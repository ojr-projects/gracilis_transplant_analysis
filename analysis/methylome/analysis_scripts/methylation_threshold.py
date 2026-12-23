"""Gene-body methylation threshold calibrated on intronic CpG depletion (data for figure S14).

The method was fixed in ../README.md before this was run. No expression data are read.
Writes to outputs_raw/:
  methylation_threshold_genes.tsv.gz     per gene: level, density, CpG o/e, classes
  methylation_threshold_mixtures.tsv     fitted mixtures (1 to 3 components) and BIC
  methylation_threshold_sensitivity.tsv  threshold, fraction methylated and agreement per variant
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import style as s

RAW, OUT = s.topic_dirs(__file__)

MEDIP = os.path.join(s.REPO, "analysis", "medip_vs_rna", "outputs_raw", "medip_table.tsv.gz")
MAPPING = os.path.join(s.REPO, "08_MeDIP_mapping", "results", "mapping_summary.tsv")
LIBRARY = {"VV": "MeDIP_VV_6F", "VM": "MeDIP_VM_10F", "MV": "MeDIP_MV_6M", "MM": "MeDIP_MM_10M",
           "Input": "MeDIP_Input"}
G = list(s.GROUPS)
MIN_LEN, MIN_INPUT, MIN_INTRON, PSEUDO = 500, 10, 200, 0.5
BLOCK, N_BOOT, SEED = 50, 1000, 1


def fit(x, k, tol=1e-9, iters=5000):
    """1-D Gaussian mixture by EM, best of several quantile starts, components in rising order."""
    x, best = np.asarray(x, float), None
    for spread in (0.5, 0.35, 0.2):
        q = np.clip(0.5 + (np.arange(k) - (k - 1) / 2) * 2 * spread / max(k - 1, 1), .02, .98)
        mu, sd, w, old = np.quantile(x, q), np.full(k, x.std() / k), np.full(k, 1 / k), -np.inf
        for _ in range(iters):
            d = w * norm.pdf(x[:, None], mu, sd)
            tot = d.sum(1) + 1e-300
            ll = np.log(tot).mean()
            r = d / tot[:, None]
            n = r.sum(0)
            w, mu = n / len(x), (r * x[:, None]).sum(0) / n
            sd = np.sqrt((r * (x[:, None] - mu) ** 2).sum(0) / n) + 1e-4
            if ll - old < tol:
                break
            old = ll
        if best is None or ll > best["ll"]:
            i = np.argsort(mu)
            best = dict(k=k, w=w[i], mu=mu[i], sd=sd[i], ll=ll)
    best["bic"] = -2 * best["ll"] * len(x) + (3 * k - 1) * np.log(len(x))
    return best


def density(x, m):
    return m["w"] * norm.pdf(np.asarray(x, float)[:, None], m["mu"], m["sd"])


def boundary(x):
    """(boundary, rule, BIC-selected fit, all fits)."""
    fits = [fit(x, k) for k in (1, 2, 3)]
    m = min(fits, key=lambda f: f["bic"])
    g = np.linspace(*np.quantile(x, [.001, .999]), 8001)
    y = density(g, m).sum(1)
    top = np.flatnonzero((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:])) + 1
    if len(top) >= 2:
        a, b = np.sort(top[np.argsort(-y[top])[:2]])
        return g[a + y[a:b].argmin()], "minimum between modes", m, fits
    return crossing(fits[1]), "two-component crossing", m, fits


def crossing(two):
    """First point above the lower mean where the two components are equally likely."""
    g = np.linspace(two["mu"][0], two["mu"].max() + 4 * two["sd"].max(), 8001)
    d = density(g, two)
    return g[np.flatnonzero(d[:, 1] >= d[:, 0])[0]]


def youden(v, low):
    """Threshold with the largest J for v >= t predicting low, and AUC."""
    o = np.argsort(-v, kind="stable")
    v, low = v[o], low[o]
    last = np.r_[v[1:] != v[:-1], True]             # ties move together
    tp, fp = np.cumsum(low)[last] / low.sum(), np.cumsum(~low)[last] / (~low).sum()
    i = np.argmax(tp - fp)
    auc = np.trapezoid(np.r_[0, tp], np.r_[0, fp])
    return v[last][i], auc, tp[i], 1 - fp[i]


def kappa(a, b):
    po, pe = np.mean(a == b), a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean())
    return (po - pe) / (1 - pe)


def load():
    if not os.path.exists(MEDIP):
        raise SystemExit("medip_table.tsv.gz absent: run ../medip_vs_rna/analysis_scripts/build_medip_table.py")
    t = pd.read_csv(MEDIP, sep="\t")
    N = pd.read_csv(MAPPING, sep="\t").set_index("library")["nondup_reads"]
    ALL = pd.read_csv(MAPPING, sep="\t").set_index("library")["mapq10_reads"]
    b = t[t["element"] == "genebody"].set_index("gene_id")
    i = t[t["element"] == "intron"].set_index("gene_id")
    i = i[i["called"] >= MIN_INTRON]
    d = b[["chrom", "start", "length", "flagged", "Input"]].copy()
    n_ip = np.mean([N[LIBRARY[g]] for g in G])
    rpm = pd.DataFrame({g: (b[g] + PSEUDO) / N[LIBRARY[g]] * 1e6 for g in G})
    inp = (b["Input"] + PSEUDO) / N[LIBRARY["Input"]] * 1e6
    d["level"] = np.log2(rpm.mean(axis=1) / inp)
    for g in G:
        d[f"level_{g}"] = np.log2(rpm[g] / inp)
    d["density"] = np.log10(rpm.mean(axis=1) * n_ip / 1e6 / (b["length"] / 1000))
    dup = np.mean([(b[f"{g}_dup"] + PSEUDO) / ALL[LIBRARY[g]] for g in G], axis=0)
    d["level_dupkept"] = np.log2(dup / ((b["Input_dup"] + PSEUDO) / ALL[LIBRARY["Input"]]))
    d["cpg_oe"] = (i["nCpG"] * i["called"] / (i["nC"] * i["nG"]).where(lambda v: v > 0)).reindex(d.index)

    z = np.load(os.path.join(RAW, "cpg_counts.npz"))["x"]       # cpg_deciles.py: stage 09 bins
    genes = pd.read_csv(os.path.join(s.REPO, "handoff", "methylome", "run_details", "per_gene_profiles",
                                     LIBRARY["MV"] + ".depth.tsv.gz"), sep="\t", usecols=[0]).iloc[:, 0]
    k = [j * s.NB + b for j in (3, 5) for b in range(s.NB)]     # introns 1 and 2
    cg, ln, c, gg = (np.nansum(z[r][:, k], axis=1) for r in (0, 1, 4, 5))
    with np.errstate(divide="ignore", invalid="ignore"):
        d["cpg_oe_introns12"] = pd.Series(np.where((ln >= MIN_INTRON) & (c * gg > 0), cg * ln / (c * gg), np.nan),
                                          genes).reindex(d.index)
    keep = (d["length"] >= MIN_LEN) & (d["flagged"] == "no") & (d["Input"] >= MIN_INPUT)
    print(f"genes {len(d)}, kept {keep.sum()}, of these with intronic CpG o/e {d.loc[keep, 'cpg_oe'].notna().sum()}")
    return d[keep].sort_values(["chrom", "start"], kind="stable")


def calibrate(d, value="level", ref="cpg_oe", cut=None):
    v = d[d[ref].notna()]
    if cut is None:
        cut = boundary(v[ref].to_numpy())[0]
    low = (v[ref] < cut).to_numpy()
    t, auc, sens, spec = youden(v[value].to_numpy(), low)
    call = (v[value] >= t).to_numpy()
    return dict(genes=len(d), genes_with_cpg_oe=len(v), cpg_boundary=cut, cpg_depleted=low.mean(), threshold=t,
                auc=auc, sensitivity=sens, specificity=spec, methylated=(d[value] >= t).mean(),
                agreement=np.mean(call == low), kappa=kappa(call, low), rho=spearmanr(v[value], v[ref])[0])


def bootstrap(d, value, cut, rng):
    """Threshold and fraction methylated over blocks of neighbouring genes."""
    n = len(d) // BLOCK
    k = np.arange(n * BLOCK).reshape(n, BLOCK)
    out = []
    for _ in range(N_BOOT):
        e = d.iloc[k[rng.integers(0, n, n)].ravel()]
        v = e[e["cpg_oe"].notna()]
        t = youden(v[value].to_numpy(), (v["cpg_oe"] < cut).to_numpy())[0]
        out.append((t, (d[value] >= t).mean()))
    return np.quantile(out, [.025, .975], axis=0)


def main():
    d = load()
    cut, rule, *_ = boundary(d["cpg_oe"].dropna().to_numpy())
    anti, rule_m, *_ = boundary(d["level"].to_numpy())
    rows = []
    for name, x in (("cpg_oe", d["cpg_oe"].dropna()), ("level", d["level"]), ("density", d["density"])):
        b, r, m, fits = boundary(x.to_numpy())
        print(f"{name}: boundary {b:.3f} ({r}), selected k = {m['k']}")
        for f in fits:
            for j in range(f["k"]):
                rows.append(dict(variable=name, k=f["k"], bic=f["bic"], selected=f["k"] == m["k"], component=j + 1,
                                 weight=f["w"][j], mean=f["mu"][j], sd=f["sd"][j], boundary=b, rule=r))
    pd.DataFrame(rows).to_csv(os.path.join(RAW, "methylation_threshold_mixtures.tsv"), sep="\t", index=False,
                              float_format="%.6g")
    main_ = calibrate(d)
    band = (d["Input"] / d["length"]).pipe(lambda v: v.between(.5 * v.median(), 2 * v.median()))
    two = crossing(fit(d["cpg_oe"].dropna().to_numpy(), 2))
    V = [("primary: MeDIP over Input", main_),
         ("density (reads per kb, log10)", calibrate(d, "density")),
         ("CpG boundary - 0.05", calibrate(d, cut=cut - .05)), ("CpG boundary + 0.05", calibrate(d, cut=cut + .05)),
         ("CpG boundary: two-component crossing", calibrate(d, cut=two)),
         ("Input reads >= 20", calibrate(d[d["Input"] >= 20])), ("Input reads >= 50", calibrate(d[d["Input"] >= 50])),
         ("Input density 0.5-2x median", calibrate(d[band])), ("density, Input density 0.5-2x median", calibrate(d[band], "density")),
         ("CpG o/e from introns 1 and 2, own boundary", calibrate(d, ref="cpg_oe_introns12")),
         ("CpG o/e from introns 1 and 2, primary boundary", calibrate(d, ref="cpg_oe_introns12", cut=cut)),
         ("duplicates kept", calibrate(d, "level_dupkept"))]
    V += [(f"{g} library alone", calibrate(d, f"level_{g}")) for g in G]
    r = pd.DataFrame([dict(variant=n, **v) for n, v in V])
    rng = np.random.default_rng(SEED)
    for i, col in ((0, "level"), (1, "density")):
        q = bootstrap(d, col, cut, rng)
        r.loc[i, ["threshold_lo", "threshold_hi", "methylated_lo", "methylated_hi"]] = [*q[:, 0], *q[:, 1]]
    v = d[d["cpg_oe"].notna()]
    low, call = (v["cpg_oe"] < cut).to_numpy(), (v["level"] >= anti).to_numpy()
    r.loc[len(r)] = dict(variant="MeDIP alone: " + rule_m, genes=len(d), genes_with_cpg_oe=len(v), cpg_boundary=cut,
                         cpg_depleted=low.mean(), threshold=anti, sensitivity=call[low].mean(),
                         specificity=(~call[~low]).mean(), methylated=(d["level"] >= anti).mean(),
                         agreement=np.mean(call == low), kappa=kappa(call, low))
    r.to_csv(os.path.join(RAW, "methylation_threshold_sensitivity.tsv"), sep="\t", index=False, float_format="%.4f")
    print(r.round(3).to_string(index=False))
    L = np.array([d[f"level_{g}"] >= main_["threshold"] for g in G])
    print("same call in all four libraries at the primary threshold:", round(np.mean(L.all(0) | ~L.any(0)), 3))
    print("genes within 0.25 log2 of the threshold:", round((d["level"] - main_["threshold"]).abs().lt(.25).mean(), 3))
    g = d[["length", "Input", "level", "density", "cpg_oe"]].copy()
    g["cpg_class"] = np.where(d["cpg_oe"].isna(), "NA", np.where(d["cpg_oe"] < cut, "depleted", "not_depleted"))
    g["medip_class"] = np.where(d["level"] >= main_["threshold"], "methylated", "unmethylated")
    g.to_csv(os.path.join(RAW, "methylation_threshold_genes.tsv.gz"), sep="\t", float_format="%.5g",
             compression=dict(method="gzip", mtime=0))
    print(pd.crosstab(g["medip_class"], g["cpg_class"]))


if __name__ == "__main__":
    main()
