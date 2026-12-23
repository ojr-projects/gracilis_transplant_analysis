"""Registered tests (design_note.md). Writes to outputs_raw/: results_tests.tsv, results_signed.tsv, results_grid.tsv."""
import sys; sys.dont_write_bytecode = True      # no __pycache__ directories
from common import *
import itertools
rng = np.random.default_rng(20261222)
rna = pd.read_csv(f"{RAW}/rna_flux.tsv.gz", sep="\t")
sheet = pd.read_csv(f"{REPO}/00_setup/sample_sheet.tsv", sep="\t")
FULL = ["vst_mean", "l_len", "l_exon", "l_cds", "l_inp", "cpgd", "gc"]; BASE = FULL[:5]
rows = []


def add(block, label, d, x, y, cov, el):
    r, a, b = partial(d, x, y, cov, rng); rows.append(dict(block=block, test=label, element=el, x=x, y=y, **r)); return a, b


def strata_p(d, x, y, cov, n=1000):
    X = design(d, cov); a, b = resid(rk(d[x]), X), resid(rk(d[y]), X)
    s = d.groupby([pd.qcut(d[c], q, labels=False, duplicates="drop") for c, q in (("vst_mean", 5), ("l_len", 4), ("l_inp", 3), ("cpgd", 4))]).ngroup().to_numpy()
    o = np.argsort(s, kind="stable"); r = np.corrcoef(a, b)[0, 1]; null = []
    for _ in range(n):
        k = np.lexsort((rng.random(len(s)), s)); null.append(np.corrcoef(a[k], b[o])[0, 1])
    return r, np.mean(null), np.std(null), (1 + (np.abs(null) >= abs(r)).sum()) / (n + 1)


grids = {}
for el in ("genebody", "exon", "intron", "promoter"):
    m = medip(el).merge(rna, on="gene_id"); d = genome_order(m[m.base >= 20])
    P = el == "genebody"
    a, b = add("P1" if P else "S1", "level v total flux", d, "level", "flux_total", FULL, el)
    if P: grids["level"] = (a, b)
    for y in ("flux_between", "flux_within"): add("S1", "level v " + y, d, "level", y, FULL, el)
    add("S1", "level v between flux given within", d, "level", "flux_between", FULL + ["flux_within"], el)
    add("S2", "level v total flux, C_base", d, "level", "flux_total", BASE, el)
    if P:
        q = pd.qcut(d.vst_mean, 5, labels=False)
        for i in range(5): add("S2", f"level v total flux, expression quintile {i+1}", d[q == i].reset_index(drop=True), "level", "flux_total", FULL, el)
        r, mu, sd, pv = strata_p(d, "level", "flux_total", FULL)
        rows.append(dict(block="S2", test="level v total flux, permuted within strata", element=el, x="level", y="flux_total", n=len(d), rho=r - mu, null_sd=sd, p=pv))
        d["neg_oe"] = -d.cpg_oe; add("S6", "minus CpG o/e v total flux, C_base", d, "neg_oe", "flux_total", BASE, el)
    noinp = [c for c in FULL if c != "l_inp"]
    add("N1", "Input density v total flux", d, "l_inp", "flux_total", noinp, el)
    s = genome_order(m[m.sim_base >= 20]); s["vst_mean"] = s.sim_vst_mean
    add("N2", "level v simulated constant-dispersion flux", s, "level", "sim_total", FULL, el)
    if el == "promoter": continue
    # variance against variance
    v = genome_order(m[(m.base >= 20) & (m.ip >= 40)]); p = share_model(v); c = v[G].to_numpy(float)
    z, v["x2"] = excess(c, p); cov = FULL + ["l_ip", "level"]
    a, b = add("P2" if P else "S3", "excess MeDIP variance v total flux", v, "x2", "flux_total", cov, el)
    if P: grids["excess variance"] = (a, b)
    simc = np.array([rng.multinomial(int(n), q) for n, q in zip(v.ip, p)], float); _, v["x2_sim"] = excess(simc, p)
    add("N3", "simulated noise-only MeDIP, adjusted", v, "x2_sim", "flux_total", cov, el)
    # naive: CV of depth-scaled MeDIP v CV of normalised expression (delta method on the VST scale is not used: raw CV is what one would do)
    nc = pd.read_csv(f"{REPO}/11_contrasts/results/rna_normalised_counts.tsv", sep="\t"); nc = nc.set_index(nc.columns[0])[sheet[sheet.assay == "RNA"].library]
    w = genome_order(m[(m.base >= 1) & (m.ip >= 8)]); pw = share_model(w)
    ncv = (nc.std(axis=1) / nc.mean(axis=1)).reindex(w.gene_id).to_numpy()
    for lab, cc in (("real", w[G].to_numpy(float)), ("simulated noise only", np.array([rng.multinomial(int(n), q) for n, q in zip(w.ip, pw)], float))):
        cn = cc / cc.sum(0) * cc.sum(0).mean(); cv = cn.std(1, ddof=1) / cn.mean(1)
        rows.append(dict(block="N3", test=f"NAIVE CV v CV, no covariates, {lab} MeDIP", element=el, x="cv_medip", y="cv_rna", n=len(w), rho=stats.spearmanr(cv, ncv, nan_policy="omit")[0]))

r = pd.DataFrame(rows); r.to_csv(f"{RAW}/results_tests.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250, "display.max_colwidth", 60); print(r.round(4).to_string())

# signed co-variation ---------------------------------------------------------------------------------
med = sheet[sheet.assay == "MeDIP"].set_index("group"); rs = sheet[sheet.assay == "RNA"]
stem = {g: "vst_" + rs[rs.original_file_stem == med.original_file_stem[g]].library.iloc[0] for g in G}; print(stem)
byg = {g: ["vst_" + l for l in rs[rs.group == g].library] for g in G}
S = []
for el in ("genebody", "exon", "intron"):
    m = medip(el).merge(rna, on="gene_id"); d = genome_order(m[(m.base >= 20) & (m.ip >= 40)])
    z, _ = excess(d[G].to_numpy(float), share_model(d)); sd = np.sqrt(d.flux_total.to_numpy())[:, None]
    X = design(d, ["vst_mean", "l_len", "gc"])
    clean = lambda e: np.clip(resid(e - e.mean(1, keepdims=True), X) / sd, -4, 4)
    cor = lambda z, e: (z * e).sum() / np.sqrt((z ** 2).sum() * (e ** 2).sum())
    e4 = clean(d[[stem[g] for g in G]].to_numpy()); em = clean(np.column_stack([d[byg[g]].mean(axis=1) for g in G]))
    for lab, e in (("matched libraries", e4), ("group means", em)):
        s = np.array([cor(z, e[:, list(o)]) for o in itertools.permutations(range(4))])
        S.append(dict(element=el, test=lab, n=len(d), S=s[0], null_sd=s[1:].std(), null_max_abs=np.abs(s[1:]).max(), rank=int((np.abs(s) >= abs(s[0]) - 1e-12).sum()), of=24, p=(np.abs(s) >= abs(s[0]) - 1e-12).mean()))
    w = {g: clean(d[byg[g]].to_numpy()) for g in G}      # deviation of each mesocosm from its group mean
    s = {o: cor(z, np.column_stack([w[g][:, i] for g, i in zip(G, o)])) for o in itertools.product(range(3), repeat=4)}
    true = tuple(byg[g].index(stem[g]) for g in G); a = np.array(list(s.values()))
    S.append(dict(element=el, test="mesocosm-specific, within group", n=len(d), S=s[true], null_sd=a.std(), null_max_abs=np.abs(a).max(), rank=int((np.abs(a) >= abs(s[true]) - 1e-12).sum()), of=81, p=(np.abs(a) >= abs(s[true]) - 1e-12).mean()))
S = pd.DataFrame(S); S.to_csv(f"{RAW}/results_signed.tsv", sep="\t", index=False, float_format="%.4g"); print(S.round(4).to_string())

pr = [r[r.block == "P1"].p.iloc[0], r[r.block == "P2"].p.iloc[0], S.p.iloc[0]]
from statsmodels.stats.multitest import multipletests
print("Holm P1,P2,P3:", multipletests(pr, method="holm")[1].round(4))

# extremes --------------------------------------------------------------------------------------------
out = []
for k, (a, b) in grids.items():
    qa, qb = (np.minimum((stats.rankdata(u) - 1) * 10 // len(u), 9).astype(int) for u in (a, b)); n = len(a)
    H = lambda s: np.log2(np.histogram2d(np.roll(qa, s), qb, bins=(np.arange(11) - .5,) * 2)[0] / (n / 100))
    o = H(0); nul = np.array([H(s) for s in rng.integers(50, n - 50, 1000)]); cor4 = [(0, 0), (0, 9), (9, 0), (9, 9)]
    mx = np.abs([[h[c] for c in cor4] for h in nul]).max(1)
    for i in range(10):
        for j in range(10):
            out.append(dict(x=k, x_decile=i + 1, flux_decile=j + 1, log2_enrichment=o[i, j], null_sd=nul[:, i, j].std(), corner_p_max=(1 + (mx >= abs(o[i, j])).sum()) / 1001 if (i, j) in cor4 else np.nan))
g = pd.DataFrame(out); g.to_csv(f"{RAW}/results_grid.tsv", sep="\t", index=False, float_format="%.4g"); print(g[g.corner_p_max.notna()].round(3).to_string())
