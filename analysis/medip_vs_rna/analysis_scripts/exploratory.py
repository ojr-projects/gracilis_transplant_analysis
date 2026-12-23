"""EXPLORATORY, written after the registered tests were read. Writes outputs_raw/results_exploratory.tsv, results_flux_by_level.tsv and signed_nulls.npz.

E1  Is P1 a class difference (methylated v unmethylated genes) or a gradient? Other flux measures, annotated genes only, Input's own part.
E2  Copy number / divergent haplotypes as the source of P2 and P3. In genes with IP no higher than Input the reads are mostly background DNA, so
    they track DNA dosage and mappability, not methylation. A methylation signal should sit in the methylated genes; a dosage signal should not.
E3  Joint re-pairing for P3: 24 group pairings x 81 mesocosm choices = 1,944.
"""
import sys; sys.dont_write_bytecode = True      # no __pycache__ directories
from common import *
import itertools
rng = np.random.default_rng(5)
rna = pd.read_csv(f"{RAW}/rna_flux.tsv.gz", sep="\t")
sheet = pd.read_csv(f"{REPO}/00_setup/sample_sheet.tsv", sep="\t")
FULL = ["vst_mean", "l_len", "l_exon", "l_cds", "l_inp", "cpgd", "gc"]
m = medip("genebody").merge(rna, on="gene_id"); d = genome_order(m[m.base >= 20])
ann = pd.read_csv(f"{REPO}/03_functional_annotation/results/AgraG.emapper.annotations.gz", sep="\t", comment="#", header=None, usecols=[0])[0]
rows = []
def add(t, dd, x, y, cov):
    dd = dd.reset_index(drop=True); r, *_ = partial(dd, x, y, cov, rng); rows.append(dict(test=t, **r))

# E1: split the bimodal level distribution at its antimode
h, e = np.histogram(d.level, 60, range=(-3, 3)); hs = np.convolve(h, np.ones(5) / 5, "same"); mid = (e[1:] + e[:-1]) / 2
w = (mid > -1.7) & (mid < 0.6); cut = mid[w][hs[w].argmin()]
d["methylated"] = d.level > cut; print("antimode", round(cut, 2), "methylated", d.methylated.mean().round(3)); print(dict(zip(mid.round(1)[::2], h[::2])))
add("level v flux, methylated class only", d[d.methylated], "level", "flux_total", FULL)
add("level v flux, unmethylated class only", d[~d.methylated], "level", "flux_total", FULL)
an = d.gene_id.isin(ann); print("annotated", an.mean().round(3))
add("level v flux, eggNOG-annotated genes only", d[an], "level", "flux_total", FULL)
add("level v flux, original BRAKER genes only", d[d.gene_id <= "AgraG027176"], "level", "flux_total", FULL)
d["ldisp"] = np.log(d.disp_total); add("level v DESeq2 dispersion (~1)", d, "level", "ldisp", FULL)
d["ldw"] = np.log(d.disp_within); add("level v DESeq2 LRT statistic given within dispersion", d, "level", "lrt", FULL + ["ldw"])
add("Input density v flux given level", d, "l_inp", "flux_total", [c for c in FULL if c != "l_inp"] + ["level"])
add("level v flux, Input density not controlled", d, "level", "flux_total", [c for c in FULL if c != "l_inp"])
d["l_ipd"] = np.log((d.ip + 1) / d.length); add("IP density (not over Input) v flux, C_full", d, "l_ipd", "flux_total", FULL)

X = design(d, FULL); q = pd.qcut(d.level, 5, labels=False)
qt = []
for y in ("flux_total", "flux_between", "flux_within"):
    ly = np.log2(d[y]); raw = ly.groupby(q).mean()
    D = np.column_stack([X] + [(q == i).astype(float) for i in range(1, 5)]); co = np.linalg.lstsq(D, ly, rcond=None)[0][-4:]
    nb = len(d) // 50; bs = []
    for _ in range(200):
        i = (rng.integers(0, nb, nb)[:, None] * 50 + np.arange(50)).ravel(); bs.append(np.linalg.lstsq(D[i], ly.to_numpy()[i], rcond=None)[0][-4:])
    bs = np.array(bs); ci = np.quantile(bs, [.025, .975], axis=0)
    for i in range(5): qt.append(dict(measure=y, quintile=i + 1, unadjusted=raw[i] - raw[0], adjusted=co[i - 1] if i else 0, lo=ci[0, i - 1] if i else 0, hi=ci[1, i - 1] if i else 0))
    bs = bs[:, -1]
    print(y, "log2 variance, quintile 5 v 1: unadjusted %.2f adjusted %.2f [%.2f, %.2f]" % (raw[4] - raw[0], co[-1], *np.quantile(bs, [.025, .975])), "adjusted by quintile", co.round(2))
pd.DataFrame(qt).to_csv(f"{RAW}/results_flux_by_level.tsv", sep="\t", index=False, float_format="%.4g")
f = d.groupby(q).agg(level=("level", "median"), genes=("base", "size"), sig=("lrt_padj", lambda v: (v < .05).mean()), base=("base", "median")); print(f.round(3))
print("LRT padj<0.05: methylated %.3f unmethylated %.3f" % ((d.lrt_padj[d.methylated] < .05).mean(), (d.lrt_padj[~d.methylated] < .05).mean()))
Xb = design(d, FULL); y = rk(d.flux_total); r0 = resid(y, design(d, ["vst_mean"])); r1 = resid(y, np.column_stack([design(d, ["vst_mean"]), spl(d.level)])); r2 = resid(y, Xb); r3 = resid(y, np.column_stack([Xb, spl(d.level)]))
print("rank R2: expression %.3f, +level %.3f | all covariates %.3f, +level %.3f" % tuple(1 - r.var() / y.var() for r in (r0, r1, r2, r3)))

# E2 / E3
med = sheet[sheet.assay == "MeDIP"].set_index("group"); rs = sheet[sheet.assay == "RNA"]
byg = {g: ["vst_" + l for l in rs[rs.group == g].library] for g in G}
true = tuple(byg[g].index("vst_" + rs[rs.original_file_stem == med.original_file_stem[g]].library.iloc[0]) for g in G)
v = genome_order(m[(m.base >= 20) & (m.ip >= 40)]); p = share_model(v); z, v["x2"] = excess(v[G].to_numpy(float), p); v["methylated"] = v.level > cut
print(v.groupby("methylated").agg(n=("ip", "size"), ip=("ip", "median"), x2=("x2", "mean")))
sd = np.sqrt(v.flux_total.to_numpy())[:, None]; X = design(v, ["vst_mean", "l_len", "gc"])
E12 = v[[c for g in G for c in byg[g]]].to_numpy(); E12 = np.clip(resid(E12 - E12.mean(1, keepdims=True), X) / sd, -4, 4)
N = v.ip.to_numpy(); Rexp = E12.reshape(-1, 4, 3); big = v.x2.to_numpy() > np.quantile(v.x2, .95)
nulls = {}
def signed(k, lab):
    zz = z[k]; e = Rexp[k]; s = {}
    zc = zz / 1.0
    for o in itertools.permutations(range(4)):
        for w in itertools.product(range(3), repeat=4):
            q = np.column_stack([e[:, g, w[g]] for g in range(4)])[:, list(o)]; q = q - q.mean(1, keepdims=True)
            s[o, w] = (zc * q).sum() / np.sqrt((zc ** 2).sum() * (q ** 2).sum())
    t = s[(0, 1, 2, 3), true]; a = np.array(list(s.values())); nulls[lab] = np.r_[t, a]
    q = np.column_stack([e[:, g, true[g]] for g in range(4)]); q = q - q.mean(1, keepdims=True); mu = N[k][:, None] * p[k]
    slope = (np.sqrt(mu) * q * zz).sum() / (mu * q ** 2).sum()                # change of ln(methylation share) per gene SD of expression
    rows.append(dict(test="signed, " + lab, n=int(k.sum()), rho=t, null_sd=a.std(), p=(np.abs(a) >= abs(t) - 1e-12).mean(), slope=slope))
al = np.ones(len(v), bool); me = v.methylated.to_numpy(); fx = v.flux_total.to_numpy()
signed(al, "all genes, 1,944 joint re-pairings"); signed(me, "methylated class"); signed(~me, "unmethylated class (IP at background)")
signed(al & ~big, "without the 5% most variable MeDIP genes"); signed(fx < np.quantile(fx, .9), "without the 10% highest-flux genes")
signed(v.gene_id.isin(ann).to_numpy(), "annotated genes")
cov = FULL + ["l_ip", "level"]
add("excess variance v flux, methylated class", v[me], "x2", "flux_total", cov); add("excess variance v flux, unmethylated class", v[~me], "x2", "flux_total", cov)
add("excess variance v flux, without the 5% most variable MeDIP genes", v[~big], "x2", "flux_total", cov)
r = pd.DataFrame(rows); r.to_csv(f"{RAW}/results_exploratory.tsv", sep="\t", index=False, float_format="%.4g"); pd.set_option("display.width", 220); print(r.round(4).to_string())
np.savez(f"{RAW}/signed_nulls.npz", **{k.split(",")[0].split(" (")[0]: v for k, v in nulls.items()})
