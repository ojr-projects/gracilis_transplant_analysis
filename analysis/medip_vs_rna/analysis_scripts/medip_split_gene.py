"""Step 1b, MeDIP only: is the excess between-library variance a property of the locus?

Read thinning shows only that the excess is not Poisson noise of that count; reads in the two halves share
the same positions. Here two DISJOINT stretches are compared: intron 1 against intron 2 of the same gene
(>= 200 bp apart, so no extended read is in both), and gene bodies of neighbouring genes. If a gene's
methylation really differs between libraries, or its copy number does, the deviations should agree.
Also: MeDIP level against CpG density and CpG o/e (does the IP behave like an IP?).
"""
import os
import numpy as np, pandas as pd
from scipy import stats
TOPIC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.dirname(os.path.dirname(TOPIC)); RAW = os.path.join(TOPIC, "outputs_raw")
G = ["VV", "VM", "MV", "MM"]
sheet = pd.read_csv(f"{REPO}/00_setup/sample_sheet.tsv", sep="\t")
lib = sheet[sheet.assay == "MeDIP"].set_index("group")["library"]
nd = pd.read_csv(f"{REPO}/08_MeDIP_mapping/results/mapping_summary.tsv", sep="\t").set_index("library").nondup_reads
rng = np.random.default_rng(2)


def dev(c, tot):
    p = tot / tot.sum(); mu = c.sum(1, keepdims=True) * p
    z = (c - mu) / np.sqrt(mu)
    return z, (z ** 2).sum(1)


def concord(a, b, tot, label):
    out = []
    for lo in (20, 80, 200):
        k = (a.sum(1) >= lo) & (b.sum(1) >= lo)
        if k.sum() < 100: continue
        za, xa = dev(a[k], tot); zb, xb = dev(b[k], tot)
        r = np.mean([stats.pearsonr(za[:, j], zb[:, j])[0] for j in range(4)])
        def boot():
            i = rng.integers(0, k.sum(), k.sum())
            return np.mean([np.corrcoef(za[i, j], zb[i, j])[0, 1] for j in range(4)])
        bs = [boot() for _ in range(300)]
        out.append(dict(pair=label, min_total=lo, genes=int(k.sum()), signed_r=r, lo=np.quantile(bs, .025), hi=np.quantile(bs, .975),
                        variance_rho=stats.spearmanr(xa, xb)[0]))
    return out


bed = {k: pd.read_csv(f"{REPO}/handoff/genome/run_details/features/{k}.bed", sep="\t", header=None,
                      names=["chrom", "start", "end", "gene_id", "score", "strand"]).drop_duplicates("gene_id").set_index("gene_id") for k in ("intron1", "intron2")}
cols = [f"{k}_{i:02d}" for k in ("intron1", "intron2") for i in range(1, 21)]
cnt = {}
for g in G:
    d = pd.read_csv(f"{REPO}/handoff/methylome/run_details/per_gene_profiles/{lib[g]}.depth.tsv.gz", sep="\t", usecols=["gene_id"] + cols, index_col=0)
    for k in bed:
        L = (bed[k].end - bed[k].start).reindex(d.index)
        cnt[g, k] = d[[c for c in cols if c.startswith(k)]].mean(axis=1) * L * nd[lib[g]] / 1e6 / 200
A = np.column_stack([cnt[g, "intron1"] for g in G]); Bm = np.column_stack([cnt[g, "intron2"] for g in G])
idx = d.index
b1, b2 = bed["intron1"].reindex(idx), bed["intron2"].reindex(idx)
gap = np.maximum(b2.start - b1.end, b1.start - b2.end)
t = pd.read_csv(f"{RAW}/medip_table.tsv.gz", sep="\t")
bad = set(t[(t.element == "genebody") & (t.flagged != "no")].gene_id)
ok = (gap >= 200).to_numpy() & ~np.isnan(A).any(1) & ~np.isnan(Bm).any(1) & ~idx.isin(bad)
gb = t[(t.element == "genebody") & (t.flagged == "no")].sort_values(["chrom", "start"]).reset_index(drop=True)
tot = gb[G].sum().to_numpy(float)
res = concord(A[ok], Bm[ok], tot, "intron 1 v intron 2, same gene")
n = gb.shift(-1)
k = (n.chrom == gb.chrom) & (n.start - gb.end >= 400)
near = k & (n.start - gb.end < 20000)
res += concord(gb.loc[near, G].to_numpy(float), n.loc[near, G].to_numpy(float), tot, "neighbouring gene bodies (0.4-20 kb apart)")
i = rng.permutation(np.flatnonzero(k)); m = len(i) // 2
res += concord(gb.loc[i[:m], G].to_numpy(float), gb.loc[i[m:2 * m], G].to_numpy(float), tot, "random gene pairs (null)")
r = pd.DataFrame(res); r.to_csv(f"{RAW}/medip_split_gene.tsv", sep="\t", index=False, float_format="%.4g"); print(r.round(3).to_string())

print("\nLevel v CpG (MeDIP and sequence only); level = log2 (sum IP + 1)/(Input + 1), rows with Input >= 10")
for el in ("promoter", "exon", "intron", "genebody"):
    d = t[(t.element == el) & (t.flagged == "no") & (t.Input >= 10)].copy()
    d["lev"] = np.log2((d[G].sum(axis=1) + 1) / (d.Input + 1)); d["cpgd"] = d.nCpG / d.length
    d["oe"] = d.nCpG * d.called / (d.nC * d.nG).clip(lower=1)
    q = pd.qcut(d.cpgd, 5, labels=False); q2 = pd.qcut(d.oe, 5, labels=False)
    print(el, len(d), "rho cpg dens %.3f  rho o/e %.3f  rho length %.3f rho Input dens %.3f" % tuple(stats.spearmanr(d.lev, v)[0] for v in (d.cpgd, d.oe, d.length, d.Input / d.length)),
          "| median level by CpG-density quintile", d.groupby(q).lev.median().round(2).tolist(), "by o/e quintile", d.groupby(q2).lev.median().round(2).tolist(),
          "| level pct 5/25/50/75/95", d.lev.quantile([.05, .25, .5, .75, .95]).round(2).tolist())
