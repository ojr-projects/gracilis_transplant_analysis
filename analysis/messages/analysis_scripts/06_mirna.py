"""Which miRNAs change (stage 11), by conservation, arm and family. No target predictions: the stage 12 gate failed."""
from scipy import stats

from common import *

k = tsv(f"{REPO}/06_miRNA_targets_network/results/mirna_classes.tsv", index_col="mirna")
d = k[["arm_type", "conservation", "family", "mean_cpm"]].copy()
for c in CONTRASTS:
    t = tsv(f"{S11}/mirna_{c}.tsv", index_col="id")
    d["baseMean"] = t.baseMean.reindex(d.index).fillna(d.get("baseMean"))
    for a, b in [("log2FC", "lfc"), ("pvalue", "p"), ("padj", "padj")]:
        d[f"{b}_{c}"] = t[a]
s = {c: d[f"padj_{c}"] < .05 for c in CONTRASTS}
d["any_sig"] = pd.DataFrame(s).any(axis=1)
save(d[d.any_sig].sort_values("p_DvD").reset_index(), "mirna_significant.tsv", table=True)
rows = []
for c in CONTRASTS:
    for (cons, arm), g in d.groupby(["conservation", "arm_type"]):
        q = g[f"padj_{c}"] < .05
        rows.append(dict(contrast=c, conservation=cons, arm=arm, tested=int(g[f"p_{c}"].notna().sum()), up=int((q & (g[f"lfc_{c}"] > 0)).sum()),
                         down=int((q & (g[f"lfc_{c}"] < 0)).sum()), median_lfc=g[f"lfc_{c}"].median(),
                         median_lfc_cpm10=g.loc[g.mean_cpm >= 10, f"lfc_{c}"].median(), n_cpm10=int((g.mean_cpm >= 10).sum())))
x = pd.DataFrame(rows)
save(x, "mirna_counts_by_class.tsv", table=True)
print(x[(x.up + x.down) > 0].to_string())
f = d[d.conservation.eq("conserved") & d.arm_type.eq("mature") & d.p_DvD.notna()].groupby("family")
fam = pd.DataFrame({"mature_loci_tested": f.size(), "median_lfc_DvD": f.lfc_DvD.median(), "up_DvD": f.apply(lambda g: int(((g.padj_DvD < .05) & (g.lfc_DvD > 0)).sum())),
                    "down_DvD": f.apply(lambda g: int(((g.padj_DvD < .05) & (g.lfc_DvD < 0)).sum())),
                    "up_OvO": f.apply(lambda g: int(((g.padj_OvO < .05) & (g.lfc_OvO > 0)).sum())), "down_OvO": f.apply(lambda g: int(((g.padj_OvO < .05) & (g.lfc_OvO < 0)).sum())),
                    "total_cpm": f.mean_cpm.sum()}).sort_values(["up_DvD", "down_DvD"], ascending=False)
save(fam.reset_index(), "mirna_families.tsv", table=True)
print(fam[(fam[["up_DvD", "down_DvD", "up_OvO", "down_OvO"]] > 0).any(axis=1)].to_string())
q = s["DvD"]
ct = pd.crosstab(d.arm_type[q], np.where(d.lfc_DvD[q] > 0, "up", "down"))
print(ct, "Fisher p", stats.fisher_exact(ct)[1])
b = s["VMvVV"] & s["MVvMM"]
opp = np.sign(d.lfc_VMvVV) != np.sign(d.lfc_MVvMM)
ok = d.p_VMvVV.notna() & d.p_MVvMM.notna()
z = [("DvD significant arm x direction Fisher p", stats.fisher_exact(ct)[1]), ("significant in both single-transplant contrasts", int(b.sum())),
     ("  of which opposite direction (tracks soil)", int((b & opp).sum())),
     ("Spearman VMvVV vs MVvMM log2FC, all tested, mean CPM >= 10", d[ok & (d.mean_cpm >= 10)].lfc_VMvVV.corr(d[ok & (d.mean_cpm >= 10)].lfc_MVvMM, method="spearman")),
     ("OvO and DvD both significant", int((s["OvO"] & s["DvD"]).sum()))]
z = pd.DataFrame(z, columns=["quantity", "value"]); save(z, "mirna_summary.tsv", table=True); print(z.to_string())
print(d[d.family.str.contains("210")][["arm_type", "mean_cpm", "lfc_DvD", "padj_DvD"]])
n = tsv(f"{S11}/mirna_design.tsv"); print(n.to_string())
