"""One row per tested gene: annotation, group means, five contrasts, response class, expression rank.

Response classes use padj < 0.05 in the stage 11 tables:
  destination_both     VMvVV and MVvMM both significant, opposite signs (tracks the soil from either origin)
  transplant_both      both significant, same sign (responds to being moved, whichever way)
  VMvVV_only / MVvMM_only   significant in one single-transplant contrast only
  origin               OvO significant; origin_fixed adds: DvD not significant and same sign of V-M in both soils
  interaction          SvC significant. With four groups, Change vs Static IS the origin x destination interaction:
                       SvC = ((VM+MV)-(VV+MM))/2 = -[(VV-VM)-(MV-MM)]/2
"""
from common import *

d = None
for c in CONTRASTS:
    t = tsv(f"{S11}/rna_{c}.tsv", index_col="id")
    if d is None:
        d = t[["baseMean"]].copy()
    for k, n in [("log2FC", "lfc"), ("lfcSE", "se"), ("stat", "stat"), ("pvalue", "p"), ("padj", "padj")]:
        d[f"{n}_{c}"] = t[k]
d.index.name = "gene"
n = tsv(f"{S11}/rna_normalised_counts.tsv", index_col="id").loc[d.index]
for g in GROUPS:
    d[f"mean_{g}"] = n.filter(regex=f"^RNA_{g}_").mean(axis=1)
d["min_lib"], d["max_lib"] = n.min(axis=1), n.max(axis=1)
d["libs_ge10"] = (n >= 10).sum(axis=1)
d["expr_pct"] = d.baseMean.rank(pct=True).mul(100).round(1)
e = eggnog().reindex(d.index)
d["name"], d["description"], d["pfam"], d["KO"] = e.Preferred_name, e.Description, e.PFAMs, e.KEGG_ko
d["seed_ortholog"], d["max_annot_lvl"], d["eggnog_evalue"] = e.seed_ortholog, e.max_annot_lvl, e.evalue
gi = tsv(f"{REPO}/handoff/genome/gene_info.tsv", index_col="gene_id")
d = d.join(gi[["chrom", "start", "end", "strand", "cds_len"]])
d["rescued"] = d.index.isin(tsv(f"{REPO}/02_gene_calling/results/rescued_genes.tsv").gene_id)
lo = liftover().dropna().groupby("AgraG_gene_id").maker_gene_id.agg(",".join)
d["old_ids"] = lo.reindex(d.index)

sig = {c: d[f"padj_{c}"].lt(0.05).fillna(False) for c in CONTRASTS}
sgn = {c: np.sign(d[f"lfc_{c}"]) for c in CONTRASTS}
b = sig["VMvVV"] & sig["MVvMM"]
d["single_class"] = np.select(
    [b & (sgn["VMvVV"] != sgn["MVvMM"]), b & (sgn["VMvVV"] == sgn["MVvMM"]), sig["VMvVV"], sig["MVvMM"]],
    ["destination_both", "transplant_both", "VMvVV_only", "MVvMM_only"], "none")
vV, vM = np.log2((d.mean_VV + 1) / (d.mean_MV + 1)), np.log2((d.mean_VM + 1) / (d.mean_MM + 1))
d["origin_lfc_in_V"], d["origin_lfc_in_M"] = vV, vM
d["origin_sig"], d["dest_sig"], d["interaction_sig"] = sig["OvO"], sig["DvD"], sig["SvC"]
d["origin_fixed"] = sig["OvO"] & ~sig["DvD"] & (np.sign(vV) == np.sign(vM))
save(d.reset_index(), "gene_master.tsv.gz")

rows = [("tested genes", int(d.p_DvD.notna().sum())), ("annotated by eggNOG", int(d.description.notna().sum()))]
for c in CONTRASTS:
    rows.append((f"{c} significant", int(sig[c].sum())))
    rows.append((f"{c} significant, up", int((sig[c] & (sgn[c] > 0)).sum())))
    rows.append((f"{c} significant and |log2FC|>=1", int((sig[c] & d[f"lfc_{c}"].abs().ge(1)).sum())))
    rows.append((f"{c} significant, with description", int((sig[c] & d.description.notna()).sum())))
for k, v in d.single_class.value_counts().items():
    rows.append((f"single-transplant class: {k}", int(v)))
rows += [("OvO significant and DvD significant", int((sig["OvO"] & sig["DvD"]).sum())),
         ("OvO significant, DvD not, same sign in both soils (origin_fixed)", int(d.origin_fixed.sum())),
         ("OvO significant, same sign in both soils", int((sig["OvO"] & (np.sign(vV) == np.sign(vM))).sum())),
         ("OvO significant, |origin LFC| >= 0.58 same sign in both soils",
          int((sig["OvO"] & (np.sign(vV) == np.sign(vM)) & (np.minimum(vV.abs(), vM.abs()) >= .58)).sum()))]
only = d[d.single_class.isin(["VMvVV_only", "MVvMM_only"])]
opp = {k: (np.sign(g.lfc_VMvVV) != np.sign(g.lfc_MVvMM)).mean() for k, g in only.groupby("single_class")}
for k, v in opp.items():
    rows.append((f"{k}: fraction with opposite (destination-tracking) sign in the other contrast", round(v, 3)))
nom = (d.p_VMvVV < .05) & (d.p_MVvMM < .05)
rows.append(("nominal p<0.05 in both, opposite sign", int((nom & (sgn["VMvVV"] != sgn["MVvMM"])).sum())))
rows.append(("nominal p<0.05 in both, same sign", int((nom & (sgn["VMvVV"] == sgn["MVvMM"])).sum())))
ok = d.p_VMvVV.notna() & d.p_MVvMM.notna()
rows.append(("Spearman VMvVV vs MVvMM Wald statistic, all genes",
             round(d.stat_VMvVV[ok].corr(d.stat_MVvMM[ok], method="spearman"), 3)))
uni = sig["VMvVV"] | sig["MVvMM"]
rows.append(("Spearman of log2FC, genes significant in either", round(d.lfc_VMvVV[uni].corr(d.lfc_MVvMM[uni], method="spearman"), 3)))
x = -d.lfc_VMvVV[uni]; y = d.lfc_MVvMM[uni]
rows.append(("same genes: median |log2FC| V-origin response / M-origin response", round(float((x.abs().median()) / y.abs().median()), 3)))
s = pd.DataFrame(rows, columns=["quantity", "value"])
save(s, "response_classes.tsv", table=True)
print(s.to_string())
