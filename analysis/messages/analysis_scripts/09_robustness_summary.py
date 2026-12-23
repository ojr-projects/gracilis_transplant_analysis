"""Which primary calls also pass the stricter readings, and which genes sit behind the P450 / steroid / ketone-body sets."""
from common import *

t = tsv(os.path.join(RAW, "enrichment_joined.tsv.gz"))
p = t[t.camera_padj < .05].copy()
p["gsea"] = p.gsea_padj < .05
p["ora"] = np.where(p.direction == "up", p.ora_up_padj, p.ora_down_padj) < .05
p["estcor_G2"], p["estcor"] = p.estcor_G2_padj < .05, p.estcor_padj < .05
a = p.groupby(["contrast", "direction"]).agg(camera=("set_id", "size"), and_gsea=("gsea", "sum"), and_ora=("ora", "sum"),
    and_estcor_G2=("estcor_G2", "sum"), and_estcor_8df=("estcor", "sum"), without_any_sig_gene=("n_sig_dir", lambda x: int((x == 0).sum()))).reset_index()
save(a, "robustness_counts.tsv", table=True)
print(a.to_string())
s = p[p.estcor_G2].sort_values(["contrast", "direction", "estcor_G2_padj"])[["contrast", "direction", "source", "set_id", "set_name", "set_size", "n_sig_dir", "camera_padj", "gsea_padj", "ora_up_padj", "ora_down_padj", "inter_gene_cor", "estcor_G2_padj", "estcor_padj"]]
save(s, "sets_passing_estimated_correlation_G2.tsv", table=True)
print(s.to_string(float_format=lambda v: f"{v:.2g}"))
d, gs = genes(), gene_sets().set_index(["source", "set_id"]).members
f = {k: set(gs[k]) for k in [("Pfam", "p450"), ("KEGG", "map00140"), ("KEGG", "map00072"), ("KEGG", "map00591"), ("KEGG", "map00590"), ("Pfam", "Collagen")]}
rows = []
for c in ["OvO", "DvD"]:
    for k, m in f.items():
        g = [x for x in d.index[d[f"padj_{c}"] < .05] if x in m]
        rows.append(dict(contrast=c, set_id=k[1], set_size=len(m), significant=len(g), up=int((d.loc[g, f"lfc_{c}"] > 0).sum()), are_p450=len(set(g) & f[("Pfam", "p450")]),
                         named_RDH5=int((d.name[g] == "RDH5").sum()), are_short_chain_dehydrogenases=int(d.pfam[g].fillna("").str.contains("adh_short").sum()), names=",".join(sorted(set(d.name[g].fillna("unnamed"))))))
r = pd.DataFrame(rows)
save(r, "p450_ketone_set_composition.tsv", table=True)
print(r.to_string())
print(t[t.set_id.eq("Collagen")][["contrast", "direction", "camera_padj", "gsea_padj", "ora_up_padj", "ora_down_padj"]].to_string())
