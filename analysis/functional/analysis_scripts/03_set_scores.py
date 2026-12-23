"""Gene-set scores per library (overview heat map) and the numbers behind OPEN_LEADS.md.

Score: genes with baseMean >= 10; log2(normalised count + 1); z score of each gene over the 12 libraries
(sd with n - 1); mean over the genes of the set. Variance shares are those of a balanced two-way layout
(destination, origin, their interaction, libraries within group) and describe the score, not a test."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
from common import *

BLOCKS = [
    ("Follow the soil", [("HSP70 family", "Pfam", "HSP70"), ("HSP90 family", "Pfam", "HSP90"),
        ("Small HSPs", "Pfam", "HSP20"), ("Protein folding", "GO", "GO:0006457"),
        ("EGR transcription factors", "Pfam", "DUF3446"), ("Glutathione metabolism", "GO", "GO:0006749"),
        ("RIG-I-like receptor pathway", "KEGG", "map04622"), ("SOX / HMG-box regulators", "Pfam", "HMG_box_2")]),
    ("Differs by origin", [("Cytochrome P450", "Pfam", "p450")]),
    ("Follow neither", [("Epithelium development", "GO", "GO:0060429"),
        ("Circulatory system development", "GO", "GO:0072359"), ("Neuron development", "GO", "GO:0048666"),
        ("Ion transport", "GO", "GO:0006811"), ("Signal transduction", "GO", "GO:0007165"),
        ("Axoneme assembly (cilium)", "GO", "GO:0035082"), ("Meiosis I", "GO", "GO:0007127"),
        ("Proteasome", "KEGG", "map03050")])]
d, n, gs = genes(), counts(), gene_sets()
z = np.log2(n[d.baseMean.reindex(n.index) >= 10] + 1)
z = z.sub(z.mean(axis=1), axis=0).div(z.std(axis=1), axis=0).dropna()
G = np.array([group(x) for x in z.columns])
o, e = np.where([g[0] == "V" for g in G], 1, -1), np.where([g[1] == "V" for g in G], 1, -1)
rows = []
for block, sets in BLOCKS:
    for label, src, sid in sets:
        m = [g for g in gs[(src, sid)] if g in z.index]
        y = z.loc[m].mean()
        v = y.to_numpy() - y.mean()
        ss = (v ** 2).sum()
        share = lambda x: 12 * (v * x).mean() ** 2 / ss
        r = dict(block=block, set=label, source=src, set_id=sid, genes=len(m), **y.to_dict())
        r |= dict(share_destination=share(e), share_origin=share(o), share_interaction=share(o * e))
        r["share_within_group"] = 1 - r["share_destination"] - r["share_origin"] - r["share_interaction"]
        for c in ("DvD", "OvO"):
            r[f"significant_{c}"] = int((d.loc[m, f"padj_{c}"] < ALPHA).sum())
        rows.append(r)
t = pd.DataFrame(rows)
save(t, "set_scores_by_library.tsv")
pd.set_option("display.width", 220, "display.max_columns", 40)
print(t.drop(columns=["source", "set_id", "block"]).round(2).to_string())
# same construction as analysis/messages: must agree
m = tsv(os.path.join(MESSAGES, "outputs_raw", "module_scores_by_library.tsv"), index_col="module")
assert np.allclose(m.loc["HSP70 family (Pfam)", list(z.columns)].astype(float),
                   t.set_index("set").loc["HSP70 family", list(z.columns)].astype(float), atol=1e-3)

s = t.set_index("set").loc[["Axoneme assembly (cilium)", "Meiosis I", "Proteasome"], list(z.columns)].astype(float)
save(s.T.corr().reset_index(), "lead_score_correlations.tsv")
print(s.T.corr().round(3))
j = tsv(os.path.join(MESSAGES, "outputs_raw", "enrichment_joined.tsv.gz"), low_memory=False)
q = j[(j.contrast == "OvO") & j.set_id.isin(["GO:0035082", "GO:0007127", "map03050", "GO:0042073"])]
q = q[["set_id", "set_name", "set_size", "direction", "camera_padj", "gsea_padj", "ora_up_padj", "estcor_G2_padj", "ora_up_overlap", "ora_down_overlap"]]
save(q, "lead_origin_tests.tsv")
print(q.to_string())
