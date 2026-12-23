"""Which tests support each gene set of Figure 4b, and a test of the polyamine/SAM genes as one set."""
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
from scipy import sparse

from common import *

sys.path.insert(0, os.path.join(REPO, "12_functional_enrichment"))
from lib12 import camera_pr

SETS = [("HSP70 family", "Pfam", "HSP70"), ("HSP90 family", "Pfam", "HSP90"), ("Small HSPs", "Pfam", "HSP20"),
        ("EGR transcription factors", "Pfam", "DUF3446"), ("Cytosolic ribosome", "GO", "GO:0022626"),
        ("Glutathione metabolism", "GO", "GO:0006749"), ("RIG-I-like receptor pathway", "KEGG", "map04622"),
        ("SOX / HMG-box regulators", "Pfam", "HMG_box_2"), ("Cytochrome P450", "Pfam", "p450"),
        ("Axoneme assembly", "GO", "GO:0035082")]
d, gs = genes(), gene_sets()
j = tsv(os.path.join(MESSAGES, "outputs_raw", "enrichment_joined.tsv.gz"), low_memory=False)
j = j.set_index(["source", "set_id", "contrast"])
# analysis/messages joined these from stage 12; check the primary test against its source
cam = tsv(os.path.join(S12, "rna_camera.tsv.gz")).set_index(["source", "set_id", "contrast"]).padj
assert np.allclose(cam.reindex(j.index), j.camera_padj, rtol=1e-3, equal_nan=True)

rows = []
for label, src, sid in SETS:
    for c in CONTRASTS:
        x = j.loc[(src, sid, c)]
        up = x.direction == "up"
        m = d.loc[[g for g in gs[(src, sid)] if g in d.index]]
        n = int(((m[f"padj_{c}"] < ALPHA) & ((m[f"lfc_{c}"] > 0) == up)).sum())
        ora = x.ora_up_padj if up else x.ora_down_padj
        rows.append(dict(set=label, source=src, set_id=sid, contrast=c, set_size=x.set_size, direction=x.direction,
                         significant_genes=n, camera_padj=x.camera_padj, gsea_padj=x.gsea_padj, ora_padj=ora,
                         estimated_cor_padj=x.estcor_G2_padj, estimated_cor_padj_8df=x.estcor_padj,
                         gsea_same_direction=(x.gsea_nes > 0) == up))
t = pd.DataFrame(rows)
assert t[t.gsea_padj < ALPHA].gsea_same_direction.all()
for k in ("camera", "gsea", "ora", "estimated_cor"):
    t[f"pass_{k}"] = t[f"{k}_padj"] < ALPHA
save(t, "set_support.tsv")
print(t.pivot(index="set", columns="contrast", values="significant_genes").reindex([x[0] for x in SETS])[CONTRASTS])

tested = set(d.index[d.p_DvD.notna()])
mem = {a: set(gs[(b, c)]) & tested for a, b, c in SETS}
o = [(a, b, len(mem[a]), len(mem[b]), len(mem[a] & mem[b])) for i, a in enumerate(mem) for b in list(mem)[i + 1:]]
o = pd.DataFrame(o, columns=["set_a", "set_b", "genes_a", "genes_b", "shared"])
save(o, "set_overlaps.tsv")
print(o[o.shared > 0].to_string())

# the polyamine/SAM genes as one set: stage 12's CAMERA, all tested genes as background
p = tsv(os.path.join(RAW, "polyamine_SAM_destination.tsv"))
rows = []
for c in ("DvD", "VMvVV", "MVvMM"):
    u = d[d[f"stat_{c}"].notna() & d[f"p_{c}"].notna()]
    for lab, q in [("all", p), *p.groupby("pathway")]:
        i = u.index.isin(q.gene)
        tt, pv, size = camera_pr(u[f"stat_{c}"].to_numpy(), sparse.csr_matrix(i.astype(float)[None, :]))
        rows.append(dict(contrast=c, genes=lab, set_size=size[0], camera_t=tt[0], camera_p=pv[0]))
save(pd.DataFrame(rows), "polyamine_SAM_set_test.tsv")
print(pd.DataFrame(rows))
