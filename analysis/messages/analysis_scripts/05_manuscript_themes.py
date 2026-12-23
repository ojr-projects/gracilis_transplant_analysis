"""The manuscript's and repair's functional themes in the re-run, all contrasts, all tests.

Terms above stage 12's upper size bound (2,000 genes) were not tested there; for those CAMERA (same function, 0.01) and
over-representation are computed here on the same background, uncorrected for multiple testing, and marked tested_in=here.
"""
from common import *
from lib12 import camera_pr, ora
from scipy import sparse

d = genes()
j = tsv(os.path.join(RAW, "enrichment_joined.tsv.gz")).set_index(["contrast", "source", "set_id"])
gs = gene_sets().set_index(["source", "set_id"])
T = [("manuscript Fig 4", "GO", x) for x in ["GO:0072359", "GO:0060429", "GO:0006811", "GO:0048666", "GO:0007165"]]
T += [("manuscript Fig 4 (sub-term)", "GO", x) for x in ["GO:0002009", "GO:0008015", "GO:0001944", "GO:0007399"]]
T += [("manuscript: said absent", "GO", x) for x in ["GO:0031072", "GO:0009408", "GO:0034605"]]
T += [("repair Fig 4", "GO", x) for x in ["GO:0006457", "GO:0006596", "GO:0006595", "GO:0006555", "GO:0000096"]]
T += [("repair Fig 4", "KEGG", x) for x in ["map00270", "map00330"]]
T += [("repair SRh", "Pfam", "Ammonium_transp"), ("repair SRh", "GO", "GO:0008519")]
T += [("new list", "KEGG", x) for x in ["map00140", "map00072", "map03010", "map03050", "map00190"]]
T += [("new list", "GO", x) for x in ["GO:0035082", "GO:0007127", "GO:0022626"]] + [("new list", "Pfam", "p450")]
bg = set(gs.loc["GO"].members.explode())
rows = []
for w, s, i in T:
    if (s, i) not in gs.index:
        print("absent from gene sets:", s, i); continue
    r = gs.loc[(s, i)]
    for c in CONTRASTS:
        b = {"claim": w, "source": s, "set_id": i, "set_name": r.set_name, "contrast": c}
        if (c, s, i) in j.index:
            q = j.loc[(c, s, i)]
            b |= dict(tested_in="stage 12", set_size=q.set_size, direction=q.direction, camera_t=q.camera_t, camera_padj=q.camera_padj,
                      gsea_padj=q.gsea_padj, estcor_G2_padj=q.estcor_G2_padj, ora_up_padj=q.ora_up_padj, ora_down_padj=q.ora_down_padj,
                      n_up=q.ora_up_overlap, n_down=q.ora_down_overlap)
        else:
            g = [x for x in d.index[d[f"p_{c}"].notna()] if x in bg]
            m = np.isin(g, r.members)
            M = sparse.csr_matrix(m.astype(float))
            t, p, n = camera_pr(d.loc[g, f"stat_{c}"], M)
            sg, l = d.loc[g, f"padj_{c}"] < .05, d.loc[g, f"lfc_{c}"]
            ku, *_, pu = ora(M, sg & (l > 0)); kd, *_, pd_ = ora(M, sg & (l < 0))
            b |= dict(tested_in="here (p, not adjusted)", set_size=n[0], direction="up" if t[0] > 0 else "down", camera_t=t[0], camera_padj=p[0],
                      ora_up_padj=pu[0], ora_down_padj=pd_[0], n_up=ku[0], n_down=kd[0])
        rows.append(b)
o = pd.DataFrame(rows)
save(o, "themes_all_contrasts.tsv", table=True)
pd.set_option("display.width", 260, "display.max_columns", 40, "display.max_colwidth", 40, "display.max_rows", 300)
print(o.drop(columns=["claim"]).to_string(float_format=lambda v: f"{v:.2g}"))
