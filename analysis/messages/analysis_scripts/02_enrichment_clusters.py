"""Join the four stage 12 RNA tests per set, add the post hoc G-2 df reading, and cluster the primary calls.

Robustness columns: camera_padj (primary, fixed inter-gene correlation 0.01), gsea_padj, ora_up/down_padj,
estcor_padj (estimated correlation, 8 df), estcor_G2_padj (same t, G-2 df; post hoc, not pre-registered),
n_sig_dir = genes of the set with padj < 0.05 in the set's direction.
Clusters: CAMERA padj < 0.05 sets of one contrast and direction, all four sources together, average linkage on
1 - (Jaccard + overlap coefficient)/2 of the tested member genes, cut at 0.75. Named by the member with the smallest p.
"""
from scipy import stats
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

from common import *
from lib12 import bh

key = ["contrast", "source", "set_id"]
rd = lambda n: tsv(f"{S12}/rna_{n}.tsv.gz")
cam = rd("camera")[key + ["set_name", "namespace", "set_size", "background_size", "direction", "statistic", "pvalue", "padj"]]
cam = cam.rename(columns={"statistic": "camera_t", "pvalue": "camera_p", "padj": "camera_padj"})
g = rd("gsea")[key + ["statistic", "padj"]].rename(columns={"statistic": "gsea_nes", "padj": "gsea_padj"})
e = rd("camera_estimated_cor")[key + ["statistic", "inter_gene_cor", "pvalue", "padj", "background_size"]]
e["p2"] = 2 * stats.t.sf(e.statistic.abs(), e.background_size - 2)
e["estcor_G2_padj"] = e.groupby(["contrast", "source"]).p2.transform(lambda s: bh(s.to_numpy()))
e = e.rename(columns={"statistic": "estcor_t", "padj": "estcor_padj"})[key + ["estcor_t", "inter_gene_cor", "estcor_padj", "estcor_G2_padj"]]
o = rd("ora")
o = o.pivot_table(index=key, columns="tested_direction", values=["padj", "statistic", "overlap"])
o.columns = [f"ora_{b}_{ {'statistic': 'fold'}.get(a, a)}" for a, b in o.columns]
t = cam.merge(g, on=key).merge(e, on=key).merge(o.reset_index(), on=key, how="left")
t["n_sig_dir"] = np.where(t.direction == "up", t.ora_up_overlap, t.ora_down_overlap)
print("sets passing G-2 version:", int((t.estcor_G2_padj < .05).sum()), "of which primary",
      int(((t.estcor_G2_padj < .05) & (t.camera_padj < .05)).sum()))
save(t, "enrichment_joined.tsv.gz")

m = genes()
sets = gene_sets().set_index(["source", "set_id"]).members
rows = []
for (c, dr), s in t[t.camera_padj < .05].groupby(["contrast", "direction"]):
    tested = set(m.index[m[f"p_{c}"].notna()])
    mem = [set(sets[(a, b)]) & tested for a, b in zip(s.source, s.set_id)]
    n = len(s)
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i):
            k = len(mem[i] & mem[j])
            D[i, j] = D[j, i] = 1 - (k / len(mem[i] | mem[j]) + k / min(len(mem[i]), len(mem[j]))) / 2
    lab = fcluster(linkage(squareform(D), "average"), .75, "distance") if n > 1 else [1]
    s = s.assign(cl=lab)
    order = s.groupby("cl").camera_p.min().sort_values().index
    for r, k in enumerate(order, 1):
        q = s[s.cl == k].sort_values("camera_p")
        for rank, (_, x) in enumerate(q.iterrows(), 1):
            rows.append({"cluster": f"{c}_{dr}_{r}", "cluster_sets": len(q), "rank_in_cluster": rank, **x.drop("cl")})
cl = pd.DataFrame(rows)
save(cl, "enrichment_clusters_all_sets.tsv")
head = cl[cl.rank_in_cluster == 1].copy()
agg = cl.groupby("cluster").agg(n_gsea=("gsea_padj", lambda x: (x < .05).sum()), n_G2=("estcor_G2_padj", lambda x: (x < .05).sum()),
                                n_est=("estcor_padj", lambda x: (x < .05).sum()),
                                members=("set_name", lambda x: "; ".join(x.astype(str)[:8])))
agg["n_ora"] = cl.assign(z=np.where(cl.direction == "up", cl.ora_up_padj, cl.ora_down_padj) < .05).groupby("cluster").z.sum()
head = head.join(agg, on="cluster")
save(head, "enrichment_clusters.tsv", table=True)
