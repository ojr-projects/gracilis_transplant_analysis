"""One pass over the working network and the 100 control networks (stage 06).

outputs_raw/
  gene_degree.tsv.gz          per scanned gene: 3'UTR length, edges in the real network, mean over controls
  degree_histograms.tsv       nodes per number of edges: real and mean of the controls (genes, miRNAs)
  target_masks.npz            genes x (real + 100 controls): target of an up / down miRNA (padj < 0.05), per contrast
  network_target_totals.tsv   targets in each stage 12 background, per network (network 0 = real)
  mirna_opposite.tsv          per significant mature-arm miRNA: targets, targets that change in the opposite
                              direction (RNA padj < 0.05), the same fraction in the control networks
  mirna_opposite_pooled.tsv   the same with the edges of all up / all down miRNAs pooled
"""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories

from netlib import *
from network_analysis import Contrast, stream_networks

G, M = genes(), working_mirnas()
nG, nM = len(G), len(M)
utr = utr_lengths()
scanned = pd.Index(G).isin(utr.index)
con = [Contrast(c, S11, M, G, scanned) for c in CONTRASTS]
rna = {}
for c in con:
    d = read_deseq(os.path.join(S11, f"rna_{c.name}.tsv")).reindex(G)
    sig = d["sig"].eq(True).to_numpy() & c.universe
    rna[c.name] = {"up": sig & (d["stat"] > 0).to_numpy(), "down": sig & (d["stat"] < 0).to_numpy()}

N = 101                                                    # column 0 = real, k = control network k
deg_g = np.zeros((nG, N), np.int32)
deg_m = np.zeros((nM, N), np.int32)
masks = {f"{c.name}_{d}": np.zeros((nG, N), bool) for c in con for d in ("up", "down")}
tested = {c.name: np.zeros((nM, N), np.int32) for c in con}           # targets tested in the RNA contrast
hit = {(c.name, d): np.zeros((nM, N), np.int32) for c in con for d in ("up", "down")}     # targets changing up / down


def add(k, m, g):
    deg_g[:, k] = np.bincount(g, minlength=nG)
    deg_m[:, k] = np.bincount(m, minlength=nM)
    for c in con:
        for d, sel in c.sel.items():
            masks[f"{c.name}_{d}"][:, k] = lib12.target_mask(m, g, sel, nG)
            hit[c.name, d][:, k] = np.bincount(m[rna[c.name][d][g]], minlength=nM)
        tested[c.name][:, k] = np.bincount(m[c.universe[g]], minlength=nM)


e = tsv(S06, "network_edges_working.tsv.gz", usecols=["mirna", "gene_id"])
add(0, pd.Index(M).get_indexer(e["mirna"]), pd.Index(G).get_indexer(e["gene_id"]))
want = tsv(S06, "control_network_edge_counts.tsv").set_index("network")["edges"]
seen = 0
for k, m, g in stream_networks(os.path.join(S06, "control_networks.tsv.gz"), M, G):
    if len(m) != want[k]:
        raise SystemExit(f"control network {k}: {len(m)} edges, expected {want[k]}")
    add(k, m, g)
    seen += 1
assert seen == 100 and deg_g[:, 0].sum() == len(e) and not deg_g[~scanned].any()

np.savez_compressed(os.path.join(RAW, "target_masks.npz"), **masks)
write_tsv(pd.DataFrame(dict(gene_id=np.array(G)[scanned], utr3_length=utr.reindex(np.array(G)[scanned]).to_numpy(),
                            edges=deg_g[scanned, 0], control_mean_edges=deg_g[scanned, 1:].mean(axis=1))),
          os.path.join(RAW, "gene_degree.tsv.gz"))
rows = []
for node, x in (("gene", deg_g[scanned]), ("mirna", deg_m)):
    top = x.max() + 1
    h = np.stack([np.bincount(x[:, k], minlength=top) for k in range(N)], axis=1)
    ctl = h[:, 1:].mean(axis=1)
    rows += [(node, i, h[i, 0], ctl[i]) for i in np.flatnonzero((h[:, 0] > 0) | (ctl > 0))]
    pos = [np.median(x[x[:, k] > 0, k]) for k in range(N)]
    print(f"{node}: median edges (nodes with an edge) real {pos[0]:g}, controls {np.mean(pos[1:]):.1f} "
          f"({min(pos[1:]):g}-{max(pos[1:]):g}); without an edge real {h[0, 0]}, controls {ctl[0]:.0f}; "
          f"max real {x[:, 0].max()}, controls mean {x[:, 1:].max(axis=0).mean():.0f}")
write_tsv(pd.DataFrame(rows, columns=["node", "edges", "real_nodes", "control_mean_nodes"]),
          os.path.join(RAW, "degree_histograms.tsv"))

# targets of up / down miRNAs in each stage 12 background; checked against stage 12
gs = gene_sets(G)
glob = tsv(S12, "mirna_target_global.tsv").set_index(["contrast", "source", "mirna_direction"])
rows = []
for c in con:
    for src in SOURCES:
        _, _, bg = gs.restrict(src, c.universe)
        for d in ("up", "down"):
            if c.sel[d].any():
                n = masks[f"{c.name}_{d}"][bg].sum(axis=0)
                r = glob.loc[(c.name, src, d)]
                assert n[0] == r["targets_in_background"] and abs(n[1:].mean() - r["control_mean_targets"]) < 0.1        # stage 12 prints 6 digits
                rows += [(c.name, src, d, k, v) for k, v in enumerate(n)]
write_tsv(pd.DataFrame(rows, columns=["contrast", "source", "mirna_direction", "network", "targets"]),
          os.path.join(RAW, "network_target_totals.tsv"))

# opposite-direction targets
rows, pooled = [], []
for c in con:
    t = tested[c.name]
    res = read_deseq(os.path.join(S11, f"mirna_{c.name}.tsv"))
    for d, opp in (("up", "down"), ("down", "up")):
        w = np.flatnonzero(c.sel[d])
        if not len(w):
            continue
        h = hit[c.name, opp]
        for i in w:
            f = h[i] / np.where(t[i] > 0, t[i], np.nan)
            ctl = f[1:][~np.isnan(f[1:])]
            r = res.loc[M[i]]
            rows.append(dict(contrast=c.name, mirna=M[i], mirna_direction=d, log2FC=r["log2FC"], lfcSE=r["lfcSE"],
                             padj=r["padj"], targets=deg_m[i, 0], targets_tested=t[i, 0], targets_opposite=h[i, 0],
                             fraction=f[0], control_mean=ctl.mean(), control_lo=np.quantile(ctl, 0.025),
                             control_hi=np.quantile(ctl, 0.975), control_mean_targets=deg_m[i, 1:].mean(),
                             p_empirical=empirical_p(f[0], ctl, "upper")))
        f = h[w].sum(axis=0) / t[w].sum(axis=0)
        u = rna[c.name][opp].sum() / c.universe.sum()
        z, mean, sd = lib12.z_against(f[0], f[1:])
        pooled.append(dict(contrast=c.name, mirna_direction=d, mirnas=len(w), edges=t[w, 0].sum(), fraction=f[0],
                           control_mean=mean, control_sd=sd, control_lo=np.quantile(f[1:], 0.025),
                           control_hi=np.quantile(f[1:], 0.975), z=z, p_empirical=empirical_p(f[0], f[1:], "upper"),
                           all_genes_fraction=u))
r = pd.DataFrame(rows)
r["p_bh"] = r.groupby("contrast")["p_empirical"].transform(bh)
write_tsv(r, os.path.join(RAW, "mirna_opposite.tsv"))
write_tsv(pd.DataFrame(pooled), os.path.join(RAW, "mirna_opposite_pooled.tsv"))
print(pd.DataFrame(pooled).to_string(index=False))
print(r.groupby("contrast").agg(n=("mirna", "size"), p05=("p_empirical", lambda x: (x < .05).sum()), minbh=("p_bh", "min")))
