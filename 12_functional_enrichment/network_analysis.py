#!/usr/bin/env python3
"""Part A (network signal test, the gate) and the miRNA-target enrichment of part B.

    network_analysis.py --s11 11_contrasts/results --s06 06_.../results --utr3 utr3.fa --work DIR --outdir DIR

Both use the working network against the 100 control networks, so the control table (29 million rows) is read
once, one network at a time. Genes: tested in the RNA contrast and with a scanned 3'UTR. miRNAs: in the
working network and tested in the miRNA contrast. Nothing here is random.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

from lib12 import (CONTRASTS, GLOBAL_Z, N_NETWORKS, SOURCES, GeneSets, bh, empirical_p, fasta_ids, holm, loo_z,
                   mean_shift, pressure, read_deseq, spearman, target_mask, write_tsv, z_against)
from scipy import stats

ALPHA_GATE = 0.05


def stream_networks(path, mirnas, genes, chunk=2_000_000):
    """Yield (k, miRNA indices, gene indices) for each control network, holding one network at a time.

    Stops on a network id outside 1..N_NETWORKS, an unknown miRNA or gene, a network whose rows are not
    contiguous, and a miRNA-gene pair listed twice in one network."""
    mi, gi = pd.Index(mirnas), pd.Index(genes)
    buf, cur, seen = [], None, set()

    def pack():
        mm, gg = np.concatenate([b[0] for b in buf]), np.concatenate([b[1] for b in buf])
        if np.unique(mm * len(gi) + gg).size != len(mm):
            sys.exit(f"control networks: duplicated miRNA-gene rows in network {cur}")
        return cur, mm, gg

    for d in pd.read_csv(path, sep="\t", usecols=["network", "mirna", "gene_id"], chunksize=chunk,
                         dtype={"network": np.int64, "mirna": str, "gene_id": str}):
        net = d["network"].to_numpy()
        if net.min() < 1 or net.max() > N_NETWORKS:
            sys.exit(f"control networks: network id outside 1..{N_NETWORKS}")
        m, g = mi.get_indexer(d["mirna"]).astype(np.int64), gi.get_indexer(d["gene_id"]).astype(np.int64)
        if (m < 0).any() or (g < 0).any():
            sys.exit("control networks: a miRNA is not in the working set or a gene has no scanned 3'UTR")
        cuts = np.flatnonzero(np.diff(net)) + 1
        for a, b in zip(np.r_[0, cuts], np.r_[cuts, len(net)]):
            if net[a] != cur:
                if cur is not None:
                    yield pack()
                cur, buf = int(net[a]), []
                if cur in seen:
                    sys.exit(f"control networks: rows of network {cur} are not contiguous")
                seen.add(cur)
            buf.append((m[a:b], g[a:b]))
    if cur is not None:
        yield pack()


class Contrast:
    """The RNA and miRNA side of one contrast, on the shared gene and miRNA index."""

    def __init__(self, name, s11, mirnas, genes, scanned):
        rna = read_deseq(os.path.join(s11, f"rna_{name}.tsv")).reindex(genes)
        mir = read_deseq(os.path.join(s11, f"mirna_{name}.tsv")).reindex(mirnas)
        self.name = name
        self.universe = rna["tested"].eq(True).to_numpy() & scanned
        self.stat = rna["stat"].to_numpy(float)[self.universe]
        self.tested_mirna = mir["tested"].eq(True).to_numpy()
        self.weight = np.where(self.tested_mirna, mir["stat"].to_numpy(float), 0.0)
        sig = mir["sig"].eq(True).to_numpy()
        self.sel = {"up": sig & (self.weight > 0), "down": sig & (self.weight < 0)}

    def measure(self, m, g, n_genes):
        """(Spearman statistic, {direction: target mask over all genes}, {direction: mean shift})."""
        rho = spearman(pressure(m, g, self.weight, n_genes)[self.universe], self.stat)
        masks = {d: target_mask(m, g, s, n_genes) for d, s in self.sel.items()}
        return rho, masks, {d: mean_shift(self.stat, t[self.universe]) for d, t in masks.items()}


def main():
    a = argparse.ArgumentParser()
    for k in ("s11", "s06", "utr3", "work", "outdir"):
        a.add_argument("--" + k, required=True)
    o = a.parse_args()
    gs = GeneSets.load(o.work)
    genes, G = gs.genes, len(gs.genes)
    scanned = pd.Index(genes).isin(fasta_ids(o.utr3))
    cl = pd.read_csv(os.path.join(o.s06, "mirna_classes.tsv"), sep="\t")
    mirnas = cl.loc[cl["working"] == 1, "mirna"].tolist()
    con = [Contrast(c, o.s11, mirnas, genes, scanned) for c in CONTRASTS]

    e = pd.read_csv(os.path.join(o.s06, "network_edges_working.tsv.gz"), sep="\t", usecols=["mirna", "gene_id"])
    rm, rg = pd.Index(mirnas).get_indexer(e["mirna"]), pd.Index(genes).get_indexer(e["gene_id"])
    assert (rm >= 0).all() and (rg >= 0).all()
    real = {c.name: c.measure(rm, rg, G) for c in con}

    n_edges = pd.read_csv(os.path.join(o.s06, "control_network_edge_counts.tsv"), sep="\t").set_index("network")["edges"]
    rho = {c.name: np.full(N_NETWORKS, np.nan) for c in con}
    shift = {(c.name, d): np.full(N_NETWORKS, np.nan) for c in con for d in ("up", "down")}
    masks = {(c.name, d): np.zeros((G, N_NETWORKS), bool) for c in con for d in ("up", "down")}
    done = 0
    for k, m, g in stream_networks(os.path.join(o.s06, "control_networks.tsv.gz"), mirnas, genes):
        if len(m) != n_edges.get(k):
            sys.exit(f"control network {k}: {len(m)} edges, expected {n_edges.get(k)}")
        for c in con:
            r, t, s = c.measure(m, g, G)
            rho[c.name][k - 1] = r
            for d in t:
                masks[c.name, d][:, k - 1], shift[c.name, d][k - 1] = t[d], s[d]
        done += 1
    if done != N_NETWORKS:
        sys.exit(f"{done} control networks read, expected {N_NETWORKS}")

    # ------------------------------------------------ A. gate
    rows, ctl = [], []
    for c in con:
        r = real[c.name][0]
        z, mean, sd = z_against(r, rho[c.name])
        rows.append(dict(contrast=c.name, genes=int(c.universe.sum()), mirnas=int(c.tested_mirna.sum()),
                         genes_with_edge=int(np.unique(rg[c.tested_mirna[rm] & c.universe[rg]]).size),
                         statistic=r, control_mean=mean, control_sd=sd, control_min=rho[c.name].min(),
                         control_max=rho[c.name].max(), z=z,
                         controls_le_real=int((rho[c.name] <= r).sum()), p_empirical=empirical_p(r, rho[c.name])))
        ctl += [(c.name, k + 1, v) for k, v in enumerate(rho[c.name])]
    gate = pd.DataFrame(rows)
    gate["p_holm"] = holm(gate["p_empirical"])
    gate["gate_passed"] = (gate["p_holm"] < ALPHA_GATE).astype(int)
    write_tsv(gate, os.path.join(o.outdir, "network_test.tsv"))
    write_tsv(pd.DataFrame(ctl, columns=["contrast", "network", "statistic"]),
              os.path.join(o.outdir, "network_test_controls.tsv"))
    passed = dict(zip(gate["contrast"], gate["gate_passed"]))

    # ------------------------------------------------ A. secondary, thresholded
    rows, ctl = [], []
    for c in con:
        for d in ("up", "down"):
            r, v = real[c.name][2][d], shift[c.name, d]
            row = dict(contrast=c.name, mirna_direction=d, mirnas=int(c.sel[d].sum()),
                       expected_sign="negative" if d == "up" else "positive",
                       targets=int(real[c.name][1][d][c.universe].sum()),
                       control_mean_targets=masks[c.name, d][c.universe].sum(axis=0).mean())
            if np.isnan(r) or np.isnan(v).any():
                row |= dict(statistic=r, control_mean=np.nan, control_sd=np.nan, z=np.nan, p_empirical=np.nan)
            else:
                z, mean, sd = z_against(r, v)
                row |= dict(statistic=r, control_mean=mean, control_sd=sd, z=z,
                            p_empirical=empirical_p(r, v, "lower" if d == "up" else "upper"))
            rows.append(row)
            ctl += [(c.name, d, k + 1, x) for k, x in enumerate(v)]
    write_tsv(pd.DataFrame(rows), os.path.join(o.outdir, "network_test_thresholded.tsv"))
    write_tsv(pd.DataFrame(ctl, columns=["contrast", "mirna_direction", "network", "statistic"]),
              os.path.join(o.outdir, "network_test_thresholded_controls.tsv"))

    # ------------------------------------------------ B. miRNA-target enrichment
    tabs, glob, gctl = [], [], []
    for c in con:
        for src in SOURCES:
            meta, member, bg = gs.restrict(src, c.universe)
            for d in ("up", "down"):
                n_mir, t = int(c.sel[d].sum()), real[c.name][1][d][bg]
                base = dict(contrast=c.name, source=src, mirna_direction=d, mirnas=n_mir, gate_passed=passed[c.name])
                if n_mir == 0:
                    glob.append(base | dict(sets=len(meta)))
                    continue
                ov = np.asarray(member @ t.astype(np.int64)).ravel()
                cov = np.asarray(member @ masks[c.name, d][bg].astype(np.int64))
                z, mean, sd = z_against(ov, cov)
                p = stats.norm.sf(z)
                x = meta.copy()
                x.insert(0, "mirna_direction", d)
                x.insert(0, "contrast", c.name)
                x["overlap"], x["control_mean"], x["control_sd"] = ov, mean, sd
                x["statistic"], x["pvalue"], x["padj"], x["gate_passed"] = z, p, bh(p), passed[c.name]
                tabs.append(x)
                nz = (loo_z(cov) >= GLOBAL_Z).sum(axis=0)
                nr = int((z >= GLOBAL_Z).sum())
                gz, gm, gsd = z_against(nr, nz)
                glob.append(base | dict(
                    sets=len(meta), sets_without_z=int(np.isnan(z).sum()), targets_in_background=int(t.sum()),
                    control_mean_targets=masks[c.name, d][bg].sum(axis=0).mean(), z_threshold=GLOBAL_Z,
                    sets_beyond_z=nr, control_mean_sets=gm, control_sd_sets=gsd, control_max_sets=int(nz.max()),
                    z=gz, p_empirical=empirical_p(nr, nz, "upper"), sets_bh_lt_0_05=int((x["padj"] < 0.05).sum())))
                gctl += [(c.name, src, d, k + 1, int(v)) for k, v in enumerate(nz)]
    x = pd.concat(tabs, ignore_index=True)
    x.insert(0, "data_type", "mirna_targets")
    x["method"] = "overlap_vs_control_networks"
    write_tsv(x, os.path.join(o.outdir, "mirna_target_enrichment.tsv.gz"))
    g = pd.DataFrame(glob)
    for col in g.columns:                               # counts stay integers beside NA
        if col.startswith("sets") or col == "targets_in_background" or col == "control_max_sets":
            g[col] = g[col].astype("Int64")
    write_tsv(g, os.path.join(o.outdir, "mirna_target_global.tsv"))
    write_tsv(pd.DataFrame(gctl, columns=["contrast", "source", "mirna_direction", "network", "sets_beyond_z"]),
              os.path.join(o.outdir, "mirna_target_global_controls.tsv.gz"))
    print(gate.to_string(index=False))


if __name__ == "__main__":
    main()
