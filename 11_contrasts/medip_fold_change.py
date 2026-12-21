#!/usr/bin/env python3
"""Fold-change-only MeDIP contrasts 1-3 (no p-values: one pooled, unreplicated library per group).

For each element table (promoter, exon, intron, genebody) and each labelling of the MeDIP libraries
(ncbi = sample-sheet `group`; thesis = `medip_group_per_thesis`):
  * median-of-ratios size factors on the 4 IP libraries (input excluded);
  * keep genes with mean normalised IP count >= --min-mean (default 10);
  * pseudocount 1 on normalised counts;
  * per contrast (A over B, Table 1) the two matched 1-vs-1 log2 ratios
        SvC: VM/VV and MV/MM    OvO: VV/MV and VM/MM    DvD: VV/VM and MV/MM
    the pooled log2FC (sum of A over sum of B), and the consistent log2FC = the smaller-magnitude
    matched ratio when both have the same sign, else 0; listed = |consistent| >= --min-lfc (default 1).
Writes medip_fc_{contrast}_{element}_{labelling}.tsv, medip_pair_correlation.tsv (Spearman between the
two matched ratios: the honesty check) and summary_medip.tsv.

Input normalisation is not offered: there is one input library for all four IPs, so it cancels
exactly from every IP/IP ratio (apart from the pseudocount).
"""
import argparse, os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

CONTRASTS = {  # name: (A groups, B groups, matched pairs (A, B))
    "SvC": (["VM", "MV"], ["VV", "MM"], [("VM", "VV"), ("MV", "MM")]),
    "OvO": (["VV", "VM"], ["MV", "MM"], [("VV", "MV"), ("VM", "MM")]),
    "DvD": (["VV", "MV"], ["VM", "MM"], [("VV", "VM"), ("MV", "MM")]),
}
LABELLINGS = {"ncbi": "group", "thesis": "medip_group_per_thesis"}


def size_factors(x):
    """DESeq-style median of ratios over rows with all counts > 0."""
    pos = (x > 0).all(axis=1)
    lg = np.log(x[pos])
    return np.exp((lg.sub(lg.mean(axis=1), axis=0)).median(axis=0))


def run(counts, lib_of_group, min_mean, min_lfc):
    ips = [lib_of_group[g] for g in ["VV", "VM", "MV", "MM"]]
    x = counts[ips].astype(float)
    sf = size_factors(x)
    n = x / sf
    keep = n.mean(axis=1) >= min_mean
    n = n[keep]
    ng = pd.DataFrame({g: n[lib_of_group[g]] for g in ["VV", "VM", "MV", "MM"]})
    out, corr = {}, {}
    for c, (A, B, pairs) in CONTRASTS.items():
        df = pd.DataFrame(index=n.index)
        df["baseMean"] = n.mean(axis=1).round(3)
        for g in ["VV", "VM", "MV", "MM"]:
            df[f"norm_{g}"] = ng[g].round(3)
        r = []
        for a, b in pairs:
            col = f"log2FC_{a}_over_{b}"
            df[col] = np.log2((ng[a] + 1) / (ng[b] + 1))
            r.append(df[col])
        df["log2FC_pooled"] = np.log2((ng[A].sum(axis=1) + 1) / (ng[B].sum(axis=1) + 1))
        same = np.sign(r[0]) == np.sign(r[1])
        df["log2FC_consistent"] = np.where(same, np.where(r[0].abs() < r[1].abs(), r[0], r[1]), 0.0)
        df["listed"] = df.log2FC_consistent.abs() >= min_lfc
        out[c] = df.round(4)
        rho = spearmanr(r[0], r[1]).statistic if len(df) > 2 else np.nan
        corr[c] = (len(df), rho, f"{pairs[0][0]}/{pairs[0][1]} vs {pairs[1][0]}/{pairs[1][1]}")
    return out, corr, sf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--counts-dir", required=True, help="dir with medip_counts_{element}.tsv")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--elements", default="promoter,exon,intron,genebody")
    ap.add_argument("--min-mean", type=float, default=10)
    ap.add_argument("--min-lfc", type=float, default=1)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    sh = pd.read_csv(a.sheet, sep="\t", dtype=str).fillna("")
    sh = sh[(sh.assay == "MeDIP") & (sh.library != "MeDIP_Input")]
    maps = {}
    for lab, col in LABELLINGS.items():
        m = dict(zip(sh[col], sh.library))
        assert sorted(m) == ["MM", "MV", "VM", "VV"], f"{lab}: groups {sorted(m)}"
        maps[lab] = m
    # the open label question only ever swaps VM <-> MV
    assert maps["ncbi"]["VV"] == maps["thesis"]["VV"] and maps["ncbi"]["MM"] == maps["thesis"]["MM"]

    corr_rows, summ_rows, sf_rows = [], [], []
    for el in a.elements.split(","):
        f = os.path.join(a.counts_dir, f"medip_counts_{el}.tsv")
        cts = pd.read_csv(f, sep="\t", index_col=0)
        libs = list(maps["ncbi"].values())
        miss = [l for l in libs if l not in cts.columns]
        assert not miss, f"{f} lacks {miss}"
        v = cts[libs].to_numpy()
        assert (v >= 0).all() and np.array_equal(v, np.round(v)), f"{f}: not integer counts"
        for lab, m in maps.items():
            res, corr, sf = run(cts, m, a.min_mean, a.min_lfc)
            if lab == "ncbi":
                sf_rows += [[el, l, round(s, 4)] for l, s in sf.items()]
            for c, df in res.items():
                df.index.name = "gene_id"
                df.to_csv(os.path.join(a.outdir, f"medip_fc_{c}_{el}_{lab}.tsv"), sep="\t")
                n, rho, desc = corr[c]
                corr_rows.append([c, el, lab, desc, n, round(rho, 4)])
                summ_rows.append(dict(assay="medip", contrast=c, fit="fold change only (pooled, unreplicated)",
                                      element=el, labelling=lab, rows_after_prefilter=len(cts), tested=n, p05=np.nan,
                                      hit_rule=f"|log2FC_consistent|>={a.min_lfc:g}", hits=int(df.listed.sum()),
                                      hits_up=int((df.listed & (df.log2FC_consistent > 0)).sum()),
                                      hits_down=int((df.listed & (df.log2FC_consistent < 0)).sum()),
                                      pair_spearman=round(rho, 4)))
    pd.DataFrame(corr_rows, columns=["contrast", "element", "labelling", "pairs", "genes", "spearman"]).to_csv(
        os.path.join(a.outdir, "medip_pair_correlation.tsv"), sep="\t", index=False)
    pd.DataFrame(sf_rows, columns=["element", "library", "size_factor"]).to_csv(
        os.path.join(a.outdir, "medip_size_factors.tsv"), sep="\t", index=False)
    S = pd.DataFrame(summ_rows)  # same columns as summary_{rna,mirna}.tsv from deseq_contrasts.R
    S.to_csv(os.path.join(a.outdir, "summary_medip.tsv"), sep="\t", index=False, na_rep="NA")
    print(pd.DataFrame(corr_rows, columns=["contrast", "element", "labelling", "pairs", "genes", "spearman"]).to_string(index=False))
    print(S[["contrast", "element", "labelling", "tested", "hits", "hits_up", "hits_down"]].to_string(index=False))


if __name__ == "__main__":
    main()
