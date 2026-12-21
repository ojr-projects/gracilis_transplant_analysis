#!/usr/bin/env python3
"""Compare new DE results with the earlier corrected run (R3_revision/deseq_v3).

RNA: gene IDs differ between annotations, so only summary numbers are compared (tested, p<0.05,
padj<0.05 total/up/down per contrast). miRNA: summary numbers, plus a per-miRNA comparison when
--mirna-map is given (TSV with columns `mirna` = new ID and `old_id` = baseline row name, e.g. built
by matching mature sequences): overlap of padj<0.05 hits, sign agreement and Pearson r of log2FC,
per fit (12-library tables for all 5 contrasts; subset_fit/ tables for VMvVV and MVvMM, which is how
the baseline fitted contrasts 4-5).

  compare_baselines.py --new results --baseline /path/to/deseq_v3 [--mirna-map map.tsv] --out results/baseline_comparison.tsv
"""
import argparse, os
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--new", required=True, help="stage 11 results dir")
ap.add_argument("--baseline", required=True, help="dir with summary_counts.tsv and {rna,mirna}_{contrast}.tsv")
ap.add_argument("--mirna-map", default=None)
ap.add_argument("--out", required=True)
a = ap.parse_args()

CON = ["SvC", "OvO", "DvD", "VMvVV", "MVvMM"]
old = pd.read_csv(os.path.join(a.baseline, "summary_counts.tsv"), sep="\t")
old = old.rename(columns={"data": "assay", "fdr05": "hits", "fdr05_higher_in_A": "hits_up", "fdr05_lower_in_A": "hits_down"})
rows = []
for assay in ["rna", "mirna"]:
    f = os.path.join(a.new, f"summary_{assay}.tsv")
    if not os.path.exists(f):
        continue
    new = pd.read_csv(f, sep="\t")
    for c in CON:
        o = old[(old.assay == assay) & (old.contrast == c)]
        for fit, n in new[new.contrast == c].groupby("fit"):
            n = n.iloc[0]
            r = dict(assay=assay, contrast=c, new_fit=fit)
            for k in ["tested", "p05", "hits", "hits_up", "hits_down"]:
                r["new_" + k] = n[k]
                r["old_" + k] = o[k].iloc[0] if len(o) else np.nan
            rows.append(r)
S = pd.DataFrame(rows)

if a.mirna_map:
    mp = pd.read_csv(a.mirna_map, sep="\t", dtype=str)[["mirna", "old_id"]].dropna()
    ext = []
    fits = [(c, "origin+destination+change" if c in ("SvC", "OvO", "DvD") else "group_12lib", f"mirna_{c}.tsv") for c in CON]
    fits += [(c, "group_6lib_subset", os.path.join("subset_fit", f"mirna_{c}.tsv")) for c in ("VMvVV", "MVvMM")]
    for c, fit, path in fits:
        n = pd.read_csv(os.path.join(a.new, path), sep="\t", index_col=0)
        o = pd.read_csv(os.path.join(a.baseline, f"mirna_{c}.tsv"), sep="\t", index_col=0)
        j = mp.join(n[["log2FC", "padj"]], on="mirna").join(o[["log2FoldChange", "padj"]].add_prefix("old_"), on="old_id")
        j = j.dropna(subset=["log2FC", "old_log2FoldChange"])
        hn, ho = j.padj < 0.05, j.old_padj < 0.05
        ext.append(dict(assay="mirna", contrast=c, new_fit=fit, mapped=len(j), hits_both=int((hn & ho).sum()),
                        hits_new_only=int((hn & ~ho).sum()), hits_old_only=int((~hn & ho).sum()),
                        sign_agree=round(float((np.sign(j.log2FC) == np.sign(j.old_log2FoldChange)).mean()), 4) if len(j) else np.nan,
                        lfc_r=round(float(np.corrcoef(j.log2FC, j.old_log2FoldChange)[0, 1]), 4) if len(j) > 2 else np.nan))
    S = S.merge(pd.DataFrame(ext), on=["assay", "contrast", "new_fit"], how="left", validate="one_to_one")

S.to_csv(a.out, sep="\t", index=False, na_rep="NA")
print(S.to_string(index=False))
