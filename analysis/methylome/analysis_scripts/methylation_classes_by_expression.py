"""Fraction of genes called methylated per expression decile (descriptive; run after the threshold was fixed).

Expression as in stage 09: mean median-of-ratios count over the 12 RNA libraries.
Reads outputs_raw/methylation_threshold_genes.tsv.gz, writes outputs_raw/methylation_classes_by_expression.tsv.
"""
import os
import sys

import pandas as pd

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import style as s

RAW, OUT = s.topic_dirs(__file__)
sys.path.insert(0, os.path.join(s.REPO, "09_methylome_models"))
import renoo2                       # noqa: E402  (stage 09, imported read-only)

if __name__ == "__main__":
    g = pd.read_csv(os.path.join(RAW, "methylation_threshold_genes.tsv.gz"), sep="\t", index_col=0)
    sheet = renoo2.read_sheet(os.path.join(s.REPO, "00_setup", "sample_sheet.tsv"))
    g["expression"] = renoo2.expression_means(os.path.join(s.REPO, "04_RNAseq_counts_isoforms", "results",
                                                           "rna_counts.tsv"), sheet, "mor").reindex(g.index)
    g = g[g["expression"].notna()]
    g["decile"] = pd.qcut(g["expression"].rank(method="first"), 10, labels=False) + 1
    g["methylated"] = g["medip_class"] == "methylated"
    g["depleted"] = (g["cpg_class"] == "depleted").where(g["cpg_class"].notna())
    t = g.groupby("decile").agg(genes=("methylated", "size"), median_expression=("expression", "median"),
                                fraction_methylated=("methylated", "mean"), fraction_cpg_depleted=("depleted", "mean"))
    t.to_csv(os.path.join(RAW, "methylation_classes_by_expression.tsv"), sep="\t", float_format="%.4f")
    print(t.round(3).to_string())
