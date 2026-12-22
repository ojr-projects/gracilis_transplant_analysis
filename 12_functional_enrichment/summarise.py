#!/usr/bin/env python3
"""Number of sets tested and at BH < 0.05 per contrast x data type x source x method x tested direction.

    summarise.py --outdir DIR
"""
import argparse
import os

import pandas as pd

from lib12 import write_tsv

a = argparse.ArgumentParser()
a.add_argument("--outdir", required=True)
d = a.parse_args().outdir
keys = ["data_type", "contrast", "source", "method", "tested_direction"]
rows = []
for f in ("rna_camera", "rna_camera_estimated_cor", "rna_gsea", "rna_ora", "mirna_target_enrichment", "medip_ora_exploratory"):
    x = pd.read_csv(os.path.join(d, f + ".tsv.gz"), sep="\t", keep_default_na=False, na_values=["NA"],
                    usecols=lambda c: c in {*keys, "mirna_direction", "direction", "padj", "gate_passed", "status",
                                            "background_size", "list_size"})
    if "mirna_direction" in x:                          # over-representation of the targets of up / down miRNAs
        x["tested_direction"] = "targets_of_" + x["mirna_direction"] + "_mirnas"
        x["direction"] = "NA"
    x["sig"] = x["padj"] < 0.05
    x["up"], x["down"] = x["sig"] & (x["direction"] == "up"), x["sig"] & (x["direction"] == "down")
    g = x.groupby(keys, sort=False)
    r = g.agg(background_size=("background_size", "first"), sets_tested=("padj", "count"), sets_bh_lt_0_05=("sig", "sum"),
              up=("up", "sum"), down=("down", "sum"))
    if f == "mirna_target_enrichment":
        r["up"] = r["down"] = pd.NA
    r["list_size"] = g["list_size"].first() if "list_size" in x else pd.NA
    r["gate_passed"] = g["gate_passed"].first() if "gate_passed" in x else pd.NA
    r["status"] = g["status"].first() if "status" in x else ("primary" if f == "rna_camera" else "confirmatory" if f == "mirna_target_enrichment" else "comparison")
    rows.append(r.reset_index())
write_tsv(pd.concat(rows, ignore_index=True), os.path.join(d, "enrichment_summary.tsv"))
