#!/usr/bin/env python3
"""Exploratory over-representation on the stage 11 MeDIP consistent-fold-change lists (primary variant).

    medip_ora.py --s11 DIR --work DIR --outdir DIR

One hypergeometric test per contrast x element x source x set, for the listed genes gained (up), lost (down)
and both; background: genes tested for that element with an annotation from the source. Not interpreted.
"""
import argparse
import os

import pandas as pd

from lib12 import MEDIP_CONTRASTS, MEDIP_ELEMENTS, SOURCES, GeneSets, bh, ora, write_tsv

a = argparse.ArgumentParser()
for k in ("s11", "work", "outdir"):
    a.add_argument("--" + k, required=True)
o = a.parse_args()
gs = GeneSets.load(o.work)
out = []
for c in MEDIP_CONTRASTS:
    for e in MEDIP_ELEMENTS:
        d = pd.read_csv(os.path.join(o.s11, f"medip_fc_{c}_{e}_ncbi.tsv"), sep="\t", index_col="gene_id")
        d = d.reindex(gs.genes)
        tested, listed, fc = d["baseMean"].notna().to_numpy(), d["listed"].eq(True).to_numpy(), d["log2FC_consistent"].to_numpy()
        for src in SOURCES:
            meta, member, bg = gs.restrict(src, tested)
            for k, h in (("up", listed & (fc > 0)), ("down", listed & (fc < 0)), ("both", listed)):
                ov, _, n, fold, p = ora(member, h[bg])
                x = meta.copy()
                x.insert(0, "contrast", c)
                x.insert(0, "data_type", f"medip_{e}")
                x["tested_direction"], x["direction"], x["statistic"], x["overlap"], x["list_size"] = k, k, fold, ov, n
                x["pvalue"], x["padj"], x["method"], x["status"] = p, bh(p) if len(p) else p, "ora_hypergeometric", "exploratory"
                out.append(x)
write_tsv(pd.concat(out, ignore_index=True), os.path.join(o.outdir, "medip_ora_exploratory.tsv.gz"))
