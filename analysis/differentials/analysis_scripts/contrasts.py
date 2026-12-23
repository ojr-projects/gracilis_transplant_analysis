"""Contrast definitions and stage 11 table loading, shared by this topic's scripts."""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import numpy as np
import pandas as pd

import style as s

STAGE11 = os.path.join(s.REPO, "11_contrasts", "results")     # read only
ALPHA = 0.05            # adjusted p
FOLD = 1.0              # |log2FC| of a 2-fold change

# key: (number, name, group A, group B)   log2FC = A over B
CONTRASTS = {
    "SvC": (1, "Change vs Static", "VM, MV", "VV, MM"),
    "OvO": (2, "Origin", "VV, VM", "MV, MM"),
    "DvD": (3, "Destination", "VV, MV", "VM, MM"),
    "VMvVV": (4, "V→M vs V→V", "VM", "VV"),
    "MVvMM": (5, "M→V vs M→M", "MV", "MM"),
}
MEDIP_CONTRASTS = ("SvC", "OvO", "DvD")
ELEMENTS = {"genebody": "Gene body", "exon": "Exons", "intron": "Introns",
            "promoter": "Promoter"}


def load_de(assay, key):
    """Stage 11 DESeq2 table (contrasts 4-5: the 12-library fit), with `direction` added."""
    d = pd.read_csv(os.path.join(STAGE11, f"{assay}_{key}.tsv"), sep="\t")
    sig = d["padj"] < ALPHA
    d["direction"] = np.where(sig & (d["log2FC"] > 0), "up",
                              np.where(sig & (d["log2FC"] < 0), "down", "ns"))
    return d


def load_medip(key, element):
    """Stage 11 fold-change table (duplicates excluded); pair1, pair2 and `call` added.

    call: consistent = listed by stage 11 (both matched pairs >= 2-fold, same sign);
          discordant = both matched pairs >= 2-fold, opposite signs.
    """
    d = pd.read_csv(os.path.join(STAGE11, f"medip_fc_{key}_{element}_ncbi.tsv"), sep="\t")
    pairs = [c for c in d.columns if "_over_" in c]
    if len(pairs) != 2:
        raise SystemExit(f"{key} {element}: expected two matched pairs, got {pairs}")
    d["pair1"], d["pair2"] = d[pairs[0]], d[pairs[1]]
    both = (d["pair1"].abs() >= FOLD) & (d["pair2"].abs() >= FOLD)
    opposite = d["pair1"] * d["pair2"] < 0
    d["call"] = np.where(d["listed"], "consistent", np.where(both & opposite, "discordant", "-"))
    if not (d["listed"] == (both & ~opposite)).all():
        raise SystemExit(f"{key} {element}: `listed` is not the two-pair rule")
    d.attrs["pairs"] = [p.replace("log2FC_", "").replace("_over_", " / ") for p in pairs]
    return d
