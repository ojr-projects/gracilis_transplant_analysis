"""Paths, readers and gene definitions shared by the scripts of analysis/functional.

Reads the numbered stages and analysis/messages; writes only in this topic."""
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TOPIC = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(TOPIC))
RAW = os.path.join(TOPIC, "outputs_raw")
MESSAGES = os.path.join(REPO, "analysis", "messages")
S11 = os.path.join(REPO, "11_contrasts", "results")
S12 = os.path.join(REPO, "12_functional_enrichment", "results")
GENOME = os.path.join(REPO, "handoff", "genome")

ALPHA = 0.05
CONTRASTS = ["SvC", "OvO", "DvD", "VMvVV", "MVvMM"]
GROUPS = ["VV", "VM", "MV", "MM"]                      # origin, then destination
FAMILIES = ["HSP70", "HSP90", "HSP40 / DNAJ", "Small HSPs", "Co-chaperones", "Chaperonins"]
_COCHAPERONES = (r"AHSA1|CDC37|CHORDC1|FKBP5|GRPEL1|HSPBP1|PPID|PTGES3|SGTB|SIL1|ST13|STIP1|STUB1|"
                 r"SUGT1|TTC4")
_CHAPERONINS = r"HSPD1|HSPE1|CCT\d[AB]?|cct-?\d"


def tsv(path, **k):
    return pd.read_csv(path, sep="\t", **k)


def save(df, name, index=False):
    df.to_csv(os.path.join(RAW, name), sep="\t", index=index, na_rep="NA", float_format="%.6g")
    print("wrote outputs_raw/" + name, df.shape)


def genes():
    """One row per gene: the five stage 11 RNA contrasts (unshrunken), annotation, positions."""
    return tsv(os.path.join(MESSAGES, "outputs_raw", "gene_master.tsv.gz"), index_col="gene",
               low_memory=False)


def counts():
    """Stage 11 normalised counts (DESeq2 size factors), genes x 12 RNA libraries."""
    n = tsv(os.path.join(S11, "rna_normalised_counts.tsv"), index_col="id")
    order = [x for g in GROUPS for x in n.columns if x.split("_")[1] == g]
    assert len(order) == 12
    return n[order]


def group(library):
    return library.split("_")[1]


def gene_sets():
    d = tsv(os.path.join(S12, "gene_sets.tsv.gz"))
    return {(r.source, r.set_id): r.genes.split(",") for r in d.itertuples()}


def chaperone_family(d):
    """Chaperone family of each gene (NaN if none). Families by Pfam domain, co-chaperones and
    chaperonins also by eggNOG name; each gene is in one family."""
    pf = d.pfam.fillna("").str.split(",")
    name = d.name.fillna("")
    has = lambda dom: pf.map(lambda x: dom in x)
    f = pd.Series(np.nan, index=d.index, dtype=object)
    f[name.str.fullmatch(_CHAPERONINS)] = "Chaperonins"
    f[has("BAG") | name.str.fullmatch(_COCHAPERONES)] = "Co-chaperones"
    f[has("HSP20")] = "Small HSPs"
    f[has("DnaJ")] = "HSP40 / DNAJ"
    f[has("HSP90")] = "HSP90"
    f[has("HSP70")] = "HSP70"
    return f
