"""Paths and loaders shared by the scripts of this topic. Reads the numbered stages, never writes to them."""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
RAW = os.path.join(HERE, "..", "outputs_raw")
TABLES = os.path.join(HERE, "..", "plots_and_tables")
S05, S06, S07, S11, S12 = (os.path.join(REPO, d, "results") for d in (
    "05_miRNA_prediction", "06_miRNA_targets_network", "07_miRNA_counts", "11_contrasts",
    "12_functional_enrichment"))
UTR3 = os.path.join(REPO, "handoff", "genome", "utr3.fa")
sys.path.insert(0, os.path.join(REPO, "12_functional_enrichment"))
import numpy as np
import pandas as pd
from scipy import sparse

import lib12
from lib12 import CONTRASTS, SOURCES, GeneSets, bh, empirical_p, holm, ora, read_deseq, write_tsv

UTR3_MD5 = "6f8ed0dd6fe474fae694daa260a18690"      # stage 06 results/inputs.tsv, utr3_fa_md5


def tsv(*path, **kw):
    return pd.read_csv(os.path.join(*path), sep="\t", **kw)


def genes():
    return tsv(REPO, "handoff", "genome", "gene_info.tsv")["gene_id"].tolist()


def utr_lengths():
    """Length of every scanned 3'UTR, by gene id; refuses a file other than the one stage 06 scanned."""
    if lib12.digest(UTR3, "md5") != UTR3_MD5:
        raise SystemExit("utr3.fa is not the file stage 06 scanned")
    out, cur = {}, None
    with open(UTR3) as f:
        for ln in f:
            if ln.startswith(">"):
                cur = ln[1:].split()[0]
                out[cur] = 0
            else:
                out[cur] += len(ln.strip())
    return pd.Series(out)


def working_mirnas():
    c = tsv(S06, "mirna_classes.tsv")
    return c.loc[c["working"] == 1, "mirna"].tolist()


def gene_sets(gene_ids):
    """Stage 12's gene sets, as written in its results."""
    t = tsv(S12, "gene_sets.tsv.gz", keep_default_na=False)
    gi = pd.Index(gene_ids)
    members = [gi.get_indexer(x.split(",")) for x in t["genes"]]
    if min(m.min() for m in members) < 0:
        raise SystemExit("gene_sets.tsv.gz: unknown gene")
    r = np.repeat(np.arange(len(t)), [len(m) for m in members])
    c = np.concatenate(members)
    m = sparse.csr_matrix((np.ones(len(r), np.int32), (r, c)), shape=(len(t), len(gene_ids)))
    return GeneSets(t[["source", "set_id", "set_name", "namespace"]], m, gene_ids)
