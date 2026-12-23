"""Paths and readers shared by the scripts of analysis/messages. Reads the numbered stages, writes only here."""
import glob
import gzip
import io
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TOPIC = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(TOPIC))
RAW = os.path.join(TOPIC, "outputs_raw")
OUT = os.path.join(TOPIC, "plots_and_tables")
S11 = os.path.join(REPO, "11_contrasts/results")
S12 = os.path.join(REPO, "12_functional_enrichment/results")
sys.path.insert(0, os.path.join(REPO, "12_functional_enrichment"))
sys.dont_write_bytecode = True

CONTRASTS = ["SvC", "OvO", "DvD", "VMvVV", "MVvMM"]
AB = {"SvC": ("transplanted", "resident"), "OvO": ("Furnas origin", "Macela origin"),
      "DvD": ("at Furnas", "at Macela"), "VMvVV": ("VM", "VV"), "MVvMM": ("MV", "MM")}
GROUPS = ["VV", "MV", "VM", "MM"]
OLD_ANALYSIS = "/mnt/c/Users/gAmEr/Documents/Spyder/gracilis/gracilis_analysis_archive/3_oliver_analysis/analysis"


def tsv(path, **k):
    return pd.read_csv(path, sep="\t", **k)


def save(df, name, table=False, index=False):
    p = os.path.join(OUT if table else RAW, name)
    df.to_csv(p, sep="\t", index=index, na_rep="NA", float_format="%.5g")
    print("wrote", os.path.relpath(p, REPO), df.shape)


def eggnog():
    p = os.path.join(REPO, "03_functional_annotation/results/AgraG.emapper.annotations.gz")
    with gzip.open(p, "rt") as f:
        lines = [ln for ln in f if not ln.startswith("##")]
    d = pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str, na_values="-")
    return d.rename(columns={"#query": "gene"}).set_index("gene")


def liftover():
    hits = glob.glob(os.path.join(REPO, "analysis/gene_id_liftover/**/*maker_to_AgraG.tsv"), recursive=True)
    if not hits:
        sys.exit("lift-over table missing: run the script in analysis/gene_id_liftover")
    return tsv(hits[0])


def genes():
    return tsv(os.path.join(RAW, "gene_master.tsv.gz"), index_col="gene", low_memory=False)


def gene_sets():
    d = tsv(os.path.join(S12, "gene_sets.tsv.gz"))
    return d.assign(members=d.genes.str.split(","))
