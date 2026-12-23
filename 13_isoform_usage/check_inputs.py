#!/usr/bin/env python3
"""Refuse inconsistent inputs, then record them.

    check_inputs.py --repo REPO --handoff DIR --out inputs.tsv

Stops unless stages 03, 04, 11 and 12 all describe the annotation "final"; every quant.sf and tx2gene.tsv has the
sha256 of the transfer archive's MANIFEST.tsv; the quantifications are the ones stage 04's isoform_fractions.tsv
was made from (same transcripts, same TPM); the sample sheet, eggNOG and stage 11 tables have the sha256 stage 12
recorded; and every gene id belongs to the annotation.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../12_functional_enrichment"))
from lib12 import CONTRASTS, digest  # noqa: E402


def kv(path):
    with open(path) as f:
        return dict(ln.rstrip("\n").split("\t")[:2] for ln in f if "\t" in ln)


def check(repo, handoff):
    r = lambda *x: os.path.join(repo, *x)  # noqa: E731
    p = {"sample_sheet": r("00_setup/sample_sheet.tsv"), "tx2gene": os.path.join(handoff, "genome/tx2gene.tsv"),
         "eggnog_annotations": r("03_functional_annotation/results/AgraG.emapper.annotations.gz"),
         "isoform_fractions": r("04_RNAseq_counts_isoforms/results/isoform_fractions.tsv"),
         "gene_sets": r("12_functional_enrichment/results/gene_sets.tsv.gz")}
    p.update({f"rna_{c}": r(f"11_contrasts/results/rna_{c}.tsv") for c in CONTRASTS})
    tagf = {"03": r("03_functional_annotation/results/run_metadata.tsv"), "04": r("04_RNAseq_counts_isoforms/results/annotation_tag.txt"),
            "11": r("11_contrasts/results/annotation_tag.txt"), "12": r("12_functional_enrichment/results/inputs.tsv")}
    man_path = os.path.join(handoff, "MANIFEST.tsv")
    missing = [f for f in [*p.values(), *tagf.values(), man_path] if not os.path.exists(f)]
    if missing:
        sys.exit("missing input(s):\n  " + "\n  ".join(missing))
    sheet = pd.read_csv(p["sample_sheet"], sep="\t", dtype=str)
    libs = sheet.loc[sheet["assay"] == "RNA", "library"].tolist()
    p.update({f"quant_{x}": os.path.join(handoff, f"isoforms/salmon/{x}.quant.sf") for x in libs})
    missing = [p[f"quant_{x}"] for x in libs if not os.path.exists(p[f"quant_{x}"])]
    if missing:
        sys.exit("missing input(s):\n  " + "\n  ".join(missing))

    tags = {"03": kv(tagf["03"]).get("annotation"), "12": kv(tagf["12"]).get("annotation_tag")}
    for s in ("04", "11"):
        with open(tagf[s]) as f:
            tags[s] = f.read().strip()
    if set(tags.values()) != {"final"}:
        sys.exit(f"annotation tags are not all 'final': {tags}")

    sha = {k: digest(f) for k, f in p.items()}
    man = pd.read_csv(man_path, sep="\t").set_index("path")["sha256"]
    for k in ["tx2gene", *(f"quant_{x}" for x in libs)]:
        rel = os.path.relpath(p[k], handoff)
        if man.get(rel) != sha[k]:
            sys.exit(f"{rel} does not have the sha256 of MANIFEST.tsv")
    m12 = pd.read_csv(tagf["12"], sep="\t").set_index("item")["sha256"]
    for k in ["sample_sheet", "eggnog_annotations", *(f"rna_{c}" for c in CONTRASTS)]:
        if m12.get(k) != sha[k]:
            sys.exit(f"{k} is not the file stage 12 used (sha256 differs from its inputs.tsv)")

    t2g = pd.read_csv(p["tx2gene"], sep="\t")
    if t2g["transcript_id"].duplicated().any():
        sys.exit("tx2gene: duplicated transcript ids")
    genes = set(t2g["gene_id"])
    frac = pd.read_csv(p["isoform_fractions"], sep="\t").set_index("transcript_id")
    if {c[:-4] for c in frac.columns if c.endswith("_TPM") and c != "mean_TPM"} != set(libs):
        sys.exit("isoform_fractions: libraries differ from the RNA libraries of the sample sheet")
    if frac.index.duplicated().any():
        sys.exit("isoform_fractions: duplicated transcript ids")
    ref = None
    for x in libs:
        q = pd.read_csv(p[f"quant_{x}"], sep="\t").set_index("Name")
        if ref is None:
            ref = q.index
        if not q.index.equals(ref) or q.index.duplicated().any():
            sys.exit(f"quant_{x}: transcripts differ from the other libraries")
        if not set(q.index) <= set(t2g["transcript_id"]):
            sys.exit(f"quant_{x}: transcripts missing from tx2gene")
        if set(q.index) != set(frac.index):
            sys.exit(f"quant_{x}: transcripts differ from stage 04 isoform_fractions.tsv")
        if not np.allclose(q["TPM"], frac.loc[q.index, f"{x}_TPM"], atol=1e-3, rtol=1e-3):
            sys.exit(f"quant_{x}: TPM differ from stage 04 isoform_fractions.tsv")
    for c in CONTRASTS:
        if not set(pd.read_csv(p[f"rna_{c}"], sep="\t", usecols=["id"])["id"]) <= genes:
            sys.exit(f"rna_{c}: gene ids outside the annotation")
    members = pd.read_csv(p["gene_sets"], sep="\t", usecols=["genes"])["genes"]
    if not set().union(*(s.split(",") for s in members)) <= genes:
        sys.exit("gene_sets: gene ids outside the annotation")
    name = lambda f: os.path.relpath(f, repo) if not os.path.relpath(f, repo).startswith("..") else os.path.basename(f)  # noqa: E731
    return [("annotation_tag", "final", "NA")] + [(k, name(f), sha[k]) for k, f in p.items()]


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    for x in ("--repo", "--handoff", "--out"):
        a.add_argument(x, required=True)
    o = a.parse_args()
    rows = check(o.repo, o.handoff)
    pd.DataFrame(rows, columns=["item", "value", "sha256"]).to_csv(o.out, sep="\t", index=False)
    print(f"inputs consistent ({len(rows) - 1} files)")
