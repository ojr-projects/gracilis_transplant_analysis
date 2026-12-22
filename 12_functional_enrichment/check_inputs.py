#!/usr/bin/env python3
"""Refuse inconsistent inputs, then record them.

    check_inputs.py --repo REPO --genome-dir DIR --control-sha256 HEX --out inputs.tsv

Stops unless stages 03, 04, 06 and 11 all carry the annotation tag "final"; proteins.faa and utr3.fa are the files
stages 03 and 06 ran on (md5); the control-network table is the one stage 06 wrote (md5, and the pinned
sha256); every gene id in the eggNOG, RNA count, edge, contrast and MeDIP tables is a gene of the annotation;
and the RNA count table has the RNA libraries of the sample sheet.
"""
import argparse
import os
import sys

import pandas as pd

from build_gene_sets import read_eggnog
from lib12 import CONTRASTS, MEDIP_CONTRASTS, MEDIP_ELEMENTS, digest, fasta_ids


def kv(path):
    with open(path) as f:
        return dict(ln.rstrip("\n").split("\t", 1) for ln in f if "\t" in ln)


def input_paths(repo, genome_dir):
    s11, s06 = os.path.join(repo, "11_contrasts/results"), os.path.join(repo, "06_miRNA_targets_network/results")
    p = {
        "eggnog_annotations": os.path.join(repo, "03_functional_annotation/results/AgraG.emapper.annotations.gz"),
        "rna_counts": os.path.join(repo, "04_RNAseq_counts_isoforms/results/rna_counts.tsv"),
        "sample_sheet": os.path.join(repo, "00_setup/sample_sheet.tsv"),
        "edges_working": os.path.join(s06, "network_edges_working.tsv.gz"),
        "control_networks": os.path.join(s06, "control_networks.tsv.gz"),
        "control_edge_counts": os.path.join(s06, "control_network_edge_counts.tsv"),
        "mirna_classes": os.path.join(s06, "mirna_classes.tsv"),
        "gene_info": os.path.join(genome_dir, "gene_info.tsv"),
        "proteins_faa": os.path.join(genome_dir, "proteins.faa"),
        "utr3_fa": os.path.join(genome_dir, "utr3.fa"),
    }
    for c in CONTRASTS:
        p[f"rna_{c}"] = os.path.join(s11, f"rna_{c}.tsv")
        p[f"mirna_{c}"] = os.path.join(s11, f"mirna_{c}.tsv")
    for c in MEDIP_CONTRASTS:
        for e in MEDIP_ELEMENTS:
            p[f"medip_{c}_{e}"] = os.path.join(s11, f"medip_fc_{c}_{e}_ncbi.tsv")
    return p


def check(repo, genome_dir, control_sha256):
    """Return (rows for inputs.tsv, annotation tag); raise SystemExit with the reason if anything disagrees."""
    p = input_paths(repo, genome_dir)
    tag_files = {
        "03": os.path.join(repo, "03_functional_annotation/results/run_metadata.tsv"),
        "04": os.path.join(repo, "04_RNAseq_counts_isoforms/results/annotation_tag.txt"),
        "06": os.path.join(repo, "06_miRNA_targets_network/results/inputs.tsv"),
        "11": os.path.join(repo, "11_contrasts/results/annotation_tag.txt"),
    }
    missing = [f for f in [*p.values(), *tag_files.values()] if not os.path.exists(f)]
    if missing:
        sys.exit("missing input(s):\n  " + "\n  ".join(missing))

    m03, m06 = kv(tag_files["03"]), kv(tag_files["06"])
    tags = {"03": m03.get("annotation"), "06": m06.get("annotation_tag")}
    for s in ("04", "11"):
        with open(tag_files[s]) as f:
            tags[s] = f.read().strip()
    if len(set(tags.values())) != 1 or not tags["11"]:
        sys.exit(f"annotation tags disagree between stages: {tags}")

    if tags["11"] != "final":
        sys.exit(f"annotation tag is {tags['11']!r}, expected 'final'")

    md5 = {k: digest(p[k], "md5") for k in ("utr3_fa", "proteins_faa", "control_networks")}
    if md5["utr3_fa"] != m06.get("utr3_fa_md5"):
        sys.exit("utr3.fa is not the file stage 06 scanned (md5 differs from stage 06 inputs.tsv)")
    if md5["proteins_faa"] != m03.get("proteins_md5"):
        sys.exit("proteins.faa is not the file stage 03 annotated (md5 differs from run_metadata.tsv)")
    if md5["control_networks"] != m06.get("control_networks", "").split("md5 ")[-1]:
        sys.exit("control_networks.tsv.gz is not the file stage 06 recorded (md5 differs from inputs.tsv)")
    if control_sha256 and digest(p["control_networks"]) != control_sha256:
        sys.exit("control_networks.tsv.gz does not have the expected sha256")

    genes = set(pd.read_csv(p["gene_info"], sep="\t", usecols=["gene_id"])["gene_id"])

    def inside(ids, universe, what):
        bad = set(ids) - universe
        if bad:
            sys.exit(f"{what}: {len(bad)} id(s) outside the expected set, e.g. {sorted(bad)[:3]}")

    utr = set(fasta_ids(p["utr3_fa"]))
    inside(utr, genes, "utr3.fa")
    egg = pd.Series([r["#query"] for r in read_eggnog(p["eggnog_annotations"])])
    if egg.duplicated().any():
        sys.exit("eggNOG table: duplicated gene ids")
    inside(egg, genes, "eggNOG table")
    counts = pd.read_csv(p["rna_counts"], sep="\t", index_col=0)
    inside(counts.index, genes, "rna_counts genes")
    if counts.index.duplicated().any():
        sys.exit("rna_counts: duplicated gene ids")
    sheet = pd.read_csv(p["sample_sheet"], sep="\t", dtype=str)
    if set(counts.columns) != set(sheet.loc[sheet["assay"] == "RNA", "library"]):
        sys.exit("rna_counts: libraries differ from the RNA libraries of the sample sheet")
    edges = pd.read_csv(p["edges_working"], sep="\t", usecols=["mirna", "gene_id"])
    inside(edges["gene_id"], utr, "working network genes")
    if edges.duplicated().any():
        sys.exit("working network: duplicated miRNA-gene rows")
    cl = pd.read_csv(p["mirna_classes"], sep="\t")
    working = set(cl.loc[cl["working"] == 1, "mirna"])
    inside(edges["mirna"], working, "working network miRNAs")
    for c in CONTRASTS:
        inside(pd.read_csv(p[f"rna_{c}"], sep="\t", usecols=["id"])["id"], genes, f"rna_{c}")
        inside(pd.read_csv(p[f"mirna_{c}"], sep="\t", usecols=["id"])["id"], set(cl["mirna"]), f"mirna_{c}")
    for c in MEDIP_CONTRASTS:
        for e in MEDIP_ELEMENTS:
            inside(pd.read_csv(p[f"medip_{c}_{e}"], sep="\t", usecols=["gene_id"])["gene_id"], genes, f"medip_{c}_{e}")

    rows = [("annotation_tag", tags["11"], "NA", "NA")]
    rows += [(k, os.path.relpath(f, repo), digest(f, "md5"), digest(f)) for k, f in p.items()]
    return rows, tags["11"]


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--repo", required=True)
    a.add_argument("--genome-dir", required=True)
    a.add_argument("--control-sha256", default="")
    a.add_argument("--out", required=True)
    o = a.parse_args()
    rows, tag = check(o.repo, o.genome_dir, o.control_sha256)
    pd.DataFrame(rows, columns=["item", "value", "md5", "sha256"]).to_csv(o.out, sep="\t", index=False)
    print(f"inputs consistent (annotation tag {tag}, {len(rows) - 1} files)")
