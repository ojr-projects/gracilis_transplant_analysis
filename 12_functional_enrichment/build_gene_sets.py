#!/usr/bin/env python3
"""Gene sets from the stage 03 eggNOG table: GO (propagated), KEGG pathways, COG categories, Pfam.

    build_gene_sets.py --eggnog AgraG.emapper.annotations.gz --gene-info gene_info.tsv --ref ref --work DIR --outdir DIR

GO terms: alternative ids are replaced by their primary id, terms obsolete or unknown in the pinned ontology
are dropped, and every gene gets all ancestors of its terms by is_a and part_of. KEGG pathways: eggNOG lists
each pathway twice (koNNNNN and mapNNNNN); the map id is used. COG: a multi-letter entry counts for each
letter. Names of KEGG maps that eggNOG uses but KEGG has since retired come from kegg_pathway_names_retired.tsv
and end in "(retired KEGG map)". go-basic.obo is downloaded into --ref once and checked against the pinned
sha256 on every run.
"""
import argparse
import csv
import gzip
import os
import sys
import tempfile
import urllib.request

import numpy as np
import pandas as pd

from lib12 import SOURCES, GeneSets, ancestors, digest, parse_obo, write_tsv

GO_RELEASE = "2026-08-05"
GO_URL = f"https://release.geneontology.org/{GO_RELEASE}/ontology/go-basic.obo"
GO_SHA256 = "b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc"

COG = {
    "A": "RNA processing and modification", "B": "Chromatin structure and dynamics",
    "C": "Energy production and conversion", "D": "Cell cycle control, cell division, chromosome partitioning",
    "E": "Amino acid transport and metabolism", "F": "Nucleotide transport and metabolism",
    "G": "Carbohydrate transport and metabolism", "H": "Coenzyme transport and metabolism",
    "I": "Lipid transport and metabolism", "J": "Translation, ribosomal structure and biogenesis",
    "K": "Transcription", "L": "Replication, recombination and repair",
    "M": "Cell wall/membrane/envelope biogenesis", "N": "Cell motility",
    "O": "Posttranslational modification, protein turnover, chaperones",
    "P": "Inorganic ion transport and metabolism",
    "Q": "Secondary metabolites biosynthesis, transport and catabolism", "R": "General function prediction only",
    "S": "Function unknown", "T": "Signal transduction mechanisms",
    "U": "Intracellular trafficking, secretion, and vesicular transport", "V": "Defense mechanisms",
    "W": "Extracellular structures", "X": "Mobilome: prophages, transposons", "Y": "Nuclear structure",
    "Z": "Cytoskeleton",
}


def fetch_go(ref):
    path = os.path.join(ref, "go-basic.obo")
    if not os.path.exists(path):
        fd, tmp = tempfile.mkstemp(".tmp", "go-basic.obo.", ref)     # own name: two runs may download at once
        os.close(fd)
        try:
            urllib.request.urlretrieve(GO_URL, tmp)
            os.replace(tmp, path)
        finally:
            if os.path.exists(tmp):
                os.remove(tmp)
    if digest(path) != GO_SHA256:
        sys.exit(f"{path} does not have the pinned sha256 (release {GO_RELEASE}); delete it to download it again")
    return path


def read_eggnog(path):
    """Yield one dict per annotated gene."""
    with gzip.open(path, "rt") as f:
        lines = (ln for ln in f if not ln.startswith("##"))
        for r in csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE):
            yield r


def kegg_names(ref):
    """{map id: name}: KEGG's current list, then the retired maps (marked) for ids that are not in it."""
    old = pd.read_csv(os.path.join(ref, "kegg_pathway_names_retired.tsv"), sep="\t", dtype=str)
    names = {k: f"{v} (retired KEGG map)" for k, v in zip(old["pathway"], old["name"])}
    return names | dict(pd.read_csv(os.path.join(ref, "kegg_pathway_names.tsv"), sep="\t").to_numpy())


def split(v):
    return [] if v in ("-", "", None) else v.split(",")


def collect(rows, terms, parents, alt, obsolete):
    """Return ({source: [(set, gene)]}, counts of how the GO annotations were handled)."""
    anc = ancestors(parents)
    pairs = {s: [] for s in SOURCES}
    used, by = set(), {"alt_id": set(), "obsolete": set(), "unknown": set()}
    for r in rows:
        g, go = r["#query"], set()
        for t in split(r["GOs"]):
            if t in alt:
                by["alt_id"].add(t)
                t = alt[t]
            if t in terms:
                used.add(t)
                go |= anc[t]
            else:
                by["obsolete" if t in obsolete else "unknown"].add(t)
        pairs["GO"] += [(t, g) for t in go]
        pairs["KEGG"] += [("map" + p[2:], g) for p in split(r["KEGG_Pathway"]) if p.startswith("ko")]
        pairs["COG"] += [(c, g) for c in r["COG_category"] if c != "-"]
        pairs["Pfam"] += [(p, g) for p in split(r["PFAMs"])]
    n = {"go_terms_used": len(used), **{f"go_terms_{k}": len(v) for k, v in by.items()}}
    return pairs, n


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    for k in ("eggnog", "gene-info", "ref", "work", "outdir"):
        a.add_argument("--" + k, required=True)
    o = a.parse_args()
    obo = fetch_go(o.ref)
    terms, parents, alt, obsolete = parse_obo(obo)
    pairs, n_go = collect(read_eggnog(o.eggnog), terms, parents, alt, obsolete)
    names = {("GO", t): v for t, v in terms.items()}
    names |= {("KEGG", k): (v, "NA") for k, v in kegg_names(o.ref).items()}
    names |= {("COG", k): (v, "NA") for k, v in COG.items()}
    names |= {("Pfam", p): (p, "NA") for p, _ in pairs["Pfam"]}
    genes = pd.read_csv(o.gene_info, sep="\t")["gene_id"].tolist()
    gs = GeneSets.from_pairs(pairs, names, genes)
    gs.save(o.work)

    ga = np.array(genes)
    out = gs.meta.copy()
    out["n_genes"] = np.asarray(gs.member.sum(axis=1)).ravel()
    out["genes"] = [",".join(ga[np.sort(gs.member[i].indices)]) for i in range(len(out))]
    write_tsv(out, os.path.join(o.outdir, "gene_sets.tsv.gz"))

    cnt = []
    for s in SOURCES:
        w = (gs.meta["source"] == s).to_numpy()
        cnt.append((s, int(w.sum()), int((np.asarray(gs.member[w].sum(axis=0)).ravel() > 0).sum()),
                    int((gs.meta.loc[w, "set_name"] == "NA").sum())))
    write_tsv(pd.DataFrame(cnt, columns=["source", "sets", "genes_annotated", "sets_without_name"]),
              os.path.join(o.outdir, "gene_set_sources.tsv"))
    rows = [("go_basic_obo", GO_URL, digest(obo, "md5"), GO_SHA256), ("go_release", GO_RELEASE, "NA", "NA")]
    for k in ("kegg_pathway_names", "kegg_pathway_names_retired"):
        f = os.path.join(o.ref, k + ".tsv")
        rows.append((k, f"12_functional_enrichment/ref/{k}.tsv", digest(f, "md5"), digest(f)))
    rows += [(k, v, "NA", "NA") for k, v in n_go.items()]
    pd.DataFrame(rows).to_csv(os.path.join(o.outdir, "inputs.tsv"), sep="\t", index=False, header=False, mode="a")
    print(pd.DataFrame(cnt, columns=["source", "sets", "genes", "unnamed"]).to_string(index=False), n_go)
