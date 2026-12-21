#!/usr/bin/env python3
"""Build the miRNA-gene network from canonical seed sites, with miRanda as support.

Edge rule: one edge per (miRNA, gene) pair with >=1 canonical 3'UTR site
(8mer, 7mer-m8, 7mer-A1). 6mer rows, if present in the sites table, are kept in the
annotated site table but never make an edge.

miRanda support: a site takes the best (max score, min energy) of the miRanda hits for
the same miRNA-gene pair whose UTR interval overlaps the site by >= --min-overlap nt.
An edge's best_miranda_score / best_energy are the best over its canonical sites;
NA when no miRanda hit overlaps any of them.

Outputs
  --out-edges     mirna gene_id n_sites site_types best_miranda_score best_energy utr3_source
                  n_8mer n_7mer_m8 n_7mer_A1 n_sites_miranda
  --out-sites     the input sites with miranda_score, miranda_energy appended (.tsv.gz)
  --out-summary   section metric value (counts, degree distributions, old-network reference)
  --out-other-edges  same edge schema plus 'region' for 5'UTR/CDS sites (not the network)
"""
import argparse
import gzip
import os
import statistics
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import seedlib  # noqa: E402

TYPE_ORDER = {"8mer": 0, "7mer-m8": 1, "7mer-A1": 2, "6mer": 3}
EDGE_COLS = ["mirna", "gene_id", "n_sites", "site_types", "best_miranda_score", "best_energy",
             "utr3_source", "n_8mer", "n_7mer_m8", "n_7mer_A1", "n_sites_miranda"]
OLD_NETWORK = {"edges": 15381, "mirnas_with_target": 1553, "genes_with_mirna": 9362}


def read_tsv(path):
    with seedlib.open_text(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(header, line.rstrip("\n").split("\t")))


def load_miranda(path):
    hits = defaultdict(list)
    if not path:
        return hits
    for r in read_tsv(path):
        hits[(r["mirna"], r["gene_id"])].append(
            (int(r["utr_start"]), int(r["utr_end"]), float(r["score"]), float(r["energy"])))
    return hits


def annotate_site(site, hits, min_overlap):
    """Return (best_score, best_energy) or (None, None)."""
    s, e = int(site["utr_pos"]), int(site["utr_end"])
    best_s, best_e = None, None
    for hs, he, sc, en in hits.get((site["mirna"], site["gene_id"]), ()):
        ov = min(e, he) - max(s, hs) + 1
        if ov >= min_overlap:
            best_s = sc if best_s is None else max(best_s, sc)
            best_e = en if best_e is None else min(best_e, en)
    return best_s, best_e


def fmt(x):
    if x is None:
        return "NA"
    return f"{x:g}"


def build_edges(sites, hits, min_overlap, annotated_out=None):
    """sites: iterable of dicts. Returns dict (region, mirna, gene) -> edge accumulator."""
    edges = {}
    for site in sites:
        sc, en = annotate_site(site, hits, min_overlap) if site.get("region", "utr3") == "utr3" else (None, None)
        if annotated_out is not None:
            annotated_out.append(site | {"miranda_score": fmt(sc), "miranda_energy": fmt(en)})
        t = site["site_type"]
        if t not in seedlib.CANONICAL:
            continue
        key = (site.get("region", "utr3"), site["mirna"], site["gene_id"])
        ed = edges.get(key)
        if ed is None:
            ed = edges[key] = {"n": 0, "types": defaultdict(int), "score": None, "energy": None,
                               "src": site.get("utr3_source", "NA"), "n_mir": 0}
        ed["n"] += 1
        ed["types"][t] += 1
        if sc is not None:
            ed["n_mir"] += 1
            ed["score"] = sc if ed["score"] is None else max(ed["score"], sc)
            ed["energy"] = en if ed["energy"] is None else min(ed["energy"], en)
    return edges


def edge_row(mirna, gene, ed):
    types = sorted(ed["types"], key=TYPE_ORDER.get)
    return [mirna, gene, ed["n"], ",".join(types), fmt(ed["score"]), fmt(ed["energy"]), ed["src"],
            ed["types"].get("8mer", 0), ed["types"].get("7mer-m8", 0), ed["types"].get("7mer-A1", 0),
            ed["n_mir"]]


def write_table(path, header, rows):
    op = gzip.open if path.endswith(".gz") else open
    with op(path + ".tmp", "wt") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    os.replace(path + ".tmp", path)


def degree_stats(prefix, degs):
    out = []
    if not degs:
        return [(prefix, "n", 0)]
    d = sorted(degs)
    q = lambda p: d[min(len(d) - 1, int(round(p * (len(d) - 1))))]  # noqa: E731
    out += [(prefix, "n", len(d)), (prefix, "min", d[0]), (prefix, "q25", q(0.25)),
            (prefix, "median", statistics.median(d)), (prefix, "q75", q(0.75)),
            (prefix, "max", d[-1]), (prefix, "mean", round(statistics.mean(d), 3))]
    return out


def histogram(prefix, degs, bins):
    out = []
    for lo, hi in bins:
        label = f"{lo}" if lo == hi else (f"{lo}+" if hi is None else f"{lo}-{hi}")
        out.append((prefix, f"deg_{label}", sum(1 for x in degs if x >= lo and (hi is None or x <= hi))))
    return out


def summarise(edge_rows, n_mirnas=None, n_genes=None, src_counts=None):
    rows = []
    mir_deg, gene_deg = defaultdict(int), defaultdict(int)
    ev_edges, ev_mir, ev_gene, n_supported = 0, set(), set(), 0
    for r in edge_rows:
        mir_deg[r[0]] += 1
        gene_deg[r[1]] += 1
        if r[4] != "NA":
            n_supported += 1
        if r[6] == "evidence":
            ev_edges += 1
            ev_mir.add(r[0])
            ev_gene.add(r[1])
    rows.append(("counts", "edges", len(edge_rows)))
    rows.append(("counts", "mirnas_with_target", len(mir_deg)))
    rows.append(("counts", "genes_with_mirna", len(gene_deg)))
    if n_mirnas is not None:
        rows.append(("counts", "mirnas_total", n_mirnas))
    if n_genes is not None:
        rows.append(("counts", "genes_with_utr3_total", n_genes))
    for k, v in sorted((src_counts or {}).items()):
        rows.append(("counts", f"genes_utr3_source_{k}", v))
    rows.append(("counts", "edges_with_miranda_support", n_supported))
    rows.append(("counts", "edges_utr3_evidence_only", ev_edges))
    rows.append(("counts", "mirnas_with_target_evidence_only", len(ev_mir)))
    rows.append(("counts", "genes_with_mirna_evidence_only", len(ev_gene)))
    for t in seedlib.CANONICAL:
        col = {"8mer": 7, "7mer-m8": 8, "7mer-A1": 9}[t]
        rows.append(("counts", f"sites_{t}", sum(int(r[col]) for r in edge_rows)))
    rows += degree_stats("mirna_degree", list(mir_deg.values()))
    rows += degree_stats("gene_degree", list(gene_deg.values()))
    rows += histogram("mirna_degree_hist", list(mir_deg.values()),
                      [(1, 1), (2, 10), (11, 50), (51, 100), (101, 500), (501, 1000), (1001, None)])
    rows += histogram("gene_degree_hist", list(gene_deg.values()),
                      [(1, 1), (2, 2), (3, 3), (4, 5), (6, 10), (11, 20), (21, None)])
    for k, v in OLD_NETWORK.items():
        rows.append(("old_network_reference", k, v))
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--miranda", help="parsed miRanda hits (parse_miranda.py); optional")
    ap.add_argument("--mirnas", help="mirnas.fa, for the total count in the summary")
    ap.add_argument("--utr3", help="utr3.fa, for gene totals in the summary")
    ap.add_argument("--sites-other", help="5'UTR/CDS sites table (scan_seed_sites --out-other)")
    ap.add_argument("--min-overlap", type=int, default=6)
    ap.add_argument("--out-edges", required=True)
    ap.add_argument("--out-sites", help="annotated 3'UTR site table (.tsv.gz)")
    ap.add_argument("--out-summary", required=True)
    ap.add_argument("--out-other-edges")
    a = ap.parse_args(argv)

    hits = load_miranda(a.miranda)
    annotated = [] if a.out_sites else None
    edges = build_edges(read_tsv(a.sites), hits, a.min_overlap, annotated)
    rows = sorted((edge_row(m, g, ed) for (reg, m, g), ed in edges.items() if reg == "utr3"),
                  key=lambda r: (r[0], r[1]))
    write_table(a.out_edges, EDGE_COLS, rows)
    if a.out_sites:
        cols = list(annotated[0].keys()) if annotated else [
            "mirna", "gene_id", "region", "utr_pos", "utr_end", "site_type", "utr3_source",
            "miranda_score", "miranda_energy"]
        write_table(a.out_sites, cols, ([s[c] for c in cols] for s in annotated))

    n_mir = len(seedlib.load_mirnas(a.mirnas)) if a.mirnas else None
    n_genes, src = None, None
    if a.utr3:
        src = defaultdict(int)
        n_genes = 0
        for _, desc, _ in seedlib.read_fasta(a.utr3):
            n_genes += 1
            src[seedlib.utr_source(desc)] += 1
    write_table(a.out_summary, ["section", "metric", "value"], summarise(rows, n_mir, n_genes, src))
    print(f"[network] {len(rows)} edges -> {a.out_edges}", file=sys.stderr)

    if a.sites_other and a.out_other_edges:
        oe = build_edges(read_tsv(a.sites_other), {}, a.min_overlap)
        orows = sorted(([reg] + edge_row(m, g, ed) for (reg, m, g), ed in oe.items()),
                       key=lambda r: (r[0], r[1], r[2]))
        write_table(a.out_other_edges, ["region"] + EDGE_COLS, orows)
        print(f"[network] {len(orows)} 5'UTR/CDS pairs -> {a.out_other_edges}", file=sys.stderr)


if __name__ == "__main__":
    main()
