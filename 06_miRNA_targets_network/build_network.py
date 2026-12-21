#!/usr/bin/env python3
"""Build the miRNA-gene network from canonical seed sites, with miRanda as support.

Edge rule (default network): one edge per (miRNA, gene) pair with >=1 canonical 3'UTR site
(8mer, 7mer-m8, 7mer-A1). 6mer rows, if present in the sites table, are kept in the
annotated site table but never make an edge. The edge table carries what is needed to apply
stricter rules later without re-running (site counts per type, miRanda support, UTR source
and length); --out-rules summarises a few such rules next to the shuffled-seed null.

miRanda support (seed-register join): a miRanda hit supports a canonical site only when its
alignment pairs the miRNA seed region with that site, i.e.
  * the alignment covers miRNA nt 2-8 (mir_start <= 2 and mir_end >= 8), and
  * the UTR position it pairs with miRNA nt 2 lies within --register-tol nt of the site's
    nt-2 position. miRanda numbers the miRNA from its 5' end and pairs antiparallel, so miRNA
    nt mir_start sits at utr_end of the hit and nt 2 at utr_end - (2 - mir_start). In a site,
    nt 2 pairs at utr_end - 1 when the site ends in the A1 base (8mer, 7mer-A1), else at
    utr_end (7mer-m8, 6mer).
The default tolerance of 1 nt only absorbs coordinate-convention / single-gap differences;
a hit pairing the miRNA 3' half, or out of register, never counts. A site takes the single
best supporting hit (max score, then min energy), and an edge the best over its sites, so
best_miranda_score and best_energy always come from the same alignment.

Outputs
  --out-edges     (.tsv or .tsv.gz) mirna gene_id n_sites site_types best_miranda_score
                  best_energy utr3_source n_8mer n_7mer_m8 n_7mer_A1 n_sites_miranda
                  miranda_supported utr3_length
  --out-sites     the input sites with miranda_score, miranda_energy appended (.tsv.gz)
  --out-summary   section metric value (counts, degree distributions, old-network reference)
  --out-rules     rule, edges, mirnas, genes for several edge rules, with the shuffled-seed
                  null's expected counts (--null-rules from null_shuffled_seeds.py) and ratios
  --out-other-edges  same edge schema plus 'region' for 5'UTR/CDS sites (not the network)
  --out-working-edges/--out-working-summary  the working network: the rows of the primary
                  network whose miRNA is in --working-mirnas (strict row subset, same columns
                  and order), its summary, and its real/null row from --null-rules-working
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
             "utr3_source", "n_8mer", "n_7mer_m8", "n_7mer_A1", "n_sites_miranda",
             "miranda_supported", "utr3_length"]
C = {c: i for i, c in enumerate(EDGE_COLS)}
OLD_NETWORK = {"edges": 15381, "mirnas_with_target": 1553, "genes_with_mirna": 9362}
# edge rules for network_summary_by_rule.tsv; names match null_shuffled_seeds.RULES
RULES = [
    ("all_canonical", "default: >=1 canonical 3'UTR site", lambda r: True),
    ("8mer", ">=1 8mer site", lambda r: int(r[C["n_8mer"]]) >= 1),
    ("ge2_sites", ">=2 canonical sites", lambda r: int(r[C["n_sites"]]) >= 2),
    ("miranda_supported", ">=1 site with a seed-register miRanda hit", lambda r: int(r[C["miranda_supported"]]) == 1),
    ("evidence_utr", "3'UTR from transcript evidence (not an inferred window)", lambda r: r[C["utr3_source"]] == "evidence"),
]


def read_tsv(path):
    with seedlib.open_text(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(header, line.rstrip("\n").split("\t")))


def load_miranda(path):
    """(mirna, gene) -> list of (utr_start, utr_end, mir_start, mir_end, score, energy)."""
    hits = defaultdict(list)
    if not path:
        return hits
    for r in read_tsv(path):
        hits[(r["mirna"], r["gene_id"])].append(
            (int(r["utr_start"]), int(r["utr_end"]), int(r["mir_start"]), int(r["mir_end"]),
             float(r["score"]), float(r["energy"])))
    return hits


def site_nt2_pos(site_type, utr_end):
    """UTR position (1-based) paired with miRNA nt 2 in a canonical/6mer site."""
    return utr_end - 1 if site_type in ("8mer", "7mer-A1") else utr_end


def hit_supports(site_type, utr_end, hit, tol=1):
    hs, he, ms, me, _, _ = hit
    if ms > 2 or me < 8:
        return False
    return abs((he - (2 - ms)) - site_nt2_pos(site_type, utr_end)) <= tol


def better(a, b):
    """Best of two (score, energy) pairs: higher score, then lower energy. None-safe."""
    if a is None:
        return b
    if b is None:
        return a
    return a if (a[0], -a[1]) >= (b[0], -b[1]) else b


def annotate_site(site, hits, tol=1):
    """Return the best supporting (score, energy) or None."""
    e, t = int(site["utr_end"]), site["site_type"]
    best = None
    for h in hits.get((site["mirna"], site["gene_id"]), ()):
        if hit_supports(t, e, h, tol):
            best = better(best, (h[4], h[5]))
    return best


def fmt(x):
    if x is None:
        return "NA"
    return f"{x:g}"


def build_edges(sites, hits, tol=1, site_sink=None):
    """sites: iterable of dicts. site_sink(site, best) is called for every site (streamed).
    Returns dict (region, mirna, gene) -> [n, n8, n7m8, n7A1, n_mir, best, src]."""
    edges = {}
    ti = {"8mer": 1, "7mer-m8": 2, "7mer-A1": 3}
    for site in sites:
        region = site.get("region", "utr3")
        best = annotate_site(site, hits, tol) if region == "utr3" else None
        if site_sink is not None:
            site_sink(site, best)
        t = site["site_type"]
        if t not in ti:
            continue
        key = (region, site["mirna"], site["gene_id"])
        ed = edges.get(key)
        if ed is None:
            ed = edges[key] = [0, 0, 0, 0, 0, None, site.get("utr3_source", "NA")]
        ed[0] += 1
        ed[ti[t]] += 1
        if best is not None:
            ed[4] += 1
            ed[5] = better(ed[5], best)
    return edges


def edge_row(mirna, gene, ed, utr_len=None):
    types = [t for t, i in (("8mer", 1), ("7mer-m8", 2), ("7mer-A1", 3)) if ed[i]]
    sc, en = ed[5] if ed[5] is not None else (None, None)
    return [mirna, gene, ed[0], ",".join(types), fmt(sc), fmt(en), ed[6], ed[1], ed[2], ed[3], ed[4],
            1 if ed[4] else 0, "NA" if utr_len is None else utr_len.get(gene, "NA")]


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
        if r[C["miranda_supported"]] == 1:
            n_supported += 1
        if r[C["utr3_source"]] == "evidence":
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
    for t, col in (("8mer", "n_8mer"), ("7mer-m8", "n_7mer_m8"), ("7mer-A1", "n_7mer_A1")):
        rows.append(("counts", f"sites_{t}", sum(int(r[C[col]]) for r in edge_rows)))
    rows += degree_stats("mirna_degree", list(mir_deg.values()))
    rows += degree_stats("gene_degree", list(gene_deg.values()))
    rows += histogram("mirna_degree_hist", list(mir_deg.values()),
                      [(1, 1), (2, 10), (11, 50), (51, 100), (101, 500), (501, 1000), (1001, None)])
    rows += histogram("gene_degree_hist", list(gene_deg.values()),
                      [(1, 1), (2, 2), (3, 3), (4, 5), (6, 10), (11, 20), (21, None)])
    for k, v in OLD_NETWORK.items():
        rows.append(("old_network_reference", k, v))
    return rows


RULE_COLS = ["rule", "description", "edges", "mirnas", "genes", "null_edges_mean", "null_edges_sd",
             "null_mirnas_mean", "null_genes_mean", "null_networks", "edges_signal_to_background",
             "genes_signal_to_background", "null_method"]


def rule_summary(edge_rows, null_rules=None):
    """One row per rule: real edges/miRNAs/genes, the null's expectation and real/null ratios."""
    null_rules = null_rules or {}
    out = []
    for name, desc, keep in RULES:
        m, g, e = set(), set(), 0
        for r in edge_rows:
            if keep(r):
                e += 1
                m.add(r[0])
                g.add(r[1])
        nr = null_rules.get(name, {})
        ne, ng = nr.get("null_edges_mean", "NA"), nr.get("null_genes_mean", "NA")
        ratio = lambda a, b: round(a / float(b), 3) if b not in ("NA", "") and float(b) > 0 else "NA"  # noqa: E731
        out.append([name, desc, e, len(m), len(g), ne, nr.get("null_edges_sd", "NA"),
                    nr.get("null_mirnas_mean", "NA"), ng, nr.get("null_networks", "NA"),
                    ratio(e, ne), ratio(len(g), ng), nr.get("null_method", "NA")])
    return out


def working_rows(prows, keep_ids):
    """Rows of the primary network whose miRNA is in keep_ids (order and columns unchanged)."""
    return [r for r in prows if r[0] in keep_ids]


def working_summary(wrows, keep_ids, n_genes, src, rule, rule_desc, description, null_row):
    """summarise() of the working network + its real/null row (null_row: one row of the
    null's --out-rules-subset table for the primary rule, or None)."""
    s = summarise(wrows, len(keep_ids), n_genes, src)
    nr = null_row or {}
    ne, ng = nr.get("null_edges_mean", "NA"), nr.get("null_genes_mean", "NA")
    ratio = lambda a, b: round(a / float(b), 4) if b not in ("NA", "") and float(b) > 0 else "NA"  # noqa: E731
    genes = len({r[1] for r in wrows})
    s += [("null", "null_method", nr.get("null_method", "NA")),
          ("null", "null_networks", nr.get("null_networks", "NA")),
          ("null", "null_edges_mean", ne), ("null", "null_edges_sd", nr.get("null_edges_sd", "NA")),
          ("null", "null_genes_mean", ng), ("null", "edges_signal_to_background", ratio(len(wrows), ne)),
          ("null", "genes_signal_to_background", ratio(genes, ng)),
          ("params", "primary_rule", rule), ("params", "primary_rule_description", rule_desc),
          ("params", "working_set", description), ("params", "working_mirnas", len(keep_ids))]
    return s


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--miranda", help="parsed miRanda hits (parse_miranda.py); optional")
    ap.add_argument("--mirnas", help="mirnas.fa, for the total count in the summary")
    ap.add_argument("--utr3", help="utr3.fa, for gene totals and utr3_length")
    ap.add_argument("--sites-other", help="5'UTR/CDS sites table (scan_seed_sites --out-other)")
    ap.add_argument("--register-tol", type=int, default=1,
                    help="max offset (nt) between a miRanda hit's miRNA-nt-2 position and the site's")
    ap.add_argument("--null-rules", help="null_shuffled_seeds.py --out-rules table")
    ap.add_argument("--out-edges", required=True)
    ap.add_argument("--out-sites", help="annotated 3'UTR site table (.tsv.gz)")
    ap.add_argument("--out-summary", required=True)
    ap.add_argument("--out-rules", help="network_summary_by_rule.tsv")
    ap.add_argument("--out-other-edges")
    ap.add_argument("--primary-rule", choices=[r[0] for r in RULES],
                    help="edge rule of the primary network (written to --out-primary-edges)")
    ap.add_argument("--out-primary-edges", help="edges of --out-edges that pass --primary-rule (.tsv.gz)")
    ap.add_argument("--out-primary-summary", help="network summary of the primary network")
    ap.add_argument("--working-mirnas", help="miRNA ids of the working network, one per line (mirna_classes.py)")
    ap.add_argument("--working-description", default="", help="recorded in the working summary")
    ap.add_argument("--null-rules-working", help="null_shuffled_seeds.py --out-rules-subset table for the same ids")
    ap.add_argument("--out-working-edges", help="primary-network rows of the working miRNAs (.tsv.gz)")
    ap.add_argument("--out-working-summary", help="summary of the working network, with its real/null row")
    a = ap.parse_args(argv)
    if bool(a.primary_rule) != bool(a.out_primary_edges):
        ap.error("--primary-rule and --out-primary-edges go together")
    if (a.working_mirnas or a.out_working_edges) and not (a.working_mirnas and a.out_working_edges and a.primary_rule):
        ap.error("--working-mirnas and --out-working-edges go together and need --primary-rule")

    utr_len, n_genes, src = None, None, None
    if a.utr3:
        utr_len, src, n_genes = {}, defaultdict(int), 0
        for name, desc, seq in seedlib.read_fasta(a.utr3):
            n_genes += 1
            src[seedlib.utr_source(desc)] += 1
            g = seedlib.gene_from_header(name)
            utr_len[g] = max(utr_len.get(g, 0), len(seq))

    hits = load_miranda(a.miranda)
    sink, fh, cols = None, None, None
    if a.out_sites:
        fh = gzip.open(a.out_sites + ".tmp", "wt") if a.out_sites.endswith(".gz") else open(a.out_sites + ".tmp", "w")

        def sink(site, best):
            nonlocal cols
            if cols is None:
                cols = list(site.keys()) + ["miranda_score", "miranda_energy"]
                fh.write("\t".join(cols) + "\n")
            sc, en = best if best is not None else (None, None)
            fh.write("\t".join([site[c] for c in cols[:-2]] + [fmt(sc), fmt(en)]) + "\n")

    edges = build_edges(read_tsv(a.sites), hits, a.register_tol, sink)
    if fh is not None:
        if cols is None:
            fh.write("\t".join(["mirna", "gene_id", "region", "utr_pos", "utr_end", "site_type",
                                "utr3_source", "miranda_score", "miranda_energy"]) + "\n")
        fh.close()
        os.replace(a.out_sites + ".tmp", a.out_sites)
    rows = sorted((edge_row(m, g, ed, utr_len) for (reg, m, g), ed in edges.items() if reg == "utr3"),
                  key=lambda r: (r[0], r[1]))
    del edges
    write_table(a.out_edges, EDGE_COLS, rows)

    n_mir = len(seedlib.load_mirnas(a.mirnas)) if a.mirnas else None
    summ = summarise(rows, n_mir, n_genes, src)
    summ.append(("params", "miranda_register_tol", a.register_tol))
    write_table(a.out_summary, ["section", "metric", "value"], summ)
    print(f"[network] {len(rows)} edges -> {a.out_edges}", file=sys.stderr)
    if a.out_rules:
        null_rules = {r["rule"]: r for r in read_tsv(a.null_rules)} if a.null_rules else None
        write_table(a.out_rules, RULE_COLS, rule_summary(rows, null_rules))

    if a.primary_rule:
        # the primary network is a row subset of the full edge table: same columns, same order
        desc, keep = next((d, k) for n, d, k in RULES if n == a.primary_rule)
        prows = [r for r in rows if keep(r)]
        write_table(a.out_primary_edges, EDGE_COLS, prows)
        if a.out_primary_summary:
            psum = summarise(prows, n_mir, n_genes, src)
            psum += [("params", "primary_rule", a.primary_rule), ("params", "primary_rule_description", desc),
                     ("params", "miranda_register_tol", a.register_tol)]
            write_table(a.out_primary_summary, ["section", "metric", "value"], psum)
        print(f"[network] primary rule {a.primary_rule}: {len(prows)} edges -> {a.out_primary_edges}",
              file=sys.stderr)
        if a.working_mirnas:
            with open(a.working_mirnas) as wf:
                keep_ids = {x.strip() for x in wf if x.strip()}
            wrows = working_rows(prows, keep_ids)
            write_table(a.out_working_edges, EDGE_COLS, wrows)
            if a.out_working_summary:
                null_w = {r["rule"]: r for r in read_tsv(a.null_rules_working)} if a.null_rules_working else {}
                write_table(a.out_working_summary, ["section", "metric", "value"],
                            working_summary(wrows, keep_ids, n_genes, src, a.primary_rule, desc,
                                            a.working_description, null_w.get(a.primary_rule)))
            print(f"[network] working network: {len(keep_ids)} miRNAs, {len(wrows)} edges -> "
                  f"{a.out_working_edges}", file=sys.stderr)

    if a.sites_other and a.out_other_edges:
        oe = build_edges(read_tsv(a.sites_other), {}, a.register_tol)
        orows = sorted(([reg] + edge_row(m, g, ed) for (reg, m, g), ed in oe.items()),
                       key=lambda r: (r[0], r[1], r[2]))
        write_table(a.out_other_edges, ["region"] + EDGE_COLS, orows)
        print(f"[network] {len(orows)} 5'UTR/CDS pairs -> {a.out_other_edges}", file=sys.stderr)


if __name__ == "__main__":
    main()
