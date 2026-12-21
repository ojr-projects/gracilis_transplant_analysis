#!/usr/bin/env python3
"""Parse miRanda per-hit lines into a flat table.

miRanda 3.3a per-hit line (one per alignment, starts with a single '>'):
    >mirna  target  score  energy  q_start q_end  r_start r_end  aln_len  subj_id%  query_id%
Fields are tab separated, start/end pairs space separated; tokenising on any whitespace
gives 11 tokens. r_start/r_end are 1-based inclusive positions on the target (3'UTR).
'>>' summary lines and alignment text are ignored.

Usage: parse_miranda.py <miranda_output|-> <out.tsv.gz>
Output columns: mirna gene_id score energy mir_start mir_end utr_start utr_end aln_len
mir_start/mir_end are miRNA positions numbered from its 5' end (nt 1); miRNA nt mir_start pairs
at the 3' end of the UTR interval (antiparallel). gene_id is normalised exactly as in
scan_seed_sites.py (seedlib.gene_from_header), so the two tables join on the same ids.
"""
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import seedlib  # noqa: E402

HEADER = ["mirna", "gene_id", "score", "energy", "mir_start", "mir_end", "utr_start", "utr_end", "aln_len"]


def parse_line(line):
    if not line.startswith(">") or line.startswith(">>"):
        return None
    t = line[1:].split()
    if len(t) < 9:
        return None
    try:
        return [t[0], seedlib.gene_from_header(t[1]), float(t[2]), float(t[3]), int(t[4]), int(t[5]), int(t[6]), int(t[7]), int(t[8])]
    except ValueError:
        return None


def parse(fh):
    for line in fh:
        r = parse_line(line)
        if r is not None:
            yield r


def main(argv):
    src, out = argv[1], argv[2]
    fh = sys.stdin if src == "-" else (gzip.open(src, "rt") if src.endswith(".gz") else open(src))
    op = gzip.open if out.endswith(".gz") or out.endswith(".gz.tmp") else open
    n = 0
    with op(out, "wt") as o:
        o.write("\t".join(HEADER) + "\n")
        for r in parse(fh):
            o.write("\t".join(map(str, r)) + "\n")
            n += 1
    print(f"[parse_miranda] {n} hits", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv)
