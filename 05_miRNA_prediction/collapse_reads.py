#!/usr/bin/env python3
"""Collapse the 12 small-RNA libraries into one miRDeep2-format reads FASTA.

Each library gets a 3-character tag (s01, s02, ... in sample-sheet order), as mapper.pl
does with a config file, so read headers are  >{tag}_{n}_x{count}  and the miRDeep2
tools (and anyone else) can split counts back per library. Identical sequences in
different libraries stay separate records, exactly like mapper.pl -d -m output.

Speed-up (default --min-pooled-count 2): sequences seen once in the whole pooled
dataset are dropped before mapping. A singleton read cannot support a precursor on its
own, and this is the usual way to shrink miRDeep2's input; it does not change which
sequences are quantified later (stage 07 recounts from the trimmed reads).

Reads are taken as-is (already trimmed to 18-30 nt); anything with non-ACGT bases or
shorter than --min-len is dropped, as mapper.pl -j -l 18 would.

Outputs: <out>.fa, <out>.tags.tsv (tag, library, reads_in, reads_kept, unique_kept),
and <out>.config.txt (mapper.pl-style 'file tag' lines, for the record).
"""
import argparse
import csv
import gzip
import os
import re
import sys
from collections import Counter
from multiprocessing import Pool

_OK = re.compile(r"^[ACGT]+$")


def count_fastq(path, min_len=18):
    c = Counter()
    n = 0
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                n += 1
                s = line.strip().upper()
                if len(s) >= min_len and _OK.match(s):
                    c[s] += 1
    return n, c


def libraries(sheet, assay="miRNA"):
    with open(sheet) as fh:
        return [r["library"] for r in csv.DictReader(fh, delimiter="\t") if r["assay"] == assay]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample-sheet", required=True)
    ap.add_argument("--reads-dir", required=True, help="dir with {library}_R1.fastq.gz")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--min-pooled-count", type=int, default=2)
    ap.add_argument("--min-len", type=int, default=18)
    ap.add_argument("--threads", type=int, default=12)
    a = ap.parse_args(argv)

    libs = libraries(a.sample_sheet)
    if not libs:
        sys.exit("no miRNA libraries in sample sheet")
    tags = [f"s{i:02d}" for i in range(1, len(libs) + 1)]
    paths = [os.path.join(a.reads_dir, f"{lib}_R1.fastq.gz") for lib in libs]
    for p in paths:
        if not os.path.exists(p):
            sys.exit(f"missing {p}")
    with Pool(min(a.threads, len(paths))) as pool:
        res = pool.starmap(count_fastq, [(p, a.min_len) for p in paths])

    pooled = Counter()
    for _, c in res:
        pooled.update(c)
    keep = {s for s, n in pooled.items() if n >= a.min_pooled_count}
    print(f"[collapse] {len(pooled)} unique sequences pooled; {len(keep)} with pooled count >= "
          f"{a.min_pooled_count}", file=sys.stderr)

    with open(a.out + ".fa.tmp", "w") as fa, open(a.out + ".tags.tsv", "w") as tt:
        tt.write("tag\tlibrary\treads_in\treads_valid\treads_kept\tunique_kept\n")
        for tag, lib, (n_in, c) in zip(tags, libs, res):
            k = 0
            kept = 0
            for s, n in sorted(c.items(), key=lambda x: (-x[1], x[0])):
                if s in keep:
                    k += 1
                    kept += n
                    fa.write(f">{tag}_{k}_x{n}\n{s}\n")
            tt.write(f"{tag}\t{lib}\t{n_in}\t{sum(c.values())}\t{kept}\t{k}\n")
    os.replace(a.out + ".fa.tmp", a.out + ".fa")
    with open(a.out + ".config.txt", "w") as fh:
        for tag, p in zip(tags, paths):
            fh.write(f"{p}\t{tag}\n")


if __name__ == "__main__":
    main()
