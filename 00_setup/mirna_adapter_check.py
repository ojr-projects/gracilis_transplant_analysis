#!/usr/bin/env python3
"""Check which 3' adapter the miRNA read-1 files carry, before trimming.

Usage: mirna_adapter_check.py ADAPTER OUT_TSV lib1=file1.fastq.gz [lib2=...]
Reads the first N_READS (env, default 200000) reads of each file and reports per library:
read count, median length, fraction containing the expected adapter's first 10 / 8 nt,
median position of the adapter (= insert length), and the most common 10-mers
starting at read position >= 15 (an adapter shows up as one k-mer in a large share of
reads, whatever the insert). Writes OUT_TSV (per library) and OUT_TSV with .top_kmers.tsv.

Gate, applied to EACH library separately (a pooled rate would let one bad library hide
behind eleven good ones): exit status 2, listing the offending libraries on stderr, if any
library has 0 reads, or has the expected adapter essentially absent (frac_adapter10 < 5%)
while its reads are still long (median > 30 nt): the adapter is then something else and
trimming with the default would be wrong. Exit 0 otherwise (also when reads are already
short, i.e. adapter-free, in which case trimming only applies the length filter).
Any other non-zero exit (e.g. 1 from an unreadable file) is a runtime error.
"""
import gzip
import itertools
import os
import statistics
import sys
from collections import Counter

K = 10
N_READS = int(os.environ.get("N_READS", "200000"))


def reads(path, n):
    with gzip.open(path, "rt") as fh:
        for i, line in enumerate(itertools.islice(fh, 4 * n)):
            if i % 4 == 1:
                yield line.strip().upper()


def check(seqs, adapter):
    a10, a8 = adapter[:10], adapter[:8]
    n = h10 = h8 = 0
    lens, pos, kmers = [], [], Counter()
    for s in seqs:
        n += 1
        lens.append(len(s))
        p = s.find(a10)
        if p >= 0:
            h10 += 1
            pos.append(p)
        if a8 in s:
            h8 += 1
        seen = set()
        for i in range(15, len(s) - K + 1):
            seen.add(s[i:i + K])
        kmers.update(seen)
    return {
        "reads": n,
        "median_len": statistics.median(lens) if lens else 0,
        "frac_adapter10": h10 / n if n else 0,
        "frac_adapter8": h8 / n if n else 0,
        "median_insert_len": statistics.median(pos) if pos else "NA",
    }, kmers, n


def main(argv):
    if len(argv) < 4:
        sys.exit(__doc__)
    adapter, out = argv[1].upper(), argv[2]
    rows, total_k, total_n = [], Counter(), 0
    for spec in argv[3:]:
        lib, path = spec.split("=", 1)
        r, k, n = check(reads(path, N_READS), adapter)
        r["library"] = lib
        rows.append(r)
        total_k.update(k)
        total_n += n
    cols = ["library", "reads", "median_len", "frac_adapter10", "frac_adapter8", "median_insert_len"]
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r[c]:.4f}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
    top = total_k.most_common(15)
    with open(out.removesuffix(".tsv") + ".top_kmers.tsv", "w") as fh:
        fh.write("kmer\tfrac_reads\tmatches_expected_adapter\n")
        for km, c in top:
            fh.write(f"{km}\t{c / max(total_n, 1):.4f}\t{km in adapter}\n")
    frac = sum(r["frac_adapter10"] * r["reads"] for r in rows) / max(total_n, 1)
    med = statistics.median([r["median_len"] for r in rows])
    print(f"expected adapter {adapter}: first 10 nt in {frac:.1%} of reads; median read length {med}")
    print("most common 10-mers at read pos >= 15: " + ", ".join(f"{k} ({c / max(total_n, 1):.1%})" for k, c in top[:5]))
    bad = [r for r in rows if r["reads"] == 0 or (r["frac_adapter10"] < 0.05 and r["median_len"] > 30)]
    if bad:
        for r in bad:
            why = "no reads" if r["reads"] == 0 else (
                f"adapter in {r['frac_adapter10']:.1%} of reads, median length {r['median_len']}")
            print(f"FAILED {r['library']}: {why}", file=sys.stderr)
        print(f"ADAPTER NOT FOUND in {len(bad)} of {len(rows)} libraries (listed above): set MIRNA_ADAPTER "
              "to the right sequence (see top k-mers) or MIRNA_FORCE=1 to trim anyway.", file=sys.stderr)
        return 2
    if frac < 0.05:
        print("expected adapter rare and reads short: reads look already adapter-trimmed; "
              "cutadapt will apply the length filter only.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
