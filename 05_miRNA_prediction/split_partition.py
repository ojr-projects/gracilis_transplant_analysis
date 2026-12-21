#!/usr/bin/env python3
"""Partition the miRDeep2 inputs by scaffold for the split (parallel) run.

Scaffolds are packed into N chunks by greedy bin packing on ARF line count
(largest first, into the currently lightest chunk). For each chunk writes
  <outdir>/chunk_XX/genome.fa              scaffolds of the chunk (only scaffolds with >=1 ARF line;
                                           a scaffold without mapped reads cannot yield a precursor)
  <outdir>/chunk_XX/reads_vs_genome.arf    ARF lines whose column 6 (genome id) is in the chunk
and <outdir>/partition.tsv (scaffold, chunk, arf_lines) + <outdir>/partition_stats.tsv.

Run-global filter reproduced here: miRDeep2 calls
  parse_mappings.pl <arf> -a 0 -b 18 -c 25 -i 5
where -i 5 drops reads with more than 5 mappings *counted inside the file it is given*
(parse_mappings.pl l.197). Splitting the ARF could lower a read's count below the cutoff,
so reads with >MAX_MAPPINGS lines in the full ARF are dropped here, globally. With
bowtie -m 5 this is expected to drop nothing; the number is reported.
The reads FASTA is NOT subset: prepare_signature.pl re-aligns all reads (1 mismatch)
to the excised precursors, so reads absent from the genome ARF can still contribute.
"""
import argparse
import os
import sys
from collections import Counter


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--arf", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--chunks", type=int, default=40)
    ap.add_argument("--max-mappings", type=int, default=5)
    a = ap.parse_args(argv)

    per_scaf, per_read = Counter(), Counter()
    with open(a.arf) as fh:
        for line in fh:
            f = line.split("\t", 6)
            if len(f) < 6:
                continue
            per_read[f[0]] += 1
            per_scaf[f[5]] += 1
    drop = {r for r, n in per_read.items() if n > a.max_mappings}
    if drop:  # recount scaffolds without the dropped reads
        per_scaf = Counter()
        with open(a.arf) as fh:
            for line in fh:
                f = line.split("\t", 6)
                if len(f) >= 6 and f[0] not in drop:
                    per_scaf[f[5]] += 1
    del per_read

    n = max(1, min(a.chunks, len(per_scaf)))
    loads = [0] * n
    assign = {}
    for s, c in sorted(per_scaf.items(), key=lambda kv: (-kv[1], kv[0])):
        k = min(range(n), key=lambda i: (loads[i], i))
        assign[s] = k
        loads[k] += c

    os.makedirs(a.outdir, exist_ok=True)
    dirs = [os.path.join(a.outdir, f"chunk_{k:02d}") for k in range(n)]
    for d in dirs:
        os.makedirs(d, exist_ok=True)

    # genome (stream; write each mapped scaffold to its chunk)
    gfh = [open(os.path.join(d, "genome.fa.tmp"), "w") for d in dirs]
    seen, out = set(), None
    with open(a.genome) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                k = assign.get(name)
                out = gfh[k] if k is not None else None
                if k is not None:
                    seen.add(name)
                    out.write(f">{name}\n")
            elif out is not None:
                out.write(line)
    for h in gfh:
        h.close()
    missing = set(assign) - seen
    if missing:
        sys.exit(f"ERROR: {len(missing)} ARF scaffolds absent from genome, e.g. {sorted(missing)[:3]}")

    afh = [open(os.path.join(d, "reads_vs_genome.arf.tmp"), "w") for d in dirs]
    nlines = [0] * n
    with open(a.arf) as fh:
        for line in fh:
            f = line.split("\t", 6)
            if len(f) < 6 or f[0] in drop:
                continue
            k = assign[f[5]]
            afh[k].write(line)
            nlines[k] += 1
    for h in afh:
        h.close()
    for d in dirs:
        for b in ("genome.fa", "reads_vs_genome.arf"):
            os.replace(os.path.join(d, b + ".tmp"), os.path.join(d, b))

    with open(os.path.join(a.outdir, "partition.tsv"), "w") as fh:
        fh.write("scaffold\tchunk\tarf_lines\n")
        for s in sorted(assign, key=lambda s: (assign[s], s)):
            fh.write(f"{s}\tchunk_{assign[s]:02d}\t{per_scaf[s]}\n")
    with open(os.path.join(a.outdir, "partition_stats.tsv"), "w") as fh:
        fh.write("chunk\tn_scaffolds\tarf_lines\n")
        for k in range(n):
            fh.write(f"chunk_{k:02d}\t{sum(1 for v in assign.values() if v == k)}\t{nlines[k]}\n")
    print(f"[partition] {len(assign)} scaffolds with mappings -> {n} chunks; "
          f"arf lines/chunk min {min(nlines)} max {max(nlines)}; "
          f"reads dropped for >{a.max_mappings} mappings: {len(drop)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
