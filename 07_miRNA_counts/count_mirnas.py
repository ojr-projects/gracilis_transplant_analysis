#!/usr/bin/env python3
"""Count curated miRNAs per small-RNA library by exact lookup of isomiR windows.

Route (replaces miRDeep2 quantifier.pl; same tolerances, no bowtie/perl, deterministic):
  For every curated mature arm and every precursor locus that carries it
  (stage 05 mature_precursor_map.tsv), all precursor substrings whose
      5' end is within +-UP (2) nt of the arm start and
      3' end is within +-DOWN (5) nt of the arm end, length >= MIN_LEN (18)
  are keys for that miRNA, plus every 1-mismatch variant of them (--mismatches 1,
  quantifier.pl's default). Each library's reads are collapsed to unique sequences
  and looked up: an exact hit wins over a 1-mismatch hit; a sequence whose best hit
  level points to more than one miRNA is 'ambiguous' and not counted.
  Identical matures from several loci are one miRNA (stage 05 dedupe), and every locus
  feeds the same key, so a read is counted once whatever locus it came from.

Outputs: --out-counts (mirna + one integer column per miRNA library, sample-sheet order),
         --out-summary (library, reads_in, reads_valid, assigned, assigned_exact,
         assigned_1mm, ambiguous, fraction_assigned), --out-unassigned (top pooled
         unassigned sequences, QC only).
"""
import argparse
import csv
import gzip
import os
import re
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool

_OK = re.compile(r"^[ACGT]+$")
EXACT, MM = {}, {}


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
    if name:
        yield name, "".join(seq)


def build_keys(precursors, arms, up=2, down=5, min_len=18, mismatches=1):
    """precursors: {pid: seq}; arms: list of (mirna, pid, start1, end1).
    Returns (exact, mm): dict key -> frozenset(mirna ids)."""
    exact = defaultdict(set)
    for mid, pid, s1, e1 in arms:
        p = precursors[pid].upper().replace("U", "T")
        s0, e0 = s1 - 1, e1  # python slice
        for s in range(max(0, s0 - up), min(len(p), s0 + up + 1)):
            for e in range(max(0, e0 - down), min(len(p), e0 + down) + 1):
                if e - s >= min_len:
                    exact[p[s:e]].add(mid)
    mm = defaultdict(set)
    if mismatches >= 1:
        for k, ids in exact.items():
            for i, b in enumerate(k):
                for x in "ACGT":
                    if x != b:
                        v = k[:i] + x + k[i + 1:]
                        if v not in exact:
                            mm[v] |= ids
    return ({k: frozenset(v) for k, v in exact.items()}, {k: frozenset(v) for k, v in mm.items()})


def assign(seq):
    """Return (mirna or None, level) with level in {'exact','1mm','ambiguous',None}."""
    ids = EXACT.get(seq)
    if ids is not None:
        return (next(iter(ids)), "exact") if len(ids) == 1 else (None, "ambiguous")
    ids = MM.get(seq)
    if ids is not None:
        return (next(iter(ids)), "1mm") if len(ids) == 1 else (None, "ambiguous")
    return None, None


def count_library(path, min_len=18):
    n_in, uniq = 0, Counter()
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                n_in += 1
                uniq[line.strip().upper()] += 1
    counts, stats, unassigned = Counter(), Counter(reads_in=n_in), Counter()
    for s, n in uniq.items():
        if len(s) < min_len or not _OK.match(s):
            continue
        stats["reads_valid"] += n
        mid, level = assign(s)
        if mid is not None:
            counts[mid] += n
            stats["assigned"] += n
            stats["assigned_" + level] += n
        elif level == "ambiguous":
            stats["ambiguous"] += n
        else:
            unassigned[s] += n
    return counts, stats, Counter(dict(unassigned.most_common(200)))


def libraries(sheet, assay="miRNA"):
    with open(sheet) as fh:
        return [r["library"] for r in csv.DictReader(fh, delimiter="\t") if r["assay"] == assay]


def write(path, header, rows):
    with open(path + ".tmp", "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    os.replace(path + ".tmp", path)


def main(argv=None):
    global EXACT, MM
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mirnas", required=True)
    ap.add_argument("--precursors", required=True)
    ap.add_argument("--map", required=True, help="mature_precursor_map.tsv from stage 05")
    ap.add_argument("--sample-sheet", required=True)
    ap.add_argument("--reads-dir", required=True)
    ap.add_argument("--up", type=int, default=2)
    ap.add_argument("--down", type=int, default=5)
    ap.add_argument("--min-len", type=int, default=18)
    ap.add_argument("--mismatches", type=int, choices=[0, 1], default=1)
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--out-counts", required=True)
    ap.add_argument("--out-summary", required=True)
    ap.add_argument("--out-unassigned")
    a = ap.parse_args(argv)

    mirnas = [m for m, _ in read_fasta(a.mirnas)]
    precs = dict(read_fasta(a.precursors))
    with open(a.map) as fh:
        arms = [(r["mirna"], r["precursor_id"], int(r["start"]), int(r["end"]))
                for r in csv.DictReader(fh, delimiter="\t")]
    missing = set(mirnas) - {m for m, *_ in arms}
    if missing:
        print(f"[count] WARNING {len(missing)} miRNAs have no precursor mapping: {sorted(missing)[:5]}",
              file=sys.stderr)
    EXACT, MM = build_keys(precs, arms, a.up, a.down, a.min_len, a.mismatches)
    amb = sum(1 for v in EXACT.values() if len(v) > 1)
    print(f"[count] {len(EXACT)} exact keys ({amb} shared by >1 miRNA), {len(MM)} 1-mismatch keys",
          file=sys.stderr)

    libs = libraries(a.sample_sheet)
    paths = [os.path.join(a.reads_dir, f"{lib}_R1.fastq.gz") for lib in libs]
    for p in paths:
        if not os.path.exists(p):
            sys.exit(f"missing {p}")
    with Pool(min(a.threads, len(paths))) as pool:  # fork: workers inherit EXACT/MM
        res = pool.starmap(count_library, [(p, a.min_len) for p in paths])

    write(a.out_counts, ["mirna"] + libs, ([m] + [c.get(m, 0) for c, _, _ in res] for m in mirnas))
    rows = []
    for lib, (_, st, _) in zip(libs, res):
        rows.append([lib, st["reads_in"], st["reads_valid"], st["assigned"], st["assigned_exact"],
                     st["assigned_1mm"], st["ambiguous"],
                     round(st["assigned"] / st["reads_in"], 4) if st["reads_in"] else "NA"])
    write(a.out_summary, ["library", "reads_in", "reads_valid", "assigned", "assigned_exact", "assigned_1mm",
                          "ambiguous", "fraction_assigned"], rows)
    if a.out_unassigned:
        pooled = Counter()
        for _, _, u in res:
            pooled.update(u)
        write(a.out_unassigned, ["sequence", "pooled_reads_top_per_library"], pooled.most_common(100))
    for r in rows:
        print(f"[count] {r[0]}: {r[3]}/{r[1]} assigned ({r[7]})", file=sys.stderr)


if __name__ == "__main__":
    main()
