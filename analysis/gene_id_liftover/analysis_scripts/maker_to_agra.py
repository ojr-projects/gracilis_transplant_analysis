#!/usr/bin/env python3
"""Lift-over of the old MAKER gene ids (Gene_N) to the final AgraG ids.

Both annotations are on the same GenBank assembly, so genes are matched by position.
Each MAKER gene is given the new gene on the same strand that shares the most coding
bases with it (ties: more shared exon bases, then the lower AgraG id). A MAKER gene
sharing no coding base with any same-strand new gene gets NA.

Output (two columns, one row per MAKER gene, not committed): outputs_raw/maker_to_AgraG.tsv

    python3 analysis/gene_id_liftover/analysis_scripts/maker_to_agra.py [maker.gtf] [new genes.gtf]
"""
import os
import re
import sys
from collections import defaultdict

TOPIC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.dirname(os.path.dirname(TOPIC))
OLD = sys.argv[1] if len(sys.argv) > 1 else \
    "/mnt/c/Users/gAmEr/Documents/Spyder/gracilis/isoform_trial/instance_results/ref/maker.gtf"
NEW = sys.argv[2] if len(sys.argv) > 2 else os.path.join(REPO, "handoff/genome/genes.gtf")
OUT = os.path.join(TOPIC, "outputs_raw", "maker_to_AgraG.tsv")
BIN = 20000
GID = re.compile(r'gene_id "([^"]+)"')


def read(path):
    """gene -> (chrom, strand), and merged CDS and exon intervals per gene."""
    loc, iv = {}, {"CDS": defaultdict(list), "exon": defaultdict(list)}
    order = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            g = GID.search(f[8]).group(1)
            if f[2] == "gene":
                loc[g] = (f[0], f[6])
                order.append(g)
            elif f[2] in iv:
                iv[f[2]][g].append((int(f[3]), int(f[4])))
    return order, loc, {k: {g: merge(v) for g, v in d.items()} for k, d in iv.items()}


def merge(ivs):
    out = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def index(loc, ivs):
    idx = defaultdict(list)
    for g, lst in ivs.items():
        for s, e in lst:
            for b in range(s // BIN, e // BIN + 1):
                idx[(loc[g], b)].append((s, e, g))
    return idx


def shared(key, lst, idx):
    """new gene -> bases shared with the merged intervals `lst`."""
    tot = defaultdict(int)
    for s, e in lst:
        seen = set()
        for b in range(s // BIN, e // BIN + 1):
            for s2, e2, g in idx.get((key, b), ()):
                if (s2, e2, g) in seen:
                    continue
                seen.add((s2, e2, g))
                ov = min(e, e2) - max(s, s2) + 1
                if ov > 0:
                    tot[g] += ov
    return tot


old_order, old_loc, old_iv = read(OLD)
_, new_loc, new_iv = read(NEW)
cds_idx, exon_idx = index(new_loc, new_iv["CDS"]), index(new_loc, new_iv["exon"])

rows, n_multi = [], 0
for g in old_order:
    c = shared(old_loc[g], old_iv["CDS"].get(g, []), cds_idx)
    if not c:
        rows.append((g, "NA"))
        continue
    x = shared(old_loc[g], old_iv["exon"].get(g, []), exon_idx)
    n_multi += len(c) > 1
    rows.append((g, min(c, key=lambda n: (-c[n], -x.get(n, 0), n))))

with open(OUT, "w") as fh:
    fh.write("maker_gene_id\tAgraG_gene_id\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")

hit = [n for _, n in rows if n != "NA"]
times = defaultdict(int)
for n in hit:
    times[n] += 1
print(f"MAKER genes                       {len(rows)}")
print(f"  with an AgraG id                {len(hit)}")
print(f"  NA (no shared coding base)      {len(rows) - len(hit)}")
print(f"  sharing CDS with >1 new gene    {n_multi}")
print(f"distinct AgraG ids used           {len(times)}")
print(f"  given to one MAKER gene only    {sum(v == 1 for v in times.values())}")
print(f"  given to several MAKER genes    {sum(v > 1 for v in times.values())}")
print(f"new genes with no MAKER id        {len(new_loc) - len(times)}")
print("written", OUT)
