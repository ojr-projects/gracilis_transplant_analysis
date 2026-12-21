#!/usr/bin/env python3
"""Explicit Rfam screen of every miRDeep2 candidate, independent of miRDeep2's 'rfam alert'.

Why: make_html.pl (miRDeep2 2.0.1.x, sub check_Rfam) maps precursor, mature, star and loop
(> 15 nt) of each candidate against Rfam_for_miRDeep.fa (bowtie -f -v 1 -a --best --strata
--norc), but it sets the 'rfam alert' only when at least TWO of mature/loop/star hit rRNA/tRNA
entries; hits of the whole precursor are filed under a key that is never read, and single-arm
hits are ignored. On this dataset that gave 0 alerts for 1,128 candidates although ~15
candidates have a component with a hit. This script reports every hit so curate.py can act on
it (curate.py --rfam-hits ... --rfam-policy drop|flag).

Steps: write <workdir>/rfam_query.fa (P:/M:/S:/L:<mirdeep2 id>; same components as
make_html.pl, loop = precursor between the arms, only if > 15 nt), run bowtie with
make_html.pl's options against --index (miRDeep2 builds it at <miRDeep2 dir>/indexes/
Rfam_index), parse. --bwt parses an existing bowtie output instead of running bowtie.

Classes from the Rfam family name in the reference header (e.g. 'X07545.1/503-621_RF00001;
5S_rRNA;'): miRNA (mir/MIR/let-7/lin-4/bantam: never a reason to drop), rRNA, tRNA, snRNA,
snoRNA, other. Rfam_for_miRDeep.fa itself holds only rRNA (41,768) and tRNA (35,427)
entries; a fuller Rfam FASTA can be given the same way (--index of its bowtie index).

Output (--out, TSV): mirdeep2_id, component (precursor/mature/star/loop), rfam_class,
n_hits, example_ref; one row per id x component x class.
"""
import argparse
import os
import re
import subprocess
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curate  # noqa: E402

COMP = {"P": "precursor", "M": "mature", "S": "star", "L": "loop"}


def rfam_class(ref):
    fam = ref.split("_RF", 1)[1] if "_RF" in ref else ref
    if re.search(r"(^|[;_-])(mir|let-7|lin-4|bantam)", fam, re.I):
        return "miRNA"
    if re.search(r"rRNA", fam, re.I):
        return "rRNA"
    if re.search(r"tRNA", fam, re.I):
        return "tRNA"
    if re.search(r"snoRNA|SNOR|snR\d|scaRNA|U3|U8|U13|U14", fam):
        return "snoRNA"
    if re.search(r"snRNA|(^|;)U(1|2|4|5|6|11|12|4atac|6atac)(;|$)", fam):
        return "snRNA"
    return "other"


def components(c):
    P, m, s = c["precursor"], c["mature"], c["star"]
    out = {"P": P, "M": m}
    if s and s != "-":
        out["S"] = s
        i, j = P.find(m), P.find(s)
        if i >= 0 and j >= 0:
            lo, hi = (i + len(m), j) if i < j else (j + len(s), i)
            if hi - lo > 15:
                out["L"] = P[lo:hi]
    return out


def write_query(cands, path):
    with open(path, "w") as fh:
        for c in cands:
            for k, seq in components(c).items():
                fh.write(f">{k}:{c['id']}\n{seq}\n")


def parse_bwt(path):
    """bowtie 1 default output: read name, strand, reference name, offset, ..."""
    hits = defaultdict(lambda: [0, None])
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            k, cid = f[0].split(":", 1)
            key = (cid, COMP[k], rfam_class(f[2]))
            hits[key][0] += 1
            hits[key][1] = hits[key][1] or f[2]
    return hits


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--result-csv", required=True)
    ap.add_argument("--index", help="bowtie-1 index prefix of the Rfam FASTA")
    ap.add_argument("--bwt", help="existing bowtie output for <workdir>/rfam_query.fa (skips bowtie)")
    ap.add_argument("--bowtie", default="bowtie")
    ap.add_argument("--workdir", default=".")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    cands, _, _ = curate.parse_result_csv(a.result_csv)
    os.makedirs(a.workdir, exist_ok=True)
    q = os.path.join(a.workdir, "rfam_query.fa")
    write_query(cands, q)
    bwt = a.bwt
    if not bwt:
        if not a.index:
            ap.error("--index or --bwt is required")
        if not os.path.exists(a.index + ".1.ebwt"):
            sys.exit(f"ERROR: bowtie index {a.index}.1.ebwt not found")
        bwt = os.path.join(a.workdir, "rfam_vs_candidates.bwt")
        subprocess.run([a.bowtie, "-f", "-v", "1", "-a", "--best", "--strata", "--norc", a.index, q, bwt],
                       check=True)
    hits = parse_bwt(bwt)
    with open(a.out + ".tmp", "w") as fh:
        fh.write("mirdeep2_id\tcomponent\trfam_class\tn_hits\texample_ref\n")
        for (cid, comp, cl), (n, ex) in sorted(hits.items()):
            fh.write(f"{cid}\t{comp}\t{cl}\t{n}\t{ex}\n")
    os.replace(a.out + ".tmp", a.out)
    ids = {k[0] for k in hits}
    by = defaultdict(int)
    for (cid, comp, cl), (n, _) in hits.items():
        by[f"{comp}:{cl}"] += 1
    print(f"[rfam_check] {len(cands)} candidates, {len(ids)} with >= 1 hit; "
          + ", ".join(f"{k}={v}" for k, v in sorted(by.items())), file=sys.stderr)


if __name__ == "__main__":
    main()
