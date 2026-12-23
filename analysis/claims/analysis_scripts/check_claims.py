"""Fail if CLAIMS.md quotes a number that is not in outputs_raw/claim_numbers.tsv for that claim, or if the outputs disagree.

Usage: check_claims.py [path to a CLAIMS.md]. Names that contain digits are listed in NAMES and skipped.
"""
import os
import re
import sys

import pandas as pd

import claim_numbers as cn

NAMES = [r"`[^`]*`", r"AgraG\d{6}", r"\b(?:GO:|map)\d+", r"\bclaims? L?\d+(?:(?:, | and )L?\d+)*", r"\bMir-\d+(?:-P\d+)?(?:-[35]p)?", r"\bLet-7\b", r"\bLog2\b|\blog2\b",
         r"\bDESeq2\b|\bmiRDeep2\b", r"\bP450\b", r"\b[35]′ ?UTRs?\b|\b[35]′", r"\bCO₂", r"\b(?:HSP|SOX|DOT|EGLN|HIF|DNAJB|BAG|CHORDC|KCNMA|ATP1A|ISYNA|P4HA|COL4A|HNRNPA|RBM|LUC7|MTA|TRA|BRAKER)\d*[A-Z]?\d*[A-Z]?\d*\b",
         r"\bprolyl 4-hydroxylase|\binositol-3-phosphate", r"\bmesocosms? \d+F(?: and \d+F)?", r"\b8-nucleotide", r"\badenosyl\w*",
         r"\+1 is a doubling", r"at least 2-fold", r"\b95% (?:bootstrap )?interval"]


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(cn.TOPIC, "plots_and_tables", "CLAIMS.md")
    N = pd.read_csv(os.path.join(cn.TOPIC, "outputs_raw", "claim_numbers.tsv"), sep="\t", dtype=str, keep_default_na=False)
    T = pd.read_csv(os.path.join(cn.TOPIC, "plots_and_tables", "claims.tsv"), sep="\t", dtype=str, keep_default_na=False)
    md = open(path).read()
    bad = []
    # 1. the stored numbers equal a fresh computation
    for r in N.itertuples():
        v, shown, src, _ = cn.resolve(r.key)
        if shown != r.shown or src != r.source_file or abs(float(v) - float(r.value)) > 1e-9 * max(1, abs(float(v))):
            bad.append(f"claim_numbers.tsv is out of date: {r.key}")
    # 2. every number in the document is a stored number of that claim
    section, cid, seen = "opening", None, set()
    for line in md.split("\n"):
        if line.startswith("## "):
            section, cid = line[3:].strip(), None
            line = re.sub(r"^## \d+\. ", "", line)
        elif line.startswith("### "):
            cid = None
            line = re.sub(r"^### [\d.]+ ", "", line)
        m = re.match(r"\*\*(L?\d+)\. ", line)
        if m:
            cid, line = m.group(1), line[m.end():]
            seen.add(cid)
        elif cid and line and not line.startswith("- **"):
            cid = None
        who = cid or "text: " + section
        rest = re.sub(r"\bsection \d+", " ", line)
        for pat in NAMES:
            rest = re.sub(pat, " ", rest)
        for s in sorted(set(N.shown[N.claim_id == who]) - {""}, key=len, reverse=True):
            rest = re.sub(r"(?<![\d.,−+])" + re.escape(s) + r"(?!\d|[.,]\d|%)", " ", rest)
        if re.search(r"[\d⁰¹²³⁴-⁹]", rest):
            bad.append(f"{who}: number not in the table: {' '.join(rest.split())[:160]}")
    # 3. the table and the document agree, and every cited file exists
    if seen != set(T.id):
        bad.append(f"claims differ between CLAIMS.md and claims.tsv: {sorted(seen ^ set(T.id))}")
    for r in T.itertuples():
        for s in [r.claim, r.evidence, r.caveat]:
            if s not in md:
                bad.append(f"{r.id}: text of claims.tsv not in CLAIMS.md: {s[:80]}")
        for f in r.source_table.split("; ") + ([r.figure] if r.figure else []):
            if not os.path.exists(os.path.join(cn.REPO, f)):
                bad.append(f"{r.id}: missing file {f}")
    print("\n".join(bad) if bad else f"OK: {len(T)} entries, {len(N)} numbers")
    sys.exit(bool(bad))


if __name__ == "__main__":
    main()
