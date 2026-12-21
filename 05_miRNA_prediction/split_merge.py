#!/usr/bin/env python3
"""Merge per-chunk miRDeep2 result_*.csv files into one result.csv that curate.py parses like a
normal miRDeep2 result.csv.

Layout of a miRDeep2 result.csv (make_html.pl): the survey table (header line starting
'miRDeep2 score', rows 10..-10), then blocks separated by blank lines, each a one-field
section title, a column header and rows. Blocks with the same title are concatenated across
chunks (headers must agree) and rows re-sorted by 'miRDeep2 score', descending.

Survey: --survey gives the table produced by re-running survey.pl on the concatenated
per-chunk output.mrd and output_permuted.mrd (permutation k of every chunk pooled; exact
for the merged set). Without it the per-chunk tables are summed here (approximate: counts and
FP means summed, SDs combined in quadrature, TP = reported - FP). The column 'estimated
probability that the miRNA candidate is a true positive' is then recomputed from the merged
survey the way make_html.pl does (row for floor(score) clamped to -10..10), also when the
chunk left it blank (always, when miRDeep2 runs without a this-species reference); NA when the
score or the survey row is missing.
Provisional ids embed the scaffold name and must be unique across chunks; duplicates abort.
"""
import argparse
import math
import os
import re
import sys

PROB_COLS = ("estimated probability that the miRNA candidate is a true positive",
             "estimated probability that the miRNA is a true positive")
PM = re.compile(r"^\s*(-?\d+(?:\.\d+)?)\s*\+/-\s*(\d+(?:\.\d+)?)")
TP = re.compile(r"^\s*(-?\d+(?:\.\d+)?)\s*\+/-\s*(\d+(?:\.\d+)?)\s*\((\d+(?:\.\d+)?)\s*\+/-\s*(\d+(?:\.\d+)?)%\)")


def read_blocks(path):
    """Return (survey_header, survey_rows, [(title, header, rows)])."""
    with open(path, errors="replace") as fh:
        lines = [l.rstrip("\n\r") for l in fh]
    groups, cur = [], []
    for l in lines:
        if l.strip():
            cur.append(l.split("\t"))
        elif cur:
            groups.append(cur)
            cur = []
    if cur:
        groups.append(cur)
    sh, srows, blocks = None, [], []
    for g in groups:
        if g[0][0].startswith("miRDeep2 score") and sh is None:
            sh, srows = g[0], g[1:]
            continue
        if len(g[0]) == 1 or (len(g[0]) >= 1 and all(not x.strip() for x in g[0][1:])):
            blocks.append((g[0][0].strip(), g[1] if len(g) > 1 else [], g[2:]))
        else:
            blocks.append(("", g[0], g[1:]))
    return sh, srows, blocks


def fnum(x):
    try:
        return float(x)
    except ValueError:
        return None


def fmt(x):
    return str(int(round(x))) if abs(x - round(x)) < 1e-9 else f"{x:.1f}"


def sum_surveys(tables):
    """Approximate merge of per-chunk survey tables."""
    header = tables[0][0]
    by = {}
    for h, rows in tables:
        if h != header:
            sys.exit("ERROR: survey headers differ between chunks")
        for r in rows:
            by.setdefault(r[0], []).append(r)
    col = {c: i for i, c in enumerate(header)}
    out = []
    for sc in sorted(by, key=lambda s: -float(s)):
        rows = by[sc]
        new = [sc]
        rep = fp = fpsd2 = None
        for i in range(1, len(header)):
            name, vals = header[i], [r[i] if i < len(r) else "" for r in rows]
            if name == "novel miRNAs reported by miRDeep2":
                rep = sum(fnum(v) or 0 for v in vals)
                new.append(fmt(rep))
            elif name == "novel miRNAs, estimated false positives":
                ms = [PM.match(v) for v in vals]
                fp = sum(float(m.group(1)) for m in ms if m)
                fpsd2 = sum(float(m.group(2)) ** 2 for m in ms if m)
                new.append(f"{fmt(fp)} +/- {fmt(math.sqrt(fpsd2))}")
            elif name == "novel miRNAs, estimated true positives" and rep is not None and fp is not None:
                tp, sd = max(0.0, rep - fp), math.sqrt(fpsd2)
                pct = 100 * tp / rep if rep else 0.0
                psd = 100 * sd / rep if rep else 0.0
                new.append(f"{fmt(tp)} +/- {fmt(sd)} ({fmt(pct)} +/- {fmt(psd)}%)")
            elif name in ("estimated signal-to-noise",):
                new.append(f"{(rep / fp):.1f}" if rep is not None and fp else "0")
            elif name == "excision gearing":
                new.append(vals[0])
            elif all(fnum(v) is not None for v in vals):
                new.append(fmt(sum(float(v) for v in vals)))
            else:
                m = [re.match(r"^\s*(\d+)", v) for v in vals]
                new.append(fmt(sum(int(x.group(1)) for x in m if x)) if all(m) else vals[0])
        out.append(new)
    return header, out


def prob_lookup(sh, srows):
    if not sh or "novel miRNAs, estimated true positives" not in sh:
        return None
    i = sh.index("novel miRNAs, estimated true positives")
    sp = {}
    for r in srows:
        m = re.search(r"\((.+)\)", r[i]) if i < len(r) else None
        if m:
            sp[int(float(r[0]))] = m.group(1)
    return sp or None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--chunk-csv", nargs="+", required=True)
    ap.add_argument("--survey", help="survey.csv from survey.pl on concatenated mrd files")
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", required=True)
    a = ap.parse_args(argv)

    surveys, sections, order = [], {}, []
    n_rows_in = 0
    for p in a.chunk_csv:
        sh, srows, blocks = read_blocks(p)
        if sh:
            surveys.append((sh, srows))
        for title, header, rows in blocks:
            if title not in sections:
                sections[title] = [header, []]
                order.append(title)
            elif header and sections[title][0] and header != sections[title][0]:
                sys.exit(f"ERROR: header of section '{title}' differs in {p}")
            elif header and not sections[title][0]:
                sections[title][0] = header
            sections[title][1].extend(rows)
            n_rows_in += len(rows)

    survey_src = "none"
    if a.survey:
        with open(a.survey) as fh:
            sl = [l.rstrip("\n\r").split("\t") for l in fh if l.strip()]
        sh, srows = sl[0], sl[1:]
        survey_src = "survey.pl on concatenated mrd (exact)"
    elif surveys:
        sh, srows = sum_surveys(surveys)
        survey_src = "sum of per-chunk tables (approximate)"
    else:
        sh, srows = None, []
    sp = prob_lookup(sh, srows)

    ids, dups, stats = set(), [], []
    n_prob = 0
    with open(a.out + ".tmp", "w") as out:
        if sh:
            out.write("\t".join(sh) + "\n")
            for r in srows:
                out.write("\t".join(r) + "\n")
            out.write("\n\n\n")
        for title in order:
            header, rows = sections[title]
            sc = header.index("miRDeep2 score") if "miRDeep2 score" in header else None
            pc = next((header.index(c) for c in PROB_COLS if c in header), None)
            if sc is not None:
                rows.sort(key=lambda r: -(fnum(r[sc]) if sc < len(r) and fnum(r[sc]) is not None else -1e9))
            for r in rows:
                if r and r[0] and title:
                    key = (title, r[0])
                    if key in ids:
                        dups.append(key)
                    ids.add(key)
                # Fill/overwrite the probability from the pooled survey whatever the chunk wrote:
                # with no this-species reference miRDeep2 leaves it blank (make_html.pl prints it
                # only when its own survey has the true-positive column).
                if sp and sc is not None and pc is not None and pc < len(r):
                    v = fnum(r[sc])
                    if v is None:
                        r[pc] = "NA"
                    else:
                        r[pc] = sp.get(max(-10, min(10, math.floor(v))), "NA")
                        n_prob += r[pc] != "NA"
            if title:
                out.write(title + "\n")
            if header:
                out.write("\t".join(header) + "\n")
            for r in rows:
                out.write("\t".join(r) + "\n")
            out.write("\n\n\n")
            stats.append((title or "(untitled)", len(rows)))
    if dups:
        os.remove(a.out + ".tmp")
        sys.exit(f"ERROR: {len(dups)} duplicate ids across chunks, e.g. {dups[:3]}")
    os.replace(a.out + ".tmp", a.out)
    with open(a.stats + ".tmp", "w") as fh:
        fh.write("key\tvalue\n")
        fh.write(f"chunks_merged\t{len(a.chunk_csv)}\n")
        fh.write(f"survey_source\t{survey_src}\n")
        fh.write(f"probability_column_recomputed\t{bool(sp)}\n")
        fh.write(f"probability_filled_rows\t{n_prob}\n")
        for t, n in stats:
            fh.write(f"rows:{t}\t{n}\n")
    os.replace(a.stats + ".tmp", a.stats)
    print(f"[merge] {len(a.chunk_csv)} chunk csvs, {n_rows_in} rows -> {a.out}; survey: {survey_src}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
