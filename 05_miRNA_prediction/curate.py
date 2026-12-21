#!/usr/bin/env python3
"""Curate miRDeep2 candidates into the stage 05 miRNA set.

Selection (per precursor locus, in this order; counts of each step go to the summary):
  1. rfam alert must be '-' (drops rRNA/tRNA-like loci)          [--keep-rfam to skip]
  2. randfold 'yes' where reported ('-'/empty = not run = pass)   [--no-require-randfold]
  3. miRDeep2 score >= --min-score (4)                            -> selection 'score'
     or score >= --rescue-min-score (1) AND the mature arm has a conserved family match
                                                                  -> 'conserved_rescue'
Conserved family match: a reference mature with the identical seed (nt 2-8) and
>= --min-identity (0.75) identity over the 5'-anchored overlap. References are tiered:
1 MirGeneDB annelids, 2 MirGeneDB all species, 3 miRBase metazoa; the best tier wins,
then the highest identity.

Collapsing: loci with an identical mature sequence form one group (one miRNA, list of
loci kept); the representative locus is the highest score, then most reads.

Naming (IDs always start 'Agra-'):
  conserved   Agra-<MirGeneDB family>-<arm>, e.g. Agra-Mir-10-5p, Agra-Let-7-5p,
              Agra-Bantam-3p; several distinct groups in one family get -P1, -P2 ...
              by pooled read count: Agra-Mir-2-P1-3p. miRBase-only families are
              normalised to the same style (miR-2a -> Mir-2).
  novel       Agra-miR-N<k>-<arm>, k by score then reads.
Arms: the mature (dominant) arm is always emitted. The star arm is emitted when the
representative locus has >= --min-star-reads star reads. 5p/3p comes from the position
in the precursor. Identical sequences are emitted once (matures take precedence); the
other names are kept in the 'aliases' column.

Outputs in --outdir: mirnas.fa, mirna_info.tsv, precursors.fa, mature_precursor_map.tsv
(for stage 07: mirna, precursor_id, start, end, 1-based in the precursor),
curation_summary.tsv, score_table.tsv (miRDeep2's score-cutoff table).
"""
import argparse
import os
import re
import sys
from collections import defaultdict

_COMP = str.maketrans("ACGTN", "TGCAN")


def dna(s):
    return (s or "").strip().upper().replace("U", "T")


def revcomp(s):
    return dna(s).translate(_COMP)[::-1]


# ------------------------------------------------------------------ miRDeep2 CSV
def parse_result_csv(path):
    """Return (candidates, score_table_rows, score_table_header)."""
    cands, table, theader = [], [], None
    header, section = None, None
    with open(path, errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\n\r")
            f = line.split("\t")
            if not line.strip():
                header = None
                continue
            if f[0].startswith("miRDeep2 score") and theader is None:
                theader, header = f, None
                continue
            if theader is not None and header is None and re.fullmatch(r"-?\d+(\.\d+)?", f[0].strip()) \
                    and len(f) == len(theader):
                table.append(f)
                continue
            if "consensus mature sequence" in f and "miRDeep2 score" in f:
                header = f
                continue
            if header is None:
                if len(f) == 1:
                    section = line.strip()
                continue
            r = dict(zip(header, f))
            try:
                score = float(r.get("miRDeep2 score", ""))
            except ValueError:
                continue
            mature = dna(r.get("consensus mature sequence"))
            if not mature or mature == "-":
                continue
            c = {
                "id": f[0], "section": section or "", "score": score,
                "prob": r.get("estimated probability that the miRNA candidate is a true positive",
                              r.get("estimated probability that the miRNA is a true positive", "NA")),
                "rfam": r.get("rfam alert", "-").strip(),
                "total": _int(r.get("total read count")), "mature_reads": _int(r.get("mature read count")),
                "loop_reads": _int(r.get("loop read count")), "star_reads": _int(r.get("star read count")),
                "randfold": r.get("significant randfold p-value", "-").strip(),
                "mirdeep_ref": r.get("miRBase miRNA", r.get("mature miRBase miRNA", "-")),
                "mirdeep_seed_example": r.get("example miRBase miRNA with the same seed", "-"),
                "mature": mature, "star": dna(r.get("consensus star sequence")),
                "precursor": dna(r.get("consensus precursor sequence")),
                "coord": r.get("precursor coordinate", ""),
            }
            c["chrom"], c["pstart"], c["pend"], c["strand"] = parse_coord(c["coord"])
            cands.append(c)
    return cands, table, theader


def _int(x):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return 0


def parse_coord(s):
    m = re.match(r"^(.+):(\d+)\.\.(\d+):([+-])$", (s or "").strip())
    if not m:
        return "NA", 0, 0, "."
    return m.group(1), int(m.group(2)), int(m.group(3)), m.group(4)


def tp_at(table, theader, score, cands=None):
    """miRDeep2's estimated true positives (and signal-to-noise) at an integer cutoff.

    The 'novel miRNAs ...' survey columns exist only when survey.pl ran with -b/-c (see
    run_mirdeep2_split.sh). Without them the novel count is still taken from the candidate
    table (novel section, score >= cutoff; 'reported_source' says which); the true-positive
    estimate needs the permuted controls per novel hairpin and stays NA.
    """
    out = _tp_from_survey(table, theader, score)
    if out.get("reported", "NA") == "NA" and cands is not None:
        out["reported"] = str(sum(1 for c in cands if "novel" in c["section"].lower() and c["score"] >= score))
        out["reported_source"] = "candidate_table"
    elif out.get("reported", "NA") != "NA":
        out["reported_source"] = "survey"
    return out


def _tp_from_survey(table, theader, score):
    if not theader:
        return {}
    for row in table:
        try:
            s = float(row[0])
        except ValueError:
            continue
        if s == score:
            d = dict(zip(theader, row))
            tp = d.get("novel miRNAs, estimated true positives", "NA")
            m = re.search(r"\((\d+(?:\.\d+)?)\s*(?:±|\+/-|\+-)\s*(\d+(?:\.\d+)?)%\)", tp)
            return {"tp_string": tp, "tp_percent": m.group(1) if m else "NA",
                    "reported": d.get("novel miRNAs reported by miRDeep2", "NA"),
                    "signal_to_noise": d.get("estimated signal-to-noise", "NA")}
    return {}


# ------------------------------------------------------------------ genome (faidx)
class Fasta:
    def __init__(self, path):
        self.fh = open(path, "rb")
        self.idx = {}
        with open(path + ".fai") as fh:
            for line in fh:
                n, ln, off, lb, lw = line.split("\t")[:5]
                self.idx[n] = (int(ln), int(off), int(lb), int(lw))

    def fetch(self, chrom, start1, end1):
        ln, off, lb, lw = self.idx[chrom]
        start1, end1 = max(1, start1), min(ln, end1)
        if end1 < start1:
            return ""
        a = off + (start1 - 1) // lb * lw + (start1 - 1) % lb
        b = off + (end1 - 1) // lb * lw + (end1 - 1) % lb
        self.fh.seek(a)
        return self.fh.read(b - a + 1).decode().replace("\n", "").replace("\r", "").upper()


def detect_coord_base(cands, genome, n=50):
    """Return 1 if 'start' is 1-based, 0 if 0-based, None if undecidable."""
    votes = {0: 0, 1: 0}
    for c in [c for c in cands if c["chrom"] in genome.idx][:n]:
        for base in (0, 1):
            g = genome.fetch(c["chrom"], c["pstart"] + (1 - base), c["pend"])
            if c["strand"] == "-":
                g = revcomp(g)
            if g == c["precursor"]:
                votes[base] += 1
    if votes[0] == votes[1]:
        return None
    return 0 if votes[0] > votes[1] else 1


def arm_locus(c, seq, base1_start):
    """Genomic interval (chrom, start1, end1, strand) of seq inside candidate c's precursor."""
    i = c["precursor"].find(seq)
    if i < 0 or c["chrom"] == "NA":
        return None
    ps = base1_start
    pe = c["pend"]
    if c["strand"] == "-":
        e = pe - i
        return c["chrom"], e - len(seq) + 1, e, "-"
    s = ps + i
    return c["chrom"], s, s + len(seq) - 1, "+"


# ------------------------------------------------------------------ references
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


def family_from_name(name, source):
    x = name.split("-", 1)[1] if "-" in name else name
    if source == "mirgenedb":
        x = re.sub(r"_(5p|3p)\*?$", "", x)
        prev = None
        while prev != x:
            prev = x
            x = re.sub(r"-(P\d+[a-z]*|o\d+|v\d+)(?=-|$)", "", x)
        return x
    # miRBase: miR-2a-3p, let-7a-5p, bantam-3p, miR-71-5p, lin-4-5p, miR-iab-4-5p
    x = re.sub(r"(-(5p|3p))?\*?$", "", x)
    m = re.match(r"^(miR|mir|let|lin|bantam)-?(\d*)([a-z]?)(-\d+)?$", x, re.I)
    if m:
        stem = {"mir": "Mir", "let": "Let", "lin": "Lin", "bantam": "Bantam"}[m.group(1).lower()]
        return stem + ("-" + m.group(2) if m.group(2) else "")
    return x[:1].upper() + x[1:]


class RefIndex:
    def __init__(self, sets):
        """sets: list of (tier, source, path); source in {'mirgenedb','mirbase'}."""
        self.by_seed = defaultdict(list)
        for tier, source, path in sets:
            if path and os.path.exists(path):
                for name, seq in read_fasta(path):
                    seq = dna(seq)
                    if len(seq) >= 8:
                        self.by_seed[seq[1:8]].append((tier, source, name, seq))

    def match(self, seq, min_identity):
        """Return (best_passing or None, nearest or None); each (tier, source, name, identity)."""
        best = near = None
        for tier, source, name, r in self.by_seed.get(seq[1:8], ()):
            L = min(len(seq), len(r))
            ident = sum(a == b for a, b in zip(seq[:L], r[:L])) / L
            cand = (tier, source, name, round(ident, 3))
            if near is None or (ident, -tier) > (near[3], -near[0]):
                near = cand
            if ident >= min_identity and (best is None or (-tier, ident) > (-best[0], best[3])):
                best = cand
        return best, near


# ------------------------------------------------------------------ curation
def curate(cands, refs, a, base1=1):
    summ = [("candidates_total", len(cands))]
    s = [c for c in cands if a.keep_rfam or c["rfam"] in ("-", "", "NA")]
    summ.append(("after_rfam_filter", len(s)))
    if a.require_randfold:
        s = [c for c in s if c["randfold"].lower() not in ("no",)]
    summ.append(("after_randfold_filter", len(s)))
    sel = []
    n_score = n_rescue = 0
    for c in s:
        best, near = refs.match(c["mature"], a.min_identity)
        c["fam_best"], c["fam_near"] = best, near
        if c["score"] >= a.min_score:
            c["selection"] = "score"
            n_score += 1
            sel.append(c)
        elif c["score"] >= a.rescue_min_score and best is not None:
            c["selection"] = "conserved_rescue"
            n_rescue += 1
            sel.append(c)
    summ += [(f"score_ge_{a.min_score:g}", n_score),
             (f"conserved_rescue_score_ge_{a.rescue_min_score:g}", n_rescue),
             ("selected_loci", len(sel))]

    # group by identical mature sequence
    groups = defaultdict(list)
    for c in sel:
        groups[c["mature"]].append(c)
    G = []
    for mseq, loci in groups.items():
        loci.sort(key=lambda c: (-c["score"], -c["total"], c["id"]))
        rep = loci[0]
        fam = rep["fam_best"]
        fam_arm = "mature"
        if fam is None and rep["star"]:
            sb, _ = refs.match(rep["star"], a.min_identity)
            if sb is not None:
                fam, fam_arm = sb, "star"
        G.append({"mature": mseq, "loci": loci, "rep": rep, "fam": fam, "fam_arm": fam_arm,
                  "family": family_from_name(fam[2], fam[1]) if fam else None,
                  "reads": sum(c["total"] for c in loci),
                  "selection": "score" if any(c["selection"] == "score" for c in loci) else "conserved_rescue"})
    summ.append(("unique_mature_groups", len(G)))

    # names
    byfam = defaultdict(list)
    novel = []
    for g in G:
        (byfam[g["family"]] if g["family"] else novel).append(g)
    for fam, gs in byfam.items():
        gs.sort(key=lambda g: (-g["reads"], -g["rep"]["score"], g["mature"]))
        safe = re.sub(r"[^A-Za-z0-9.-]", "_", fam)
        for k, g in enumerate(gs, 1):
            g["base"] = f"Agra-{safe}" + (f"-P{k}" if len(gs) > 1 else "")
    novel.sort(key=lambda g: (-g["rep"]["score"], -g["reads"], g["mature"]))
    for k, g in enumerate(novel, 1):
        g["base"] = f"Agra-miR-N{k}"
    order = sorted([g for g in G if g["family"]], key=lambda g: g["base"]) + novel
    summ += [("conserved_groups", sum(1 for g in G if g["family"])), ("novel_groups", len(novel))]

    # arms
    def arm_of(c, seq, other):
        i, j = c["precursor"].find(seq), c["precursor"].find(other) if other else -1
        if i >= 0 and j >= 0:
            return "5p" if i < j else "3p"
        if i >= 0:
            return "5p" if i + len(seq) / 2 < len(c["precursor"]) / 2 else "3p"
        return "NA"

    emitted, seq2id, records = [], {}, {}
    for phase in ("mature", "star"):
        for g in order:
            rep = g["rep"]
            if phase == "mature":
                seq, other, reads = g["mature"], rep["star"], sum(c["mature_reads"] for c in g["loci"])
            else:
                seq, other, reads = rep["star"], g["mature"], rep["star_reads"]
                if not seq or seq == "-" or len(seq) < a.min_star_len or rep["star_reads"] < a.min_star_reads:
                    continue
            arm = arm_of(rep, seq, other)
            if phase == "star" and arm == g.get("mature_arm"):
                arm = "3p" if arm == "5p" else "5p"
            if phase == "mature":
                g["mature_arm"] = arm
            mid = f"{g['base']}-{arm}"
            g.setdefault("arm_ids", {})[seq] = None
            if seq in seq2id:
                records[seq2id[seq]]["aliases"].append(mid)
                g["arm_ids"][seq] = seq2id[seq]
                continue
            seq2id[seq] = mid
            g["arm_ids"][seq] = mid
            loci = [arm_locus(c, seq, c["pstart"] + (1 - base1)) for c in g["loci"]]
            loci = [x for x in loci if x]
            best, near = (g["fam"], g["rep"]["fam_near"]) if phase == "mature" else refs.match(seq, a.min_identity)
            fam_here = g["family"]
            records[mid] = {
                "id": mid, "sequence": seq, "seed": seq[1:8],
                "locus": f"{loci[0][0]}:{loci[0][1]}-{loci[0][2]}" if loci else "NA",
                "strand": loci[0][3] if loci else rep["strand"], "score": rep["score"],
                "family": fam_here or "novel", "arm": arm, "arm_type": phase,
                "precursor_group": g["base"], "n_loci": len(g["loci"]),
                "loci": ";".join(f"{x[0]}:{x[1]}-{x[2]}:{x[3]}" for x in loci) or "NA",
                "read_count": reads, "selection": g["selection"],
                "family_ref": best[2] if best else "NA", "family_ref_identity": best[3] if best else "NA",
                "family_source": (["", "mirgenedb_annelid", "mirgenedb_all", "mirbase_metazoa"][best[0]]
                                  if best else "NA"),
                "nearest_ref": near[2] if near else "NA", "nearest_ref_identity": near[3] if near else "NA",
                "mirdeep2_ids": ";".join(c["id"] for c in g["loci"]),
                "mirdeep2_prob": rep["prob"], "randfold": rep["randfold"], "aliases": []}
            emitted.append(mid)
    summ += [("emitted_mature_arms", sum(1 for m in emitted if records[m]["arm_type"] == "mature")),
             ("emitted_star_arms", sum(1 for m in emitted if records[m]["arm_type"] == "star")),
             ("final_mirnas", len(emitted))]

    # precursors + map
    precs, pmap = [], []
    for g in order:
        for k, c in enumerate(g["loci"], 1):
            pid = f"{g['base']}.L{k}"
            precs.append((pid, f"{c['chrom']}:{c['pstart'] + (1 - base1)}-{c['pend']}:{c['strand']} "
                               f"mirdeep2_id={c['id']} score={c['score']:g}", c["precursor"]))
            for seq, mid in g.get("arm_ids", {}).items():
                i = c["precursor"].find(seq)
                if mid and i >= 0:
                    pmap.append((mid, pid, i + 1, i + len(seq)))
    gi = {g["base"]: k for k, g in enumerate(order)}
    emitted.sort(key=lambda m: (gi[records[m]["precursor_group"]], records[m]["arm"]))
    return [records[m] for m in emitted], precs, pmap, summ


INFO_COLS = ["id", "sequence", "seed", "locus", "strand", "score", "family", "arm", "arm_type",
             "precursor_group", "n_loci", "loci", "read_count", "selection", "family_ref",
             "family_ref_identity", "family_source", "nearest_ref", "nearest_ref_identity",
             "mirdeep2_ids", "mirdeep2_prob", "randfold", "aliases"]


def write_outputs(outdir, records, precs, pmap, summ, table, theader):
    os.makedirs(outdir, exist_ok=True)
    with open(f"{outdir}/mirnas.fa", "w") as fh:
        for r in records:
            fh.write(f">{r['id']}\n{r['sequence']}\n")
    with open(f"{outdir}/mirna_info.tsv", "w") as fh:
        fh.write("\t".join(INFO_COLS) + "\n")
        for r in records:
            row = dict(r, aliases=";".join(r["aliases"]) or "NA", score=f"{r['score']:g}")
            fh.write("\t".join(str(row[c]) for c in INFO_COLS) + "\n")
    with open(f"{outdir}/precursors.fa", "w") as fh:
        for pid, desc, seq in precs:
            fh.write(f">{pid} {desc}\n{seq}\n")
    with open(f"{outdir}/mature_precursor_map.tsv", "w") as fh:
        fh.write("mirna\tprecursor_id\tstart\tend\n")
        for row in pmap:
            fh.write("\t".join(map(str, row)) + "\n")
    with open(f"{outdir}/curation_summary.tsv", "w") as fh:
        fh.write("step\tvalue\n")
        for k, v in summ:
            fh.write(f"{k}\t{v}\n")
    if theader:
        with open(f"{outdir}/score_table.tsv", "w") as fh:
            fh.write("\t".join(theader) + "\n")
            for row in table:
                fh.write("\t".join(row) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--result-csv", required=True)
    ap.add_argument("--refs-dir", help="get_references.sh output dir (uses the standard file names)")
    ap.add_argument("--ref-annelid"), ap.add_argument("--ref-mirgenedb-all"), ap.add_argument("--ref-mirbase")
    ap.add_argument("--genome", help="genome.fa with .fai: verifies/derives coordinate base")
    ap.add_argument("--min-score", type=float, default=4.0)
    ap.add_argument("--rescue-min-score", type=float, default=1.0)
    ap.add_argument("--min-identity", type=float, default=0.75)
    ap.add_argument("--min-star-reads", type=int, default=5)
    ap.add_argument("--min-star-len", type=int, default=18)
    ap.add_argument("--no-require-randfold", dest="require_randfold", action="store_false")
    ap.add_argument("--keep-rfam", action="store_true")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)

    rd = a.refs_dir
    refs = RefIndex([
        (1, "mirgenedb", a.ref_annelid or (rd and f"{rd}/mirgenedb_annelid_mature.fa")),
        (2, "mirgenedb", a.ref_mirgenedb_all or (rd and f"{rd}/mirgenedb_all_mature.fa")),
        (3, "mirbase", a.ref_mirbase or (rd and f"{rd}/mirbase_metazoa_mature.fa"))])
    cands, table, theader = parse_result_csv(a.result_csv)
    base1, checked = 1, "assumed_1based"
    if a.genome:
        b = detect_coord_base(cands, Fasta(a.genome))
        if b is not None:
            base1, checked = b, f"verified_{'1' if b == 1 else '0'}based"
    records, precs, pmap, summ = curate(cands, refs, a, base1)
    tp = tp_at(table, theader, a.min_score, cands)
    summ += [("precursor_coordinate_base", checked),
             (f"mirdeep2_novel_reported_at_score_{a.min_score:g}", tp.get("reported", "NA")),
             ("mirdeep2_novel_reported_source", tp.get("reported_source", "NA")),
             (f"mirdeep2_est_true_positives_at_score_{a.min_score:g}", tp.get("tp_string", "NA")),
             (f"mirdeep2_est_true_positive_percent_at_score_{a.min_score:g}", tp.get("tp_percent", "NA")),
             (f"mirdeep2_signal_to_noise_at_score_{a.min_score:g}", tp.get("signal_to_noise", "NA")),
             ("params", f"min_score={a.min_score:g};rescue_min_score={a.rescue_min_score:g};"
                        f"min_identity={a.min_identity};min_star_reads={a.min_star_reads};"
                        f"require_randfold={a.require_randfold};keep_rfam={a.keep_rfam}")]
    write_outputs(a.outdir, records, precs, pmap, summ, table, theader)
    for k, v in summ:
        print(f"[curate] {k}: {v}", file=sys.stderr)


if __name__ == "__main__":
    main()
