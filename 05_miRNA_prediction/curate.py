#!/usr/bin/env python3
"""Curate miRDeep2 candidates into the stage 05 miRNA set.

Selection (per precursor locus, in this order; counts of each step go to the summary):
  1. rfam alert must be '-' (miRDeep2's own; see rfam_check.py)   [--keep-rfam to skip]
     with --rfam-hits (rfam_check.py): precursor/mature/star hit to rRNA/tRNA/snRNA/snoRNA
     -> dropped (--rfam-policy drop) or flagged; loop-only hits flagged; miRNA families kept
  2. miRDeep2 score >= --min-score (4)                            -> selection 'score'
     or score >= --rescue-min-score (1) AND the mature arm has a conserved family match
                                                                  -> 'conserved_rescue'
  3. randfold, --randfold-scope (reported 'no' fails; '-'/empty = not run = pass):
       rescue (default)  required only for 'conserved_rescue' loci. Loci at score >= --min-score
                         are kept whatever randfold says: the miRDeep2 score already carries the
                         randfold term, and its true-positive estimate at the cut-off is over all
                         reported loci. Requiring it again dropped 61 loci at score >= 4 (2026-12-21),
                         49 with conserved seeds (Mir-10, Mir-279, Mir-1996, Bantam, Mir-34 ...).
       all               required for every locus (the rule used before 2026-12-21)
       none              never required (= --no-require-randfold)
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
Arms: the mature (dominant) arm is always emitted. Each distinct consensus star sequence
over the group's loci is emitted when its star reads summed over the loci carrying it are
>= --min-star-reads; the representative's star keeps the plain name, others get .2, .3 ...
5p/3p comes from the position in the precursor. Identical sequences are emitted once
(matures take precedence); the other names go to 'aliases' and their loci/reads are added.

Precursors: --genome is required (--no-genome for tests only); each precursor gets --flank
(10) genomic nt per side, clipped at scaffold ends, so stage 07's isomiR window (5' +-2,
3' +-5) can extend past miRDeep2's minimal consensus precursor.

Outputs in --outdir: mirnas.fa, mirna_info.tsv, precursors.fa (flanked),
precursors_core.fa (consensus, no flank), mature_precursor_map.tsv (for stage 07: mirna,
precursor_id, start, end 1-based in the flanked precursor; core_start, core_end, flank5,
flank3), curation_summary.tsv, score_table.tsv (miRDeep2's score-cutoff table),
rfam_hits.tsv (with --rfam-hits).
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
            prob = r.get("estimated probability that the miRNA candidate is a true positive",
                         r.get("estimated probability that the miRNA is a true positive", "NA")).strip()
            c = {
                "id": f[0], "section": section or "", "score": score,
                "prob": prob if prob not in ("", "-") else "NA",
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
        if re.match(r"Novel-", x):  # species-specific MirGeneDB family: keep the species code
            x = name.split("-", 1)[0] + "-" + x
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
    x = re.sub(r"^mi[rR]-", "Mir-", x)  # e.g. miR-iab-4 -> Mir-iab-4, never 'MiR-'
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
            cand = (tier, source, name, ident)  # unrounded; rounded only when written
            if near is None or (ident, -tier) > (near[3], -near[0]):
                near = cand
            if ident >= min_identity and (best is None or (-tier, ident) > (-best[0], best[3])):
                best = cand
        return best, near


# ------------------------------------------------------------------ Rfam check
STRUCTURAL = ("rRNA", "tRNA", "snRNA", "snoRNA")


def read_rfam_hits(path):
    """rfam_check.py output -> {mirdeep2_id: [(component, rfam_class, n_hits, example_ref)]}."""
    hits = defaultdict(list)
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(header, line.rstrip("\n").split("\t")))
            hits[r["mirdeep2_id"]].append((r["component"], r["rfam_class"], int(r["n_hits"]), r["example_ref"]))
    return hits


def rfam_verdict(h):
    """Drop when the precursor, mature or star matches a structural RNA (rRNA/tRNA/snRNA/snoRNA);
    loop-only or other-class hits are flagged; hits to Rfam miRNA families never count."""
    struct = {comp for comp, cl, _, _ in h if cl in STRUCTURAL}
    if struct & {"precursor", "mature", "star"}:
        return "drop"
    if any(cl != "miRNA" for _, cl, _, _ in h):
        return "flag"
    return "none"


# ------------------------------------------------------------------ precursors with flanks
def flank_precursor(c, genome, base1, flank):
    """Precursor plus up to `flank` genomic nt each side (clipped at scaffold ends), in the
    precursor's orientation. Returns (seq, flank5, flank3, gstart1, gend1); the interior
    seq[flank5:len-flank3] is asserted to equal miRDeep2's consensus precursor."""
    core = c["precursor"]
    ps1, pe = c["pstart"] + (1 - base1), c["pend"]
    if genome is None or flank <= 0:
        return core, 0, 0, ps1, pe
    if c["chrom"] not in genome.idx:
        raise ValueError(f"{c['id']}: scaffold {c['chrom']} not in genome")
    ln = genome.idx[c["chrom"]][0]
    fs, fe = max(1, ps1 - flank), min(ln, pe + flank)
    g = re.sub(r"[^ACGTN]", "N", genome.fetch(c["chrom"], fs, fe))
    if c["strand"] == "-":
        g, lf, rf = revcomp(g), fe - pe, ps1 - fs
    else:
        lf, rf = ps1 - fs, fe - pe
    if g[lf:len(g) - rf] != core:
        raise ValueError(f"{c['id']}: genome {c['chrom']}:{ps1}-{pe}:{c['strand']} does not reproduce "
                         f"the consensus precursor")
    return g, lf, rf, fs, fe


# ------------------------------------------------------------------ curation
def curate(cands, refs, a, base1=1, genome=None, rfam_hits=None):
    flank = getattr(a, "flank", 10)
    summ = [("candidates_total", len(cands))]
    s = [c for c in cands if a.keep_rfam or c["rfam"] in ("-", "", "NA")]
    summ.append(("after_rfam_filter", len(s)))  # miRDeep2's own 'rfam alert'
    rfam_rows = []
    for c in cands:
        c["rfam_check"] = "NA" if rfam_hits is None else "-"
    if rfam_hits is not None:
        policy = getattr(a, "rfam_policy", "drop")
        kept = []
        for c in s:
            h = rfam_hits.get(c["id"], [])
            v = rfam_verdict(h)
            if h:
                c["rfam_check"] = ";".join(sorted({f"{comp}:{cl}" for comp, cl, _, _ in h}))
            action = {"drop": "dropped" if policy == "drop" else "flagged", "flag": "flagged",
                      "none": "kept_mirna_family"}[v]
            for comp, cl, n, ex in h:
                rfam_rows.append((c["id"], f"{c['score']:g}", comp, cl, n, ex, action))
            if not (v == "drop" and policy == "drop"):
                kept.append(c)
        summ.append(("rfam_check_candidates_with_hits", sum(1 for c in s if rfam_hits.get(c["id"]))))
        s = kept
        summ.append(("after_rfam_check", len(s)))
    def rf_no(c):
        return c["randfold"].lower() == "no"
    if a.randfold_scope == "all":
        s = [c for c in s if not rf_no(c)]
    summ.append(("after_randfold_filter", len(s)))
    sel = []
    n_score = n_rescue = n_rescue_refused = 0
    for c in s:
        best, near = refs.match(c["mature"], a.min_identity)
        c["fam_best"], c["fam_near"] = best, near
        if c["score"] >= a.min_score:
            c["selection"] = "score"
            n_score += 1
            sel.append(c)
        elif c["score"] >= a.rescue_min_score and best is not None:
            if a.randfold_scope == "rescue" and rf_no(c):
                n_rescue_refused += 1
                continue
            c["selection"] = "conserved_rescue"
            n_rescue += 1
            sel.append(c)
    summ += [(f"score_ge_{a.min_score:g}", n_score),
             (f"conserved_rescue_score_ge_{a.rescue_min_score:g}", n_rescue),
             ("conserved_rescue_refused_randfold_no", n_rescue_refused),
             ("selected_loci_randfold_no", sum(1 for c in sel if rf_no(c))),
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

    def star_variants(g):
        """Distinct consensus star sequences over the group's loci, reads summed over the loci
        carrying each; kept if >= min_star_reads and >= min_star_len. The representative
        locus's star comes first (keeps the plain name), then by reads."""
        by = {}
        for c in g["loci"]:
            st = c["star"]
            if st and st != "-" and len(st) >= a.min_star_len:
                e = by.setdefault(st, [0, []])
                e[0] += c["star_reads"]
                e[1].append(c)
        out = [(sq, n, cs) for sq, (n, cs) in by.items() if n >= a.min_star_reads]
        out.sort(key=lambda x: (x[0] != g["rep"]["star"], -x[1], x[0]))
        return out

    def loci_of(carriers, seq):
        out = []
        for c in carriers:
            x = arm_locus(c, seq, c["pstart"] + (1 - base1))
            if x and x not in out:
                out.append(x)
        return out

    emitted, seq2id, records = [], {}, {}
    n_extra_star = 0
    for phase in ("mature", "star"):
        for g in order:
            rep = g["rep"]
            if phase == "mature":
                items = [(g["mature"], sum(c["mature_reads"] for c in g["loci"]), g["loci"], rep["star"])]
            else:
                items = [(sq, n, cs, g["mature"]) for sq, n, cs in star_variants(g)]
            # k = position of the sequence among this group's arms of this phase. It advances for every
            # variant, also one merged into an already emitted miRNA as an alias, so the id that
            # alias carries (e.g. the plain -3p) is never given again to a different sequence.
            for k, (seq, reads, carriers, other) in enumerate(items):
                arm = arm_of(carriers[0], seq, other)
                if phase == "star" and arm == g.get("mature_arm"):
                    arm = "3p" if arm == "5p" else "5p"
                if phase == "mature":
                    g["mature_arm"] = arm
                mid = f"{g['base']}-{arm}" + (f".{k + 1}" if k > 0 else "")
                g.setdefault("arm_ids", {})[seq] = None
                loci = loci_of(carriers, seq)
                if seq in seq2id:  # identical to an arm already emitted: one miRNA, merged evidence
                    r = records[seq2id[seq]]
                    r["aliases"].append(mid)
                    r["read_count"] += reads
                    for x in loci:
                        if x not in r["_loci"]:
                            r["_loci"].append(x)
                    r["mirdeep2_ids"] += [c["id"] for c in carriers if c["id"] not in r["mirdeep2_ids"]]
                    g["arm_ids"][seq] = seq2id[seq]
                    continue
                n_extra_star += phase == "star" and k > 0
                seq2id[seq] = mid
                g["arm_ids"][seq] = mid
                top = carriers[0]
                if phase == "mature":
                    best, near, src = g["fam"], rep["fam_near"], ("this_arm" if g["fam_arm"] == "mature"
                                                                    else "other_arm")
                else:
                    best, near = refs.match(seq, a.min_identity)
                    src = "this_arm" if best else "NA"
                rf = sorted({x for c in carriers for x in c["rfam_check"].split(";")} - {"-", "NA"})
                records[mid] = {
                    "id": mid, "sequence": seq, "seed": seq[1:8], "_loci": loci,
                    "strand": loci[0][3] if loci else top["strand"], "score": top["score"],
                    "family": g["family"] or "novel", "arm": arm, "arm_type": phase,
                    "precursor_group": g["base"], "read_count": reads, "selection": g["selection"],
                    "family_ref": best[2] if best else "NA",
                    "family_ref_identity": round(best[3], 3) if best else "NA",
                    "family_source": (["", "mirgenedb_annelid", "mirgenedb_all", "mirbase_metazoa"][best[0]]
                                      if best else "NA"),
                    "family_ref_from": src if best else "NA",
                    "nearest_ref": near[2] if near else "NA",
                    "nearest_ref_identity": round(near[3], 3) if near else "NA",
                    "mirdeep2_ids": [c["id"] for c in carriers],
                    "mirdeep2_prob": top["prob"], "randfold": top["randfold"],
                    "rfam_check": ";".join(rf) if rf else carriers[0]["rfam_check"], "aliases": []}
                emitted.append(mid)
    for r in records.values():
        L = r.pop("_loci")
        r["locus"] = f"{L[0][0]}:{L[0][1]}-{L[0][2]}" if L else "NA"
        r["n_loci"] = len(L)
        r["loci"] = ";".join(f"{x[0]}:{x[1]}-{x[2]}:{x[3]}" for x in L) or "NA"
        r["mirdeep2_ids"] = ";".join(r["mirdeep2_ids"])
    summ += [("emitted_mature_arms", sum(1 for m in emitted if records[m]["arm_type"] == "mature")),
             ("emitted_star_arms", sum(1 for m in emitted if records[m]["arm_type"] == "star")),
             ("emitted_star_arms_additional_sequences", n_extra_star),
             ("final_mirnas", len(emitted))]

    # precursors (+ genomic flanks) + map
    precs, pmap = [], []
    n_clipped = 0
    for g in order:
        for k, c in enumerate(g["loci"], 1):
            pid = f"{g['base']}.L{k}"
            seq, lf, rf, gs, ge = flank_precursor(c, genome, base1, flank)
            n_clipped += genome is not None and flank > 0 and (lf < flank or rf < flank)
            L = len(c["precursor"])
            # genomic interval of the un-flanked core (left/right flank swap on the minus strand)
            cs, ce = (gs + lf, ge - rf) if c["strand"] != "-" else (gs + rf, ge - lf)
            tail = f"mirdeep2_id={c['id']} score={c['score']:g}"
            precs.append((pid, f"{c['chrom']}:{gs}-{ge}:{c['strand']} {tail} "
                               f"flank5={lf} flank3={rf} core={lf + 1}-{lf + L}", seq, c["precursor"],
                          f"{c['chrom']}:{cs}-{ce}:{c['strand']} {tail}"))
            for aseq, mid in g.get("arm_ids", {}).items():
                i = c["precursor"].find(aseq)
                if mid and i >= 0:
                    pmap.append((mid, pid, lf + i + 1, lf + i + len(aseq), i + 1, i + len(aseq), lf, rf))
    summ += [("precursor_flank_nt", flank if genome is not None else 0),
             ("precursors_flank_clipped_at_scaffold_end", n_clipped)]
    gi = {g["base"]: k for k, g in enumerate(order)}
    emitted.sort(key=lambda m: (gi[records[m]["precursor_group"]], records[m]["arm"], m))
    return [records[m] for m in emitted], precs, pmap, summ, rfam_rows


INFO_COLS = ["id", "sequence", "seed", "locus", "strand", "score", "family", "arm", "arm_type",
             "precursor_group", "n_loci", "loci", "read_count", "selection", "family_ref",
             "family_ref_identity", "family_source", "nearest_ref", "nearest_ref_identity",
             "mirdeep2_ids", "mirdeep2_prob", "randfold", "aliases", "family_ref_from", "rfam_check"]
MAP_COLS = ["mirna", "precursor_id", "start", "end", "core_start", "core_end", "flank5", "flank3"]


class _Atomic:
    """open(path, 'w') that only replaces path when the block finishes without error."""

    def __init__(self, path):
        self.path = path

    def __enter__(self):
        self.fh = open(self.path + ".tmp", "w")
        return self.fh

    def __exit__(self, et, *_):
        self.fh.close()
        if et is None:
            os.replace(self.path + ".tmp", self.path)
        else:
            os.remove(self.path + ".tmp")


def write_outputs(outdir, records, precs, pmap, summ, table, theader, rfam_rows=None):
    os.makedirs(outdir, exist_ok=True)
    with _Atomic(f"{outdir}/mirnas.fa") as fh:
        for r in records:
            fh.write(f">{r['id']}\n{r['sequence']}\n")
    with _Atomic(f"{outdir}/mirna_info.tsv") as fh:
        fh.write("\t".join(INFO_COLS) + "\n")
        for r in records:
            row = dict(r, aliases=";".join(r["aliases"]) or "NA", score=f"{r['score']:g}")
            fh.write("\t".join(str(row[c]) for c in INFO_COLS) + "\n")
    with _Atomic(f"{outdir}/precursors.fa") as fh:
        for pid, desc, seq, _, _ in precs:
            fh.write(f">{pid} {desc}\n{seq}\n")
    with _Atomic(f"{outdir}/precursors_core.fa") as fh:  # miRDeep2 consensus precursors, no flanks
        for pid, _, _, core, core_desc in precs:   # header carries the core's own genomic interval
            fh.write(f">{pid} {core_desc}\n{core}\n")
    with _Atomic(f"{outdir}/mature_precursor_map.tsv") as fh:
        fh.write("\t".join(MAP_COLS) + "\n")
        for row in pmap:
            fh.write("\t".join(map(str, row)) + "\n")
    with _Atomic(f"{outdir}/curation_summary.tsv") as fh:
        fh.write("step\tvalue\n")
        for k, v in summ:
            fh.write(f"{k}\t{v}\n")
    if theader:
        with _Atomic(f"{outdir}/score_table.tsv") as fh:
            fh.write("\t".join(theader) + "\n")
            for row in table:
                fh.write("\t".join(row) + "\n")
    if rfam_rows is not None:
        with _Atomic(f"{outdir}/rfam_hits.tsv") as fh:
            fh.write("mirdeep2_id\tscore\tcomponent\trfam_class\tn_hits\texample_ref\taction\n")
            for row in rfam_rows:
                fh.write("\t".join(map(str, row)) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--result-csv", required=True)
    ap.add_argument("--refs-dir", help="get_references.sh output dir (uses the standard file names)")
    ap.add_argument("--ref-annelid"), ap.add_argument("--ref-mirgenedb-all"), ap.add_argument("--ref-mirbase")
    ap.add_argument("--genome", help="genome.fa with .fai: verifies the coordinate base and adds precursor flanks")
    ap.add_argument("--no-genome", action="store_true",
                    help="test runs only: no flanks, coordinate base from --assume-coord-base")
    ap.add_argument("--assume-coord-base", type=int, choices=[0, 1], default=1,
                    help="with --no-genome: base of miRDeep2's precursor start (real runs: 0)")
    ap.add_argument("--flank", type=int, default=10,
                    help="genomic nt added to each precursor end (clipped at scaffold ends)")
    ap.add_argument("--min-score", type=float, default=4.0)
    ap.add_argument("--rescue-min-score", type=float, default=1.0)
    ap.add_argument("--min-identity", type=float, default=0.75)
    ap.add_argument("--min-star-reads", type=int, default=5)
    ap.add_argument("--min-star-len", type=int, default=18)
    ap.add_argument("--randfold-scope", choices=["rescue", "all", "none"], default="rescue",
                    help="which loci must not have randfold 'no': rescue = only conserved-rescue loci "
                         "(default), all = every locus, none = no locus")
    ap.add_argument("--no-require-randfold", dest="randfold_scope", action="store_const", const="none")
    ap.add_argument("--keep-rfam", action="store_true", help="ignore miRDeep2's own 'rfam alert'")
    ap.add_argument("--rfam-hits", help="rfam_check.py output (mature/star/loop/precursor vs Rfam)")
    ap.add_argument("--rfam-policy", choices=["drop", "flag"], default="drop",
                    help="drop: remove loci whose precursor, mature or star matches rRNA/tRNA/snRNA/"
                         "snoRNA (loop-only hits are flagged); flag: only annotate")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)
    if not a.genome and not a.no_genome:
        ap.error("--genome is required (coordinate base check and precursor flanks for stage 07); "
                 "--no-genome only for test runs")

    rd = a.refs_dir
    refs = RefIndex([
        (1, "mirgenedb", a.ref_annelid or (rd and f"{rd}/mirgenedb_annelid_mature.fa")),
        (2, "mirgenedb", a.ref_mirgenedb_all or (rd and f"{rd}/mirgenedb_all_mature.fa")),
        (3, "mirbase", a.ref_mirbase or (rd and f"{rd}/mirbase_metazoa_mature.fa"))])
    cands, table, theader = parse_result_csv(a.result_csv)
    genome = None
    if a.genome:
        genome = Fasta(a.genome)
        b = detect_coord_base(cands, genome)
        if b is None:
            sys.exit("ERROR: cannot determine miRDeep2's coordinate base from the genome "
                     "(no or tied matches of the consensus precursors)")
        base1, checked = b, f"verified_{'1' if b == 1 else '0'}based"
    else:
        base1, checked = a.assume_coord_base, f"assumed_{a.assume_coord_base}based_no_genome"
    rfam_hits = read_rfam_hits(a.rfam_hits) if a.rfam_hits else None
    try:
        records, precs, pmap, summ, rfam_rows = curate(cands, refs, a, base1, genome, rfam_hits)
    except ValueError as e:
        sys.exit(f"ERROR: {e}")
    tp = tp_at(table, theader, a.min_score, cands)
    summ += [("precursor_coordinate_base", checked),
             (f"mirdeep2_novel_reported_at_score_{a.min_score:g}", tp.get("reported", "NA")),
             ("mirdeep2_novel_reported_source", tp.get("reported_source", "NA")),
             (f"mirdeep2_est_true_positives_at_score_{a.min_score:g}", tp.get("tp_string", "NA")),
             (f"mirdeep2_est_true_positive_percent_at_score_{a.min_score:g}", tp.get("tp_percent", "NA")),
             (f"mirdeep2_signal_to_noise_at_score_{a.min_score:g}", tp.get("signal_to_noise", "NA")),
             ("params", f"min_score={a.min_score:g};rescue_min_score={a.rescue_min_score:g};"
                        f"min_identity={a.min_identity};min_star_reads={a.min_star_reads};"
                        f"min_star_len={a.min_star_len};randfold_scope={a.randfold_scope};"
                        f"keep_rfam={a.keep_rfam};flank={a.flank if genome else 0};"
                        f"rfam_hits={'yes' if rfam_hits is not None else 'no'};rfam_policy={a.rfam_policy}")]
    write_outputs(a.outdir, records, precs, pmap, summ, table, theader,
                  rfam_rows if rfam_hits is not None else None)
    for k, v in summ:
        print(f"[curate] {k}: {v}", file=sys.stderr)


if __name__ == "__main__":
    main()
