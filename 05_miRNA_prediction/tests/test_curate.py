"""Unit tests for curate.py on a synthetic miRDeep2 result.csv. Run from the stage dir:
python3 -m unittest discover -s tests -v"""
import os
import random
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import curate  # noqa: E402

LET7 = "TGAGGTAGTAGGTTGTATAGTT"
MIR1 = "TGGAATGTAAAGAAGTATGTAT"
MIR2A = "TATCACAGCCAGCTTTGATGAGC"
MIR2B = "TATCACAGCCCGCTTTGTTGACT"
NOVEL = "ACGTTGCAAGCTAGGCTTACGA"
NOVEL2 = "GGCATTCAGGATCCAATGCAAT"
LOOP = "GTTTAAGCTTAAACTTGAC"

rng = random.Random(0)


def rnd(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def hairpin(five, three):
    return "AAGC" + five + LOOP + three + "GCTT"


SCORE_HEADER = ("miRDeep2 score\tnovel miRNAs reported by miRDeep2\tnovel miRNAs, estimated false positives\t"
                "novel miRNAs, estimated true positives\tknown miRNAs in species\tknown miRNAs in data\t"
                "known miRNAs detected by miRDeep2\testimated signal-to-noise\texcision gearing")
CAND_COLS = ["provisional id", "miRDeep2 score", "estimated probability that the miRNA candidate is a true positive",
             "rfam alert", "total read count", "mature read count", "loop read count", "star read count",
             "significant randfold p-value", "miRBase miRNA", "example miRBase miRNA with the same seed",
             "UCSC browser", "NCBI blastn", "consensus mature sequence", "consensus star sequence",
             "consensus precursor sequence", "precursor coordinate"]


class Synthetic:
    """Builds a genome and a result.csv; coordinates 1-based (or 0-based) like miRDeep2."""

    def __init__(self, d, zero_based=False):
        self.d, self.rows, self.chroms = d, [], {}
        self.zero = zero_based

    def add(self, cid, score, mature, star, mature_5p=True, strand="+", chrom="chr1",
            star_reads=20, randfold="yes", rfam="-", total=1000):
        five, three = (mature, star) if mature_5p else (star, mature)
        prec = hairpin(five, three)
        seq = self.chroms.setdefault(chrom, [])
        pad = rnd(30)
        start = sum(len(x) for x in seq) + len(pad) + 1
        seq.append(pad)
        seq.append(prec if strand == "+" else curate.revcomp(prec))
        end = start + len(prec) - 1
        cs = start - 1 if self.zero else start
        rna = lambda s: s.lower().replace("t", "u")  # noqa: E731
        self.rows.append([cid, f"{score}", "90 +/- 3%", rfam, str(total), str(total - star_reads - 2), "2",
                          str(star_reads), randfold, "-", "-", "-", "-", rna(mature), rna(star), rna(prec),
                          f"{chrom}:{cs}..{end}:{strand}"])
        return chrom, start, end

    def write(self):
        g = f"{self.d}/genome.fa"
        with open(g, "w") as fh, open(g + ".fai", "w") as fai:
            off = 0
            for c, parts in self.chroms.items():
                s = "".join(parts) + rnd(30)
                h = f">{c}\n"
                off += len(h)
                lines = [s[i:i + 60] for i in range(0, len(s), 60)]
                fh.write(h + "\n".join(lines) + "\n")
                fai.write(f"{c}\t{len(s)}\t{off}\t60\t61\n")
                off += len(s) + len(lines)
        csv = f"{self.d}/result.csv"
        with open(csv, "w") as fh:
            fh.write(SCORE_HEADER + "\n")
            fh.write("10\t5\t0 ± 0\t5 ± 0 (100 ± 0%)\t0\t0\t0 (0%)\t9.1\t1\n")
            fh.write("4\t9\t1 ± 1\t8 ± 1 (89 ± 8%)\t0\t0\t0 (0%)\t6.2\t1\n")
            fh.write("\n\nnovel miRNAs predicted by miRDeep2\n")
            fh.write("\t".join(CAND_COLS) + "\n")
            for r in self.rows:
                fh.write("\t".join(r) + "\n")
            fh.write("\n\nmature miRBase miRNAs not detected by miRDeep2\ntag id\tmiRDeep2 score\n")
        return g, csv


def refs(d):
    with open(f"{d}/annelid.fa", "w") as fh:
        fh.write(f">Efe-Let-7-P10_5p\n{LET7[:-1]}A\n>Efe-Mir-1-P9_3p\n{MIR1}\n>Cte-Mir-2-o13_3p\n{MIR2A}\n")
    with open(f"{d}/mirbase.fa", "w") as fh:
        fh.write(f">dme-miR-2b-3p\n{MIR2B}\n")
    return ["--ref-annelid", f"{d}/annelid.fa", "--ref-mirbase", f"{d}/mirbase.fa"]


def load_info(out):
    with open(f"{out}/mirna_info.tsv") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        return {r["id"]: r for r in (dict(zip(h, l.rstrip("\n").split("\t"))) for l in fh)}


class Curate(unittest.TestCase):
    def build(self, d, zero=False):
        s = Synthetic(d, zero)
        self.loc_let7 = s.add("c1_1", 10.2, LET7, curate.revcomp(LET7)[2:22], star_reads=30)
        s.add("c1_2", 2.1, MIR1, curate.revcomp(MIR1)[2:22], mature_5p=False, strand="-", star_reads=0)
        s.add("c1_3", 2.5, rnd(22), rnd(22))                      # novel, low score -> out
        s.add("c1_4", 6.0, NOVEL, curate.revcomp(NOVEL)[3:21], star_reads=1)
        s.add("c2_5", 5.0, NOVEL, curate.revcomp(NOVEL)[3:21], chrom="chr2", strand="-", star_reads=1)
        s.add("c1_6", 8.0, rnd(22), rnd(22), randfold="no")       # randfold fail
        s.add("c1_7", 9.0, rnd(22), rnd(22), rfam="rRNA")         # rfam
        s.add("c1_8", 4.5, MIR2A, rnd(21), mature_5p=False, total=500, star_reads=0)
        s.add("c1_9", 1.5, MIR2B, rnd(21), mature_5p=False, total=900, star_reads=0)
        s.add("c1_10", 4.2, NOVEL2, NOVEL, star_reads=12)         # star identical to N1 mature
        s.add("c1_11", 0.5, curate.revcomp(MIR1)[:22], rnd(22))   # conserved? no; below rescue
        return s.write()

    def run_curate(self, d, zero=False, extra=()):
        g, csv = self.build(d, zero)
        out = f"{d}/out"
        extra = list(extra)
        if not any(x in ("--randfold-scope", "--no-require-randfold") for x in extra):
            extra += ["--randfold-scope", "all"]   # the older rule; the default scope has its own test
        curate.main(["--result-csv", csv, "--genome", g, "--outdir", out] + refs(d) + extra)
        return out, load_info(out)

    def test_selection_and_names(self):
        with tempfile.TemporaryDirectory() as d:
            out, info = self.run_curate(d)
            self.assertEqual(sorted(info), sorted([
                "Agra-Let-7-5p", "Agra-Let-7-3p", "Agra-Mir-1-3p", "Agra-Mir-2-P1-3p", "Agra-Mir-2-P2-3p",
                "Agra-miR-N1-5p", "Agra-miR-N2-5p"]))
            # N1 (score 6) beats N2 (score 4.2); N2's star == N1 mature -> alias, not duplicated
            self.assertEqual(info["Agra-miR-N1-5p"]["sequence"], NOVEL)
            # 2 loci as N1 mature + N2's locus where the same sequence is the star (alias merged)
            self.assertEqual(info["Agra-miR-N1-5p"]["n_loci"], "3")
            self.assertEqual(info["Agra-miR-N1-5p"]["mirdeep2_ids"], "c1_4;c2_5;c1_10")
            self.assertEqual(info["Agra-miR-N1-5p"]["aliases"], "Agra-miR-N2-3p")
            self.assertNotIn("Agra-miR-N2-3p", info)
            seqs = [r["sequence"] for r in info.values()]
            self.assertEqual(len(seqs), len(set(seqs)))
            self.assertEqual(info["Agra-Mir-1-3p"]["selection"], "conserved_rescue")
            # paralogues numbered by pooled reads: MIR2B (900) is P1; it matches the annelid
            # Mir-2 at 0.83 identity, and the annelid tier beats the identical miRBase entry
            self.assertEqual(info["Agra-Mir-2-P1-3p"]["sequence"], MIR2B)
            self.assertEqual(info["Agra-Mir-2-P1-3p"]["family_source"], "mirgenedb_annelid")
            self.assertEqual(info["Agra-Mir-2-P1-3p"]["selection"], "conserved_rescue")
            self.assertEqual(info["Agra-Let-7-5p"]["seed"], LET7[1:8])
            self.assertEqual(info["Agra-Let-7-3p"]["arm_type"], "star")

    def test_counts_and_tp(self):
        with tempfile.TemporaryDirectory() as d:
            out, _ = self.run_curate(d)
            summ = dict(l.rstrip("\n").split("\t") for l in open(f"{out}/curation_summary.tsv"))
            self.assertEqual(summ["candidates_total"], "11")
            self.assertEqual(summ["after_rfam_filter"], "10")
            self.assertEqual(summ["after_randfold_filter"], "9")
            self.assertEqual(summ["score_ge_4"], "5")
            self.assertEqual(summ["conserved_rescue_score_ge_1"], "2")
            self.assertEqual(summ["unique_mature_groups"], "6")
            self.assertEqual(summ["mirdeep2_est_true_positive_percent_at_score_4"], "89")
            self.assertEqual(summ["precursor_coordinate_base"], "verified_1based")

    def test_loci_and_map(self):
        for zero in (False, True):
            with tempfile.TemporaryDirectory() as d:
                out, info = self.run_curate(d, zero)
                chrom, start, end = self.loc_let7
                # mature on 5' arm after the 4-nt 'AAGC' flank
                self.assertEqual(info["Agra-Let-7-5p"]["locus"], f"{chrom}:{start + 4}-{start + 4 + len(LET7) - 1}")
                g = curate.Fasta(f"{d}/genome.fa")
                for r in info.values():
                    for loc in r["loci"].split(";"):
                        c, rest, strand = loc.rsplit(":", 2)
                        s, e = map(int, rest.split("-"))
                        seq = g.fetch(c, s, e)
                        self.assertEqual(seq if strand == "+" else curate.revcomp(seq), r["sequence"], loc)
                precs = {n: s for n, s in curate.read_fasta(f"{out}/precursors.fa")}
                cores = {n: s for n, s in curate.read_fasta(f"{out}/precursors_core.fa")}
                rows = [l.rstrip("\n").split("\t") for l in open(f"{out}/mature_precursor_map.tsv")][1:]
                for mid, pid, s, e, cs, ce, f5, f3 in rows:
                    seq = info[mid]["sequence"] if mid in info else None
                    self.assertEqual(precs[pid][int(s) - 1:int(e)], seq)       # flanked precursor
                    self.assertEqual(cores[pid][int(cs) - 1:int(ce)], seq)     # miRDeep2 consensus
                    self.assertEqual((f5, f3), ("10", "10"))                    # 30-nt pads: no clipping
                    self.assertEqual(int(s) - int(cs), 10)
                    self.assertEqual(precs[pid][10:-10], cores[pid])
                rows = [r[:4] for r in rows]
                # N1 mature mapped in both of its loci and in N2's precursor (as N2's star)
                self.assertEqual(sorted(p for m, p, _, _ in rows if m == "Agra-miR-N1-5p"),
                                 ["Agra-miR-N1.L1", "Agra-miR-N1.L2", "Agra-miR-N2.L1"])

    def test_randfold_scope_rescue_is_default(self):
        # default: randfold 'no' is kept at score >= min-score, refused for conserved rescue
        with tempfile.TemporaryDirectory() as d:
            s = Synthetic(d, False)
            s.add("c1_1", 8.0, LET7, curate.revcomp(LET7)[2:22], randfold="no")            # score: kept
            s.add("c1_2", 2.0, MIR1, curate.revcomp(MIR1)[2:22], mature_5p=False, randfold="no")  # rescue: out
            s.add("c1_3", 2.0, MIR2A, rnd(21), mature_5p=False, randfold="yes")            # rescue: kept
            g, csv = s.write()
            for scope, want in ((None, ["Let-7", "Mir-2"]), ("all", ["Mir-2"]), ("none", ["Let-7", "Mir-1", "Mir-2"])):
                out = f"{d}/out_{scope}"
                curate.main(["--result-csv", csv, "--genome", g, "--outdir", out] + refs(d)
                            + (["--randfold-scope", scope] if scope else []))
                fams = sorted({r["family"] for r in load_info(out).values()})
                self.assertEqual(fams, want, scope)
                summ = dict(l.rstrip("\n").split("\t") for l in open(f"{out}/curation_summary.tsv"))
                if scope is None:
                    self.assertEqual(summ["conserved_rescue_refused_randfold_no"], "1")
                    self.assertEqual(summ["selected_loci_randfold_no"], "1")
                    self.assertIn("randfold_scope=rescue", summ["params"])

    def test_thresholds(self):
        with tempfile.TemporaryDirectory() as d:
            _, info = self.run_curate(d, extra=["--min-star-reads", "50", "--no-require-randfold"])
            self.assertNotIn("Agra-Let-7-3p", info)
            self.assertEqual(sum(1 for k in info if k.startswith("Agra-miR-N")), 3)


class Family(unittest.TestCase):
    def test_names(self):
        f = curate.family_from_name
        self.assertEqual(f("Efe-Mir-10-P2g_5p", "mirgenedb"), "Mir-10")
        self.assertEqual(f("Pdu-Mir-2-o25-v1_3p", "mirgenedb"), "Mir-2")
        self.assertEqual(f("Cte-Let-7_5p", "mirgenedb"), "Let-7")
        self.assertEqual(f("Efe-Bantam-P6_3p", "mirgenedb"), "Bantam")
        self.assertEqual(f("dme-miR-2a-3p", "mirbase"), "Mir-2")
        self.assertEqual(f("hsa-let-7a-5p", "mirbase"), "Let-7")
        self.assertEqual(f("dme-bantam-3p", "mirbase"), "Bantam")
        self.assertEqual(f("cel-miR-1-3p", "mirbase"), "Mir-1")



class ShortSurvey(unittest.TestCase):
    """Survey from survey.pl without -b/-c: only score, signal-to-noise, gearing."""

    def test_reported_from_candidates_tp_na(self):
        th = ["miRDeep2 score", "estimated signal-to-noise", "excision gearing"]
        table = [[str(s), "5.9", "3"] for s in range(10, -11, -1)]
        cands = [{"section": "novel miRNAs predicted by miRDeep2", "score": x} for x in (6.0, 4.0, 3.9)] + \
                [{"section": "mature miRBase miRNAs detected by miRDeep2", "score": 9.0}]
        tp = curate.tp_at(table, th, 4, cands)
        self.assertEqual(tp["reported"], "2")
        self.assertEqual(tp["reported_source"], "candidate_table")
        self.assertEqual(tp["tp_percent"], "NA")
        self.assertEqual(tp["signal_to_noise"], "5.9")

    def test_full_survey_from_dev_null_refs(self):
        # header and row exactly as survey.pl -a .. -b /dev/null -c /dev/null -d 3 prints them
        th = SCORE_HEADER.split("\t")
        table = [["4", "2", "1 +/- 0", "1 +/- 0 (50 +/- 0%)", "1", "0", "0 (0%)", "2", "3"]]
        tp = curate.tp_at(table, th, 4, [])
        self.assertEqual((tp["reported"], tp["tp_percent"], tp["reported_source"]), ("2", "50", "survey"))

if __name__ == "__main__":
    unittest.main()
