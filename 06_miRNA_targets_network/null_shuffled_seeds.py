#!/usr/bin/env python3
"""Shuffled-seed null for canonical 3'UTR site and target counts.

For each curated miRNA, N controls (default 100) are made by shuffling the whole mature
sequence while preserving its dinucleotide composition (Altschul-Erickson Euler-path
shuffle; first and last nucleotide kept). A control is rejected if its seed (nt 2-8)
equals the seed of ANY real curated miRNA; after --max-tries rejections the control
falls back to a mononucleotide shuffle (same rejection rule), and is dropped if that also
fails. The RNG is seeded per miRNA from (--seed, miRNA id), so results do not depend on
miRNA order or on the number of miRNAs.

Counting is exact and identical to scan_seed_sites.py, but uses indexes built once:
  * site counts: Counter of every 8-nt window over the 'N'-joined UTRs. A core occurrence
    at i is the window [i-1, i+7); its flanks classify it (see seedlib.py).
  * target counts: per 7-mer gene bitsets (Python ints). A gene has >=1 canonical site
    iff it contains m8+core (7mer-m8 or 8mer) or core+'A' (7mer-A1 or 8mer).

Outputs
  --out           per-miRNA table + final 'ALL' row (real vs null sites and targets)
  --out-controls  long table of every control (mirna, control, method, sequence, seed,
                  sites, targets), so stage 12 can rebuild control target sets.
"""
import argparse
import gzip
import os
import random
import statistics
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import seedlib  # noqa: E402

BASES = "ACGT"


# ---------------------------------------------------------------- shuffles
def dinuc_shuffle(s, rng):
    """Uniform random sequence with the same dinucleotide counts, first and last base."""
    if len(s) <= 2:
        return s
    edges = {}
    for a, b in zip(s, s[1:]):
        edges.setdefault(a, []).append(b)
    last = s[-1]
    while True:
        last_edge = {v: rng.choice(outs) for v, outs in edges.items() if v != last}
        ok = True
        for v in last_edge:
            seen, u = set(), v
            while u != last:
                if u in seen:
                    ok = False
                    break
                seen.add(u)
                u = last_edge[u]
            if not ok:
                break
        if ok:
            break
    lists = {}
    for v, outs in edges.items():
        outs = list(outs)
        if v in last_edge:
            outs.remove(last_edge[v])
            rng.shuffle(outs)
            outs.append(last_edge[v])
        else:
            rng.shuffle(outs)
        lists[v] = outs
    res, idx, u = [s[0]], {v: 0 for v in lists}, s[0]
    for _ in range(len(s) - 1):
        nxt = lists[u][idx[u]]
        idx[u] += 1
        res.append(nxt)
        u = nxt
    return "".join(res)


def mono_shuffle(s, rng):
    x = list(s)
    rng.shuffle(x)
    return "".join(x)


def make_controls(mid, seq, n, real_seeds, base_seed, max_tries=50):
    rng = random.Random(f"{base_seed}:{mid}")
    out = []
    for _ in range(n):
        got = None
        for method, fn in (("dinuc", dinuc_shuffle), ("mono", mono_shuffle)):
            for _ in range(max_tries):
                c = fn(seq, rng)
                if seedlib.seed(c) not in real_seeds:
                    got = (method, c)
                    break
            if got:
                break
        if got:
            out.append(got)
    return out


# ---------------------------------------------------------------- indexes
class UTRIndex:
    def __init__(self, targets):
        S = "N" + "N".join(seq for _, _, seq in targets) + "N"
        self.win = Counter(S[j:j + 8] for j in range(len(S) - 7))
        self.n_genes = len(targets)
        nbytes = (len(targets) + 7) // 8
        bits = {}
        for g, (_, _, seq) in enumerate(targets):
            byte, mask = g >> 3, 1 << (g & 7)
            for k in {seq[j:j + 7] for j in range(len(seq) - 6)}:
                b = bits.get(k)
                if b is None:
                    b = bits[k] = bytearray(nbytes)
                b[byte] |= mask
        self.bits = {k: int.from_bytes(v, "little") for k, v in bits.items()}

    def site_counts(self, mseq):
        core, m8 = seedlib.site_keys(mseq)
        c = {t: 0 for t in ("8mer", "7mer-m8", "7mer-A1", "6mer")}
        for f5 in "ACGTN":
            for f3 in "ACGTN":
                n = self.win.get(f5 + core + f3, 0)
                if not n:
                    continue
                t = "8mer" if (f5 == m8 and f3 == "A") else "7mer-m8" if f5 == m8 else \
                    "7mer-A1" if f3 == "A" else "6mer"
                c[t] += n
        return c

    def target_count(self, mseq):
        core, m8 = seedlib.site_keys(mseq)
        x = self.bits.get(m8 + core, 0) | self.bits.get(core + "A", 0)
        return bin(x).count("1")

    def canonical(self, mseq):
        c = self.site_counts(mseq)
        return c, sum(c[t] for t in seedlib.CANONICAL), self.target_count(mseq)


# ---------------------------------------------------------------- main
def run(mirnas, targets, n_controls, base_seed, max_tries=50):
    idx = UTRIndex(targets)
    real_seeds = {seedlib.seed(s) for _, s in mirnas}
    per, controls = [], []
    tot_real_s = tot_null_s = tot_real_t = tot_null_t = 0.0
    for mid, seq in mirnas:
        c, rs, rt = idx.canonical(seq)
        ctl = make_controls(mid, seq, n_controls, real_seeds, base_seed, max_tries)
        ns, nt = [], []
        for k, (method, cs) in enumerate(ctl, 1):
            _, s_, t_ = idx.canonical(cs)
            ns.append(s_)
            nt.append(t_)
            controls.append([mid, k, method, cs, seedlib.seed(cs), s_, t_])
        n = len(ctl)
        ms = statistics.mean(ns) if ns else float("nan")
        mt = statistics.mean(nt) if nt else float("nan")
        sds = statistics.stdev(ns) if n > 1 else float("nan")
        sdt = statistics.stdev(nt) if n > 1 else float("nan")
        p_t = (1 + sum(1 for x in nt if x >= rt)) / (1 + n)
        per.append([mid, seedlib.seed(seq), c["8mer"], c["7mer-m8"], c["7mer-A1"], rs, rt, n,
                    sum(1 for m, _ in ctl if m == "dinuc"), round(ms, 3), round(sds, 3),
                    round(mt, 3), round(sdt, 3), ratio(rs, ms), ratio(rt, mt), round(p_t, 4)])
        if ns:
            tot_real_s += rs
            tot_null_s += ms
            tot_real_t += rt
            tot_null_t += mt
    per.append(["ALL", "NA", sum(r[2] for r in per), sum(r[3] for r in per), sum(r[4] for r in per),
                int(tot_real_s), int(tot_real_t), sum(r[7] for r in per), sum(r[8] for r in per),
                round(tot_null_s, 3), "NA", round(tot_null_t, 3), "NA",
                ratio(tot_real_s, tot_null_s), ratio(tot_real_t, tot_null_t), "NA"])
    return per, controls, idx


def ratio(a, b):
    return round(a / b, 4) if b and b == b else "NA"


COLS = ["mirna", "seed", "real_8mer", "real_7mer_m8", "real_7mer_A1", "real_sites", "real_targets",
        "null_n", "null_n_dinuc", "null_mean_sites", "null_sd_sites", "null_mean_targets",
        "null_sd_targets", "sites_ratio", "targets_ratio", "p_targets"]
CTL_COLS = ["mirna", "control", "method", "sequence", "seed", "sites", "targets"]


def write(path, header, rows):
    op = gzip.open if path.endswith(".gz") else open
    with op(path + ".tmp", "wt") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    os.replace(path + ".tmp", path)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mirnas", required=True)
    ap.add_argument("--utr3", required=True)
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--max-tries", type=int, default=50)
    ap.add_argument("--utr3-source", choices=["all", "evidence"], default="all",
                    help="restrict UTRs by utr3_source (match the network you compare with)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-controls")
    a = ap.parse_args(argv)
    targets = seedlib.load_targets(a.utr3)
    if a.utr3_source == "evidence":
        targets = [t for t in targets if t[1] == "evidence"]
    mirnas = seedlib.load_mirnas(a.mirnas)
    per, controls, _ = run(mirnas, targets, a.n, a.seed, a.max_tries)
    write(a.out, COLS, per)
    if a.out_controls:
        write(a.out_controls, CTL_COLS, controls)
    allrow = per[-1]
    print(f"[null] {len(mirnas)} miRNAs x {a.n} controls; signal/background sites={allrow[13]} "
          f"targets={allrow[14]}", file=sys.stderr)


if __name__ == "__main__":
    main()
