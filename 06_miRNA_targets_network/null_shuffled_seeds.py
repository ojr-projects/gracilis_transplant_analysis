#!/usr/bin/env python3
"""Shuffled-seed null for canonical 3'UTR site and target counts.

For each curated miRNA, N controls (default 100) are made by shuffling the whole mature
sequence while preserving its dinucleotide composition (Altschul-Erickson Euler-path
shuffle; first and last nucleotide kept). A control is rejected if its seed (nt 2-8)
equals the seed of ANY real curated miRNA; after --max-tries rejections the control
falls back to a mononucleotide shuffle (same rejection rule), and is dropped if that also
fails. The RNG is seeded per miRNA from (--seed, miRNA id), so results do not depend on
miRNA order or on the number of miRNAs.

Counting is exact and identical to scan_seed_sites.py, from one positional index built once:
every 8-nt window of 'N'+UTR+'N' -> array of gene indices (one entry per occurrence). A core
occurrence at i is the window [i-1, i+7); its flanks classify it (see seedlib.py). From the
windows of a (real or control) seed come its site counts per type and its target gene sets
under the edge rules of build_network.py: all_canonical (>=1 canonical site), 8mer (>=1 8mer),
ge2_sites (>=2 canonical sites) and evidence_utr (>=1 site, evidence 3'UTR only). miRanda
support has no null (miRanda is not run on controls).

Outputs
  --out           per-miRNA table + final 'ALL' row (real vs null sites and targets, per site
                  type and per rule). 'ALL' sums only miRNAs that have >=1 control.
  --out-controls  long table of every control (mirna, control, method, sequence, seed,
                  sites, targets, per-type sites and per-rule targets), so stage 12 can
                  rebuild control target sets.
  --out-rules     network-level null per rule: null network k = control k of every miRNA;
                  mean/sd over k of edges, mean miRNAs with >=1 target and mean genes (union),
                  next to the real network's numbers.
"""
import argparse
import gzip
import os
import random
import statistics
import sys
from array import array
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
TYPES = ("8mer", "7mer-m8", "7mer-A1", "6mer")
# null edge rules, names as in build_network.RULES (miRanda support has no null)
RULES = ("all_canonical", "8mer", "ge2_sites", "evidence_utr")


def _type(f5, f3, m8):
    return "8mer" if (f5 == m8 and f3 == "A") else "7mer-m8" if f5 == m8 else \
        "7mer-A1" if f3 == "A" else "6mer"


class UTRIndex:
    """Positional 8-mer index: window f5+core+f3 -> array of gene indices, one entry per
    occurrence. Windows come from 'N'+seq+'N' per target, i.e. exactly the windows the scanner
    classifies in the N-joined sequence, so site counts and per-gene site sets are exact.
    Targets sharing a gene id (after seedlib.gene_from_header) are one gene."""

    def __init__(self, targets):
        gid, self.genes, self.evidence = {}, [], set()
        pos = {}
        for name, src, seq in targets:
            g = gid.get(name)
            if g is None:
                g = gid[name] = len(self.genes)
                self.genes.append(name)
            if src == "evidence":
                self.evidence.add(g)
            p = "N" + seq + "N"
            for j in range(len(p) - 7):
                w = p[j:j + 8]
                a = pos.get(w)
                if a is None:
                    a = pos[w] = array("I")
                a.append(g)
        self.pos = pos
        self.n_genes = len(self.genes)

    def windows(self, mseq):
        """Yield (site_type, gene index array) for every flank combination present."""
        core, m8 = seedlib.site_keys(mseq)
        for f5 in "ACGTN":
            for f3 in "ACGTN":
                arr = self.pos.get(f5 + core + f3)
                if arr:
                    yield _type(f5, f3, m8), arr

    def profile(self, mseq):
        """Site counts per type and the target gene sets under each null rule."""
        c = {t: 0 for t in TYPES}
        canon, eight = [], set()
        for t, arr in self.windows(mseq):
            c[t] += len(arr)
            if t != "6mer":
                canon.extend(arr)
                if t == "8mer":
                    eight.update(arr)
        per_gene = Counter(canon)
        allg = set(per_gene)
        sets = {"all_canonical": allg, "8mer": eight,
                "ge2_sites": {g for g, n in per_gene.items() if n >= 2},
                "evidence_utr": allg & self.evidence}
        return c, sets

    def site_counts(self, mseq):
        return self.profile(mseq)[0]

    def target_count(self, mseq):
        return len(self.profile(mseq)[1]["all_canonical"])

    def canonical(self, mseq):
        c, sets = self.profile(mseq)
        return c, sum(c[t] for t in seedlib.CANONICAL), len(sets["all_canonical"])


# ---------------------------------------------------------------- main
def _mean(x):
    return statistics.mean(x) if x else None


def _sd(x):
    return statistics.stdev(x) if len(x) > 1 else None


def _r(x, k=3):
    return "NA" if x is None else round(x, k)


def run(mirnas, targets, n_controls, base_seed, max_tries=50):
    """Returns (per-miRNA rows + ALL row, control rows, rule rows, index).

    Null network k = control k of every miRNA; its edges, miRNAs with >=1 target and genes
    (union) are computed per rule and averaged over k. A miRNA with fewer than k controls
    contributes nothing to network k (rare: only when every shuffle hits a real seed)."""
    idx = UTRIndex(targets)
    real_seeds = {seedlib.seed(s) for _, s in mirnas}
    per, controls = [], []
    net = {r: [[0, 0, set()] for _ in range(n_controls)] for r in RULES}  # edges, mirnas, genes
    real_net = {r: [0, 0, set()] for r in RULES}
    tot = Counter()
    for mid, seq in mirnas:
        c, sets = idx.profile(seq)
        rs = sum(c[t] for t in seedlib.CANONICAL)
        rt = {r: len(sets[r]) for r in RULES}
        for r in RULES:
            if rt[r]:
                real_net[r][0] += rt[r]
                real_net[r][1] += 1
                real_net[r][2] |= sets[r]
        ctl = make_controls(mid, seq, n_controls, real_seeds, base_seed, max_tries)
        ns, nt = [], {r: [] for r in RULES}
        ntype = {t: [] for t in seedlib.CANONICAL}
        for k, (method, cs) in enumerate(ctl, 1):
            cc, cset = idx.profile(cs)
            s_ = sum(cc[t] for t in seedlib.CANONICAL)
            ns.append(s_)
            for t in seedlib.CANONICAL:
                ntype[t].append(cc[t])
            for r in RULES:
                n_r = len(cset[r])
                nt[r].append(n_r)
                if n_r:
                    nk = net[r][k - 1]
                    nk[0] += n_r
                    nk[1] += 1
                    nk[2] |= cset[r]
            controls.append([mid, k, method, cs, seedlib.seed(cs), s_, len(cset["all_canonical"]),
                             cc["8mer"], cc["7mer-m8"], cc["7mer-A1"],
                             len(cset["8mer"]), len(cset["ge2_sites"]), len(cset["evidence_utr"])])
        n = len(ctl)
        ms, mt = _mean(ns), _mean(nt["all_canonical"])
        p_t = round((1 + sum(1 for x in nt["all_canonical"] if x >= rt["all_canonical"])) / (1 + n), 4) if n else "NA"
        row = [mid, seedlib.seed(seq), c["8mer"], c["7mer-m8"], c["7mer-A1"], rs, rt["all_canonical"], n,
               sum(1 for m, _ in ctl if m == "dinuc"), _r(ms), _r(_sd(ns)),
               _r(mt), _r(_sd(nt["all_canonical"])), ratio(rs, ms), ratio(rt["all_canonical"], mt), p_t]
        row += [_r(_mean(ntype[t])) for t in seedlib.CANONICAL]
        for r in RULES[1:]:
            row += [rt[r], _r(_mean(nt[r]))]
        per.append(row)
        if n:  # ALL sums only over miRNAs that have controls, for every column
            tot.update({"8mer": c["8mer"], "7mer-m8": c["7mer-m8"], "7mer-A1": c["7mer-A1"],
                        "real_s": rs, "null_s": ms, "n": n, "dinuc": row[8]})
            for r in RULES:
                tot["real_t:" + r] += rt[r]
                tot["null_t:" + r] += _mean(nt[r])
            for t in seedlib.CANONICAL:
                tot["null_type:" + t] += _mean(ntype[t])
    allrow = ["ALL", "NA", tot["8mer"], tot["7mer-m8"], tot["7mer-A1"], int(tot["real_s"]),
              int(tot["real_t:all_canonical"]), tot["n"], tot["dinuc"], _r(tot["null_s"]), "NA",
              _r(tot["null_t:all_canonical"]), "NA", ratio(tot["real_s"], tot["null_s"]),
              ratio(tot["real_t:all_canonical"], tot["null_t:all_canonical"]), "NA"]
    allrow += [_r(tot["null_type:" + t]) for t in seedlib.CANONICAL]
    for r in RULES[1:]:
        allrow += [int(tot["real_t:" + r]), _r(tot["null_t:" + r])]
    per.append(allrow)
    rules = []
    for r in RULES:
        ks = net[r]
        e = [x[0] for x in ks]
        rules.append([r, real_net[r][0], real_net[r][1], len(real_net[r][2]), _r(_mean(e)), _r(_sd(e)),
                      _r(_mean([x[1] for x in ks])), _r(_mean([len(x[2]) for x in ks])), len(ks),
                      ratio(real_net[r][0], _mean(e))])
    return per, controls, rules, idx


def ratio(a, b):
    return round(a / b, 4) if b else "NA"


COLS = ["mirna", "seed", "real_8mer", "real_7mer_m8", "real_7mer_A1", "real_sites", "real_targets",
        "null_n", "null_n_dinuc", "null_mean_sites", "null_sd_sites", "null_mean_targets",
        "null_sd_targets", "sites_ratio", "targets_ratio", "p_targets",
        "null_mean_8mer", "null_mean_7mer_m8", "null_mean_7mer_A1",
        "real_targets_8mer", "null_mean_targets_8mer", "real_targets_ge2_sites", "null_mean_targets_ge2_sites",
        "real_targets_evidence_utr", "null_mean_targets_evidence_utr"]
CTL_COLS = ["mirna", "control", "method", "sequence", "seed", "sites", "targets",
            "n_8mer", "n_7mer_m8", "n_7mer_A1", "targets_8mer", "targets_ge2_sites", "targets_evidence_utr"]
RULE_COLS = ["rule", "real_edges", "real_mirnas", "real_genes", "null_edges_mean", "null_edges_sd",
             "null_mirnas_mean", "null_genes_mean", "null_networks", "edges_ratio"]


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
    ap.add_argument("--out-rules", help="network-level null per edge rule (for build_network --null-rules)")
    a = ap.parse_args(argv)
    targets = seedlib.load_targets(a.utr3)
    if a.utr3_source == "evidence":
        targets = [t for t in targets if t[1] == "evidence"]
    mirnas = seedlib.load_mirnas(a.mirnas)
    per, controls, rules, _ = run(mirnas, targets, a.n, a.seed, a.max_tries)
    write(a.out, COLS, per)
    if a.out_rules:
        write(a.out_rules, RULE_COLS, rules)
    if a.out_controls:
        write(a.out_controls, CTL_COLS, controls)
    allrow = per[-1]
    print(f"[null] {len(mirnas)} miRNAs x {a.n} controls; signal/background sites={allrow[13]} "
          f"targets={allrow[14]}", file=sys.stderr)


if __name__ == "__main__":
    main()
