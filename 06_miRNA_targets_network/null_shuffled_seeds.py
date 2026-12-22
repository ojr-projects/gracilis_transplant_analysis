#!/usr/bin/env python3
"""Control-seed null for canonical 3'UTR site and target counts.

Two methods (--null-method; the method is written into every output):

seedperm (default, primary since 2026-12-21): composition-matched seed null. Each control
  seed is a distinct permutation of the real seed (nt 2-8), so it has exactly the real seed's
  base composition; it also keeps the real seed's number of CpG dinucleotides whenever at
  least N such permutations exist. Otherwise every CpG-matched permutation is used and the
  rest are filled with the permutations closest in CpG count ('cpg_relaxed' = 1). A
  permutation equal to the seed of ANY real curated miRNA (the real seed included) is never
  used. Low-complexity seeds have few distinct permutations: all usable ones are taken, up to
  N, and never duplicated, so such a miRNA has fewer than N controls (recorded as null_n,
  with the number possible in null_n_possible). Only nt 2-8 change: a site's type depends on
  the target base opposite nt 1 (A1) and on nt 2-8 only, so nothing else needs shuffling and
  counting is the real scan's. The control sequence is the real mature with nt 2-8 replaced.
dinuc (the earlier method): N shuffles of the whole mature sequence preserving its
  dinucleotide composition (Altschul-Erickson Euler-path shuffle; first and last nucleotide
  kept). A control is rejected if its seed equals the seed of any real curated miRNA; after
  --max-tries rejections it falls back to a mononucleotide shuffle (same rule), and is dropped
  if that also fails. Control seeds then differ in composition from the real seed, and the
  control target counts are very spread out (sd about half the mean).

The RNG is seeded per miRNA from (--seed, method, miRNA id), so results do not depend on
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
                  sites, targets, per-type sites and per-rule targets).
  --out-rules     network-level null per rule: null network k = control k of every miRNA;
                  mean/sd over k of edges, mean miRNAs with >=1 target and mean genes (union),
                  next to the real network's numbers. A miRNA with n < N controls (n >= 1)
                  takes control ((k-1) mod n) + 1 in network k, so every null network holds
                  every miRNA that has controls (its expected contribution is unbiased).
  --subset/--out-rules-subset  the same network-level table restricted to the miRNA ids
                  in --subset (one per line), e.g. the expressed mature-arm working network.
  --out-control-networks  .tsv.gz: the --subset null networks under the 8mer rule written
                  as one long edge table (column 'network' = k; built with the same
                  ((k-1) mod n)+1 rule; columns NET_COLS; rows sorted by network, mirna,
                  gene_id); --out-control-network-counts gets the edges, miRNAs and genes
                  per network. The run fails unless each network's edge count equals the
                  8mer null count for k in --out-rules-subset's computation. These are the control networks stage 12
                  uses; nothing downstream rebuilds them.
"""
import argparse
import functools
import gzip
import io
import itertools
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


def cpg(s):
    return s.count("CG")


@functools.lru_cache(maxsize=None)
def _perms_sorted(letters):
    return tuple(sorted(set("".join(p) for p in itertools.permutations(letters))))


def seed_permutations(s):
    """All distinct permutations of s, sorted (deterministic)."""
    return _perms_sorted("".join(sorted(s)))


def make_seedperm_controls(mid, seq, n, real_seeds, base_seed):
    """Composition-matched controls: (controls, info).

    controls: list of (method, control mature sequence), method 'seedperm' (same CpG count as
    the real seed) or 'seedperm_cpg_relaxed'. info: n_possible (usable distinct permutations),
    n_cpg_possible (of those, CpG-matched), cpg_relaxed (0/1). Never contains duplicates, the
    real seed or any real curated seed."""
    rs = seedlib.seed(seq)
    pool = [p for p in seed_permutations(rs) if p != rs and p not in real_seeds]
    target = cpg(rs)
    matched = [p for p in pool if cpg(p) == target]
    rng = random.Random(f"{base_seed}:seedperm:{mid}")
    if len(matched) >= n:
        chosen = rng.sample(matched, n)
    else:
        rest = [p for p in pool if cpg(p) != target]
        rng.shuffle(rest)
        rest.sort(key=lambda p: abs(cpg(p) - target))  # stable: random order within a CpG distance
        chosen = matched + rest[:n - len(matched)]
        rng.shuffle(chosen)
    ctl = [("seedperm" if cpg(p) == target else "seedperm_cpg_relaxed", seq[0] + p + seq[8:])
           for p in chosen]
    info = {"n_possible": len(pool), "n_cpg_possible": len(matched),
            "cpg_relaxed": int(any(m != "seedperm" for m, _ in ctl))}
    return ctl, info


METHODS = ("seedperm", "dinuc")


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

    def edges_8mer(self, mseq):
        """The 8mer-rule edges of a seed, with canonical site counts per type:
        {gene index: (n_8mer, n_7mer_m8, n_7mer_A1)} for every gene with >= 1 8mer site. Same
        windows as profile(), so the keys are exactly profile(mseq)[1]['8mer']."""
        cnt = {t: Counter() for t in seedlib.CANONICAL}
        for t, arr in self.windows(mseq):
            if t in cnt:
                cnt[t].update(arr)
        c8, c7m, c7a = cnt["8mer"], cnt["7mer-m8"], cnt["7mer-A1"]
        return {g: (n, c7m[g], c7a[g]) for g, n in c8.items()}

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


def p_upper(real, null):
    """Empirical one-sided p: (1 + #controls >= real) / (1 + n)."""
    return round((1 + sum(1 for x in null if x >= real)) / (1 + len(null)), 4) if null else "NA"


class _Net:
    """Real network and N null networks (per rule) for one set of miRNAs."""

    def __init__(self, n):
        self.null = {r: [[0, 0, set()] for _ in range(n)] for r in RULES}  # edges, mirnas, genes
        self.real = {r: [0, 0, set()] for r in RULES}

    def add(self, sets, csets):
        """sets: real target sets per rule; csets: per-control sets (may be shorter than N)."""
        for r in RULES:
            if sets[r]:
                x = self.real[r]
                x[0] += len(sets[r])
                x[1] += 1
                x[2] |= sets[r]
        if not csets:
            return
        for r in RULES:
            for k, nk in enumerate(self.null[r]):
                s = csets[k % len(csets)][r]
                if s:
                    nk[0] += len(s)
                    nk[1] += 1
                    nk[2] |= s

    def rows(self, method):
        out = []
        for r in RULES:
            ks = self.null[r]
            e = [x[0] for x in ks]
            out.append([r, self.real[r][0], self.real[r][1], len(self.real[r][2]), _r(_mean(e)), _r(_sd(e)),
                        _r(_mean([x[1] for x in ks])), _r(_mean([len(x[2]) for x in ks])), len(ks),
                        ratio(self.real[r][0], _mean(e)), method])
        return out


NET_COLS = ["network", "mirna", "gene_id", "n_sites", "site_types", "utr3_source", "n_8mer", "n_7mer_m8",
            "n_7mer_A1", "utr3_length", "control"]
NET_COUNT_COLS = ["network", "edges", "mirnas", "genes", "null_edges", "null_method"]


class ControlNetworks:
    """The --subset null networks under the 8mer rule (the working network's rule), as edge
    tables: network k = for every subset miRNA with n >= 1 controls, the 8mer-rule edges of its
    control ((k-1) mod n)+1, the same control _Net.add uses. Rows carry the real miRNA id the
    control stands in for, and the working edge table's columns that apply to a control
    (no miRanda columns); 'network' = k, 'control' = the control number in --out-controls."""

    def __init__(self, n, idx, targets):
        self.n, self.idx = n, idx
        self.blocks = [[] for _ in range(n)]  # per network: (mirna, [line prefixes])
        self.src, self.ulen = {}, {}
        for name, src, seq in targets:  # as build_network: max length over a gene's records
            self.src.setdefault(name, src)
            self.ulen[name] = max(self.ulen.get(name, 0), len(seq))

    def add(self, mid, ctl_seqs):
        if not ctl_seqs:
            return
        per_ctl = []
        for cs in ctl_seqs:
            lines = []
            for g, (a, b, c) in self.idx.edges_8mer(cs).items():
                gene = self.idx.genes[g]
                types = ",".join(t for t, x in (("8mer", a), ("7mer-m8", b), ("7mer-A1", c)) if x)
                lines.append((gene, f"{mid}\t{gene}\t{a + b + c}\t{types}\t{self.src[gene]}\t{a}\t{b}\t{c}\t{self.ulen[gene]}"))
            lines.sort()
            per_ctl.append([x for _, x in lines])
        for k in range(self.n):
            j = k % len(per_ctl)
            self.blocks[k].append((mid, j + 1, per_ctl[j]))

    def write(self, path, counts_path, method):
        """All networks in one gzipped long table (columns NET_COLS, rows sorted by network,
        mirna, gene_id; gzip mtime 0, so identical inputs give identical bytes) and the edge
        counts per network (NET_COUNT_COLS). Fails, writing neither file, unless every network's
        edge count equals null_edges[k], the count the network-level null (_Net) computed for it
        (set by run() as self.null_edges)."""
        null_edges = self.null_edges
        counts = []
        try:
            with open(path + ".tmp", "wb") as raw, \
                    gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
                fh = io.TextIOWrapper(gz, encoding="ascii", newline="\n")
                fh.write("\t".join(NET_COLS) + "\n")
                for k, blocks in enumerate(self.blocks, 1):
                    e, genes, mirnas = 0, set(), 0
                    for mid, j, lines in sorted(blocks, key=lambda b: b[0]):
                        head, tail = f"{k}\t", f"\t{j}\n"
                        for ln in lines:
                            fh.write(head + ln + tail)
                        if lines:
                            mirnas += 1
                            genes.update(ln.split("\t", 2)[1] for ln in lines)
                        e += len(lines)
                    if e != null_edges[k - 1]:
                        raise SystemExit(f"control network {k}: {e} edges written, null counted {null_edges[k - 1]}")
                    counts.append([k, e, mirnas, len(genes), null_edges[k - 1], method])
                fh.flush()
                fh.detach()
        except BaseException:
            if os.path.exists(path + ".tmp"):
                os.remove(path + ".tmp")
            raise
        os.replace(path + ".tmp", path)
        write(counts_path, NET_COUNT_COLS, counts)
        return counts


def run(mirnas, targets, n_controls, base_seed, max_tries=50, method="seedperm", subset=None,
        control_networks=False):
    """Returns (per-miRNA rows + ALL row, control rows, rule rows, index[, subset rule rows]).

    Null network k = control k of every miRNA; its edges, miRNAs with >=1 target and genes
    (union) are computed per rule and averaged over k. A miRNA with 1 <= n < N controls takes
    control ((k-1) mod n)+1 in network k; one with no controls (every candidate is a real seed)
    is left out of the null networks but stays in the real network numbers (the count of such
    miRNAs is printed). With subset (set of ids) a second rule table for those miRNAs only is
    returned as a fifth element; with control_networks (needs subset) a ControlNetworks
    holding the subset's 8mer-rule null networks as edge tables is returned as a sixth."""
    if method not in METHODS:
        raise ValueError(f"unknown null method {method}")
    idx = UTRIndex(targets)
    real_seeds = {seedlib.seed(s) for _, s in mirnas}
    per, controls = [], []
    net = _Net(n_controls)
    sub = _Net(n_controls) if subset is not None else None
    if control_networks and subset is None:
        raise ValueError("control_networks needs subset")
    cn = ControlNetworks(n_controls, idx, targets) if control_networks else None
    tot = Counter()
    for mid, seq in mirnas:
        c, sets = idx.profile(seq)
        rs = sum(c[t] for t in seedlib.CANONICAL)
        rt = {r: len(sets[r]) for r in RULES}
        if method == "seedperm":
            ctl, info = make_seedperm_controls(mid, seq, n_controls, real_seeds, base_seed)
        else:
            ctl = make_controls(mid, seq, n_controls, real_seeds, base_seed, max_tries)
            info = {"n_possible": "NA", "n_cpg_possible": "NA", "cpg_relaxed": "NA"}
        ns, nt = [], {r: [] for r in RULES}
        ntype = {t: [] for t in seedlib.CANONICAL}
        csets = []
        for k, (cmethod, cs) in enumerate(ctl, 1):
            cc, cset = idx.profile(cs)
            csets.append(cset)
            s_ = sum(cc[t] for t in seedlib.CANONICAL)
            ns.append(s_)
            for t in seedlib.CANONICAL:
                ntype[t].append(cc[t])
            for r in RULES:
                nt[r].append(len(cset[r]))
            controls.append([mid, k, cmethod, cs, seedlib.seed(cs), s_, len(cset["all_canonical"]),
                             cc["8mer"], cc["7mer-m8"], cc["7mer-A1"],
                             len(cset["8mer"]), len(cset["ge2_sites"]), len(cset["evidence_utr"])])
        net.add(sets, csets)
        if sub is not None and mid in subset:
            sub.add(sets, csets)
            if cn is not None:
                cn.add(mid, [cs for _, cs in ctl])
        n = len(ctl)
        ms, mt = _mean(ns), _mean(nt["all_canonical"])
        row = [mid, seedlib.seed(seq), c["8mer"], c["7mer-m8"], c["7mer-A1"], rs, rt["all_canonical"], n,
               sum(1 for m, _ in ctl if m == "dinuc"), _r(ms), _r(_sd(ns)),
               _r(mt), _r(_sd(nt["all_canonical"])), ratio(rs, ms), ratio(rt["all_canonical"], mt),
               p_upper(rt["all_canonical"], nt["all_canonical"])]
        row += [_r(_mean(ntype[t])) for t in seedlib.CANONICAL]
        for r in RULES[1:]:
            row += [rt[r], _r(_mean(nt[r]))]
        row += [_r(_sd(nt["8mer"])), p_upper(rt["8mer"], nt["8mer"]), method, cpg(seedlib.seed(seq)),
                info["n_possible"], info["n_cpg_possible"], info["cpg_relaxed"]]
        per.append(row)
        if n:  # ALL sums only over miRNAs that have controls, for every column
            tot.update({"8mer": c["8mer"], "7mer-m8": c["7mer-m8"], "7mer-A1": c["7mer-A1"],
                        "real_s": rs, "null_s": ms, "n": n, "dinuc": row[8]})
            for r in RULES:
                tot["real_t:" + r] += rt[r]
                tot["null_t:" + r] += _mean(nt[r])
            for t in seedlib.CANONICAL:
                tot["null_type:" + t] += _mean(ntype[t])
        else:
            tot["no_controls"] += 1
    allrow = ["ALL", "NA", tot["8mer"], tot["7mer-m8"], tot["7mer-A1"], int(tot["real_s"]),
              int(tot["real_t:all_canonical"]), tot["n"], tot["dinuc"], _r(tot["null_s"]), "NA",
              _r(tot["null_t:all_canonical"]), "NA", ratio(tot["real_s"], tot["null_s"]),
              ratio(tot["real_t:all_canonical"], tot["null_t:all_canonical"]), "NA"]
    allrow += [_r(tot["null_type:" + t]) for t in seedlib.CANONICAL]
    for r in RULES[1:]:
        allrow += [int(tot["real_t:" + r]), _r(tot["null_t:" + r])]
    allrow += ["NA", "NA", method, "NA", "NA", "NA", sum(1 for x in per if x[-1] == 1)]
    per.append(allrow)
    if tot["no_controls"]:
        print(f"[null] {tot['no_controls']} miRNAs have no usable control", file=sys.stderr)
    out = (per, controls, net.rows(method), idx)
    if sub is None:
        return out
    if cn is None:
        return out + (sub.rows(method),)
    cn.null_edges = [x[0] for x in sub.null["8mer"]]
    return out + (sub.rows(method), cn)


def ratio(a, b):
    return round(a / b, 4) if b else "NA"


COLS = ["mirna", "seed", "real_8mer", "real_7mer_m8", "real_7mer_A1", "real_sites", "real_targets",
        "null_n", "null_n_dinuc", "null_mean_sites", "null_sd_sites", "null_mean_targets",
        "null_sd_targets", "sites_ratio", "targets_ratio", "p_targets",
        "null_mean_8mer", "null_mean_7mer_m8", "null_mean_7mer_A1",
        "real_targets_8mer", "null_mean_targets_8mer", "real_targets_ge2_sites", "null_mean_targets_ge2_sites",
        "real_targets_evidence_utr", "null_mean_targets_evidence_utr",
        "null_sd_targets_8mer", "p_targets_8mer", "null_method", "seed_cpg",
        "null_n_possible", "null_n_cpg_possible", "cpg_relaxed"]
CTL_COLS = ["mirna", "control", "method", "sequence", "seed", "sites", "targets",
            "n_8mer", "n_7mer_m8", "n_7mer_A1", "targets_8mer", "targets_ge2_sites", "targets_evidence_utr"]
RULE_COLS = ["rule", "real_edges", "real_mirnas", "real_genes", "null_edges_mean", "null_edges_sd",
             "null_mirnas_mean", "null_genes_mean", "null_networks", "edges_ratio", "null_method"]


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
    ap.add_argument("--null-method", choices=METHODS, default="seedperm",
                    help="seedperm: permutations of the real seed (composition- and, where possible, "
                         "CpG-matched; default). dinuc: dinucleotide shuffle of the whole mature (earlier method)")
    ap.add_argument("--max-tries", type=int, default=50, help="dinuc method only")
    ap.add_argument("--utr3-source", choices=["all", "evidence"], default="all",
                    help="restrict UTRs by utr3_source (match the network you compare with)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-controls")
    ap.add_argument("--out-rules", help="network-level null per edge rule (for build_network --null-rules)")
    ap.add_argument("--subset", help="miRNA ids, one per line: also write the network-level null for them")
    ap.add_argument("--out-rules-subset", help="network-level null per rule for --subset")
    ap.add_argument("--out-control-networks",
                    help=".tsv.gz: the --subset null networks under the 8mer rule as one long edge table "
                         "(needs --subset and --out-control-network-counts)")
    ap.add_argument("--out-control-network-counts", help="edges, miRNAs and genes per control network")
    a = ap.parse_args(argv)
    if bool(a.subset) != bool(a.out_rules_subset):
        ap.error("--subset and --out-rules-subset go together")
    if a.out_control_networks and not (a.subset and a.out_control_network_counts):
        ap.error("--out-control-networks needs --subset and --out-control-network-counts")
    targets = seedlib.load_targets(a.utr3)
    if a.utr3_source == "evidence":
        targets = [t for t in targets if t[1] == "evidence"]
    mirnas = seedlib.load_mirnas(a.mirnas)
    subset = None
    if a.subset:
        with open(a.subset) as fh:
            subset = {x.strip() for x in fh if x.strip()}
        unknown = subset - {m for m, _ in mirnas}
        if unknown:
            raise SystemExit(f"--subset has {len(unknown)} ids not in --mirnas, e.g. {sorted(unknown)[:3]}")
    res = run(mirnas, targets, a.n, a.seed, a.max_tries, a.null_method, subset,
              control_networks=bool(a.out_control_networks))
    per, controls, rules = res[:3]
    write(a.out, COLS, per)
    if a.out_rules:
        write(a.out_rules, RULE_COLS, rules)
    if a.out_rules_subset:
        write(a.out_rules_subset, RULE_COLS, res[4])
    if a.out_controls:
        write(a.out_controls, CTL_COLS, controls)
    if a.out_control_networks:
        cnt = res[5].write(a.out_control_networks, a.out_control_network_counts, a.null_method)
        e = [r[1] for r in cnt]
        print(f"[null] control networks: {len(e)} written to {a.out_control_networks}, edges per network "
              f"min {min(e)} mean {_r(_mean(e))} max {max(e)}; each equals the null count", file=sys.stderr)
    allrow = per[-1]
    short = sum(1 for r in per[:-1] if r[7] < a.n)
    print(f"[null] method {a.null_method}: {len(mirnas)} miRNAs x {a.n} controls ({short} with fewer, "
          f"{allrow[-1]} CpG-relaxed); signal/background sites={allrow[13]} targets={allrow[14]}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
