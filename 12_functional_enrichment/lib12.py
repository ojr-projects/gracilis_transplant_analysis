"""Shared functions of stage 12 (statistics, gene sets, input readers). No side effects on import.

The design is fixed in docs/WORK_PLAN.md, "Pre-registered design (2026-12-22)". The constants below
restate it; they are not tuning parameters.
"""
import gzip
import hashlib
import os

import numpy as np
import pandas as pd
from scipy import sparse, stats

CONTRASTS = ["SvC", "OvO", "DvD", "VMvVV", "MVvMM"]
MEDIP_CONTRASTS = ["SvC", "OvO", "DvD"]
MEDIP_ELEMENTS = ["promoter", "exon", "intron", "genebody"]
SOURCES = ["GO", "KEGG", "COG", "Pfam"]
SIZE_BOUNDS = {"GO": (10, 2000), "KEGG": (10, 2000), "COG": (10, 2000), "Pfam": (5, 2000)}
ALPHA = 0.05
INTER_GENE_COR = 0.01
GLOBAL_Z = 2.0          # fixed z of the miRNA-target global statistic (set before any result was computed)
N_NETWORKS = 100


# ---------------------------------------------------------------- files
def digest(path, kind="sha256"):
    h = hashlib.new(kind)
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def write_tsv(df, path):
    """Write a TSV (gzipped if the name ends in .gz, with no timestamp so equal content gives equal bytes)."""
    text = df.to_csv(sep="\t", index=False, na_rep="NA", float_format="%.6g")
    if path.endswith(".gz"):
        with open(path, "wb") as raw, gzip.GzipFile("", "wb", 6, raw, mtime=0) as f:
            f.write(text.encode())
    else:
        with open(path, "w") as f:
            f.write(text)


def read_deseq(path):
    """Stage 11 DESeq2 table indexed by id. `tested` = p-value not NA (stage 11's definition)."""
    d = pd.read_csv(path, sep="\t", index_col="id")
    d["tested"] = d["pvalue"].notna()
    d["sig"] = d["padj"].lt(ALPHA).fillna(False)      # padj is NA after independent filtering: not significant
    return d


def fasta_ids(path):
    with open(path) as f:
        return [ln[1:].split()[0] for ln in f if ln.startswith(">")]


# ---------------------------------------------------------------- multiple testing
def bh(p):
    """Benjamini-Hochberg; NA stays NA and is not counted as a test."""
    p = np.asarray(p, float)
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    if ok.any():
        out[ok] = stats.false_discovery_control(p[ok], method="bh")
    return out


def holm(p):
    p = np.asarray(p, float)
    m, order = len(p), np.argsort(p, kind="stable")
    adj = np.empty(m)
    adj[order] = np.minimum(1, np.maximum.accumulate(p[order] * (m - np.arange(m))))
    return adj


# ---------------------------------------------------------------- calibration against control networks
def empirical_p(real, controls, tail="lower"):
    """(1 + number of controls at least as extreme as the real value) / (1 + number of controls)."""
    c = np.asarray(controls, float)
    n = np.sum(c <= real) if tail == "lower" else np.sum(c >= real)
    return (1 + int(n)) / (1 + len(c))


def z_against(real, controls):
    """z of `real` against control values on the last axis (sd with n - 1). NA where the sd is 0."""
    c = np.asarray(controls, float)
    mean, sd = c.mean(axis=-1), c.std(axis=-1, ddof=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        z = np.where(sd > 0, (np.asarray(real, float) - mean) / np.where(sd > 0, sd, 1), np.nan)
    return z[()], mean, sd                            # [()]: a plain number when `real` is one


def loo_z(controls):
    """z of each control against the other controls (same shape as `controls`, sets x networks)."""
    c = np.asarray(controls, float)
    n = c.shape[-1]
    s, ss = c.sum(-1, keepdims=True), (c ** 2).sum(-1, keepdims=True)
    mean = (s - c) / (n - 1)
    var = (ss - c ** 2 - (n - 1) * mean ** 2) / (n - 2)
    var = np.where(var > 1e-9, var, np.nan)           # integers: a true non-zero variance is >= 1/(n-1)
    return (c - mean) / np.sqrt(var)


# ---------------------------------------------------------------- network statistics
def pressure(mirna_idx, gene_idx, weights, n_genes):
    """Per gene, the sum of its edges' miRNA weights. Genes without an edge score 0."""
    return np.bincount(gene_idx, weights=weights[mirna_idx], minlength=n_genes)


def target_mask(mirna_idx, gene_idx, selected, n_genes):
    """Genes with at least one edge from a selected miRNA."""
    return np.bincount(gene_idx[selected[mirna_idx]], minlength=n_genes) > 0


def spearman(x, y):
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    rx, ry = rx - rx.mean(), ry - ry.mean()
    d = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    return float((rx * ry).sum() / d) if d > 0 else np.nan


def mean_shift(stat, is_target):
    """Mean statistic of targets minus non-targets."""
    if not is_target.any() or is_target.all():
        return np.nan
    return float(stat[is_target].mean() - stat[~is_target].mean())


# ---------------------------------------------------------------- set tests
def direction_label(v):
    """"up" / "down" by sign; "NA" where the statistic is 0 or missing."""
    v = np.asarray(v, float)
    return np.select([v > 0, v < 0], ["up", "down"], "NA")


def camera_pr(stat, member, cor=INTER_GENE_COR, df=None):
    """limma::cameraPR(use.ranks = FALSE), vectorised. member: sets x genes 0/1 sparse matrix over `stat`.

    cor is one value or one per set; df defaults to G - 2 as in cameraPR. Returns t, two-sided p, size.
    """
    stat = np.asarray(stat, float)
    G = len(stat)
    m = np.asarray(member.sum(axis=1)).ravel().astype(float)
    m2 = G - m
    delta = G / m2 * (member @ stat / m - stat.mean())
    pooled = ((G - 1) * stat.var(ddof=1) - delta ** 2 * m * m2 / G) / (G - 2)
    vif = 1 + (m - 1) * cor
    t = delta / np.sqrt(pooled * (vif / m + 1 / m2))
    p = 2 * stats.t.sf(np.abs(t), G - 2 if df is None else df)
    return t, np.minimum(p, 1), m.astype(int)


def ora(member, hits):
    """Hypergeometric upper tail. member: sets x background genes; hits: boolean over the background."""
    hits = np.asarray(hits, bool)
    N, n = len(hits), int(hits.sum())
    m = np.asarray(member.sum(axis=1)).ravel().astype(int)
    k = np.asarray(member @ hits.astype(int)).ravel().astype(int)
    p = np.minimum(stats.hypergeom.sf(k - 1, N, m, n), 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        fold = np.where((n > 0) & (m > 0), (k / max(n, 1)) / (m / N), np.nan)
    return k, m, n, fold, p


# ---------------------------------------------------------------- GO
def parse_obo(path):
    """Return ({term: (name, namespace)}, {term: parents by is_a / part_of}, {alt_id: term}, obsolete ids)."""
    terms, parents, alt, obsolete = {}, {}, {}, set()

    def flush(t):
        if not t.get("id"):
            return
        if t.get("obsolete"):
            obsolete.update([t["id"], *t["alt"]])     # an alternative id of an obsolete term is obsolete too
            return
        terms[t["id"]] = (t["name"], t["ns"])
        parents[t["id"]] = t["parents"]
        for a in t["alt"]:
            alt[a] = t["id"]

    cur, in_term = {}, False
    with open(path) as f:
        for ln in f:
            ln = ln.rstrip("\n")
            if ln.startswith("["):
                flush(cur)
                in_term = ln == "[Term]"
                cur = {"parents": set(), "alt": []}
            elif in_term and ": " in ln:
                k, v = ln.split(": ", 1)
                if k == "id":
                    cur["id"] = v
                elif k == "name":
                    cur["name"] = v
                elif k == "namespace":
                    cur["ns"] = v
                elif k == "alt_id":
                    cur["alt"].append(v)
                elif k == "is_a":
                    cur["parents"].add(v.split(" ")[0])
                elif k == "relationship" and v.startswith("part_of "):
                    cur["parents"].add(v.split(" ")[1])
                elif k == "is_obsolete" and v == "true":
                    cur["obsolete"] = True
    flush(cur)
    return terms, parents, {a: t for a, t in alt.items() if a not in terms}, obsolete


def ancestors(parents):
    """{term: the term itself and everything above it}."""
    memo = {}

    def up(t):
        if t not in memo:
            memo[t] = {t}.union(*(up(p) for p in parents.get(t, ()))) if parents.get(t) else {t}
        return memo[t]

    for t in parents:
        up(t)
    return memo


# ---------------------------------------------------------------- gene sets
class GeneSets:
    """meta: one row per set (source, set_id, set_name, namespace); member: sets x genes 0/1 matrix."""

    def __init__(self, meta, member, genes):
        self.meta, self.member, self.genes = meta.reset_index(drop=True), member.tocsr(), list(genes)

    @classmethod
    def from_pairs(cls, pairs, names, genes):
        """pairs: {source: iterable of (set_id, gene)}; names: {(source, set_id): (name, namespace)}."""
        gi = {g: i for i, g in enumerate(genes)}
        rows, r, c = [], [], []
        for src in SOURCES:
            pp = sorted(set(pairs.get(src, ())))
            ids = sorted({s for s, _ in pp})
            si = {s: len(rows) + i for i, s in enumerate(ids)}
            rows += [(src, s, *names.get((src, s), ("NA", "NA"))) for s in ids]
            r += [si[s] for s, _ in pp]
            c += [gi[g] for _, g in pp]
        meta = pd.DataFrame(rows, columns=["source", "set_id", "set_name", "namespace"])
        m = sparse.csr_matrix((np.ones(len(r), np.int32), (r, c)), shape=(len(rows), len(genes)))
        return cls(meta, m, genes)

    def restrict(self, source, tested):
        """Background = tested genes with at least one annotation from the source; size bounds applied after.

        Returns (meta of the kept sets, kept sets x background matrix, background as indices into genes)."""
        w = np.flatnonzero((self.meta["source"] == source).to_numpy())
        m = self.member[w]
        bg = np.flatnonzero(np.asarray(tested, bool) & (np.asarray(m.sum(axis=0)).ravel() > 0))
        m = m[:, bg]
        size = np.asarray(m.sum(axis=1)).ravel()
        lo, hi = SIZE_BOUNDS[source]
        keep = (size >= lo) & (size <= hi)
        meta = self.meta.iloc[w[keep]].reset_index(drop=True)
        meta["set_size"], meta["background_size"] = size[keep].astype(int), len(bg)
        return meta, m[keep], bg

    def save(self, d):
        self.meta.to_csv(os.path.join(d, "sets.meta.tsv"), sep="\t", index=False)
        sparse.save_npz(os.path.join(d, "sets.member.npz"), self.member)
        with open(os.path.join(d, "sets.genes.txt"), "w") as f:
            f.write("\n".join(self.genes) + "\n")

    @classmethod
    def load(cls, d):
        with open(os.path.join(d, "sets.genes.txt")) as f:
            genes = f.read().split()
        return cls(pd.read_csv(os.path.join(d, "sets.meta.tsv"), sep="\t", keep_default_na=False),
                   sparse.load_npz(os.path.join(d, "sets.member.npz")), genes)
