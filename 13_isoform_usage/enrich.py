#!/usr/bin/env python3
"""Functional tests of the DTU genes and their overlap with differential expression.

    enrich.py --repo REPO --outdir DIR       (reads _genes.tsv, gene_covariates.tsv, dtu_transcripts.tsv and calibration_summary.tsv written there by dtu.R)

The design is fixed in docs/WORK_PLAN.md, stage 13, part B. Over-representation, BH, Holm and the gene-set class are
stage 12's functions, imported and not copied.
"""
import argparse
import os
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import sparse, stats

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../12_functional_enrichment"))
from build_gene_sets import read_eggnog  # noqa: E402
from lib12 import ALPHA, CONTRASTS, SOURCES, GeneSets, bh, holm, ora, read_deseq, write_tsv  # noqa: E402

SPLICING = [("GO", "GO:0008380"), ("GO", "GO:0006397"), ("GO", "GO:0005681"), ("KEGG", "map03040")]


def load_sets(path, genes):
    """Stage 12's sets as a GeneSets over `genes` (the genes tested for DTU)."""
    d = pd.read_csv(path, sep="\t", keep_default_na=False)
    gi = {g: i for i, g in enumerate(genes)}
    r, c = [], []
    for i, s in enumerate(d["genes"]):
        k = [gi[g] for g in s.split(",") if g in gi]
        r += [i] * len(k)
        c += k
    m = sparse.csr_matrix((np.ones(len(r), np.int32), (r, c)), shape=(len(d), len(genes)))
    return GeneSets(d[["source", "set_id", "set_name", "namespace"]], m, genes)


def splicing_masks(gs):
    """{name: boolean over genes} for the union and each of the four registered sets."""
    out = {}
    for src, sid in SPLICING:
        w = np.flatnonzero((gs.meta["source"] == src) & (gs.meta["set_id"] == sid))
        if len(w) != 1:
            sys.exit(f"registered set {src} {sid} not found once in the gene sets")
        out[sid] = np.asarray(gs.member[w[0]].todense()).ravel() > 0
    return {"splicing_union": np.any(list(out.values()), axis=0), **out}


def annotated(gs, sources):
    w = gs.meta["source"].isin(sources).to_numpy()
    return np.asarray(gs.member[np.flatnonzero(w)].sum(axis=0)).ravel() > 0


def tested_for(t):
    """{gene list: (hits, genes tested)}. A gene without a value in the list's own test column was not tested by it."""
    cols = {"primary": "padj", "empirical_null": "padj_empirical_null", "dexseq": "qvalue_dexseq"}
    return {k: (t[c].lt(ALPHA).fillna(False).to_numpy(bool), t[c].notna().to_numpy()) for k, c in cols.items()}


def hyper(in_set, hits, bg):
    """One set against one background: overlap, set size, hits, background, fold, odds ratio, one-sided p."""
    s, h = in_set[bg], hits[bg]
    k, m, n, N = int((s & h).sum()), int(s.sum()), int(h.sum()), int(bg.sum())
    p = float(ora(sparse.csr_matrix(s.astype(np.int32)[None, :]), h)[4][0]) if n else 1.0
    fold = (k / n) / (m / N) if n and m else np.nan
    b, c, d = m - k, n - k, N - m - n + k
    return dict(dtu_in_set=k, set_size=m, dtu_genes=n, background=N, expected=m * n / N if N else np.nan, fold=fold,
                odds_ratio=(k * d / (b * c)) if b * c else np.nan, pvalue=p)


def adjusted(in_set, hits, bg, cov):
    """Logistic regression of DTU on membership and the covariates: odds ratio and one-sided Wald p (NaN if not estimable)."""
    s, h = in_set[bg].astype(float), hits[bg].astype(float)
    if h.sum() < 10 or (s * h).sum() == 0 or (s * h).sum() == s.sum():
        return np.nan, np.nan
    x = np.log2(cov.loc[bg, ["n_tested", "mean_gene_count", "median_transcript_length"]].to_numpy(float))
    x = (x - x.mean(0)) / np.where(x.std(0) > 0, x.std(0), 1)
    try:
        f = sm.Logit(h, np.column_stack([np.ones(len(h)), s, x])).fit(disp=0)
    except np.linalg.LinAlgError:
        return np.nan, np.nan
    if not f.mle_retvals["converged"]:
        return np.nan, np.nan
    return float(np.exp(f.params[1])), float(stats.norm.sf(f.params[1] / f.bse[1]))


def main(repo, outdir):
    g = pd.read_csv(os.path.join(outdir, "_genes.tsv"), sep="\t")
    cov = pd.read_csv(os.path.join(outdir, "gene_covariates.tsv"), sep="\t")
    genes = cov["gene_id"].tolist()
    gs = load_sets(os.path.join(repo, "12_functional_enrichment/results/gene_sets.tsv.gz"), genes)
    masks = splicing_masks(gs)
    ann = annotated(gs, ["GO", "KEGG"])
    bgs = {"tested_annotated": ann, "tested_all": np.ones(len(genes), bool)}
    egg = pd.DataFrame(read_eggnog(os.path.join(repo, "03_functional_annotation/results/AgraG.emapper.annotations.gz")))
    egg = egg.set_index("#query")[["Preferred_name", "Description"]].replace("-", "NA")

    hyp, scan, de_rows, tables, not_de = [], [], [], [], {}
    for c in CONTRASTS:
        t = g[g["contrast"] == c].set_index("gene_id").reindex(genes)
        lists = tested_for(t)
        for ln, (hits, dtu_tested) in lists.items():
            for bn, bg in bgs.items():
                bg = bg & dtu_tested
                for sn, s in masks.items():
                    main_test = ln == "primary" and bn == "tested_annotated" and sn == "splicing_union"
                    row = dict(contrast=c, gene_list=ln, background_def=bn, gene_set=sn,
                               role="pre-registered" if main_test else "beside", **hyper(s, hits, bg))
                    row["adjusted_odds_ratio"], row["adjusted_pvalue"] = adjusted(s, hits, bg, cov)
                    p = t["pvalue"].to_numpy(float)
                    a, b = p[bg & s & ~np.isnan(p)], p[bg & ~s & ~np.isnan(p)]
                    row["ranksum_pvalue"] = (float(stats.mannwhitneyu(a, b, alternative="less").pvalue)
                                             if ln == "primary" and len(a) and len(b) else np.nan)
                    hyp.append(row)
        for src in SOURCES:
            meta, m, bg = gs.restrict(src, t["pvalue"].notna().to_numpy())
            h = lists["primary"][0][bg]
            k, _, n, fold, p = ora(m, h)
            meta = meta.assign(contrast=c, dtu_genes=n, overlap=k, fold=fold, pvalue=p, padj=bh(p))
            meta["genes"] = [",".join(np.asarray(genes)[bg[m[i].indices[h[m[i].indices]]]]) or "NA" for i in range(m.shape[0])]
            scan.append(meta.sort_values("pvalue", kind="stable"))
        d = read_deseq(os.path.join(repo, f"11_contrasts/results/rna_{c}.tsv")).reindex(genes)
        tested = d["tested"].fillna(False).astype(bool).to_numpy()
        de = d["sig"].fillna(False).astype(bool).to_numpy()
        for ln in ("primary", "dexseq"):
            hits, dtu_tested = lists[ln]
            both = tested & dtu_tested
            x, y = hits[both], de[both]
            tab = [[int((x & y).sum()), int((x & ~y).sum())], [int((~x & y).sum()), int((~x & ~y).sum())]]
            f = stats.fisher_exact(tab)
            de_rows.append(dict(contrast=c, gene_list=ln, genes_tested_in_both=int(both.sum()), dtu=int(x.sum()), de=int(y.sum()),
                                both=tab[0][0], expected=x.sum() * y.sum() / both.sum(),
                                odds_ratio=f[0], pvalue=f[1]))
        not_de[c] = int((lists["primary"][0] & tested & ~de).sum())       # genes untested in stage 11 are neither DE nor "not DE"
        t = t.reset_index()
        t["log2FC_expression"], t["padj_expression"] = d["log2FC"].to_numpy(), d["padj"].to_numpy()
        t["splicing_set"] = masks["splicing_union"].astype(int)
        t["name"] = egg["Preferred_name"].reindex(genes).fillna("NA").to_numpy()
        t["description"] = egg["Description"].reindex(genes).fillna("NA").to_numpy()
        front = ["contrast", "gene_id", "name"]
        tables.append(t[front + [x for x in t.columns if x not in front]])

    hyp = pd.DataFrame(hyp)
    main_rows = hyp["role"] == "pre-registered"
    hyp.loc[main_rows, "p_holm"] = holm(hyp.loc[main_rows, "pvalue"])
    hyp.loc[main_rows, "holds"] = (hyp.loc[main_rows, "p_holm"] < ALPHA).map({True: "yes", False: "no"})
    hyp.loc[main_rows, "robust_to_adjustment"] = [
        "NA" if h == "no" else ("yes" if p < ALPHA else "no") for h, p in zip(hyp.loc[main_rows, "holds"], hyp.loc[main_rows, "adjusted_pvalue"])]
    hyp = pd.concat([hyp[main_rows], hyp[~main_rows]])
    write_tsv(hyp, os.path.join(outdir, "splicing_hypothesis.tsv"))
    scan = pd.concat(scan)
    front = ["contrast", "source", "set_id", "set_name", "namespace", "set_size", "background_size", "dtu_genes", "overlap"]
    write_tsv(scan[front + ["fold", "pvalue", "padj", "genes"]], os.path.join(outdir, "enrichment_scan_exploratory.tsv.gz"))
    write_tsv(pd.DataFrame(de_rows), os.path.join(outdir, "overlap_with_expression.tsv"))
    allg = pd.concat(tables)
    write_tsv(allg, os.path.join(outdir, "dtu_genes.tsv.gz"))
    tx = pd.read_csv(os.path.join(outdir, "dtu_transcripts.tsv"), sep="\t")
    write_tsv(tx, os.path.join(outdir, "dtu_transcripts.tsv.gz"))
    os.remove(os.path.join(outdir, "dtu_transcripts.tsv"))
    cal = pd.read_csv(os.path.join(outdir, "calibration_summary.tsv"), sep="\t").set_index("contrast")
    rows = []
    for c in CONTRASTS:
        t, x = allg[allg["contrast"] == c], tx[tx["contrast"] == c]
        hit = t[t["dtu"] == 1]
        rows.append(dict(contrast=c, genes_tested=int(t["pvalue"].notna().sum()), transcripts_tested=int(x["pvalue"].notna().sum()),
                         dtu_genes=len(hit), dtu_genes_delta_ge_0_1=int((hit["max_abs_delta_usage"] >= 0.1).sum()),
                         dtu_transcripts=int(x["dtu_transcript"].sum()), dtu_genes_not_de=not_de[c],
                         dtu_genes_empirical_null=int(t["padj_empirical_null"].lt(ALPHA).sum()), dexseq_genes=int(t["qvalue_dexseq"].lt(ALPHA).sum()),
                         primary_and_dexseq=int((hit["qvalue_dexseq"] < ALPHA).sum()), supported=int(cal.loc[c, "supported"])))
    write_tsv(pd.DataFrame(rows), os.path.join(outdir, "summary.tsv"))


if __name__ == "__main__":
    warnings.filterwarnings("ignore", message=".*Perfect separation.*")
    a = argparse.ArgumentParser()
    a.add_argument("--repo", required=True)
    a.add_argument("--outdir", required=True)
    o = a.parse_args()
    main(o.repo, o.outdir)
