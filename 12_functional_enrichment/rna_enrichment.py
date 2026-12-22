#!/usr/bin/env python3
"""RNA-seq enrichment (part B). Two steps around enrich_rna.R:

    rna_enrichment.py prepare --s11 DIR --work DIR        # filtered sets and statistics per contrast x source
    rna_enrichment.py finish  --s11 DIR --work DIR --outdir DIR

finish: CAMERA pre-ranked on the DESeq2 Wald statistic (primary, inter-gene correlation 0.01), CAMERA with the
correlation estimated per set, GSEA (from fgsea), over-representation on the padj < 0.05 lists, and the
comparison of the methods. Benjamini-Hochberg is within contrast x source x tested direction: the two-sided
tests are one family, over-representation has three (up, down, both).
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy import stats

from lib12 import CONTRASTS, SOURCES, GeneSets, bh, camera_pr, direction_label, ora, read_deseq, write_tsv


def blocks(gs, s11):
    for c in CONTRASTS:
        d = read_deseq(os.path.join(s11, f"rna_{c}.tsv")).reindex(gs.genes)
        for src in SOURCES:
            meta, member, bg = gs.restrict(src, d["tested"].eq(True).to_numpy())
            yield c, src, meta, member, d.iloc[bg]


def prepare(o):
    gs = GeneSets.load(o.work)
    for c, src, meta, member, d in blocks(gs, o.s11):
        d["stat"].rename_axis("id").to_csv(os.path.join(o.work, f"{c}.{src}.stat.tsv"), sep="\t")
        r, g = member.nonzero()
        pd.DataFrame({"set_id": meta["set_id"].to_numpy()[r], "id": d.index.to_numpy()[g]}).to_csv(
            os.path.join(o.work, f"{c}.{src}.members.tsv"), sep="\t", index=False)


def agree(a, b):
    """Agreement of two methods given (signed statistic, significance) per set, in the same set order."""
    (sa, ha), (sb, hb) = a, b
    ok = ~(np.isnan(sa) | np.isnan(sb))
    both = ha & hb
    varied = ok.sum() > 2 and np.ptp(sa[ok]) > 0 and np.ptp(sb[ok]) > 0
    return dict(sets=len(sa), sig_a=int(ha.sum()), sig_b=int(hb.sum()), sig_both=int(both.sum()),
                sig_both_same_direction=int((both & (np.sign(sa) == np.sign(sb))).sum()),
                jaccard=both.sum() / (ha | hb).sum() if (ha | hb).any() else np.nan,
                spearman_statistic=stats.spearmanr(sa[ok], sb[ok])[0] if varied else np.nan)


def finish(o):
    gs = GeneSets.load(o.work)
    out = {k: [] for k in ("camera", "camera_estimated_cor", "gsea", "ora")}
    comp, dfs = [], set()
    for c, src, meta, member, d in blocks(gs, o.s11):
        r = pd.read_csv(os.path.join(o.work, f"{c}.{src}.r.tsv"), sep="\t").set_index("set_id").reindex(meta["set_id"])
        assert r["size"].to_numpy().tolist() == meta["set_size"].tolist(), "R and Python disagree on the sets"
        base = meta.copy()
        base.insert(0, "contrast", c)
        base.insert(0, "data_type", "rna")
        stat = d["stat"].to_numpy(float)

        def table(tested, direction, statistic, p, method, **extra):
            x = base.copy()
            x["tested_direction"], x["direction"], x["statistic"] = tested, direction, statistic
            for k, v in extra.items():
                x[k] = v
            x["pvalue"], x["padj"], x["method"] = p, bh(p), method
            return x

        t, p, _ = camera_pr(stat, member)
        cam = table("two_sided", direction_label(t), t, p, "camera_pr_cor0.01")
        # as limma::camera with inter.gene.cor = NA: negative correlations set to 0, residual degrees of freedom
        cor = r["correlation"].to_numpy(float)
        df, = r["df_residual"].unique()                   # of the contrast's stage 11 design, written by enrich_rna.R
        dfs.add(int(df))
        te, pe, _ = camera_pr(stat, member, np.maximum(cor, 0), min(int(df), len(stat) - 2))
        est = table("two_sided", direction_label(te), te, pe, "camera_estimated_cor", inter_gene_cor=cor)
        nes, pg = r["NES"].to_numpy(float), r["pval"].to_numpy(float)
        es = r["ES"].to_numpy(float)
        gsea = table("two_sided", direction_label(es), nes, pg, "gsea_preranked_fgsea", enrichment_score=es)
        lists = {"up": (d["sig"] & (d["stat"] > 0)), "down": (d["sig"] & (d["stat"] < 0)), "both": d["sig"]}
        o_t = {}
        for k, h in lists.items():
            ov, _, n, fold, po = ora(member, h.eq(True).to_numpy())
            o_t[k] = table(k, k, fold, po, "ora_hypergeometric", overlap=ov, list_size=n)
        out["camera"].append(cam)
        out["camera_estimated_cor"].append(est)
        out["gsea"].append(gsea)
        out["ora"] += list(o_t.values())

        # one signed value per set from the two one-sided tests: the smaller p decides the sign (up on a tie)
        up, dn = o_t["up"]["pvalue"].to_numpy(), o_t["down"]["pvalue"].to_numpy()
        signed = np.where(up <= dn, -np.log10(np.maximum(up, 1e-300)), np.log10(np.maximum(dn, 1e-300)))
        m = {"camera": (t, (cam["padj"] < 0.05).to_numpy()), "camera_estimated_cor": (te, (est["padj"] < 0.05).to_numpy()),
             "gsea": (nes, (gsea["padj"] < 0.05).to_numpy()),
             "ora_up_or_down": (signed, ((o_t["up"]["padj"] < 0.05) | (o_t["down"]["padj"] < 0.05)).to_numpy())}
        for a, b in (("camera", "gsea"), ("camera", "ora_up_or_down"), ("gsea", "ora_up_or_down"),
                     ("camera", "camera_estimated_cor")):
            comp.append(dict(contrast=c, source=src, method_a=a, method_b=b) | agree(m[a], m[b]))
    for k, v in out.items():
        write_tsv(pd.concat(v, ignore_index=True), os.path.join(o.outdir, f"rna_{k}.tsv.gz"))
    write_tsv(pd.DataFrame(comp), os.path.join(o.outdir, "rna_method_comparison.tsv"))
    with open(os.path.join(o.outdir, "inputs.tsv"), "a") as f:
        f.write(f"camera_estimated_cor_residual_df\t{','.join(map(str, sorted(dfs)))}\tNA\tNA\n")


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("step", choices=["prepare", "finish"])
    a.add_argument("--s11", required=True)
    a.add_argument("--work", required=True)
    a.add_argument("--outdir")
    o = a.parse_args()
    prepare(o) if o.step == "prepare" else finish(o)
