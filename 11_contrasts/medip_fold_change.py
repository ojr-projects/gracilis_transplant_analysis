#!/usr/bin/env python3
"""Fold-change-only MeDIP contrasts 1-3 (no p-values: one pooled, unreplicated library per group).

For each element table (promoter, exon, intron, genebody), with the MeDIP libraries labelled by the
sample-sheet `group` column (the NCBI labels; labelling = "ncbi" in every table and file name):
  * median-of-ratios size factors on the 4 IP libraries (input excluded);
  * keep genes with mean normalised IP count >= --min-mean (default 10);
  * pseudocount 1 on normalised counts;
  * per contrast (A over B, Table 1) the two matched 1-vs-1 log2 ratios
        SvC: VM/VV and MV/MM    OvO: VV/MV and VM/MM    DvD: VV/VM and MV/MM
    the pooled log2FC (mean of A over mean of B, pseudocount 1 as for the matched ratios), and the
    consistent log2FC = the smaller-magnitude matched ratio when both have the same sign, else 0;
    listed = |consistent| >= --min-lfc (default 1).
  * discordant = genes where both matched ratios reach --min-lfc but with opposite signs: under pure
    noise this is as likely as a concordant (listed) call, so it is the built-in empirical noise floor
    for `hits` (reported in summary_medip.tsv).
Writes medip_fc_{contrast}_{element}_{labelling}.tsv, medip_pair_correlation.tsv (Spearman between the
two matched ratios: the honesty check), medip_size_factors.tsv and summary_medip.tsv. --variant
(primary = duplicates excluded, dupkept = duplicates kept) is recorded in the summary, correlation and
size-factor tables.

Labelling note: the VM/MV label question is closed (PI decision 2026-12-21; genotype check, stage 08
genotype_check_library_match.png): the NCBI labels are correct and the only ones used. The earlier
second labelling (sheet column medip_group_per_thesis) is no longer read; stale *_thesis.tsv outputs
in --outdir and --filtered-outdir are deleted on every run. Matched SvC pairs: 10F/6F and 6M/10M.

Input normalisation is not offered: there is one input library for all four IPs, so it cancels
exactly from every IP/IP ratio (apart from the pseudocount).

Input region filter (sensitivity set, optional): with --flags (stage 10 input_region_flags.tsv) and
--filtered-outdir, every element table is re-analysed after dropping the features flagged there for
that element (frac of length in anomalous input bins >= stage 10 threshold; size factors re-estimated
on the remaining rows) and written to --filtered-outdir with the same file names.
medip_input_filter_comparison.tsv (in --outdir) lists, per contrast/element/labelling, tested, hits,
discordant and pair Spearman with and without the filter. The flag table's annotation_tag column must
equal --expect-tag; if the table is absent or the tag differs, the filtered set is skipped with a note
(tags are never mixed). The unfiltered outputs do not depend on these options.
"""
import argparse, os, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

CONTRASTS = {  # name: (A groups, B groups, matched pairs (A, B))
    "SvC": (["VM", "MV"], ["VV", "MM"], [("VM", "VV"), ("MV", "MM")]),
    "OvO": (["VV", "VM"], ["MV", "MM"], [("VV", "MV"), ("VM", "MM")]),
    "DvD": (["VV", "MV"], ["VM", "MM"], [("VV", "VM"), ("MV", "MM")]),
}
LABELLINGS = {"ncbi": "group"}  # NCBI labels only (label item closed 2026-12-21)
MIN_SF_ROWS = 50


def write_tsv(df, path, **kw):
    df.to_csv(path + ".tmp", sep="\t", na_rep="NA", **kw)
    os.replace(path + ".tmp", path)


def size_factors(x):
    """DESeq-style median of ratios over rows with all counts > 0 (at least MIN_SF_ROWS of them)."""
    pos = (x > 0).all(axis=1)
    assert pos.sum() >= MIN_SF_ROWS, f"only {pos.sum()} rows with all IP counts > 0: too sparse for size factors"
    lg = np.log(x[pos])
    sf = np.exp((lg.sub(lg.mean(axis=1), axis=0)).median(axis=0))
    assert np.isfinite(sf).all() and (sf > 0).all(), f"bad size factors {dict(sf)}"
    return sf, int(pos.sum())


def run(counts, lib_of_group, min_mean, min_lfc):
    ips = [lib_of_group[g] for g in ["VV", "VM", "MV", "MM"]]
    x = counts[ips].astype(float)
    sf, n_sf = size_factors(x)
    n = x / sf
    keep = n.mean(axis=1) >= min_mean
    n = n[keep]
    ng = pd.DataFrame({g: n[lib_of_group[g]] for g in ["VV", "VM", "MV", "MM"]})
    out, corr = {}, {}
    for c, (A, B, pairs) in CONTRASTS.items():
        df = pd.DataFrame(index=n.index)
        df["baseMean"] = n.mean(axis=1).round(3)
        for g in ["VV", "VM", "MV", "MM"]:
            df[f"norm_{g}"] = ng[g].round(3)
        r = []
        for a, b in pairs:
            col = f"log2FC_{a}_over_{b}"
            df[col] = np.log2((ng[a] + 1) / (ng[b] + 1))
            r.append(df[col])
        df["log2FC_pooled"] = np.log2((ng[A].mean(axis=1) + 1) / (ng[B].mean(axis=1) + 1))
        same = np.sign(r[0]) == np.sign(r[1])
        df["log2FC_consistent"] = np.where(same, np.where(r[0].abs() < r[1].abs(), r[0], r[1]), 0.0)
        df["listed"] = df.log2FC_consistent.abs() >= min_lfc
        out[c] = df.round(4)
        rho = spearmanr(r[0], r[1]).statistic if len(df) > 2 else np.nan
        disc = int(((r[0].abs() >= min_lfc) & (r[1].abs() >= min_lfc) & ~same).sum())
        corr[c] = (len(df), rho, f"{pairs[0][0]}/{pairs[0][1]} vs {pairs[1][0]}/{pairs[1][1]}", disc)
    return out, corr, sf, n_sf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--counts-dir", required=True, help="dir with medip_counts_{element}.tsv")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--elements", default="promoter,exon,intron,genebody")
    ap.add_argument("--min-mean", type=float, default=10)
    ap.add_argument("--min-lfc", type=float, default=1)
    ap.add_argument("--variant", default="primary", choices=["primary", "dupkept"],
                    help="primary = duplicates excluded; dupkept = duplicates kept (sensitivity)")
    ap.add_argument("--flags", help="stage 10 input_region_flags.tsv (optional sensitivity filter)")
    ap.add_argument("--expect-tag", help="annotation tag the flag table must carry")
    ap.add_argument("--filtered-outdir", help="where the input-filtered set is written")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    sh = pd.read_csv(a.sheet, sep="\t", dtype=str).fillna("")
    sh = sh[(sh.assay == "MeDIP") & (sh.group != "Input")]
    maps = {}
    for lab, col in LABELLINGS.items():
        m = dict(zip(sh[col], sh.library))
        assert sorted(m) == ["MM", "MV", "VM", "VV"], f"{lab}: groups {sorted(m)}"
        maps[lab] = m
    remove_thesis_outputs(a.outdir)
    if a.filtered_outdir:
        remove_thesis_outputs(a.filtered_outdir)

    tables = {}
    for el in a.elements.split(","):
        f = os.path.join(a.counts_dir, f"medip_counts_{el}.tsv")
        cts = pd.read_csv(f, sep="\t", index_col=0)
        libs = list(maps["ncbi"].values())
        miss = [l for l in libs if l not in cts.columns]
        assert not miss, f"{f} lacks {miss}"
        v = cts[libs].to_numpy()
        assert (v >= 0).all() and np.array_equal(v, np.round(v)), f"{f}: not integer counts"
        tables[el] = cts
    S, C = analyse(tables, maps, a, a.outdir)

    flags = load_flags(a)
    if flags is None:
        return
    os.makedirs(a.filtered_outdir, exist_ok=True)
    filt, dropped = {}, {}
    for el, cts in tables.items():
        bad = set(flags.loc[(flags.element == el) & (flags.flagged == "yes"), "gene_id"])
        keep = ~cts.index.isin(bad)
        filt[el], dropped[el] = cts[keep], int((~keep).sum())
    print(f"\ninput-filtered set: dropped {dropped}")
    SF, CF = analyse(filt, maps, a, a.filtered_outdir)
    k = ["variant", "contrast", "element", "labelling"]
    cols = ["rows_after_prefilter", "tested", "hits", "discordant", "pair_spearman"]
    cmp_ = S[k + cols].merge(SF[k + cols], on=k, suffixes=("_unfiltered", "_filtered"), validate="one_to_one")
    cmp_.insert(4, "features_dropped", cmp_.element.map(dropped))
    cmp_.insert(4, "flag_tag", a.expect_tag)
    write_tsv(cmp_, os.path.join(a.outdir, "medip_input_filter_comparison.tsv"), index=False)
    print(cmp_.to_string(index=False))


def remove_thesis_outputs(d):
    """Delete per-contrast tables of the retired thesis labelling left by an earlier run."""
    if os.path.isdir(d):
        for f in sorted(os.listdir(d)):
            if f.startswith("medip_fc_") and f.endswith("_thesis.tsv"):
                os.remove(os.path.join(d, f))


def load_flags(a):
    """The stage 10 flag table, or None (with a note) when it is absent or on another annotation."""
    if not (a.flags and a.filtered_outdir):
        return None
    if not os.path.isfile(a.flags):
        print(f"NOTE: no input flag table {a.flags}: input-filtered set skipped", file=sys.stderr)
        return None
    fl = pd.read_csv(a.flags, sep="\t", dtype=str)
    need = {"gene_id", "element", "flagged", "annotation_tag"}
    assert need <= set(fl.columns), f"{a.flags} lacks {sorted(need - set(fl.columns))}"
    tags = sorted(set(fl.annotation_tag))
    if not a.expect_tag or tags != [a.expect_tag]:
        print(f"NOTE: {a.flags} carries annotation tag(s) {tags}, counts are on '{a.expect_tag}': "
              "input-filtered set skipped (tags are never mixed)", file=sys.stderr)
        return None
    assert set(fl.flagged) <= {"yes", "no"}, f"{a.flags}: flagged must be yes/no"
    return fl


def analyse(tables, maps, a, outdir):
    """The contrasts on {element: counts}; writes the per-contrast tables and the three summaries."""
    corr_rows, summ_rows, sf_rows = [], [], []
    for el, cts in tables.items():
        for lab, m in maps.items():
            res, corr, sf, n_sf = run(cts, m, a.min_mean, a.min_lfc)
            if lab == "ncbi":
                sf_rows += [[a.variant, el, l, round(s, 4), n_sf] for l, s in sf.items()]
            for c, df in res.items():
                df.index.name = "gene_id"
                write_tsv(df, os.path.join(outdir, f"medip_fc_{c}_{el}_{lab}.tsv"))
                n, rho, desc, disc = corr[c]
                corr_rows.append([a.variant, c, el, lab, desc, n, round(rho, 4)])
                summ_rows.append(dict(assay="medip", contrast=c, fit="fold_change_only_pooled",
                                      element=el, labelling=lab, variant=a.variant,
                                      rows_after_prefilter=len(cts), tested=n, p05=np.nan,
                                      hit_rule=f"|log2FC_consistent|>={a.min_lfc:g}", hits=int(df.listed.sum()),
                                      hits_up=int((df.listed & (df.log2FC_consistent > 0)).sum()),
                                      hits_down=int((df.listed & (df.log2FC_consistent < 0)).sum()),
                                      pair_spearman=round(rho, 4), discordant=disc))
    C = pd.DataFrame(corr_rows, columns=["variant", "contrast", "element", "labelling", "pairs", "genes", "spearman"])
    write_tsv(C, os.path.join(outdir, "medip_pair_correlation.tsv"), index=False)
    write_tsv(pd.DataFrame(sf_rows, columns=["variant", "element", "library", "size_factor", "rows_used"]),
              os.path.join(outdir, "medip_size_factors.tsv"), index=False)
    S = pd.DataFrame(summ_rows)  # columns of summary_{rna,mirna}.tsv plus variant and discordant
    write_tsv(S, os.path.join(outdir, "summary_medip.tsv"), index=False)
    print(C.to_string(index=False))
    print(S[["variant", "contrast", "element", "labelling", "tested", "hits", "discordant", "hits_up", "hits_down"]].to_string(index=False))
    return S, C


if __name__ == "__main__":
    main()
