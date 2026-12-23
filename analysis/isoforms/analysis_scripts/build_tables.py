"""Tables behind Supplementary_isoform_usage, and the list of the 51 destination DTU genes.

No test is re-run. Stage 13's numbers are read, cross-checked against each other and against stages 04, 11 and 12,
and the script stops on any disagreement. Added here: the exact 95% interval of each odds ratio, which stage 13
does not give."""
import gzip
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import numpy as np
import pandas as pd
from scipy import stats

import style as s

RAW, OUT = s.topic_dirs(__file__)
S13 = os.path.join(s.REPO, "13_isoform_usage", "results")
CONTRASTS = ["SvC", "OvO", "DvD", "VMvVV", "MVvMM"]
SETS = ["GO:0008380", "GO:0006397", "GO:0005681", "map03040"]
EXAMPLES = ["AgraG013594", "AgraG001349", "AgraG023518", "AgraG002949", "AgraG022559", "AgraG013360"]


def stage13(name):
    return pd.read_csv(os.path.join(S13, name), sep="\t")


def check(ok, what):
    if not ok:
        raise SystemExit("FAILED: " + what)
    print("ok:", what)


def write(d, folder, name):
    d.to_csv(os.path.join(folder, name), sep="\t", index=False, float_format="%.6g", na_rep="NA")
    print("wrote", name, len(d))


genes, tx = stage13("dtu_genes.tsv.gz"), stage13("dtu_transcripts.tsv.gz")
summ = stage13("summary.tsv").set_index("contrast").loc[CONTRASTS]
cal = stage13("calibration_summary.tsv").set_index("contrast").loc[CONTRASTS]
runs = stage13("calibration_runs.tsv")

# ---- a: true against mock labels ---------------------------------------------------------
sig = genes.assign(dtu=genes["padj"] < 0.05, en=genes["padj_empirical_null"] < 0.05).groupby("contrast")[["dtu", "en"]].sum()
mock = runs[runs["mock"] > 0].groupby("contrast")
a = pd.DataFrame(dict(
    genes_tested=genes.groupby("contrast").size(), dtu_genes=sig["dtu"], dtu_genes_empirical_null=sig["en"],
    mocks=mock.size(), mock_median=mock["dtu_genes"].median(), mock_max=mock["dtu_genes"].max(),
    mocks_with_a_call=mock["dtu_genes"].apply(lambda v: (v > 0).sum()))).loc[CONTRASTS]
true = runs[runs["mock"] == 0].set_index("contrast").loc[CONTRASTS]
a["p_empirical"] = [(1 + (mock.get_group(k)["dtu_genes"] >= a.loc[k, "dtu_genes"]).sum()) / (1 + a.loc[k, "mocks"])
                    for k in CONTRASTS]
a["frac_p05_true"], a["frac_p05_mock_median"] = true["frac_p05"], mock["frac_p05"].median()
check((a["dtu_genes"] == summ["dtu_genes"]).all() and (a["dtu_genes"] == true["dtu_genes"]).all()
      and (a["dtu_genes_empirical_null"] == summ["dtu_genes_empirical_null"]).all(), "DTU genes per contrast")
check(np.allclose(a["p_empirical"], cal["p_empirical"], atol=1e-5) and (a["mock_max"] == cal["mock_max"]).all()
      and (a["mocks"] == cal["mocks"]).all(), "calibration summary")
a["supported_stage13"] = summ["supported"]
write(a.rename_axis("contrast").reset_index(), RAW, "dtu_calibration.tsv")

# ---- gene sets, annotated background -------------------------------------------------------
background = set(genes.loc[genes["contrast"] == "DvD", "gene_id"])
member, annotated = {}, set()
with gzip.open(os.path.join(s.REPO, "12_functional_enrichment", "results", "gene_sets.tsv.gz"), "rt") as f:
    next(f)
    for line in f:
        src, sid, *_, g = line.rstrip("\n").split("\t")
        if src in ("GO", "KEGG"):
            g = background.intersection(g.split(","))
            annotated |= g
            if sid in SETS:
                member[sid] = g
member["splicing_union"] = set().union(*member.values())

d = genes[(genes["contrast"] == "DvD") & (genes["padj"] < 0.05)].sort_values(["padj", "pvalue"]).reset_index(drop=True)
hits = set(d["gene_id"])

# ---- c: splicing hypothesis ----------------------------------------------------------------
h = stage13("splicing_hypothesis.tsv")
h = h[(h["contrast"] == "DvD") & (h["gene_list"] == "primary")
      & (h["background_def"] == "tested_annotated")].set_index("gene_set")
rows = []
for sid in ["splicing_union"] + SETS:
    r, m = h.loc[sid], member[sid]
    k, n, M, N = len(m & hits), len(hits & annotated), len(m), len(annotated)
    t = [[k, n - k], [M - k, N - M - n + k]]
    ci = stats.contingency.odds_ratio(t, kind="conditional").confidence_interval(0.95)
    check((k, n, M, N) == (r["dtu_in_set"], r["dtu_genes"], r["set_size"], r["background"])
          and np.isclose(stats.hypergeom.sf(k - 1, N, M, n), r["pvalue"], rtol=1e-4)
          and np.isclose(t[0][0] * t[1][1] / (t[0][1] * t[1][0]), r["odds_ratio"], rtol=1e-4), f"hypothesis, {sid}")
    rows.append(dict(gene_set=sid, role=r["role"], observed=k, expected=r["expected"], set_size=M, dtu_genes=n,
                     background=N, odds_ratio=r["odds_ratio"], ci_low=ci.low, ci_high=ci.high, pvalue=r["pvalue"],
                     p_holm=r["p_holm"], genes=",".join(sorted(m & hits))))
write(pd.DataFrame(rows), RAW, "splicing_destination.tsv")

# ---- d: overlap with differential expression -----------------------------------------------
de = pd.read_csv(os.path.join(s.REPO, "11_contrasts", "results", "rna_DvD.tsv"), sep="\t").set_index("id")
de = de.loc[de["pvalue"].notna(), "padj"]     # tested = has a p-value, as in stage 13; a padj lost to filtering counts as not significant
both = [g for g in background if g in de.index]
o = stage13("overlap_with_expression.tsv")
o = o[(o["contrast"] == "DvD") & (o["gene_list"] == "primary")].iloc[0]
x = pd.DataFrame(dict(dtu=["DTU" if g in hits else "other tested" for g in both], de=[de[g] < 0.05 for g in both]))
ov = x.groupby("dtu")["de"].agg(["sum", "size"]).loc[["DTU", "other tested"]]
check((ov.loc["DTU", "sum"], ov.loc["DTU", "size"], x["de"].sum(), len(x))
      == (o["both"], o["dtu"], o["de"], o["genes_tested_in_both"]), "overlap with expression")
write(pd.DataFrame(dict(genes=ov.index, n=ov["size"].values, differentially_expressed=ov["sum"].values,
                        fisher_odds_ratio=o["odds_ratio"], fisher_p=o["pvalue"], expected_overlap=[o["expected"], np.nan])),
      RAW, "overlap_destination.tsv")

# ---- the 51 genes; b: change within each origin --------------------------------------------
u = tx.set_index(["contrast", "transcript_id"])[["usage_A", "usage_B", "delta_usage", "padj_transcript"]]
top = d["top_transcript"]
dv, vm, mv = (u.loc[k].loc[top] for k in ("DvD", "VMvVV", "MVvMM"))
frac = pd.read_csv(os.path.join(s.REPO, "04_RNAseq_counts_isoforms", "results", "isoform_fractions.tsv"), sep="\t")
frac = frac.set_index("transcript_id")
egg = {}
with gzip.open(os.path.join(s.REPO, "03_functional_annotation", "results", "AgraG.emapper.annotations.gz"), "rt") as f:
    for line in f:
        if line.startswith("#query"):
            col = {c: i for i, c in enumerate(line.rstrip("\n").split("\t"))}
        elif not line.startswith("#"):
            v = line.rstrip("\n").split("\t")
            if v[0] in hits:
                egg[v[0]] = [np.nan if v[col[c]] == "-" else v[col[c]] for c in ("Preferred_name", "Description")]
name = [egg.get(g, [np.nan] * 2)[0] for g in d["gene_id"]]
desc = [egg.get(g, [np.nan] * 2)[1] for g in d["gene_id"]]
check(pd.Series(name).fillna("").tolist() == d["name"].fillna("").tolist(), "names agree with eggNOG")
check(np.allclose(dv["delta_usage"], d["top_delta_usage"]), "usage change of the top isoform")
table = pd.DataFrame(dict(
    gene_id=d["gene_id"], preferred_name=name, description=desc, isoforms_tested=d["n_tested"],
    dtu_isoforms=d["n_dtu_transcripts"], top_isoform=top, usage_furnas=dv["usage_A"].values,
    usage_macela=dv["usage_B"].values, usage_change=dv["delta_usage"].values,
    usage_change_furnas_origin=-vm["delta_usage"].values, usage_change_macela_origin=mv["delta_usage"].values,
    pvalue=d["pvalue"], padj=d["padj"], padj_empirical_null=d["padj_empirical_null"],
    log2FC_expression=d["log2FC_expression"], padj_expression=d["padj_expression"],
    differentially_expressed=np.where(d["padj_expression"] < 0.05, "yes", "no"),
    splicing_annotated=["yes" if g in member["splicing_union"] else "no" if g in annotated else "no GO/KEGG annotation"
                        for g in d["gene_id"]],
    dtu_in_other_contrasts=[",".join(k for k in CONTRASTS if k != "DvD" and
                                     ((genes["contrast"] == k) & (genes["gene_id"] == g) & (genes["padj"] < 0.05)).any()) or "none"
                            for g in d["gene_id"]]))
check((table["splicing_annotated"] == "yes").tolist() == (d["splicing_set"] == 1).tolist(), "splicing flag")
check(len(table) == 51 and (table["differentially_expressed"] == "yes").sum() == o["both"], "51 genes, expression flag")
write(table, OUT, "dtu_genes_destination.tsv")
two = table[["usage_change_furnas_origin", "usage_change_macela_origin"]]
print("same sign in both origins:", (np.sign(two).prod(axis=1) > 0).sum(), "| |change| >= 0.1 for the top isoform:",
      (table["usage_change"].abs() >= 0.1).sum(), "| in both origins:", (two.abs() >= 0.1).all(axis=1).sum(),
      "| largest gap from the average:", (two.mean(axis=1) - table["usage_change"]).abs().max(),
      "| larger in Macela origin:", (two.iloc[:, 1].abs() > two.iloc[:, 0].abs()).sum())
print(table["splicing_annotated"].value_counts().to_dict(), table["isoforms_tested"].value_counts().to_dict())

# ---- e: usage per library ------------------------------------------------------------------
sheet = pd.read_csv(os.path.join(s.REPO, "00_setup", "sample_sheet.tsv"), sep="\t")
sheet = sheet[sheet["assay"] == "RNA"].set_index("library")
out = []
for g in EXAMPLES:
    r = table.set_index("gene_id").loc[g]
    f = frac[frac["gene_id"] == g][[f"{k}_frac" for k in sheet.index]]
    check(len(f) == 2 and np.allclose(f.sum(), 1, atol=2e-4), f"{g}: two isoforms, shares sum to 1")
    v = f.loc[r["top_isoform"]].to_numpy()
    fur = (sheet["destination"] == "V").to_numpy()
    check(np.isclose(v[fur].mean() - v[~fur].mean(), r["usage_change"], atol=2e-4), f"{g}: change from stage 04 shares")
    check(v[fur].min() > v[~fur].max() or v[fur].max() < v[~fur].min(), f"{g}: destinations do not overlap")
    out += [dict(gene_id=g, isoform=t, library=k, group=sheet.loc[k, "group"], replicate=sheet.loc[k, "replicate"],
                 share=f.loc[t, f"{k}_frac"]) for t in f.index for k in sheet.index]
write(pd.DataFrame(out), RAW, "example_genes_usage.tsv")
