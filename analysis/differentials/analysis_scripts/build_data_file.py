"""Supplementary Data File: one TSV per sheet, in plots_and_tables/Supplementary_Data_File/.

Joins the stage 11 tables to annotation; nothing is re-fitted. write_xlsx.py turns the
TSVs into the workbook. Run count_features.py first."""
import os
import shutil
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
import contrasts as c
import pandas as pd

s = c.s
RAW, OUT = s.topic_dirs(__file__)
DEST = os.path.join(OUT, "Supplementary_Data_File")
EGGNOG = {"Preferred_name": "eggnog_preferred_name", "Description": "eggnog_description",
          "COG_category": "cog_category", "KEGG_ko": "kegg_ko", "KEGG_Pathway": "kegg_pathway",
          "PFAMs": "pfam"}
MIRNA = ["family", "sequence", "seed", "arm", "arm_type", "locus", "strand", "n_loci", "score",
         "selection", "family_ref", "family_source", "nearest_ref"]
SIX = "{:.6g}".format           # six significant digits; p-values stay in e-notation


def repo(*parts):
    return os.path.join(s.REPO, *parts)


def gene_annotation():
    e = pd.read_csv(repo("03_functional_annotation", "results", "AgraG.emapper.annotations.gz"),
                    sep="\t", skiprows=4, quoting=3, dtype=str)
    e = e[~e["#query"].str.startswith("##")].set_index("#query")
    if len(e) != 24523 or not e.index.is_unique:
        raise SystemExit(f"eggNOG table: {len(e)} genes, expected 24,523 unique")
    e = e[list(EGGNOG)].rename(columns=EGGNOG).replace("-", "")
    e["kegg_ko"] = e["kegg_ko"].str.replace("ko:", "", regex=False)
    path = repo("analysis", "gene_id_liftover", "outputs_raw", "maker_to_AgraG.tsv")
    if not os.path.exists(path):
        raise SystemExit("maker_to_AgraG.tsv is absent: run gene_id_liftover's maker_to_agra.py")
    m = pd.read_csv(path, sep="\t").dropna()
    m = m.assign(n=m["maker_gene_id"].str.extract(r"(\d+)$")[0].astype(int)).sort_values("n")
    old = m.groupby("AgraG_gene_id")["maker_gene_id"].agg(";".join).rename("old_maker_ids")
    return e.join(old, how="outer").fillna("")


def mirna_annotation():
    m = pd.read_csv(repo("05_miRNA_prediction", "results", "mirna_info.tsv"), sep="\t",
                    keep_default_na=False).set_index("id")[MIRNA]
    m = m.rename(columns={"score": "mirdeep2_score", "selection": "selected_by"})
    n = pd.read_csv(repo("07_miRNA_counts", "results", "mirna_counts.tsv"), sep="\t", index_col=0)
    m["raw_count_12_libraries"] = n.sum(axis=1)
    m["libraries_detected"] = (n > 0).sum(axis=1)
    if m["raw_count_12_libraries"].isna().any():
        raise SystemExit("stage 05 and 07 miRNA ids differ")
    return m


def de_sheet(assay, key, annotation, idname):
    d = c.load_de(assay, key).sort_values(["pvalue", "id"], na_position="last")
    out = d[["id", "baseMean", "log2FC", "lfcSE", "stat", "pvalue", "padj", "log2FC_shrunk",
             "direction"]].rename(columns={"id": idname})
    for col in out.columns[1:-1]:
        out[col] = out[col].map(lambda v: "" if pd.isna(v) else SIX(v))
    # rounding must not move a gene across the threshold
    back = pd.to_numeric(out["padj"]) < c.ALPHA
    if (back != (out["direction"] != "ns")).any():
        raise SystemExit(f"{assay} {key}: rounding changes a call")
    out = out.join(annotation, on=idname)
    if assay == "mirna" and out["sequence"].isna().any():
        raise SystemExit(f"{key}: miRNA without annotation")
    return out.fillna("")


def medip_sheet(element, annotation):
    out = None
    for key in c.MEDIP_CONTRASTS:
        d = c.load_medip(key, element).set_index("gene_id")
        n, pairs = c.CONTRASTS[key][0], d.attrs["pairs"]
        if out is None:
            out = d[["baseMean", "norm_VV", "norm_VM", "norm_MV", "norm_MM"]].copy()
        t = d[["log2FC_pooled", "pair1", "pair2", "log2FC_consistent", "listed"]].copy()
        t["opposite_directions"] = d["call"] == "discordant"
        t.columns = [f"C{n}_{key}_{x}" for x in (
            "log2FC_pooled", *("log2FC_" + p.replace(" / ", "_over_") for p in pairs),
            "log2FC_consistent", "listed", "opposite_directions")]
        out = out.join(t, how="outer", validate="1:1")
    if out.isna().any().any():
        raise SystemExit(f"{element}: contrasts cover different genes")
    keep = annotation[["eggnog_preferred_name", "eggnog_description", "old_maker_ids"]]
    return out.join(keep).fillna("").rename_axis("gene_id").reset_index()


def readme(sheets):
    rows = [
        ("About", "Differential analyses of the Amynthas gracilis reciprocal transplant: RNA-seq, "
                  "miRNA-seq and exploratory MeDIP-seq."),
        ("Groups", "Origin then destination; V = Furnas (degassing), M = Macela (reference). "
                   "VV, VM, MV, MM; three RNA and three miRNA libraries and one pooled MeDIP library per group."),
        ("Orientation", "log2FC = group A over group B. 'up' = higher in group A."),
    ]
    for key, (n, name, a, b) in c.CONTRASTS.items():
        fit = "~ origin + destination + change" if n < 4 else "~ group"
        rows.append((f"Contrast {n}, {key}", f"{name}: A = {a}; B = {b}. DESeq2 design {fit}, all 12 libraries."))
    rows += [
        ("Threshold", "Differential = Benjamini-Hochberg adjusted p < 0.05 (padj). Unadjusted p is given but not used."),
        ("MeDIP", "One pooled, unreplicated library per group: fold changes only, no p-values. Overall, listed genes are no "
                  "more frequent than genes changing as strongly in opposite directions in the two matched pairs, "
                  "so the lists are exploratory and not evidence of differential methylation."),
        ("MeDIP contrasts", "The listed genes of SvC are the opposite_directions genes of DvD and the reverse, "
                            "because the two contrasts use the same two library pairs with one ratio inverted."),
        ("Features included", "RNA and miRNA: total count >= 10 over the 12 libraries. MeDIP: mean normalised count "
                              ">= 10 over the four libraries, duplicate reads excluded."),
        ("Number format", "RNA and miRNA statistics are rounded to six significant digits."),
        ("Versions", "Genome GCA_056882515.1; annotation of this study, 30,429 genes (AgraG ids). DESeq2 1.46.0 "
                     "(R 4.4.3); featureCounts 2.1.1; eggNOG-mapper 2.1.15 with eggNOG 5.0.2; miRNAs from miRDeep2."),
    ]
    rows += [(f"Sheet {n}", text) for n, (_, text) in sheets.items()]
    rows += [("Column " + k, v) for k, v in (
        ("baseMean", "mean normalised count over the libraries of the fit (MeDIP: the four libraries)"),
        ("log2FC, lfcSE, stat, pvalue", "DESeq2 maximum-likelihood log2 fold change, its standard error, Wald statistic and p"),
        ("padj", "Benjamini-Hochberg adjusted p; blank if removed by independent filtering or an outlier"),
        ("log2FC_shrunk", "DESeq2 lfcShrink, type 'normal'; used in the MA plots"),
        ("direction", "up or down at padj < 0.05, otherwise ns"),
        ("eggnog_*, cog_category, kegg_*, pfam", "eggNOG-mapper annotation; blank if none"),
        ("old_maker_ids", "gene ids of the earlier MAKER annotation whose best same-strand coding overlap is this gene, ';'-separated"),
        ("mirdeep2_score, selected_by, family_ref, nearest_ref", "miRDeep2 score, curation rule, and reference miRNAs (MirGeneDB, miRBase)"),
        ("raw_count_12_libraries, libraries_detected", "miRNA reads summed over the 12 libraries; libraries with at least one read"),
        ("norm_VV ... norm_MM", "MeDIP normalised count per pooled library"),
        ("C*_log2FC_pooled", "log2((mean of A + 1) / (mean of B + 1))"),
        ("C*_log2FC_X_over_Y", "log2 ratio of one matched library pair"),
        ("C*_log2FC_consistent", "the smaller of the two matched log2 ratios if they share a sign, otherwise 0"),
        ("C*_listed", "both matched pairs change at least 2-fold in the same direction"),
        ("C*_opposite_directions", "both matched pairs change at least 2-fold in opposite directions (the noise floor)"),
    )]
    return pd.DataFrame(rows, columns=["item", "description"])


def main():
    genes, mirnas = gene_annotation(), mirna_annotation()
    sheets = {}
    sample = pd.read_csv(repo("00_setup", "sample_sheet.tsv"), sep="\t", keep_default_na=False)
    # the thesis label column is a retired record; the URLs and md5s follow from the run id
    sample = sample.drop(columns=["medip_group_per_thesis", "fastq_urls", "fastq_md5"])
    # the "OPEN" MeDIP label notes were closed on 2026-12-21 (work plan, section 3)
    sample["note"] = sample["note"].where(~sample["note"].str.startswith("OPEN"), "")
    sheets["Samples"] = (sample, "sequencing libraries: SRA run, assay, group, replicate")
    de = pd.read_csv(os.path.join(RAW, "de_counts.tsv"), sep="\t")
    sheets["Summary_DE"] = (de, "features tested and differential per contrast, RNA and miRNA; "
                                "*_2fold = of these, |log2FC| >= 1")
    me = pd.read_csv(os.path.join(RAW, "medip_counts.tsv"), sep="\t")
    sheets["Summary_MeDIP"] = (me, "exploratory counts per element and contrast, with the Spearman "
                                   "correlation of the two matched pairs")
    for assay, label, ann, idname in (("rna", "RNA", genes, "gene_id"), ("mirna", "miRNA", mirnas, "mirna")):
        for key, (n, name, _, _) in c.CONTRASTS.items():
            sheets[f"{label}_{n}_{key}"] = (de_sheet(assay, key, ann, idname),
                                            f"{label} results, contrast {n} ({name}), sorted by p")
    for element, name in c.ELEMENTS.items():
        sheets[f"MeDIP_{element}"] = (medip_sheet(element, genes),
                                      f"exploratory MeDIP fold changes, {name.lower()}, contrasts 1-3")
    sheets = {"README": (readme(sheets), ""), **sheets}
    shutil.rmtree(DEST, ignore_errors=True)
    os.makedirs(DEST)
    for i, (name, (t, _)) in enumerate(sheets.items()):
        if t.astype(str).apply(lambda col: col.str.contains(r"[\t\n\r]")).any().any():
            raise SystemExit(f"{name}: tab or newline inside a cell")
        gz = dict(method="gzip", mtime=0) if len(t) > 5000 else None
        t.to_csv(os.path.join(DEST, f"{i:02d}_{name}.tsv" + (".gz" if gz else "")), sep="\t",
                 index=False, quoting=3, quotechar="\x00", compression=gz)
        print(name, t.shape)


if __name__ == "__main__":
    main()
