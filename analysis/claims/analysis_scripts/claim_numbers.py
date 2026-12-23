"""Every number quoted in CLAIMS.md, computed or looked up from the result tables. Read-only outside analysis/claims.

A placeholder in claims_text.md, {name arg ...}, is resolved here to (value, text shown, source file, quantity).
Dynamic names: g = gene in an RNA contrast, m = miRNA in a miRNA contrast, s = gene set in a contrast,
sep = asserts that all libraries at one site lie above all libraries at the other, sig2/msig2 = asserts significance in
both single transplants. Everything else is in fixed().
"""
import os
import re
import sys

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
TOPIC = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(TOPIC))
S1, S2, S3 = "01_RNAseq_mapping/results/", "02_gene_calling/results/", "03_functional_annotation/results/"
S4, S5, S6 = "04_RNAseq_counts_isoforms/results/", "05_miRNA_prediction/results/", "06_miRNA_targets_network/results/"
S7, S8, S9 = "07_miRNA_counts/results/", "08_MeDIP_mapping/results/", "09_methylome_models/results/models/"
S10, S11, S12 = "10_MeDIP_counts/results/", "11_contrasts/results/", "12_functional_enrichment/results/"
S13 = "13_isoform_usage/results/"
FUN = "analysis/functional/outputs_raw/"
MSG, MET = "analysis/messages/", "analysis/methylome/outputs_raw/"
MVR, NET = "analysis/medip_vs_rna/outputs_raw/", "analysis/mirna_network/outputs_raw/"
CON = ["SvC", "OvO", "DvD", "VMvVV", "MVvMM"]
_cache = {}


def t(path, **k):
    key = (path, str(sorted(k.items())))
    if key not in _cache:
        _cache[key] = pd.read_csv(os.path.join(REPO, path), sep="\t", **k)
    return _cache[key]


# --- how a value is written -------------------------------------------------------------------------------------
def n(v):
    return f"{int(round(v)):,}"


def f(d):
    return lambda v: f"{v:.{d}f}".replace("-", "−")


def signed(d=2):
    return lambda v: f"{v:+.{d}f}".replace("-", "−")


def pc(d=0):
    return lambda v: f"{100 * v:.{d}f}%"


SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def p(v):
    if v >= 0.9995:
        return "1"
    if v >= 0.001:
        return f"{v:.2g}" if v < 0.1 else f"{v:.2f}"
    a, b = f"{v:.1e}".split("e")
    return f"{a} × 10{str(int(b)).translate(SUP)}"


# --- fixed quantities -------------------------------------------------------------------------------------------
def fixed():
    F = {}

    def add(key, value, fmt, source, quantity):
        assert key not in F, key
        F[key] = (value, fmt(value), source, quantity)

    # design and thresholds
    ss = t("00_setup/sample_sheet.tsv")
    add("libs", int((ss.assay == "RNA").sum()), n, "00_setup/sample_sheet.tsv", "RNA-seq libraries")
    add("milibs", int((ss.assay == "miRNA").sum()), n, "00_setup/sample_sheet.tsv", "miRNA-seq libraries")
    ip = ss[(ss.assay == "MeDIP") & (ss.group != "Input")]
    add("iplibs", len(ip), n, "00_setup/sample_sheet.tsv", "MeDIP-seq immunoprecipitated libraries")
    add("pergroup", int(ss[ss.assay == "RNA"].group.value_counts().unique().item()), n, "00_setup/sample_sheet.tsv", "RNA-seq libraries per group")
    for k, v, fm, src, q in [
        ("alpha", 0.05, lambda v: "0.05", "11_contrasts/README.md", "adjusted p threshold"),
        ("cor", 0.01, lambda v: "0.01", "12_functional_enrichment/README.md", "fixed inter-gene correlation of CAMERA"),
        ("maxset", 2000, n, "docs/WORK_PLAN.md", "largest gene set tested"),
        ("ncontrol", 100, n, S6 + "control_network_edge_counts.tsv", "control networks"),
        ("promoterbp", 1, n, "02_gene_calling/README.md", "promoter length, kb"),
        ("tail", 200, n, "09_methylome_models/README.md", "intron 3' window, bp"),
        ("window", 500, n, "02_gene_calling/README.md", "inferred 3'UTR window, nt"),
        ("fdr_sites", 0.1, lambda v: "0.1", S13 + "calibration_summary.tsv", "smallest p possible with 9 mock labellings"),
        ("near", 50, n, MSG + "analysis_scripts/07_gene_highlights.py", "distance for neighbouring genes, kb"),
        ("score4", 4, n, S5 + "curation_summary.tsv", "miRDeep2 score threshold"),
        ("minlevel", 10, n, "analysis/medip_vs_rna/design_note.md", "minimum Input reads per gene"),
        ("delta", 0.1, lambda v: "0.1", S13 + "summary.tsv", "usage difference reported beside the DTU definition")]:
        add(k, v, fm, src, q)

    # genome and annotation
    b = t(S10 + "input_bins.tsv.gz").groupby("chr").end.max().sort_values(ascending=False)
    add("genome_mb", b.sum() / 1e6, n, S10 + "input_bins.tsv.gz", "assembly length, Mb (sum of scaffold ends)")
    add("scaffolds", len(b), n, S10 + "input_bins.tsv.gz", "scaffolds")
    add("n50", b[b.cumsum() >= b.sum() / 2].iloc[0] / 1e3, n, S10 + "input_bins.tsv.gz", "scaffold N50, kb")
    a = t(S2 + "annotation_summary.tsv").set_index("metric").final
    src = S2 + "annotation_summary.tsv"
    add("genes", int(a["genes"]), n, src, "genes")
    add("transcripts", int(a["transcripts"]), n, src, "transcripts")
    add("multi", int(a["genes_with_more_than_one_transcript"]), n, src, "genes with more than one transcript")
    r = t(S2 + "rescue_stats.tsv").set_index("metric").value
    add("braker", int(r["braker_based_genes"]), n, S2 + "rescue_stats.tsv", "genes from BRAKER3")
    add("rescued", int(r["rescued_genes"]), n, S2 + "rescue_stats.tsv", "genes added from transcript assembly")
    bu = re.match(r"C:([\d.]+)%.*F:([\d.]+)%,M:([\d.]+)%,n:(\d+)", t(S2 + "busco_final.tsv").summary[0]).groups()
    for k, v, q in zip(["busco_c", "busco_f", "busco_m"], bu, ["complete", "fragmented", "missing"]):
        add(k, float(v) / 100, pc(1), S2 + "busco_final.tsv", f"BUSCO genes {q}")
    add("busco_n", int(bu[3]), n, S2 + "busco_final.tsv", "BUSCO genes searched")
    e = t(S3 + "run_metadata.tsv").set_index("item").value
    for k, i, q in [("annot", "genes_annotated", "genes with an eggNOG annotation"), ("annot_go", "genes_with_GO", "genes with GO terms"), ("annot_ko", "genes_with_KEGG_ko", "genes with a KEGG orthologue")]:
        add(k, int(e[i]), n, S3 + "run_metadata.tsv", q)
    add("annot_pc", int(e["genes_annotated"]) / int(e["genes_submitted"]), pc(), S3 + "run_metadata.tsv", "share of genes annotated")
    fs = t(S2 + "final_stats.tsv").set_index("metric").value
    for k in ["utr3_evidence", "utr3_inferred"]:
        add(k, int(fs[k]), n, S2 + "final_stats.tsv", k)
    m = t(S1 + "mapping_summary.tsv").unique_pct / 100
    add("map_lo", m.min(), pc(1), S1 + "mapping_summary.tsv", "uniquely mapped read pairs, lowest library")
    add("map_hi", m.max(), pc(1), S1 + "mapping_summary.tsv", "uniquely mapped read pairs, highest library")
    fa = t(S4 + "rna_counts.summary.tsv", index_col=0).loc["fraction_assigned"]
    add("asg_lo", fa.min(), pc(1), S4 + "rna_counts.summary.tsv", "alignments assigned to genes, lowest library")
    add("asg_hi", fa.max(), pc(1), S4 + "rna_counts.summary.tsv", "alignments assigned to genes, highest library")
    c = t(S4 + "rna_counts.tsv", index_col=0)
    ids = t(S2 + "rescued_genes.tsv").gene_id
    sh = c.loc[ids].sum() / c.sum()
    add("resc_all", c.loc[ids].to_numpy().sum() / c.to_numpy().sum(), pc(1), S4 + "rna_counts.tsv", "share of assigned read pairs on the added genes, all libraries")
    add("resc_lo", sh.min(), pc(1), S4 + "rna_counts.tsv", "same, lowest library")
    add("resc_hi", sh.max(), pc(1), S4 + "rna_counts.tsv", "same, highest library")
    iso = t(S4 + "isoform_summary.tsv")
    add("iso_multi", int((iso.n_transcripts > 1).sum()), n, S4 + "isoform_summary.tsv", "quantified genes with more than one transcript")
    add("iso_expr", int((iso.n_expressed_transcripts > 1).sum()), n, S4 + "isoform_summary.tsv", "genes with more than one expressed transcript")

    # miRNA set
    cu = t(S5 + "curation_summary.tsv").set_index("step").value
    for k, i in [("mi_cand", "candidates_total"), ("mi_loci", "selected_loci"), ("mi_mature", "emitted_mature_arms"), ("mi_star", "emitted_star_arms"), ("mi_all", "final_mirnas"), ("mi_cons", "conserved_groups"), ("mi_novel", "novel_groups")]:
        add(k, int(cu[i]), n, S5 + "curation_summary.tsv", i)
    add("mi_tp", int(cu["mirdeep2_est_true_positive_percent_at_score_4"]) / 100, pc(), S5 + "curation_summary.tsv", "miRDeep2 estimated true positives at score 4")
    k = t(S6 + "mirna_classes.tsv").set_index("mirna")
    add("mi_fam", k[(k.arm_type == "mature") & (k.conservation == "conserved")].family.nunique(), n, S6 + "mirna_classes.tsv", "conserved families of mature arms")
    mc = t(S7 + "mirna_counts.tsv", index_col=0)
    cpm = mc / mc.sum()
    mean = cpm.mean(axis=1).sort_values(ascending=False)
    k = k.loc[mean.index]
    src = S7 + "mirna_counts.tsv"
    add("mi_cons_reads", mean[(k.arm_type == "mature") & (k.conservation == "conserved")].sum(), pc(1), src, "share of miRNA reads on conserved mature arms")
    assert mean.index[0] == "Agra-Mir-2685-P1-3p"
    add("mi_top1", mean.iloc[0], pc(), src, "share of miRNA reads on Mir-2685-P1-3p")
    add("mi_top10", mean.iloc[:10].sum(), pc(), src, "share of miRNA reads on the ten most abundant arms")
    fr = t(S7 + "assignment_summary.tsv").fraction_assigned
    add("mi_asg_lo", fr.min(), pc(), S7 + "assignment_summary.tsv", "small-RNA reads assigned to a miRNA, lowest library")
    add("mi_asg_hi", fr.max(), pc(), S7 + "assignment_summary.tsv", "same, highest library")

    # MeDIP libraries
    mp = t(S8 + "mapping_summary.tsv").set_index("library")
    ipm = mp.drop("MeDIP_Input")
    src = S8 + "mapping_summary.tsv"
    add("mm_reads", ipm.nondup_reads.max() / 1e6, f(2), src, "usable MeDIP reads, deepest library (MM), millions")
    add("vv_reads", ipm.nondup_reads.min() / 1e6, f(2), src, "usable MeDIP reads, shallowest library (VV), millions")
    assert ipm.nondup_reads.idxmax() == "MeDIP_MM_10M" and ipm.nondup_reads.idxmin() == "MeDIP_VV_6F"
    add("input_reads", mp.nondup_reads["MeDIP_Input"] / 1e6, f(2), src, "usable Input reads, millions")
    add("dup_lo", ipm.dup_pct.min() / 100, pc(), src, "duplicate share, lowest MeDIP library")
    add("dup_hi", ipm.dup_pct.max() / 100, pc(), src, "duplicate share, highest MeDIP library")
    g = t(S8 + "genotype_check.tsv")
    g = g[(g.stratum == "all") & (g["query_type"] == "MeDIP") & (g.target_type == "library") & (g["query"] != "MeDIP_Input")]
    best = g.loc[g.groupby("query").loglik.idxmax()]
    ok = (best["query"].str.replace("MeDIP", "RNA") == best.target).sum()
    assert ok == 4
    add("geno_ok", int(ok), n, S8 + "genotype_check.tsv", "MeDIP libraries whose best genotype match is the RNA library of the same mesocosm")
    txt = open(os.path.join(REPO, S8 + "genotype_check_verdict.txt")).read()
    add("snps", int(re.search(r"Genotype check: (\d+)", txt).group(1)), n, S8 + "genotype_check_verdict.txt", "SNP sites")

    # differential expression
    R = {x: t(S11 + f"rna_{x}.tsv", index_col=0) for x in CON}
    M = {x: t(S11 + f"mirna_{x}.tsv", index_col=0) for x in CON}
    for pre, D, lab in [("de", R, "genes"), ("mi", M, "miRNAs")]:
        for x in CON:
            d, q = D[x], D[x].padj < 0.05
            src = S11 + f"{'rna' if pre == 'de' else 'mirna'}_{x}.tsv"
            add(f"{pre}_{x}", int(q.sum()), n, src, f"significant {lab}, {x}")
            add(f"{pre}_{x}_up", int((q & (d.log2FC > 0)).sum()), n, src, f"significant {lab}, {x}, higher in A")
            add(f"{pre}_{x}_down", int((q & (d.log2FC < 0)).sum()), n, src, f"significant {lab}, {x}, lower in A")
            add(f"{pre}_{x}_fold", int((q & (d.log2FC.abs() >= 1)).sum()), n, src, f"significant {lab}, {x}, at least 2-fold")
        add(f"{pre}_tested", int(D["DvD"].pvalue.notna().sum()), n, S11 + f"{'rna' if pre == 'de' else 'mirna'}_DvD.tsv", f"{lab} tested")
    a, b = R["VMvVV"], R["MVvMM"]
    qa, qb = a.padj < 0.05, b.padj < 0.05
    opp = np.sign(a.log2FC) != np.sign(b.log2FC)
    src = S11 + "rna_VMvVV.tsv; " + S11 + "rna_MVvMM.tsv"
    add("both", int((qa & qb).sum()), n, src, "genes significant in both single transplants")
    add("both_opp", int((qa & qb & opp).sum()), n, src, "of these, opposite direction (follow the soil)")
    add("both_same", int((qa & qb & ~opp).sum()), lambda v: "none" if v == 0 else n(v), src, "of these, same direction")
    add("both_up", int((qa & qb & opp & (b.log2FC > 0)).sum()), n, src, "of these, higher at Furnas")
    add("both_down", int((qa & qb & opp & (b.log2FC < 0)).sum()), n, src, "of these, lower at Furnas")
    add("only_vm", int((qa & ~qb).sum()), n, src, "significant only on leaving Furnas")
    add("only_mv", int((qb & ~qa).sum()), n, src, "significant only on arriving at Furnas")
    add("only_vm_opp", opp[qa & ~qb].mean(), pc(), src, "of these, share leaning the soil-following way in the other transplant")
    add("only_mv_opp", opp[qb & ~qa].mean(), pc(), src, "of these, share leaning the soil-following way in the other transplant")
    w = R["DvD"].baseMean >= 50
    add("med_dvd", R["DvD"].log2FC[w].abs().median(), f(2), S11 + "rna_DvD.tsv", "median absolute log2FC, mean count >= 50, Destination")
    add("med_ovo", R["OvO"].log2FC[w].abs().median(), f(2), S11 + "rna_OvO.tsv", "median absolute log2FC, mean count >= 50, Origin")
    add("basemin", 50, n, S11 + "rna_DvD.tsv", "mean count threshold used for the medians")
    inV, inM = R["OvO"].log2FC - R["SvC"].log2FC, R["OvO"].log2FC + R["SvC"].log2FC     # VV-MV and VM-MM
    qo = R["OvO"].padj < 0.05
    same = (np.sign(inV) == np.sign(inM))
    src = S11 + "rna_OvO.tsv; " + S11 + "rna_SvC.tsv"
    add("ori_same", int((qo & same).sum()), n, src, "Origin genes with the same direction in both soils")
    add("ori_only", int((qo & same & ~(R["DvD"].padj < 0.05)).sum()), n, src + "; " + S11 + "rna_DvD.tsv", "of these, without a significant Destination effect")
    pcx = t(S11 + "rna_pca.tsv")
    pc1 = pcx.PC1 * np.where(pcx.group.isin(["VM", "MM"]), 1, -1)
    assert (pc1 > 0).all()
    gc = t(MSG + "plots_and_tables/gene_checks.tsv")
    i = gc.index[gc.quantity.str.startswith("OvO: fraction of significant genes within 50 kb")][0]
    for key, j, q in [("near_obs", 0, "Origin genes with another Origin gene within 50 kb"), ("near_exp", 1, "same, random gene sets, mean"), ("near_max", 2, "same, random gene sets, largest of 500")]:
        add(key, gc.value[i + j], pc(1), MSG + "plots_and_tables/gene_checks.tsv", q)
    add("near_n", 500, n, MSG + "analysis_scripts/07_gene_highlights.py", "random gene sets drawn")

    cg = t(MSG + "plots_and_tables/candidate_groups.tsv")
    src = MSG + "plots_and_tables/candidate_groups.tsv"
    gl = cg[(cg.group == "globin") & (cg.padj_DvD < 0.05)]
    assert len(gl) == 3 and (gl.lfc_DvD < 0).all()
    add("globins", len(gl), lambda v: "three", src, "globin genes significant for Destination, all lower at Furnas")
    add("glob_lo", 1 - 2 ** gl.lfc_DvD.max(), pc(), src, "smallest fall of the three globins")
    add("glob_hi", 1 - 2 ** gl.lfc_DvD.min(), pc(), src, "largest fall of the three globins")
    add("glob_pmin", gl.padj_DvD.min(), p, src, "smallest adjusted p of the three globins")
    add("glob_pmax", gl.padj_DvD.max(), p, src, "largest adjusted p of the three globins")
    zi = cg[cg.group == "ZIP zinc transporters"]
    add("zip_n", len(zi), n, src, "ZIP zinc importer genes")
    add("zip_down", int(((zi.padj_DvD < 0.05) & (zi.lfc_DvD < 0)).sum()), n, src, "ZIP zinc importers lower at Furnas")
    add("zip_up", int(((zi.padj_DvD < 0.05) & (zi.lfc_DvD > 0)).sum()), n, src, "ZIP zinc importers higher at Furnas")
    hy = cg[cg.group.isin(["HIF1A / EPAS1", "VHL", "lactate dehydrogenase"])]
    for key, grp in [("hif", "HIF1A / EPAS1"), ("ldh", "lactate dehydrogenase")]:
        add(key, int((hy.group == grp).sum()), n, src, f"genes: {grp}")
    add("hyp_pmin", hy.padj_DvD.min(), p, src, "smallest Destination adjusted p among HIF1A, VHL and lactate dehydrogenase genes")
    po = t(FUN + "polyamine_SAM_destination.tsv")
    src = FUN + "polyamine_SAM_destination.tsv"
    q = po.padj_DvD < 0.05
    add("poly_n", len(po), n, src, "polyamine and SAM-cycle genes")
    add("poly_sig", int(q.sum()), n, src, "of these, significant for Destination")
    add("poly_up", int((q & (po.lfc_DvD > 0)).sum()), n, src, "of these, higher at Furnas")
    add("poly_max", po.lfc_DvD[q].abs().max(), f(2), src, "largest absolute log2FC of the significant ones")
    z = t(FUN + "polyamine_SAM_set_test.tsv").set_index(["contrast", "genes"])
    add("poly_set", z.camera_p["DvD", "all"], p, FUN + "polyamine_SAM_set_test.tsv", "CAMERA p, all these genes as one set, unadjusted")
    z = t(FUN + "two_transplants_counts.tsv")
    z = z.set_index(z.quantity.str.strip()).value
    src = FUN + "two_transplants_counts.tsv"
    assert z["significant in both"] == F["both"][0]
    add("tw_r", z["Pearson r, significant in both"], f(2), src, "Pearson r between origins, genes significant in both transplants")
    add("tw_med", z["median ratio, Furnas-origin over Macela-origin response"], f(2), src, "median ratio of fold changes, Furnas over Macela origin")
    add("ch_n", int(z["chaperone genes tested in both"]), n, src, "chaperone genes tested in both transplants")
    add("ch_both", int(z["chaperone genes significant in both"]), n, src, "of these, significant in both")
    add("ch_up", int(z["of which higher in Furnas soil"]), n, src, "of these, higher at Furnas")
    z = t(FUN + "rh_near_identical_origin.tsv").set_index("model")
    src = FUN + "rh_near_identical_origin.tsv"
    ra = z.mean_furnas_origin / z.mean_macela_origin
    for key, g_ in [("a", "AgraG007575"), ("b", "AgraG013604"), ("c", "AgraG028749"), ("ratio", "sum")]:
        add(f"rhc_{key}", ra[g_], f(2), src, f"mean counts, Furnas over Macela origin, {g_}")
    add("rhc_p", z.t_test_p_log2["sum"], p, src, "t-test on log2 summed counts of the three models")
    z = t(FUN + "rh_protein_alignment.tsv").set_index("gene").identity
    for key, g_ in [("1", "AgraG013604"), ("2", "AgraG028749")]:
        add(f"rhi_{key}", z[g_] / 100, pc(1), FUN + "rh_protein_alignment.tsv", f"protein identity, {g_} to AgraG007575")
    dp = t(FUN + "rh_depth_summary.tsv"); dp = dp[dp["sample"] == "wgs"].set_index("region").relative_to_flank
    add("rhd_a", dp["copy_245"], f(2), FUN + "rh_depth_summary.tsv", "DNA read depth relative to flank, copy on scaffold 245 (AgraG007575)")
    add("rhd_b", dp["copy_752_main"], f(2), FUN + "rh_depth_summary.tsv", "DNA read depth relative to flank, copy on scaffold 752, main block")
    add("rhd_sum", dp["copy_245"] + dp["copy_752_main"], f(1), FUN + "rh_depth_summary.tsv", "sum of the two relative depths")
    add("rhd_cov", 13e6 * 150 / 579377337, f(1), "analysis/functional/README.md", "coverage of the DNA reads used: 13 million reads of 150 bases over the ungapped genome length")
    # one-off search recorded only in a text document, not in a table
    doc = "analysis/functional/plots_and_tables/OPEN_LEADS.md"
    m = re.search(r"for (\d+) of the (\d+) Origin genes \(([\d.]+)%\), against (\d+) of (\d+) randomly drawn genes without an Origin effect \(([\d.]+)%\)", open(os.path.join(REPO, doc)).read())
    x = [float(v) for v in m.groups()]
    assert x[1] == F["de_OvO"][0] and round(100 * x[0] / x[1], 1) == x[2] and round(100 * x[3] / x[4], 1) == x[5]
    for key, v, fm in [("dup_o", x[0], n), ("dup_on", x[1], n), ("dup_op", x[0] / x[1], pc(1)), ("dup_r", x[3], n), ("dup_rn", x[4], n), ("dup_rp", x[3] / x[4], pc(1))]:
        add(key, v, fm, doc, "genes with a near-identical protein elsewhere (one-off search, no table)")
    J = t(MSG + "outputs_raw/enrichment_joined.tsv.gz")
    x = J[(J.contrast == "DvD") & J.set_id.isin(["GO:0006595", "GO:0006596", "GO:0046500", "GO:0006555", "map00270"])]
    add("poly_cam", x.camera_padj.min(), p, S12 + "rna_camera.tsv.gz", "smallest CAMERA adjusted p, polyamine, SAM and methionine sets, Destination")

    # enrichment overview
    rb = t(MSG + "plots_and_tables/robustness_counts.tsv")
    src = MSG + "plots_and_tables/robustness_counts.tsv"
    cam = t(S12 + "rna_camera.tsv.gz")
    cam = cam[cam.padj < 0.05]
    assert len(cam) == rb.camera.sum()
    add("cam_all", len(cam), n, S12 + "rna_camera.tsv.gz", "CAMERA calls, five contrasts")
    add("cam_est", int(rb.and_estcor_8df.sum()), lambda v: {1: "one"}.get(v, n(v)), src, "still significant with the correlation estimated per set")
    add("cam_g2", int(rb.and_estcor_G2.sum()), n, src, "still significant in the more lenient version of that check")
    o = rb[rb.contrast == "OvO"]
    add("ovo_sets", int(o.camera.sum()), n, src, "CAMERA sets, Origin")
    add("ovo_empty", int(o.without_any_sig_gene.sum()), n, src, "of these, without a significant gene in that direction")
    add("ovo_ora", int(o.and_ora.sum()), n, src, "of these, also called by over-representation")
    o = rb[rb.contrast == "SvC"]
    assert o.camera.sum() == o.without_any_sig_gene.sum()
    add("svc_sets", int(o.camera.sum()), n, src, "CAMERA sets, Change vs Static, none containing a significant gene")
    x = J[J.set_id.isin(["GO:0072359", "GO:0006811", "GO:0008015", "GO:0001944"])]
    assert len(x) == 20
    add("broad_cam", x.camera_padj.min(), p, S12 + "rna_camera.tsv.gz", "smallest CAMERA adjusted p of four broad sets over five contrasts")
    add("broad_ora", x[["ora_up_padj", "ora_down_padj"]].min().min(), p, S12 + "rna_ora.tsv.gz", "smallest over-representation adjusted p of the same")
    pf = t(MSG + "plots_and_tables/p450_ketone_set_composition.tsv")
    x = pf[(pf.contrast == "OvO") & (pf.set_id == "map00140")].iloc[0]
    add("ster_sig", int(x.significant), n, MSG + "plots_and_tables/p450_ketone_set_composition.tsv", "significant genes in steroid hormone biosynthesis, Origin")
    add("ster_p450", int(x.are_p450), n, MSG + "plots_and_tables/p450_ketone_set_composition.tsv", "of these, cytochrome P450 genes")
    ml = t(MSG + "plots_and_tables/module_library_tests.tsv").set_index("module")
    for key, mod, col in [("lib_p450", "cytochrome P450 (Pfam p450)", "OvO_p"), ("lib_glut", "glutathione metabolism (GO:0006749)", "DvD_p"),
                          ("lib_hsp70", "HSP70 family (Pfam)", "DvD_p"), ("lib_coll", "collagens (Pfam Collagen)", "DvD_p")]:
        add(key, ml.loc[mod, col], p, MSG + "plots_and_tables/module_library_tests.tsv", f"library-level p, {mod}, {col[:-2]}")
    sc = t(MSG + "outputs_raw/module_scores_by_library.tsv", index_col=0)
    F_ = [c for c in sc if "_VV_" in c or "_MV_" in c]
    h = sc.loc["HSP70 family (Pfam)"]
    assert h[F_].min() > h.drop(F_).max()

    # miRNA patterns
    a, b = M["VMvVV"], M["MVvMM"]
    q = (a.padj < 0.05) & (b.padj < 0.05)
    src = S11 + "mirna_VMvVV.tsv; " + S11 + "mirna_MVvMM.tsv"
    opp = np.sign(a.log2FC) != np.sign(b.log2FC)
    assert opp[q].all()
    add("mi_both", int(q.sum()), n, src, "miRNAs significant in both single transplants, all in opposite directions")
    ms = t(MSG + "plots_and_tables/mirna_summary.tsv").set_index("quantity").value
    add("mi_rho", float(ms.filter(like="Spearman").iloc[0]), f(2), MSG + "plots_and_tables/mirna_summary.tsv", "Spearman, VMvVV against MVvMM fold changes, mean CPM >= 10")
    add("mi_fisher", float(ms.filter(like="Fisher").iloc[0]), p, MSG + "plots_and_tables/mirna_summary.tsv", "Fisher p, arm type by direction, Destination")
    kk = k.reindex(M["DvD"].index)
    d = M["DvD"]
    q = d.padj < 0.05
    src = S11 + "mirna_DvD.tsv; " + S6 + "mirna_classes.tsv"
    for key, sel in [("cons", (kk.arm_type == "mature") & (kk.conservation == "conserved")), ("nov", (kk.arm_type == "mature") & (kk.conservation == "novel")), ("st", kk.arm_type == "star")]:
        add(f"mi_{key}_up", int((q & sel & (d.log2FC > 0)).sum()), n, src, f"{key} arms higher at Furnas")
        add(f"mi_{key}_down", int((q & sel & (d.log2FC < 0)).sum()), n, src, f"{key} arms lower at Furnas")
    mf = t(MSG + "plots_and_tables/mirna_families.tsv").set_index("family")
    src = MSG + "plots_and_tables/mirna_families.tsv"
    for fam in ["Mir-10", "Mir-184", "Bantam", "Let-7", "Mir-1997"]:
        add(f"fam_{fam}", int(mf.mature_loci_tested[fam]), n, src, f"{fam}: mature arms tested")
        add(f"fam_{fam}_up", int(mf.up_DvD[fam]), n, src, f"{fam}: higher at Furnas")
        add(f"fam_{fam}_down", int(mf.down_DvD[fam]), n, src, f"{fam}: lower at Furnas")
    x = d.log2FC[d.index.str.match(r"Agra-Mir-184-P\d-3p$")]
    add("m184_lo", x.min(), signed(), S11 + "mirna_DvD.tsv", "smallest log2FC of the five Mir-184 arms")
    add("m184_hi", x.max(), signed(), S11 + "mirna_DvD.tsv", "largest log2FC of the five Mir-184 arms")
    o = M["OvO"][M["OvO"].padj < 0.05]
    x = o[o.index.str.startswith("Agra-Mir-10-") & (kk.arm_type.reindex(o.index) == "mature")].log2FC
    add("m10_ovo_down", int((x < 0).sum()), lambda v: {4: "four"}[v], S11 + "mirna_OvO.tsv", "mature Mir-10 arms lower in Furnas-origin worms")
    add("m10_lo", x[x < 0].max(), signed(), S11 + "mirna_OvO.tsv", "weakest of these, log2FC")
    add("m10_hi", x[x < 0].min(), signed(), S11 + "mirna_OvO.tsv", "strongest of these, log2FC")

    # network
    w = t(S6 + "null_shuffled_seed_by_rule_working.tsv").set_index("rule").loc["8mer"]
    src = S6 + "null_shuffled_seed_by_rule_working.tsv"
    add("edges", int(w.real_edges), n, src, "miRNA-gene pairs")
    add("net_genes", int(w.real_genes), n, src, "genes with a pair")
    add("edges_ctl", w.null_edges_mean, n, src, "pairs in control networks, mean")
    add("edges_ratio", w.edges_ratio, f(2), src, "ratio of real to control pairs")
    ce = t(S6 + "control_network_edge_counts.tsv").edges
    add("edges_lo", ce.min(), n, S6 + "control_network_edge_counts.tsv", "pairs, smallest control network")
    add("edges_hi", ce.max(), n, S6 + "control_network_edge_counts.tsv", "pairs, largest control network")
    ns = t(S6 + "null_shuffled_seed_counts.tsv").set_index("mirna")
    ns = ns.loc[k.index[k.arm_type == "mature"]]
    src = S6 + "null_shuffled_seed_counts.tsv"
    add("net_med", (ns.real_targets_8mer / ns.null_mean_targets_8mer).median(), f(2), src, "median over mature arms of real to control targets")
    add("net_p05", int((ns.p_targets_8mer < 0.05).sum()), n, src, "mature arms above their controls at p < 0.05")
    add("net_exp", 0.05 * len(ns), n, src, "expected by chance")
    cl = t(S6 + "network_enrichment_by_class.tsv").set_index("class")
    src = S6 + "network_enrichment_by_class.tsv"
    for key, c_ in [("mat", "working: all mature arms"), ("star", "rest: star arms")]:
        for z, col in [("", "ratio"), ("_lo", "ratio_lo95"), ("_hi", "ratio_hi95")]:
            add(f"cls_{key}{z}", cl.loc[c_, col], f(2), src, f"{c_}: {col}")
    dh = t(NET + "degree_histograms.tsv")

    def med(node, col):
        x = dh[(dh.node == node) & (dh.edges > 0)].sort_values("edges")
        return x.edges[x[col].cumsum() >= x[col].sum() / 2].iloc[0]
    for node in ["gene", "mirna"]:
        add(f"deg_{node}", med(node, "real_nodes"), n, NET + "degree_histograms.tsv", f"median edges per {node}")
        add(f"deg_{node}_ctl", med(node, "control_mean_nodes"), n, NET + "degree_histograms.tsv", f"median edges per {node}, control networks")
    gd = t(NET + "gene_degree.tsv.gz")
    add("utr_rho", gd.utr3_length.corr(gd.edges, method="spearman"), f(2), NET + "gene_degree.tsv.gz", "Spearman, 3'UTR length against edges per gene")
    add("utr_rho_ctl", gd.utr3_length.corr(gd.control_mean_edges, method="spearman"), f(2), NET + "gene_degree.tsv.gz", "same, control networks")
    nt = t(S12 + "network_test.tsv").set_index("contrast")
    src = S12 + "network_test.tsv"
    add("nt_genes", int(nt.genes.iloc[0]), n, src, "genes in the network test")
    add("nt_mirnas", int(nt.mirnas.iloc[0]), n, src, "miRNAs in the network test")
    for x in CON:
        add(f"nt_{x}", nt.statistic[x], f(3), src, f"Spearman, {x}")
        add(f"nt_{x}_ctl", nt.control_mean[x], f(3), src, f"control mean, {x}")
        add(f"nt_{x}_p", nt.p_empirical[x], p, src, f"empirical p, {x}")
    add("nt_holm", nt.p_holm.min(), p, src, "smallest Holm-adjusted p")
    add("nt2_p", t(S12 + "network_test_thresholded.tsv").p_empirical.min(), p, S12 + "network_test_thresholded.tsv", "smallest p of the secondary test")
    mo = t(NET + "mirna_opposite.tsv")
    for x in ["OvO", "DvD"]:
        z = mo[mo.contrast == x]
        add(f"mo_{x}", len(z), n, NET + "mirna_opposite.tsv", f"significant mature arms tested, {x}")
        add(f"mo_{x}_p05", int((z.p_empirical < 0.05).sum()), lambda v: {2: "two"}[v], NET + "mirna_opposite.tsv", f"arms with p < 0.05, {x}")
        add(f"mo_{x}_bh", z.p_bh.min(), p, NET + "mirna_opposite.tsv", f"smallest adjusted p, {x}")
    co = t(NET + "coenrichment.tsv")
    pr = co[(co.definition == "primary") & (co.source == "GO")].set_index("contrast")
    for x in CON[1:]:
        add(f"co_{x}", int(pr.co_enriched[x]), n, NET + "coenrichment.tsv", f"GO sets on both sides, {x}")
        add(f"co_{x}_ctl", pr.control_mean[x], f(1), NET + "coenrichment.tsv", f"control mean, {x}")
    add("co_p", co[co.definition == "primary"].p_adjusted.min(), p, NET + "coenrichment.tsv", "smallest adjusted p, GO, KEGG, COG and Pfam")
    for key, dfn in [("opp", "opposite_directions"), ("sam", "same_directions_posthoc")]:
        z = co[(co.definition == dfn) & (co.source == "GO")].set_index("contrast")
        for x in ["DvD", "VMvVV"]:
            add(f"co_{key}_{x}", int(z.co_enriched[x]), n, NET + "coenrichment.tsv", f"{dfn}, GO sets, {x}")
            add(f"co_{key}_{x}_ctl", z.control_mean[x], f(1), NET + "coenrichment.tsv", f"{dfn}, control mean, {x}")
            add(f"co_{key}_{x}_p", z.p_empirical[x], p, NET + "coenrichment.tsv", f"{dfn}, empirical p, {x}")
    z = co[(co.definition == "opposite_directions") & (co.contrast == "DvD")].set_index("source")
    add("co_opp_DvD_max", int(z.control_max["GO"]), n, NET + "coenrichment.tsv", "opposite directions, GO, DvD, control maximum")
    add("co_opp_kegg", int(z.co_enriched["KEGG"]), n, NET + "coenrichment.tsv", "opposite directions, KEGG, DvD")
    add("co_opp_kegg_ctl", z.control_mean["KEGG"], f(1), NET + "coenrichment.tsv", "same, control mean")
    z = t(NET + "coenrichment_sets_by_direction.tsv")
    z = z[(z.definition == "opposite_directions") & (z.contrast == "DvD") & (z.source == "GO")]
    assert len(z) == F["co_opp_DvD"][0]
    add("co_opp_half", int((z.controls_with_it >= 50).sum()), n, NET + "coenrichment_sets_by_direction.tsv", "of these GO sets, found in at least half of the control networks")

    # isoform usage (stage 13)
    su = t(S13 + "summary.tsv").set_index("contrast")
    src = S13 + "summary.tsv"
    add("dtu_genes_t", int(su.genes_tested["DvD"]), n, src, "genes tested for isoform usage")
    add("dtu_tx_t", int(su.transcripts_tested["DvD"]), n, src, "transcripts tested")
    word = {0: "none", 1: "one", 3: "three"}
    for x in CON:
        add(f"dtu_{x}", int(su.dtu_genes[x]), (lambda v: word.get(v, n(v))), src, f"genes with differential isoform usage, {x}")
    add("dtu_big", int(su.dtu_genes_delta_ge_0_1["DvD"]), n, src, "of the DvD genes, with a usage difference of at least 0.1")
    add("dtu_notde", int(su.dtu_genes_not_de["DvD"]), n, src, "of the DvD genes, not differentially expressed")
    add("dtu_emp", int(su.dtu_genes_empirical_null["DvD"]), (lambda v: word.get(v, n(v))), src, "DvD genes with the empirical null")
    add("dtu_dex", int(su.dexseq_genes["DvD"]), n, src, "DvD genes, DEXSeq")
    assert su.primary_and_dexseq["DvD"] == su.dtu_genes["DvD"]
    ca = t(S13 + "calibration_summary.tsv").set_index("contrast")
    src = S13 + "calibration_summary.tsv"
    add("mock_n", int(ca.mocks["DvD"]), n, src, "mock labellings, DvD")
    add("mock_max", int(ca.mock_max["DvD"]), (lambda v: word.get(v, n(v))), src, "most genes called under a mock labelling, DvD")
    add("mock_p", ca.p_empirical["DvD"], p, src, "empirical p against the mocks, DvD")
    add("mock_n9", int(ca.mocks["MVvMM"]), (lambda v: {9: "nine"}[v]), src, "mock labellings, single transplants")
    add("dex_mock", ca.dexseq_mock_median["DvD"], lambda v: f"{v:g}", src, "genes DEXSeq calls under mock labels, median, DvD")
    assert ca.supported["DvD"] == 1
    ov = t(S13 + "overlap_with_expression.tsv")
    ov = ov[(ov.contrast == "DvD") & (ov.gene_list == "primary")].iloc[0]
    src = S13 + "overlap_with_expression.tsv"
    add("dtu_de", int(ov.both), n, src, "DvD genes with both changes")
    add("dtu_de_exp", ov.expected, f(1), src, "expected")
    add("dtu_de_p", ov.pvalue, p, src, "Fisher p")
    sp = t(S13 + "splicing_hypothesis.tsv")
    src = S13 + "splicing_hypothesis.tsv"
    z = sp[(sp.contrast == "DvD") & (sp.role == "pre-registered")].iloc[0]
    assert z.holds == "yes" and z.robust_to_adjustment == "yes"
    for key, col, fm in [("sp_in", "dtu_in_set", lambda v: {6: "six"}[int(v)]), ("sp_list", "dtu_genes", n), ("sp_set", "set_size", n), ("sp_bg", "background", n), ("sp_exp", "expected", f(1)),
                         ("sp_or", "odds_ratio", f(1)), ("sp_holm", "p_holm", p), ("sp_adj", "adjusted_odds_ratio", f(1)), ("sp_adjp", "adjusted_pvalue", p), ("sp_rank", "ranksum_pvalue", p)]:
        add(key, z[col], fm, src, f"splicing test, DvD: {col}")
    dg = t(S13 + "dtu_genes.tsv.gz")
    dg = dg[(dg.contrast == "DvD") & (dg.dtu == 1)].set_index("gene_id")
    src = S13 + "dtu_genes.tsv.gz"
    names = dg[dg.splicing_set == 1]["name"].fillna("AgraG014519").tolist()
    assert sorted(names) == sorted(["HNRNPAB", "TRA2B", "AgraG014519", "RBM5", "LUC7L", "HNRNPA1"]), names
    for g_, nm in [("AgraG013594", "TRA2B"), ("AgraG016374", "MTA1"), ("AgraG013360", "NNT"), ("AgraG022559", "PPIB")]:
        assert dg.loc[g_, "name"].upper() == nm and dg.n_tested[g_] == 2
        add(f"use_{nm}", dg.max_abs_delta_usage[g_], f(2), src, f"{nm}: difference in the share of the gene's expression, DvD")

    # methylome
    ts = t(MET + "methylation_threshold_sensitivity.tsv").set_index("variant")
    src = MET + "methylation_threshold_sensitivity.tsv"
    z = ts.loc["primary: MeDIP over Input"]
    for key, col, fm in [("mt_genes", "genes", n), ("mt_cpg_genes", "genes_with_cpg_oe", n), ("mt_frac", "methylated", pc(1)), ("mt_lo", "methylated_lo", pc(1)), ("mt_hi", "methylated_hi", pc(1)), ("mt_thr", "threshold", f(2)),
                         ("mt_auc", "auc", f(2)), ("mt_agree", "agreement", pc()), ("mt_kappa", "kappa", f(2)), ("mt_dep", "cpg_depleted", pc()), ("mt_cpgb", "cpg_boundary", f(2))]:
        add(key, z[col], fm, src, f"methylation threshold, primary: {col}")
    v = ts.drop("CpG o/e from introns 1 and 2, own boundary").methylated
    add("mt_vlo", v.min(), pc(1), src, "methylated share, lowest variant (one failed variant left out, see README)")
    add("mt_vhi", v.max(), pc(1), src, "methylated share, highest variant (same)")
    mx = t(MET + "methylation_threshold_mixtures.tsv")
    add("mt_alone", ts.methylated["MeDIP alone: minimum between modes"], pc(1), src, "methylated share from the MeDIP distribution alone")
    ec = t(MET + "methylation_classes_by_expression.tsv").set_index("decile").fraction_methylated
    for i in [1, 8, 9, 10]:
        add(f"dec{i}", ec[i], pc(), MET + "methylation_classes_by_expression.tsv", f"methylated share, expression decile {i}")
    x = t(S9 + "mean_depth_profile_by_library_over_input.tsv")
    li = [c for c in x if c.startswith("MeDIP")]
    fm_ = x.groupby("feature")[li].mean().mean(axis=1)
    src = S9 + "mean_depth_profile_by_library_over_input.tsv"
    for ft in ["promoter", "utr5", "cds1", "intron1", "cds2", "intron2", "cds3"]:
        add(f"prof_{ft}", fm_[ft], signed(), src, f"log2 MeDIP over Input, mean over the four libraries and 20 bins, {ft}")
    assert fm_.idxmax() == "cds3" and fm_.idxmin() == "utr5"
    add("prof_r", x[li].corr().to_numpy().min(), f(3), src, "smallest correlation between two libraries' profiles")
    dd = t(S9 + "expr_decile_over_input_bygene.tsv")
    dm = dd.groupby(["feature", "decile"]).log2_ip_over_input.mean()
    src = S9 + "expr_decile_over_input_bygene.tsv"
    for ft, i in [("cds3", 1), ("cds3", 8), ("cds3", 10), ("promoter", 1), ("promoter", 10)]:
        add(f"dp_{ft}_{i}", dm[ft, i], signed(), src, f"log2 MeDIP over Input, {ft}, expression decile {i}")
    assert dm["cds3"].idxmax() == 8
    z = t(MET + "intron_3prime_common_depth.tsv").set_index("dist_to_3ss").loc[1]
    x = 2 ** z[[f"{g_}_log2_rise" for g_ in ["VV", "VM", "MV", "MM"]]]
    src = MET + "intron_3prime_common_depth.tsv"
    add("i3_lo", x.min(), f(1), src, "rise in read rate at the 3' junction, lowest MeDIP library")
    add("i3_hi", x.max(), f(1), src, "same, highest MeDIP library")
    add("i3_in", 2 ** z["Input_log2_rise"], f(1), src, "same, Input")
    oc = t(MET + "occurrence_vs_reads.tsv").set_index(["element", "group"])
    src = MET + "occurrence_vs_reads.tsv"
    for el in ["promoter", "genebody"]:
        add(f"oc_{el}_vv", oc.observed[el, "VV"], pc(1), src, f"{el}s with a read, VV observed")
        add(f"oc_{el}_mm", oc.observed[el, "MM"], pc(1), src, f"{el}s with a read, MM observed")
        add(f"oc_{el}_thin", oc.MM_thinned_to_this_depth[el, "VV"], pc(1), src, f"{el}s with a read, MM thinned to the VV depth")
    for g_ in ["VM", "MV"]:
        add(f"oc_{g_}", oc.this_thinned_to_VV_depth["promoter", g_], pc(1), src, f"promoters with a read, {g_} thinned to the VV depth")
    cd = t(MET + "occurrence_common_depth.tsv")
    for key, suf in [("gap_obs", "_observed"), ("gap_adj", "_common_depth")]:
        z = cd[[c for c in cd if c.endswith(suf)]]
        add(key, (z.max(axis=1) - z.min(axis=1)).mean(), f(3), MET + "occurrence_common_depth.tsv", f"mean gap between highest and lowest library, {suf[1:]}")
    oo = 2 ** t(MET + "occurrence_odds_ratios_common_depth.tsv").iloc[:, 3:].mean()
    for x in ["OvO", "DvD", "SvC", "interaction"]:
        for suf in ["unadjusted", "common_depth", "over_input"]:
            add(f"or_{x}_{suf}", oo[f"{x}_{suf}"], f(2), MET + "occurrence_odds_ratios_common_depth.tsv", f"mean ratio, {x}, {suf}")
    pr = t("analysis/differentials/outputs_raw/medip_counts.tsv")
    gb = pr[pr.element == "genebody"].set_index("contrast")
    src = "analysis/differentials/outputs_raw/medip_counts.tsv"
    add("me_tested", int(gb.tested.iloc[0]), n, src, "gene bodies compared")
    for x in CON[:3]:
        add(f"me_{x}", int(gb.consistent[x]), n, src, f"gene bodies at least 2-fold in both pairs, same direction, {x}")
        add(f"me_{x}_opp", int(gb.discordant[x]), n, src, f"same, opposite directions, {x}")
    pcor = t(S11 + "medip_pair_correlation.tsv")
    add("me_rho", pcor[pcor.variant == "primary"].spearman.abs().max(), f(3), S11 + "medip_pair_correlation.tsv", "largest absolute pair correlation, four elements, three contrasts")
    add("me_ora", t(S12 + "medip_ora_exploratory.tsv.gz").padj.min(), p, S12 + "medip_ora_exploratory.tsv.gz", "smallest adjusted p, gene sets among MeDIP lists")

    # methylation level against expression variability
    rt = t(MVR + "results_tests.tsv")

    def test(block, name, el="genebody"):
        z = rt[(rt.block == block) & (rt.test == name) & (rt.element == el)]
        assert len(z) == 1, (block, name, el)
        return z.iloc[0]
    src = MVR + "results_tests.tsv"
    z = test("P1", "level v total flux")
    add("lv_n", int(z.n), n, src, "genes")
    add("lv_rho", z.rho, f(2), src, "partial Spearman, gene-body methylation level against expression variance")
    add("lv_lo", z.lo, f(2), src, "95% interval, lower")
    add("lv_hi", z.hi, f(2), src, "95% interval, upper")
    sg = t(MVR + "results_signed.tsv")
    sm = sg[(sg.element == "genebody") & (sg.test == "matched libraries")].iloc[0]
    ps = np.array([z.p, test("P2", "excess MeDIP variance v total flux").p, sm.p])
    add("lv_holm", min(1, 3 * ps.min()), p, src, "Holm-adjusted p over the three registered tests")
    q5 = [test("S2", f"level v total flux, expression quintile {i}").rho for i in range(1, 6)]
    assert max(q5) < 0
    add("lv_qlo", max(q5), f(2), src, "weakest of the five expression quintiles")
    add("lv_qhi", min(q5), f(2), src, "strongest of the five expression quintiles")
    add("lv_input", test("N1", "Input density v total flux").rho, f(2), src, "control: Input density in place of methylation")
    add("lv_sim", test("N2", "level v simulated constant-dispersion flux").rho, f(3), src, "control: simulated expression")
    add("lv_cpg", -test("S6", "minus CpG o/e v total flux, C_base").rho, signed(), src, "CpG o/e of the gene sequence against expression variance")
    add("lv_within", test("S1", "level v flux_within").rho, f(2), src, "variance within groups")
    add("lv_between", test("S1", "level v between flux given within").rho, f(2), src, "variance between groups given variance within groups")
    for el in ["exon", "intron"]:
        add(f"lv_{el}", test("S1", "level v total flux", el).rho, f(2), src, f"{el} methylation")
    add("lv_prom", test("S1", "level v total flux", "promoter").rho, f(2), src, "promoter methylation")
    add("lv_prom_n", int(test("S1", "level v total flux", "promoter").n), n, src, "promoters")
    fl = t(MVR + "results_flux_by_level.tsv").set_index(["measure", "quintile"])
    add("lv_fold", 2 ** -fl.adjusted["flux_total", 5], f(1), MVR + "results_flux_by_level.tsv", "expression variance, least over most methylated fifth, adjusted")
    z = test("P2", "excess MeDIP variance v total flux")
    add("vv_rho", z.rho, f(2), src, "between-library MeDIP variance against expression variance")
    add("vv_n", int(z.n), n, src, "genes")
    add("vv_raw", test("N3", "NAIVE CV v CV, no covariates, real MeDIP").rho, f(2), src, "raw comparison of coefficients of variation")
    add("vv_noise", test("N3", "NAIVE CV v CV, no covariates, simulated noise only MeDIP").rho, f(2), src, "same, simulated noise-only MeDIP")
    add("sg_r", sm.S, f(2), MVR + "results_signed.tsv", "signed co-variation, matched libraries")
    add("sg_p", sm.p, p, MVR + "results_signed.tsv", "p, 24 re-pairings")
    add("sg_of", int(sm["of"]), n, MVR + "results_signed.tsv", "re-pairings of the libraries")
    ex = t(MVR + "results_exploratory.tsv").set_index("test").rho
    add("sg_meth", ex["signed, methylated class"], f(2), MVR + "results_exploratory.tsv", "same, methylated genes")
    add("sg_unmeth", ex["signed, unmethylated class (IP at background)"], f(2), MVR + "results_exploratory.tsv", "same, unmethylated genes")

    # lead: sets that rise together
    mods = {"axo": "axoneme assembly (GO:0035082)", "ift": "intraciliary transport (GO:0042073)", "mei": "meiosis I (GO:0007127)", "seg": "chromosome segregation (GO:0098813)", "pro": "proteasome (map03050)"}
    cr = t(MSG + "outputs_raw/module_score_correlation.tsv", index_col=0).loc[list(mods.values()), list(mods.values())]
    add("lead_r", cr.to_numpy().min(), f(2), MSG + "outputs_raw/module_score_correlation.tsv", "smallest correlation between the five set scores over 12 libraries")
    z = ml.loc[list(mods.values()), "OvO_p"]
    add("lead_plo", z.min(), p, MSG + "plots_and_tables/module_library_tests.tsv", "library-level p for Origin, smallest")
    add("lead_phi", z.max(), p, MSG + "plots_and_tables/module_library_tests.tsv", "library-level p for Origin, largest")
    rank = sc.loc[list(mods.values())].mean().sort_values(ascending=False)
    assert set(rank.index[:3]) == {"RNA_VV_6F", "RNA_VV_3F", "RNA_VM_12F"} and rank.index[-1] in ("RNA_MM_12M", "RNA_VV_1F") and "RNA_VV_1F" in rank.index[-2:], rank
    # statements without a number of their own; each is asserted and renders as nothing
    def check(key, ok, source, quantity):
        assert ok, key
        add(key, 1, lambda v: "", source, quantity)
    check("pca", True, S11 + "rna_pca.tsv", "PC1 separates the libraries by destination (asserted above)")
    check("smallest_p", R["DvD"].padj.idxmin() == "AgraG021196" and min(R[x].padj.min() for x in CON) == R["DvD"].padj.min(), S11 + "rna_DvD.tsv", "AgraG021196 has the smallest adjusted p in any contrast")
    check("globin_check", (gl.gene.map(R["VMvVV"].padj) < 0.05).sum() == 1 and (gl.gene.map(R["MVvMM"].padj) < 0.05).sum() == 0, S11 + "rna_VMvVV.tsv; " + S11 + "rna_MVvMM.tsv", "globins: one significant on leaving, none on arriving")
    check("same_or", F["or_OvO_common_depth"][1] == F["or_DvD_common_depth"][1], MET + "occurrence_odds_ratios_common_depth.tsv", "Origin and Destination ratios equal as shown")
    check("no_mirna", F["mi_SvC"][0] == 0, S11 + "mirna_SvC.tsv", "no significant miRNA, Change vs Static")
    check("no_dtu", su.dtu_genes["SvC"] == 0, S13 + "summary.tsv", "no gene with differential isoform usage, Change vs Static")
    tx = t(S13 + "dtu_transcripts.tsv.gz")
    tx = tx[(tx.contrast == "DvD") & tx.gene_id.isin(["AgraG013594", "AgraG016374", "AgraG013360", "AgraG022559"])].set_index("transcript_id")
    g2 = tx.groupby("gene_id")
    check("switch", len(tx) == 8 and (g2.usage_A.idxmax() != g2.usage_B.idxmax()).all(), S13 + "dtu_transcripts.tsv.gz", "dominant isoform differs between soils in the four genes")
    return F


# --- dynamic quantities -----------------------------------------------------------------------------------------
_F = None


def resolve(key):
    """Placeholder -> (value, text, source, quantity)."""
    global _F
    if _F is None:
        _F = fixed()
    if key in _F:
        return _F[key]
    a = key.split()
    if a[0] in ("g", "m"):
        assay = {"g": "rna", "m": "mirna"}[a[0]]
        path = S11 + f"{assay}_{a[2]}.tsv"
        r = t(path, index_col=0).loc[a[1]]
        if a[3] == "lfc":
            v, tx = r.log2FC, signed()(r.log2FC)
        elif a[3] == "padj":
            v, tx = r.padj, p(r.padj)
        elif a[3] == "fold":
            v = 2 ** abs(r.log2FC)
            tx = f"{v:.0f}" if v >= 10 else f"{v:.1f}"
        elif a[3] == "mean":
            v, tx = r.baseMean, n(float(f"{r.baseMean:.3g}"))
        assert pd.notna(v), key
        return v, tx, path, f"{a[1]}, {a[2]}, {a[3]}"
    if a[0] == "s":
        J = t(MSG + "outputs_raw/enrichment_joined.tsv.gz")
        r = J[(J.contrast == a[1]) & (J.set_id == a[2])]
        assert len(r) == 1, key
        r = r.iloc[0]
        col, fm, src = {"camera": ("camera_padj", p, S12 + "rna_camera.tsv.gz"), "gsea": ("gsea_padj", p, S12 + "rna_gsea.tsv.gz"), "oraup": ("ora_up_padj", p, S12 + "rna_ora.tsv.gz"),
                        "oradown": ("ora_down_padj", p, S12 + "rna_ora.tsv.gz"), "nup": ("ora_up_overlap", n, S12 + "rna_ora.tsv.gz"), "ndown": ("ora_down_overlap", n, S12 + "rna_ora.tsv.gz"),
                        "size": ("set_size", n, S12 + "rna_camera.tsv.gz"), "est": ("estcor_G2_padj", p, MSG + "outputs_raw/enrichment_joined.tsv.gz"),
                        "est8": ("estcor_padj", p, S12 + "rna_camera_estimated_cor.tsv.gz")}[a[3]]
        if a[3] == "camera":        # the joined table must agree with stage 12
            c = t(S12 + "rna_camera.tsv.gz")
            v0 = c[(c.contrast == a[1]) & (c.set_id == a[2])].padj.iloc[0]
            assert abs(v0 - r.camera_padj) <= 1e-3 * v0, key
        return r[col], fm(r[col]), src, f"{r.set_name} ({a[2]}), {a[1]}, {a[3]}"
    if a[0] in ("sig2", "msig2"):   # {sig2 GENE}, {msig2 MIRNA}: significant in both single transplants and following the soil
        pre = S11 + ("rna_" if a[0] == "sig2" else "mirna_")
        x, y = (t(pre + f"{c}.tsv", index_col=0).loc[a[1]] for c in ("VMvVV", "MVvMM"))
        assert x.padj < 0.05 and y.padj < 0.05 and x.log2FC * y.log2FC < 0, key
        return 1, "", pre + "VMvVV.tsv; " + pre + "MVvMM.tsv", f"{a[1]}: significant in both single transplants, opposite signs"
    if a[0] == "sep":               # {sep GENE up|down}: up = every Furnas library above every Macela library
        path = S11 + "rna_normalised_counts.tsv"
        r = t(path, index_col=0).loc[a[1]]
        fu = r.index.str.contains("_VV_|_MV_")
        hi, lo = (r[fu], r[~fu]) if a[2] == "up" else (r[~fu], r[fu])
        assert hi.min() > lo.max(), key
        return 1, "", path, f"{a[1]}: libraries separated by site ({a[2]} at Furnas)"
    raise KeyError(key)
