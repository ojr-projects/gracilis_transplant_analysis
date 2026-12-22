# *Amynthas gracilis* transplant experiment: transfer archive

Archive version **{{VERSION}}**, built {{BUILT}}. Please quote the archive version in every report.

## What this archive is

This archive is the shared starting point for two independent analyses of the reciprocal-transplant experiment: RNA-seq, miRNA-seq and MeDIP-seq from earthworms moved between two sites (V = Furnas, M = Macela). Both analyses begin at the same place, after counting and before any contrast, and are compared afterwards.

Three documents sit beside this README. `ANALYSIS_PLAN.md` says what to analyse and what is fixed for both analyses. `METHODS.md` describes how every file here was made, stage by stage, with tools and versions. `sample_sheet.tsv` is the only source of library labels.

## How it is organised

There is one directory per kind of data: `genome/` (gene annotation and functional annotation), `rnaseq/`, `isoforms/`, `mirna/`, `medip/`, `methylome/` and `network/` (the miRNA–target network).

The files at the top level of each directory are the starting point. There is exactly one version of each, so both analyses start from identical inputs and nothing upstream of them needs to be rebuilt. The count tables, the methylome models and the network all use the gene ids of `genome/gene_info.tsv`, and their library columns use the library names of `sample_sheet.tsv`.

Each directory also has a `run_details/` folder. It holds background: run statistics, software versions, settings, figures, larger intermediate tables, and sensitivity variants that our own analysis looks at but does not start from. Nothing in `run_details/` is an input to the analysis plan.

Tables are tab-separated text with a header line. Files ending in `.gz` are gzip-compressed.

## What is deliberately left out

- All contrast and enrichment results of our own analysis, so that the two analyses stay independent until they are compared.
- Reads, alignments, coverage tracks and other bulky files. They are held by Oliver.

Files left out of this particular build, if any (none when the build is complete). Not included in this build:
{{NOT_INCLUDED}}

## The genome sequence

The genome sequence is included as `genome/genome.fa`, uncompressed, so that it sits beside the annotation. It is NCBI assembly {{ACCESSION}} with the scaffold names cut to their accessions (for example `JBTVQG010000001.1`), which are the names used in every coordinate column of the archive. The NCBI download it was made from:
{{GENOME_CHECKSUMS}}

## Checking the files

`MANIFEST.tsv` lists every file with its size and SHA-256. To check them all from inside the archive directory:

```
tail -n +2 MANIFEST.tsv | awk -F'\t' '{print $3"  "$1}' | sha256sum -c
```

`VERSION` records the archive version, the build time, the source commit `{{COMMIT}}` (uncommitted changes to tracked files: {{DIRTY}}), the annotation (`{{TAG}}`) and the audit status of each upstream stage, also shown here:

| Stage | Audit status when built |
|---|---|
{{STATUSES}}

## Files

Each directory's list is in two parts. **Starting files** are the inputs to the analysis plan and are the ones that matter. **`run_details/`** files are background and can be ignored until a question comes up.

### Top level

- `README.md` — This file.
- `ANALYSIS_PLAN.md` — The analysis to run on these files and what both analyses keep fixed.
- `METHODS.md` — How each file in the archive was produced, with tools, versions and parameters.
- `MANIFEST.tsv` — Every other file with its relative path, size in bytes, SHA-256 and the place it was copied from.
- `VERSION` — Archive version, build details and the audit status of each upstream stage.
- `sample_sheet.tsv` — One row per sequencing library, with its group, origin, destination and replicate; the `group` column gives the labels to use.

### genome/

**Starting files** (inputs to the analysis plan):

- `genome/genome.fa` — The genome sequence that every coordinate in the archive refers to.
- `genome/genome.fa.fai` — The index of the genome sequence.
- `genome/genes.gtf` — All genes and transcripts of the final annotation.
- `genome/gene_info.tsv` — One row per gene: position, strand, representative transcript, number of transcripts, CDS length and whether its UTRs come from transcript evidence.
- `genome/tx2gene.tsv` — Transcript id to gene id.
- `genome/proteins.faa` — One protein per gene, from its representative transcript.
- `genome/cds.fa` — The coding sequence of each gene's representative transcript.
- `genome/transcripts.fa` — The sequence of every transcript.
- `genome/utr3.fa` — The 3′UTR of each gene's representative transcript, the sequences the miRNA network was built on.
- `genome/eggnog_annotations.tsv.gz` — eggNOG functional annotation per gene (orthologues, GO, KEGG, COG, Pfam); genes not listed have no annotation.
- `genome/rescued_genes.tsv` — The genes added from the transcript-based provisional annotation, with the provisional id each came from.

**`run_details/`** (background only, not inputs):

- `genome/run_details/rep_transcripts.gtf` — The representative transcript of each gene only.
- `genome/run_details/features/*.bed` — The gene regions used for the methylome models (promoters, UTRs, CDS, introns, 3′ flank), one file per region.
- `genome/run_details/features/elements.saf` — The promoter, exon, intron and gene-body regions used for the MeDIP counts.
- `genome/run_details/annotation_summary.tsv` — Gene and transcript statistics of the provisional, intermediate and final annotations side by side.
- `genome/run_details/final_stats.tsv` — Statistics of the final annotation.
- `genome/run_details/rescue_stats.tsv` — The numbers behind the gene rescue.
- `genome/run_details/attach_utrs_stats.tsv` — How UTRs were attached to the gene models.
- `genome/run_details/compare_old_models.tsv` — Overlap with the gene models of the original publication.
- `genome/run_details/busco_final.tsv` — BUSCO completeness of the proteins.
- `genome/run_details/busco_final_short_summary.txt` — BUSCO's own short summary of the same run.
- `genome/run_details/braker_version.txt` — Version of the gene caller.
- `genome/run_details/eggnog_run_metadata.tsv` — Versions and settings of the functional annotation run.
- `genome/run_details/eggnog_seed_orthologs.tsv.gz` — The search hits the functional annotation was built from.

### rnaseq/

**Starting files** (inputs to the analysis plan):

- `rnaseq/counts.tsv` — Raw read-pair counts, one row per gene and one column per RNA-seq library.

**`run_details/`** (background only, not inputs):

- `rnaseq/run_details/count_summary.tsv` — How many reads per library were counted, and why the rest were not.
- `rnaseq/run_details/versions.txt` — Software versions of the counting step.
- `rnaseq/run_details/star_mapping_summary.tsv` — Read mapping statistics per library.
- `rnaseq/run_details/star_run_metadata.txt` — Version and settings of the read mapper.
- `rnaseq/run_details/trim_summary.tsv` — Read trimming statistics for every library of all three assays.

### isoforms/

These tables describe transcript isoforms per library and per group. No test of differential isoform usage has been run; the group comparison in `isoform_summary.tsv` is descriptive.

**Starting files** (inputs to the analysis plan):

- `isoforms/isoform_fractions.tsv` — One row per transcript: its abundance in each library and its share of its gene's expression.
- `isoforms/isoform_summary.tsv` — One row per gene with several transcripts: how many are expressed, which one dominates overall and in each group, and whether the dominant one differs between groups.
- `isoforms/salmon/*.quant.sf` — The transcript-level quantification of each RNA-seq library, named by library.

**`run_details/`** (background only, not inputs):

- `isoforms/run_details/salmon_mapping_rates.tsv` — Share of reads assigned to transcripts per library.
- `isoforms/run_details/versions.txt` — Software versions of the quantification step.

### mirna/

**Starting files** (inputs to the analysis plan):

- `mirna/mirnas.fa` — The sequences of the curated mature miRNAs.
- `mirna/mirna_info.tsv` — One row per mature miRNA: sequence, seed, genomic locus, arm, family and how it was selected.
- `mirna/counts.tsv` — Raw read counts, one row per miRNA and one column per miRNA-seq library.

**`run_details/`** (background only, not inputs):

- `mirna/run_details/curation_summary.tsv` — How many candidates passed each curation step.
- `mirna/run_details/curate.log` — Log of the curation step.
- `mirna/run_details/score_table.tsv` — The prediction tool's estimate of true and false positives at each score cut-off.
- `mirna/run_details/mature_precursor_map.tsv` — Where each mature miRNA sits on its precursor.
- `mirna/run_details/precursors.fa` — Precursor hairpin sequences with some genomic flank.
- `mirna/run_details/precursors_core.fa` — Precursor hairpin sequences without flank.
- `mirna/run_details/rfam_hits.tsv` — Candidates that resembled other RNA classes, and what was done with them.
- `mirna/run_details/references_manifest.tsv` — The reference miRNA sets used, with sources and checksums.
- `mirna/run_details/collapse_tags.tsv` — Reads per library entering miRNA prediction.
- `mirna/run_details/mirdeep2_result.csv.gz` — The full output table of the miRNA prediction.
- `mirna/run_details/split_vs_unsplit.tsv` — Agreement between a fast trial prediction run and the final one.
- `mirna/run_details/assignment_summary.tsv` — Share of reads per library assigned to the curated miRNAs.
- `mirna/run_details/unassigned_top.tsv` — The most abundant read sequences not assigned to any curated miRNA.
- `mirna/run_details/counts_inputs.tsv` — Checksums of the miRNA set the counts were made from.
- `mirna/run_details/adapter_check.tsv` — The adapter check run on each miRNA library before trimming.

### medip/

MeDIP-seq has four IP libraries, each a pool for one group, and one Input library, without replication. The top-level tables are the single setting our own analysis starts from (duplicate reads excluded, 1 kb promoter, no region filter); the variants in `run_details/` are sensitivity checks, not starting points.

**Starting files** (inputs to the analysis plan):

- `medip/counts_promoter.tsv` — Raw read counts per gene promoter, one column per MeDIP library including the Input.
- `medip/counts_exon.tsv` — The same for the exons of each gene.
- `medip/counts_intron.tsv` — The same for the introns of each gene.
- `medip/counts_genebody.tsv` — The same for the whole gene.

**`run_details/`** (background only, not inputs):

- `medip/run_details/assignment_summary.tsv` — How many reads per library were counted, and why the rest were not.
- `medip/run_details/featurecounts_settings.tsv` — The counting settings used for each library.
- `medip/run_details/featurecounts_version.txt` — Version of the counting tool.
- `medip/run_details/input_regions/input_region_flags.tsv` — Genes and elements lying in regions where the Input library looks anomalous; our analysis uses this only for a sensitivity check.
- `medip/run_details/input_regions/input_bins.tsv.gz` — Input library read counts in fixed genomic windows, with their flags.
- `medip/run_details/input_regions/input_bins_summary.tsv` — Summary of the flagged windows.
- `medip/run_details/sensitivity_duplicates_kept/counts_*.tsv` — The same four count tables with duplicate reads kept, a sensitivity variant.
- `medip/run_details/sensitivity_duplicates_kept/assignment_summary.tsv` — Counting statistics of the duplicates-kept variant.
- `medip/run_details/sensitivity_duplicates_kept/input_region_flags.tsv` — Input-region flags of the duplicates-kept variant.
- `medip/run_details/sensitivity_duplicates_kept/input_bins_summary.tsv` — Input window summary of the duplicates-kept variant.
- `medip/run_details/mapping/fragment_length.tsv` — Estimated fragment lengths and the length the reads were extended to.
- `medip/run_details/mapping/mapping_summary.tsv` — Mapping and duplicate statistics per library.
- `medip/run_details/mapping/run_metadata.txt` — Versions and settings of the mapping step.
- `medip/run_details/mapping/genotype_check_verdict.txt` — The genotype check that confirmed which animals each MeDIP pool came from.
- `medip/run_details/mapping/genotype_check_library_match.png` — Figure of the genotype check.
- `medip/run_details/mapping/genotype_check_origin.tsv` — Origin-informative allele fractions per library.
- `medip/run_details/mapping/genotype_check_metadata.txt` — Inputs and settings of the genotype check.

### methylome/

Aggregate methylation profiles along a standard gene template, given as built for context. Group columns use the `group` labels of `sample_sheet.tsv`; `_ncbi` in a file name means exactly that.

**Starting files** (inputs to the analysis plan):

- `methylome/occurrence_profile_ncbi.tsv` — Per position along the gene template and per group, the share of genes with any methylation signal.
- `methylome/occurrence_profile_by_library.tsv` — The same per library.
- `methylome/mean_depth_profile_ncbi.tsv` — Per position and group, the mean methylation signal.
- `methylome/mean_depth_profile_by_library.tsv` — The same per library.
- `methylome/mean_depth_profile_ncbi_over_input.tsv` — The group profiles relative to the Input library, which corrects their shape but not differences between groups.
- `methylome/mean_depth_profile_by_library_over_input.tsv` — The same per library.
- `methylome/n_genes_represented_by_library.tsv` — How many genes contribute to each position of the template.
- `methylome/odds_ratios_ncbi.tsv` — Per position, odds ratios of methylation occurrence for the three main contrasts and their interaction.
- `methylome/expr_decile_depth_rankaligned.tsv` — Methylation profile per gene-expression decile, built the way the original publication built it.
- `methylome/expr_decile_depth_bygene.tsv` — The same built gene by gene, for comparison.
- `methylome/expr_decile_prob_rankaligned.tsv` — Methylation occurrence per expression decile, original construction.
- `methylome/expr_decile_prob_bygene.tsv` — The same built gene by gene.
- `methylome/expr_decile_meanexpr_rankaligned.tsv` — Mean expression of each decile, original construction.
- `methylome/expr_decile_meanexpr_bygene.tsv` — The same built gene by gene.
- `methylome/expr_decile_n_rankaligned.tsv` — Number of genes in each decile, original construction.
- `methylome/expr_decile_n_bygene.tsv` — The same built gene by gene.
- `methylome/expr_decile_over_input_rankaligned.tsv` — Decile profiles relative to the Input library, original construction.
- `methylome/expr_decile_over_input_bygene.tsv` — The same built gene by gene.
- `methylome/intron3p_occurrence_ncbi.tsv` — Methylation occurrence base by base over the last 200 bp of introns, per group.
- `methylome/cpg_oe_profile.tsv` — CpG observed/expected along the template, as a covariate.

**`run_details/`** (background only, not inputs):

- `methylome/run_details/expr_decile_settings.txt` — Settings of the expression-decile models.
- `methylome/run_details/over_input_settings.txt` — Settings of the Input-relative models.
- `methylome/run_details/library_depth_summary.tsv` — Signal coverage per library.
- `methylome/run_details/variant_comparison.tsv` — How closely the duplicates-kept profiles follow the main ones.
- `methylome/run_details/versions.txt` — Software versions.
- `methylome/run_details/cpg_bin_sums.tsv` — The sums behind the CpG profile.
- `methylome/run_details/figures/*.pdf` — Plots of the top-level models.
- `methylome/run_details/variant_promoter34/*` — The same models with the short promoter window of the original publication instead of 1 kb.
- `methylome/run_details/variant_duplicates_kept/*` — The same models with duplicate reads kept.
- `methylome/run_details/variant_duplicates_kept_promoter34/*` — The same models with duplicates kept and the short promoter window.
- `methylome/run_details/per_gene_profiles/*.depth.tsv.gz` — Per library, the methylation signal of every gene at every template position, from which the models are built.
- `methylome/run_details/per_gene_profiles/*.occurrence.tsv.gz` — The same as presence or absence of signal.
- `methylome/run_details/per_gene_profiles/cpg_oe.tsv.gz` — CpG observed/expected per gene and template position.

### network/

The miRNA–target network and the control networks it is tested against. Single edges are close to chance, so the network is meant to be used only against its control networks.

**Starting files** (inputs to the analysis plan):

- `network/edges.tsv.gz` — The network: one row per miRNA–gene pair, with the number and types of seed sites and supporting alignment scores.
- `network/nodes_mirna.tsv` — Every curated miRNA with its arm, conservation and expression; the network's miRNAs are the rows with `working` = 1.
- `network/control_networks.tsv.gz` — The 100 control networks in one table, each built like the network but with a composition-matched control seed in place of each real seed; the `network` column says which control network a row belongs to (the table is sorted by it), and the `mirna` column names the real miRNA each control stands in for.

**`run_details/`** (background only, not inputs):

- `network/run_details/edges_8mer_all_mirnas.tsv.gz` — The same kind of network for all curated miRNAs, star arms included.
- `network/run_details/edges_all_rules.tsv.gz` — Every miRNA–gene pair with any seed site, the table the network was selected from.
- `network/run_details/sites.tsv.gz` — Every individual seed site in the 3′UTRs.
- `network/run_details/sites_other_regions.tsv.gz` — Seed sites in coding sequence, kept apart from the network.
- `network/run_details/control_seeds.tsv.gz` — Every control seed and its target counts.
- `network/run_details/null_per_mirna.tsv` — Per miRNA, its targets against those of its own controls.
- `network/run_details/null_by_rule.tsv` — Network size against the controls under several site rules, all miRNAs.
- `network/run_details/null_by_rule_working.tsv` — The same for the network's miRNAs.
- `network/run_details/network_summary.tsv` — Size and degree statistics of the any-site table.
- `network/run_details/network_summary_by_rule.tsv` — Size of the network under several site rules against the controls.
- `network/run_details/network_summary_8mer_all_mirnas.tsv` — Summary of the all-miRNA network.
- `network/run_details/network_summary_working.tsv` — Summary of the network, with its comparison to the control networks.
- `network/run_details/enrichment_by_class.tsv` — Excess of targets over the controls by miRNA class.
- `network/run_details/enrichment_by_class.png` — Figure of the same.
- `network/run_details/enrichment_by_class.pdf` — The same figure as PDF.
- `network/run_details/degree_distribution_provisional.tsv` — An exploratory histogram of targets per miRNA, made on an earlier annotation and not updated.
- `network/run_details/degree_distribution_provisional.png` — Figure of the same.
- `network/run_details/control_network_edge_counts.tsv` — The number of edges, miRNAs and genes in each control network.
- `network/run_details/inputs.tsv` — Annotation, input checksums and parameters of the network run.
- `network/run_details/run.log` — Log of the network run.
