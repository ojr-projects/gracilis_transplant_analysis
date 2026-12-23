# Interfaces between stages

Every stage script follows this contract so stages can be built independently and run in parallel. Paths on the box; override with the environment variables.

## Environment

| Variable | Default | Meaning |
|---|---|---|
| `GRAC_REPO` | `$HOME/gracilis_transplant_analysis` | Clone of this repo |
| `GRAC_DATA` | `$HOME/data` | Genome and reads |
| `GRAC_WORK` | `$HOME/work` | Bulk per-stage outputs, `$GRAC_WORK/<NN>/` |
| `THREADS` | stage-specific | Threads for this script |
| `ANNOT` | `$GRAC_WORK/02/annotation/current` | Annotation directory to use (symlink to `provisional` or `final`) |

- Tools run via `micromamba run -n <env> ...`. Each stage lists its env(s) in `00_setup/envs/<env>.yml`.
- Library IDs are the `library` column of `00_setup/sample_sheet.tsv` (e.g. `RNA_VV_1F`, `miRNA_MM_8M`, `MeDIP_VM_10F`, `MeDIP_Input`). Scripts loop over the sheet; no hard-coded sample lists.
- Small results to commit go in `<stage>/results/` in the repo. Bulk output goes in `$GRAC_WORK/<NN>/`.
- Scripts are idempotent: skip a step when its output exists, write to a temp name and rename on success.

## Files

| Producer | Path | Content |
|---|---|---|
| 00 | `$GRAC_DATA/genome/genome.fa` (+`.fai`) | Genome, headers cut to the accession (`JBTVQG010000001.1`) |
| 00 | `$GRAC_DATA/genome/genome.sm.fa` | Soft-masked genome |
| 00 | `$GRAC_DATA/reads/raw/{run}_1.fastq.gz`, `_2` (paired) or `{run}.fastq.gz` | ENA downloads |
| 00 | `$GRAC_DATA/reads/trim/{library}_R1.fastq.gz` (+`_R2` for RNA) | Trimmed reads. miRNA: read 1 only, adapter-trimmed, 18–30 nt. MeDIP: single-end. |
| 01 | `$GRAC_WORK/01/bam/{library}.bam` (+`.bai`), `$GRAC_WORK/01/merged.bam` | STAR alignments, coordinate-sorted |
| 02 | `$GRAC_WORK/02/annotation/{provisional,final}/` and symlink `current` | Annotation directory, layout below. `current` points at `final` since 2026-12-21. Since 2026-12-22 `final` = BRAKER3-based genes (`AgraG000001`–`AgraG027176`, unchanged) + 3,253 rescued provisional genes (`AgraG027177`–`AgraG030429`; map to `AgraP` ids in `02_gene_calling/results/rescued_genes.tsv`); the BRAKER-only set is `final_braker_only` |
| 03 | `03_functional_annotation/results/AgraG.emapper.annotations.gz`, `AgraG.emapper.seed_orthologs.gz`, `run_metadata.tsv` | Local eggNOG-mapper output for the final `proteins.faa`, gzipped; one row per `gene_id` in the `query` column (used by stage 12). Env `eggnog2` is built by `03_functional_annotation/setup.sh` (spec `03_functional_annotation/env_eggnog.yml`), not by `00_setup/bootstrap.sh`; database md5s in `results/eggnog_data_md5.txt`. |
| 04 | `04_RNAseq_counts_isoforms/results/rna_counts.tsv` | `gene_id` + one integer column per RNA library |
| 04 | `.../results/isoform_fractions.tsv`, `isoform_summary.tsv` | Per-transcript TPM/fraction per library; per-gene isoform count and dominant isoform |
| 05 | `05_miRNA_prediction/results/mirnas.fa`, `mirna_info.tsv`, `precursors.fa` (10 nt genomic flank each side), `precursors_core.fa` (no flank), `mature_precursor_map.tsv` (arm `start`/`end` on the flanked precursor, plus `core_start`, `core_end`, `flank5`, `flank3`), `rfam_hits.tsv` | Curated mature miRNAs (`Agra-miR-N-5p/3p` or family name where conserved); info: id, sequence, seed (nt 2–8), locus, strand, score, family |
| 06 | `06_miRNA_targets_network/results/network_edges.tsv.gz` | One row per miRNA-gene pair with at least one canonical site: `mirna, gene_id, n_sites`, per-type site counts, `miranda_supported, best_miranda_score, best_energy, utr3_source, utr3_length` |
| 06 | `.../results/network_edges_primary.tsv.gz`, `network_summary_primary.tsv` | **Primary network** (use this downstream): rows of `network_edges.tsv.gz` with at least one 8mer site (`PRIMARY_RULE=8mer`), same columns |
| 06 | `.../results/network_summary_by_rule.tsv`, `null_shuffled_seed_by_rule.tsv`, `inputs.tsv` | Edge, miRNA and gene counts under stricter edge rules against the control-seed null (`null_method` column); annotation tag and input checksums |
| 06 | `.../results/network_edges_working.tsv.gz`, `network_summary_working.tsv`, `null_shuffled_seed_by_rule_working.tsv`, `mirna_classes.tsv` | **Working network** (stage 12 uses this): rows of the primary network whose miRNA is a mature arm with mean CPM ≥ `MIN_CPM` (default 0: all mature arms) from `07_miRNA_counts/results/mirna_counts.tsv`; same columns. Its summary carries its real/null row. `mirna_classes.tsv`: per miRNA `arm_type, conservation, family, mean_cpm, expressed, working`. Stage 06 needs stage 07 counts covering exactly the miRNAs of `mirnas.fa` |
| 06 | `.../results/sites.tsv.gz`, `null_shuffled_seed_counts.tsv`, `null_shuffled_seed_controls.tsv.gz` | Every site; per-miRNA null counts and empirical p (`p_targets`, `p_targets_8mer`); every control (`mirna, control, method, sequence, seed`, counts). Null method (`null_method` column; default `seedperm` = permutations of the real seed nt 2-8, CpG-matched where possible, never a real seed; earlier method `dinuc`). A miRNA with n < `NULL_N` controls uses control ((k-1) mod n)+1 in null network k |
| 06 | `.../results/control_networks.tsv.gz` (gitignored, ~180 MB; on the box), `control_network_edge_counts.tsv` | **Control networks** of the working network (stage 12 uses these as given; nothing downstream rebuilds them): network k = for every working miRNA its control ((k-1) mod n)+1 under the 8mer rule. One long table, columns `network` (k), `mirna` (the real miRNA the control stands in for), `gene_id, n_sites, site_types, utr3_source, n_8mer, n_7mer_m8, n_7mer_A1, utr3_length` (as in the edge tables; no miRanda columns), `control` (number in `null_shuffled_seed_controls.tsv.gz`); rows sorted by `network, mirna, gene_id`. `control_network_edge_counts.tsv`: `network, edges, mirnas, genes, null_edges, null_method`; each network's edge count equals the null count for k (checked when written and again by `run.sh`) |
| 06 | `.../results/network_enrichment_by_class.{tsv,png,pdf}` | Real/null 8mer-target excess by arm x conservation x expression; supplementary-figure candidate |
| 07 | `07_miRNA_counts/results/mirna_counts.tsv` | `mirna` + one integer column per miRNA library |
| 08 | `$GRAC_WORK/08/bam/{library}.bam` (+`.bai`) | bowtie2, MAPQ≥10, duplicates marked |
| 08 | `$GRAC_WORK/08/bw/{library}.cpm.bw`, `$GRAC_WORK/08/fragment_length.tsv` | CPM coverage of extended reads, duplicates excluded; `bw_dupkept/` holds the same with duplicates kept |
| 09 | `09_methylome_models/results/profile_{library}.{depth,occurrence}.tsv.gz` | `gene_id` × 180 bins, columns `{feature}_{01..20}` in template order |
| 09 | `.../results/models/*.tsv`, `figures/*.pdf` | Aggregated models and plots; group-level files carry the suffix `_ncbi` (groups from the sheet `group` column, the only labelling since the label item was closed 2026-12-21; no `_thesis` outputs). `*_over_input.tsv` (+ `over_input_settings.txt`, `*over_input*.pdf`): aggregate log2 IP/Input enrichment with Input support and a `input_thin` flag; for model shape only, not group differences |
| 10 | `10_MeDIP_counts/results/medip_counts_{promoter,exon,intron,genebody}.tsv` | `gene_id` + one integer column per MeDIP library, duplicates excluded. The duplicates-kept variant has the same files under `results/dupkept/`, as do stages 09 and 11. Also `input_bins.tsv.gz`, `input_bins_summary.tsv` and `input_region_flags.tsv` (`gene_id element length_bp frac_high frac_low flagged annotation_tag`: input artefact-region flags, one row per feature; per variant; absent if there is no Input library). |
| 11 | `11_contrasts/results/{rna,mirna}_{SvC,OvO,DvD,VMvVV,MVvMM}.tsv` | `id, baseMean, log2FC, lfcSE, stat, pvalue, padj, log2FC_shrunk` |
| 11 | `.../results/medip_fc_{SvC,OvO,DvD}_{element}_ncbi.tsv`, `summary_counts.tsv` | MeDIP fold changes, NCBI labels (sheet `group`; `labelling` column = `ncbi`; the `thesis` labelling was removed 2026-12-21); counts of hits. Input-region-filtered sensitivity set in `results/{,dupkept/}input_filtered/` (same names), compared in `medip_input_filter_comparison.tsv` |
| 12 | `12_functional_enrichment/results/network_test.tsv`, `network_test_controls.tsv`, `network_test_thresholded.tsv` (+ `_controls`) | Network signal test, one row per contrast: `contrast, genes, mirnas, genes_with_edge, statistic, control_mean, control_sd, control_min, control_max, z, controls_le_real, p_empirical, p_holm, gate_passed`; the control values; the secondary thresholded test |
| 12 | `.../results/rna_{camera,camera_estimated_cor,gsea,ora}.tsv.gz`, `rna_method_comparison.tsv` | RNA enrichment, one row per contrast × source × tested direction × set: `data_type, contrast, source, set_id, set_name, namespace, set_size, background_size, tested_direction, direction, statistic, pvalue, padj, method` (+ method-specific columns). `rna_camera` is the primary test |
| 12 | `.../results/mirna_target_enrichment.tsv.gz`, `mirna_target_global.tsv` (+ `_controls.tsv.gz`) | miRNA-target enrichment against the control networks, with `gate_passed`; do not interpret rows with `gate_passed` = 0 |
| 12 | `.../results/medip_ora_exploratory.tsv.gz`, `enrichment_summary.tsv`, `gene_sets.tsv.gz`, `gene_set_sources.tsv`, `inputs.tsv` | Exploratory MeDIP over-representation; counts of significant sets; every gene set with its member genes (`genes`, comma-separated); input checksums, versions, seed |
| 13 | `13_isoform_usage/results/dtu_genes.tsv.gz`, `dtu_transcripts.tsv.gz`, `summary.tsv` | Differential transcript usage, one row per contrast × gene (`padj`, `dtu`, `top_transcript`, `top_delta_usage`, comparison tests, stage 11 expression, annotation) and contrast × transcript (`usage_A, usage_B, delta_usage, log_odds_diff, statistic, pvalue, padj_transcript`); A over B as in Table 1. Inputs: the salmon `quant.sf` files and `tx2gene.tsv` of the transfer archive. Env `dtu_r` (`13_isoform_usage/env_dtu_r.yml`) |
| 13 | `.../results/splicing_hypothesis.tsv`, `enrichment_scan_exploratory.tsv.gz`, `overlap_with_expression.tsv` | The pre-registered splicing test (`role` = `pre-registered`) and what is reported beside it; exploratory scan of all stage 12 sets; overlap with stage 11 |
| 13 | `.../results/calibration_summary.tsv`, `calibration_runs.tsv`, `mock_labels.tsv`, `pvalue_histograms.{tsv,png}`, `inputs.tsv` | Mock-label calibration (`supported` per contrast: do not interpret lists with 0); input checksums, versions, seed |
| 13 | `.../results/filter_summary.tsv`, `gene_covariates.tsv`, `orientation_check.tsv` | Transcripts and genes left at each filter step; per tested gene `n_quantified, n_tested, mean_gene_count, median_transcript_length` (covariates of the adjusted regression); per contrast, agreement of the model's sign with the observed usage difference |

## Annotation directory layout (stage 02)

| File | Content |
|---|---|
| `genes.gtf`, `genes.gff3` | All genes and transcripts. Gene IDs `AgraG000001` (final) or `AgraP000001` (provisional); transcripts `<gene>.t1`… Features: gene, transcript, exon, CDS, five_prime_utr, three_prime_utr. Source (column 2) in final: `BRAKER3_StringTie`, or `StringTie_TransDecoder_rescue` for rescued provisional genes, which are numbered after, and listed after, all BRAKER-based genes in every file of the directory (each block in genome order). |
| `rep_transcripts.gtf` | One representative transcript per gene |
| `tx2gene.tsv` | `transcript_id, gene_id` |
| `gene_info.tsv` | `gene_id, chrom, start, end, strand, rep_transcript, n_transcripts, cds_len, utr5_source, utr3_source` (source: `evidence`, `inferred`, `none`) |
| `proteins.faa`, `transcripts.fa`, `cds.fa` | One protein per gene (representative); all transcripts; representative CDS |
| `utr3.fa` | 3′UTR of the representative transcript, sense strand, header `>gene_id utr3_source=...` |
| `features/{promoter1k,promoter34,utr5,cds1,cds2,cds3,intron1,intron2,utr3,flank3}.bed` | BED6, name = `gene_id`, strand = gene strand, representative transcript, clipped to scaffold bounds. Multi-piece UTRs: one line per piece, in genomic order. CDS and introns numbered in transcription order. |
| `features/elements.saf` | featureCounts SAF, `GeneID` = `gene_id|promoter`, `|exon`, `|intron`, `|genebody` |

Coordinates: BED is 0-based half-open; GTF/GFF/SAF are 1-based inclusive.

Stages 04, 06, 07, 09, 10 and 11 write `results/annotation_tag.txt` or `results/inputs.tsv` last, recording the annotation (provisional or final) and input checksums their results were made from. A stage refuses inputs made from a different annotation.
