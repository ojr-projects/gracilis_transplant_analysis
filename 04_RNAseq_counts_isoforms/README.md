# 04_RNAseq_counts_isoforms

Per-gene fragment counts and isoform details for the 12 RNA-seq libraries against the stage 02 annotation.

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). **Status: gene counts run on the final annotation (2026-12-21); salmon isoforms on the final annotation still running.** `isoform_tables.py` was first tested on synthetic salmon output. Audit status is in `CODE_AUDIT.md`.

## Run

```bash
THREADS=48 bash 04_RNAseq_counts_isoforms/run.sh            # uses $ANNOT (default $GRAC_WORK/02/annotation/current)
SKIP_SALMON=1 bash 04_RNAseq_counts_isoforms/run.sh         # counts only (minutes), unblocks stage 11
SALMON_DECOY=0 bash 04_RNAseq_counts_isoforms/run.sh        # transcriptome-only index if the decoy index is too slow
```

Envs: `map` (featureCounts, python/pandas for the reshape), `annot` (salmon, python/pandas). Sources `00_setup/lib.sh` (`mrun`, `wait_env`). Trimmed FASTQs are checked before the salmon index is built; `featureCounts -T` is capped at 64. Libraries come from `00_setup/sample_sheet.tsv` (assay `RNA`).

## Steps

1. **featureCounts** (one call, all 12 BAMs from `$GRAC_WORK/01/bam/`): `-p --countReadPairs -s 0 -C --primary -t exon -g gene_id`. Fragments, unstranded, chimeric pairs dropped, multi-mappers not counted (STAR NH>1), `-B` off so pairs with one mapped mate still count. BAM-path columns are renamed to library IDs and the order is asserted against the sheet.
2. **salmon index** on `transcripts.fa` with the genome as decoy (`-k 31`), built once per annotation and decoy setting (`$GRAC_WORK/04/<tag>/salmon/index_decoy{1,0}`).
3. **salmon quant** per library: `-l A --validateMappings --gcBias`, `SALMON_JOBS` (4) jobs in parallel, `THREADS/SALMON_JOBS` threads each, into `salmon/quant_decoy{1,0}/<library>`. Each job runs under `set -euo pipefail`, clears any partial output first and must produce `quant.sf`; any failed job stops the script.
4. **isoform_tables.py**: TPM and isoform fraction per transcript; per-gene summary.

## Outputs

| File | Content |
|---|---|
| `results/rna_counts.tsv` | `gene_id` + one integer column per RNA library (sheet order). The input to stage 11. |
| `results/rna_counts.summary.tsv` | featureCounts assignment summary per library, with a `fraction_assigned` row |
| `results/isoform_fractions.tsv` | `transcript_id, gene_id, {lib}_TPM…, {lib}_frac…, mean_TPM, mean_frac` |
| `results/isoform_summary.tsv` | `gene_id, n_transcripts, n_expressed_transcripts, gene_mean_TPM, dominant_transcript, dominant_fraction, dominant_{VV,VM,MV,MM}, dominant_differs_between_groups, rep_transcript, dominant_is_rep` |
| `results/salmon_mapping_rates.tsv` | salmon reads processed, % mapped, detected library type |
| `results/versions.txt` | featureCounts and salmon versions, salmon decoy setting |
| `results/annotation_tag.txt` | which annotation (`provisional` or `final`) the tables above describe; written last, only when every requested output is complete |

Definitions: isoform fraction = transcript TPM / gene TPM in that library. Expressed transcript: mean TPM ≥ 1 and mean fraction ≥ 0.1. Dominant overall = highest mean fraction; dominant per group = highest summed TPM in that group's 3 libraries (empty if the gene is silent in the group). Dominant fields are filled only for genes with mean gene TPM ≥ 1.

**Provisional vs final annotation.** `results/` always holds the tables for the annotation `$ANNOT` currently points to (recorded in `annotation_tag.txt`), so other stages read one fixed path. The tag file is deleted at the start of every run and written only at the end; if it is missing or names another annotation, all old tables in `results/` are deleted before anything runs, so a `SKIP_SALMON=1` run after switching to `final` leaves no provisional isoform tables behind. Downstream stages must treat `results/` without `annotation_tag.txt` as incomplete. Bulk work goes to `$GRAC_WORK/04/<tag>/` (featureCounts raw output, salmon index and quant), so provisional and final runs never overwrite each other and are each idempotent. Commit only the final-annotation tables.

## Run record

- 2026-12-21, provisional annotation: featureCounts and salmon (featureCounts v2.1.1, salmon 2.14.0, decoy index).
- 2026-12-21, final annotation: re-run with `run_downstream.sh` from the repo root. It runs this stage first with `SKIP_SALMON=1` (counts only, `THREADS=16`), then the salmon step last. featureCounts v2.1.1 (`results/versions.txt`).

**Isoform tables (final annotation, salmon, 2026-12-21).** `isoform_fractions.tsv`, `isoform_summary.tsv`, `salmon_mapping_rates.tsv` and `annotation_tag.txt` (`final`) are from the final annotation. Salmon mapped 64.3–67.3% of reads per library (provisional 69.6–71.9%). Of 10,564 genes with more than one transcript in the summary, 6,778 have more than one expressed transcript, and in 3,796 the dominant transcript differs between groups.

## Results (final annotation)

- 27,176 genes in `results/rna_counts.tsv`.
- featureCounts assigned fraction per library: 0.710–0.748 (`results/rna_counts.summary.tsv`). On the provisional annotation it was 0.763–0.792.

**Open issue, under review (not resolved): provisional genes with no final counterpart.** 3,501 provisional genes have no same-strand overlapping gene in the final annotation. 2,889 of them had a mean of at least 10 reads per library. Together they carried 9.1% of the reads assigned on the provisional annotation. They are mostly multi-exon (median 5 exons, median CDS 927 bp). It was checked by the lead session on 2026-12-21; the check is not a committed script or table.
