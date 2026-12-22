# 11_contrasts

DESeq2 contrasts for RNA and miRNA (5 each) and fold-change-only MeDIP contrasts (3).

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). **Status: run on the final annotation (2026-12-21; re-run 2026-12-22 on the final annotation with the rescued provisional genes; see Run record and Results).** Validated first on the earlier corrected count tables (below). Audit status is in `CODE_AUDIT.md`.

## Run

```bash
THREADS=12 bash 11_contrasts/run.sh
# optional: BASELINE_DIR=<old deseq_v3 dir> MIRNA_MAP=<mirna→old_id tsv> for compare_baselines.py
```

Reads `04_…/results/rna_counts.tsv`, `07_…/results/mirna_counts.tsv`, `10_…/results/medip_counts_{element}.tsv` and, if present, the duplicates-kept variant `10_…/results/dupkept/medip_counts_{element}.tsv`; any missing input is skipped with a note.

**Annotation tags and stale outputs.** RNA and MeDIP tables depend on the annotation. The run stops if `rna_counts.tsv` or the MeDIP tables exist without their stage's `annotation_tag.txt` (stage incomplete), or if stages 04 and 10 carry different tags (override: `ALLOW_MIXED_TAGS=1`). Every run deletes `results/` and rebuilds it (nothing is reused, so tables from an earlier annotation or a now-missing assay cannot survive); `results/input_tags.tsv` records the input tags and `results/annotation_tag.txt` is written last, only after every step succeeded. A failure in any step kills the background DESeq2 jobs. RNA and miRNA fits run in parallel. Envs: `r` (DESeq2, data.table), `annot` (python/pandas/scipy). Each script can be run alone (see headers).

## Contrasts (Table 1: log2FC = A over B)

| # | Name | A | B | Fit |
|---|---|---|---|---|
| 1 | SvC | Change (VM, MV) | Static (VV, MM) | `~ origin + destination + change`, coef `change_Change_vs_Static` |
| 2 | OvO | origin V (VV, VM) | origin M (MV, MM) | same fit, coef `origin_V_vs_M` |
| 3 | DvD | destination V (VV, MV) | destination M (VM, MM) | same fit, coef `destination_V_vs_M` |
| 4 | VMvVV | VM | VV | `~ group` on all 12, contrast VM vs VV |
| 5 | MVvMM | MV | MM | `~ group` on all 12, contrast MV vs MM |

- The three-term model has 4 parameters for 4 cells (full rank, asserted); each coefficient equals the average of the two matched log ratios, e.g. change = ((VM+MV) − (VV+MM))/2.
- Contrasts 4–5 are also fitted on the 6-library subsets (`~ group`, earlier approach) → `results/subset_fit/`.
- Wald test, BH, `alpha = 0.05` for independent filtering. Pre-filter: total count ≥ 10 (`MIN_TOTAL`).
- `log2FC_shrunk`: `lfcShrink(type = "normal")` for every contrast — works for coefficients and contrasts alike, fast, and matches the earlier work.

**Guards against the historical errors.** Factors are built only from the sample sheet; count columns are matched to library IDs and reordered, with an assertion (any column order on disk is fine, a missing library stops the run); input must be non-negative integers; `resultsNames` are asserted; every contrast runs an orientation check (Spearman between log2FC and the A-over-B group-mean ratio of normalised counts must be > 0.5 and signs of strong hits must agree ≥ 90 %, else the run stops).

## MeDIP (`medip_fold_change.py`)

No p-values (one pooled, unreplicated IP library per group). Median-of-ratios size factors on the 4 IP libraries; genes with mean normalised count ≥ 10 kept; pseudocount 1. Per contrast: the two matched ratios (SvC: VM/VV, MV/MM; OvO: VV/MV, VM/MM; DvD: VV/VM, MV/MM), the pooled ratio (sum A / sum B), and the consistent log2FC (smaller-magnitude matched ratio if same sign, else 0); `listed` = |consistent| ≥ 1. Libraries are labelled by the sample-sheet `group` column (the NCBI labels; `labelling` = `ncbi` in every table and file name), so the SvC matched pairs are 10F/6F and 6M/10M. **Labels (2026-12-21):** the VM/MV label item is closed by the PI: the genotype check (`08_MeDIP_mapping/results/genotype_check_library_match.png`) matched each MeDIP library to the RNA-seq library of the same file stem, so the NCBI labels are correct. The second labelling run until then (`thesis`, sheet column `medip_group_per_thesis`, VM and MV swapped) was removed: the column is no longer read and no `_thesis` output is written; the `ncbi` outputs are byte-identical to before (see `CODE_AUDIT.md`). `medip_fold_change.py` deletes stale `medip_fc_*_thesis.tsv` in its output dirs; `run.sh` rebuilds `results/` from empty anyway. The pooled log2FC is log2((mean A + 1)/(mean B + 1)), the same pseudocount scale as the matched ratios. Size factors need ≥ 50 genes with all four IP counts > 0 (else the run stops). `discordant` in the summary = genes where both matched ratios reach |log2FC| ≥ 1 with opposite signs; under pure noise a concordant call is as likely, so `discordant` is the empirical noise floor for `hits`.

**Duplicates-kept sensitivity variant.** 63–71 % of MeDIP IP reads are flagged duplicates (1.3–2.2 M usable reads per library), so both versions are reported: primary (duplicates excluded) in `results/`, duplicates kept in `results/dupkept/` with the same file names. `summary_counts.tsv`, `medip_pair_correlation.tsv` and `medip_size_factors.tsv` carry a `variant` column (`primary` / `dupkept`; NA for RNA and miRNA); `results/medip_pair_correlation.tsv` holds both variants. `medip_pair_correlation.tsv` gives the Spearman correlation between the two matched ratios (the honesty check). Input normalisation is not offered: one input serves all four IPs, so it cancels from every IP/IP ratio.

**Input-region sensitivity set (added 2026-12-21 at the PI's request).** Stage 10 flags features lying mostly (≥ 50 % of their length) in input bins with anomalously high coverage (collapsed repeats, copy-number artefacts) or near-zero coverage (unmappable); see `10_MeDIP_counts/README.md`. For each variant, `medip_fold_change.py` repeats every MeDIP contrast after dropping the features flagged for that element in the same variant's `input_region_flags.tsv` (size factors and the mean ≥ 10 filter re-applied to the remaining rows) and writes the same file layout to `results/input_filtered/` and `results/dupkept/input_filtered/`. `results/medip_input_filter_comparison.tsv` (both variants) gives side by side, per contrast × element (labelling `ncbi`): rows, tested, hits (listed), discordant and matched-pair Spearman, unfiltered and filtered, plus `features_dropped` and `flag_tag`. The flag table's `annotation_tag` must equal the MeDIP tag; if the table is absent or on another annotation, the filtered set is skipped with a `NOTE` in the log (tags are never mixed). The unfiltered outputs are unchanged by this (verified byte-identical, see `CODE_AUDIT.md`). The filtered set is a sensitivity check for artefact regions, not an input normalisation; `summary_counts.tsv` holds only the unfiltered results. The `dupkept` count tables must carry the same annotation tag as the primary ones, or the run stops.

## Outputs (`results/`)

| File | Content |
|---|---|
| `{rna,mirna}_{SvC,OvO,DvD,VMvVV,MVvMM}.tsv` | `id, baseMean, log2FC, lfcSE, stat, pvalue, padj, log2FC_shrunk` |
| `subset_fit/{rna,mirna}_{VMvVV,MVvMM}.tsv` | same, from the 6-library fits |
| `{assay}_normalised_counts.tsv`, `{assay}_design.tsv`, `{assay}_pca.{pdf,tsv}` | size-factor normalised counts; design used; VST PCA (top 500) |
| `medip_fc_{contrast}_{element}_ncbi.tsv` | normalised counts per group, matched ratios, pooled, consistent, listed |
| `medip_pair_correlation.tsv`, `medip_size_factors.tsv` | honesty check; IP size factors |
| `dupkept/medip_*`, `dupkept/summary_medip.tsv` | MeDIP duplicates-kept variant, same layout |
| `{,dupkept/}input_filtered/` | MeDIP input-region-filtered sensitivity set, same layout |
| `medip_input_filter_comparison.tsv` | tested, hits, discordant, pair Spearman with vs without the input filter (both variants) |
| `summary_counts.tsv` | strict TSV, columns `assay contrast fit element labelling variant rows_after_prefilter tested p05 hit_rule hits hits_up hits_down discordant pair_spearman`; `fit` ∈ `origin+destination+change`, `group_12lib`, `group_6lib_subset`, `fold_change_only_pooled` |
| `input_tags.tsv`, `annotation_tag.txt` | annotation tag of each input; tag of the complete run |
| `baseline_comparison.tsv` | optional, from `compare_baselines.py` |

## Run record

- 2026-12-21: run on the provisional annotation (stage 04 and 10 tables tagged `provisional`).
- 2026-12-21: re-run on the final annotation with `run_downstream.sh` from the repo root, after stages 04 (counts) and 10. Defaults throughout (`MIN_TOTAL=10`, `alpha = 0.05`). DESeq2 1.46.0 on the box (`results/sessionInfo_{rna,mirna}.txt`). `results/input_tags.tsv`: rna `final`, medip `final`, mirna annotation-independent; `results/annotation_tag.txt` = `final`.
- 2026-12-22: re-run the same way on the final annotation with the 3,253 rescued provisional genes (30,429 genes; stage 02 README), after stages 04 and 10 were re-run on it. The numbers below are from this run.

## Results (final annotation)

RNA (`results/summary_rna.tsv`): 29,263 genes pass the pre-filter, 29,244 tested (12-library fits). FDR hits, padj < 0.05 (up / down, A over B):

| RNA | SvC | OvO | DvD | VMvVV | MVvMM |
|---|---|---|---|---|---|
| 12-library fit | 3 (2 / 1) | 342 (144 / 198) | 3,322 (1,718 / 1,604) | 1,318 (598 / 720) | 1,101 (603 / 498) |
| 6-library subset fit | – | – | – | 778 (371 / 407) | 1,031 (584 / 447) |
| BRAKER-only final annotation, 12-library fit | 3 | 298 | 3,089 | 1,254 | 1,045 |
| provisional annotation, 12-library fit | 9 | 349 | 3,199 | 1,283 | 1,067 |

miRNA (`results/summary_mirna.tsv`): does not depend on the annotation. The miRNA tables are byte-identical to the provisional run (checked with `git diff` against the previous commit; only the `mirna_pca.pdf` bytes differ). 904 miRNAs tested; hits SvC 0, OvO 20, DvD 138, VMvVV 65, MVvMM 52 (subset fits 34 and 69).

MeDIP (`results/summary_medip.tsv`, primary variant, NCBI labels): listed genes (|consistent log2FC| ≥ 1) per contrast, with `discordant` (the noise floor) in brackets:

| Element | tested | SvC | OvO | DvD |
|---|---|---|---|---|
| promoter | 603 | 3 (9) | 3 (2) | 9 (3) |
| exon | 12,884 | 19 (19) | 19 (16) | 19 (19) |
| intron | 15,942 | 44 (34) | 39 (42) | 34 (44) |
| gene body | 18,304 | 48 (40) | 42 (46) | 40 (48) |

Hits are close to the discordant count in every cell, as they were on the provisional and the BRAKER-only final annotation. The matched-pair Spearman is between −0.055 and 0.055 (duplicates kept: between −0.031 and 0.031). The duplicates-kept variant and the input-filtered sets are in `summary_counts.tsv`, `dupkept/summary_medip.tsv` and `medip_input_filter_comparison.tsv`.

## Validation (2026-12-21, local, DESeq2 1.42.0)

Run on `R3_revision/deseq_v3/rna_fragment_counts.tsv` and `mirna_counts.tsv` (columns renamed via `original_file_stem`, `--stem-columns`). Contrasts 1–3 reproduce the earlier corrected results gene for gene (log2FC r = 1.0000, sign agreement 100 %, identical p-values; p<0.05 counts identical). FDR hit counts differ slightly only because independent filtering now uses `alpha = 0.05`:

| RNA | SvC | OvO | DvD | VMvVV | MVvMM |
|---|---|---|---|---|---|
| earlier (6-lib subset for 4–5) | 0 | 180 | 2158 | 505 | 645 |
| this script, subset fit | 0 | 199 | 2182 | 491 | 637 |
| this script, 12-library fit | – | – | – | 853 | 685 |

(Re-run 2026-12-21 after the audit fixes, same DESeq2 1.42.0 env, `build_de/base_rna.tsv`: the numbers above; the code before the fixes gives byte-identical tables on the same input. An earlier version of this table listed 196 / 2181 / 502 / 643 / 856 / 691, which neither version reproduces.)

miRNA contrasts 1–3 and subset fits match the earlier counts exactly (7, 163, 577, 205, 454); the 12-library fit gives 273 (VMvVV) and 332 (MVvMM). MeDIP script tested on synthetic counts with a planted 4× origin effect: under `ncbi` 193/293 planted genes listed in OvO and ~0 in SvC/DvD; (at the time also run under the since-retired `thesis` labelling, where the same genes moved to DvD, as expected from the VM/MV swap). Unplanted matched-pair Spearman ≈ 0.01.

`tests/test_medip_filter.sh` (synthetic counts and flags): the unfiltered outputs are identical with and without the filter options, and (with `OLD_SCRIPT=`) byte-identical to the script before this change; the filtered set equals a run on counts with exactly the flagged rows removed by hand; flags apply per element; a wrong tag or a missing table skips the filtered set with a note. PASS (pandas 3.1.2, scipy 1.18.1). On the committed provisional stage 10 tables, the new and old scripts give byte-identical outputs for both variants, identical to the committed `results/`.

Thesis labelling removed (2026-12-21): `tests/test_medip_filter.sh` now also checks that no `_thesis` file is written, that stale ones are deleted from both output dirs, and that every table has `labelling` = `ncbi` only; with `OLD_SCRIPT=` it compares unfiltered and input-filtered outputs to the earlier script after dropping that script's thesis files and rows: byte-identical. On the committed stage 10 tables (both variants, with flags) the new script reproduces the committed `ncbi` files, `medip_size_factors.tsv`, `summary_medip.tsv`, the merged `medip_pair_correlation.tsv`, `medip_input_filter_comparison.tsv` and `summary_counts.tsv` byte for byte once the thesis rows are removed from the committed tables.
