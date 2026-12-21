# Code Audit: 11_contrasts

**Status: ALL CLEAR** (Confirmation - 2026-12-21 - round 2)

_Entries are newest first. The first audit is at the bottom._

## Confirmation - 2026-12-21 - round 2

VERDICT: ALL CLEAR

### Judgement of post-response changes

| Item | Change (short) | Judgement | Reason |
|---|---|---|---|
| Change after response 1 (2026-12-21, input-filtered MeDIP sensitivity set) | `medip_fold_change.py` (`analyse`, `load_flags`, `--flags`/`--expect-tag`/`--filtered-outdir`, `medip_input_filter_comparison.tsv`) and `run.sh:98-111, 145-150` | confirmed sound | Unfiltered `analyse()` path is unchanged; `load_flags()` validates required columns, `flagged ∈ {yes, no}`, and exact `annotation_tag == --expect-tag` match (skipping with a `NOTE` rather than mixing tags); filtered set drops flagged `gene_id`s per element, re-estimates size factors and `mean >= 10` filter into `input_filtered/`, merges both variants' comparison tables atomically, and leaves `summary_counts.tsv` strictly unfiltered. Verified on committed `results/`: `medip_input_filter_comparison.tsv` has 24 rows (`2 variants × 3 contrasts × 4 elements × ncbi`), `features_dropped` matches stage 10's `input_bins_summary.tsv` for all 8 `(variant, element)` pairs exactly, and 0 flagged exon genes leak into `input_filtered/medip_fc_OvO_exon_ncbi.tsv`. |
| Change after response 2 (2026-12-21, round-1 minor finding) | `run.sh:56-64` validates `$MED/dupkept/annotation_tag.txt` exists and equals `$MED_TAG` | confirmed fixed | Stops if `dupkept` count tables exist without `dupkept/annotation_tag.txt` or on a different annotation tag than primary, and propagates `DK_TAG` into `MED_TAG` if only `dupkept` exists. |
| Change after response (2026-12-21, thesis removal) | `LABELLINGS = {"ncbi": "group"}` and `remove_thesis_outputs()` (`medip_fold_change.py:49, 121-123, 157-162`); `tests/test_medip_filter.sh` | confirmed sound | `deseq_contrasts.R` and the RNA/miRNA path are untouched; `medip_fold_change.py` reads only `group` (`ncbi`), keeps `_ncbi` file names and `labelling` column schema stable, and deletes stale `medip_fc_*_thesis.tsv` in standalone runs (`run.sh` wipes `results/` fresh). `bash -n` passes on `run.sh` and `tests/test_medip_filter.sh`; `ast.parse` passes on `medip_fold_change.py`. |

### New findings

None.

### Verification of "Effect on results"

Accurate. Note that commit `60167e8` has already executed the box re-run mentioned in the thesis-removal entry: 0 thesis files remain among the 95 files in `results/`, and 0 thesis rows remain in `summary_counts.tsv`, `summary_medip.tsv`, `dupkept/summary_medip.tsv`, `medip_pair_correlation.tsv`, and `medip_input_filter_comparison.tsv`.

## Change after response — 2026-12-21 (thesis labelling removed)

Code changed again after the entry below; the stage still needs re-confirmation. `deseq_contrasts.R` and the RNA/miRNA path are untouched.

**Why:** decision by Oliver (PI), 2026-12-21: the MeDIP VM/MV label item is closed. A genotype check showed each MeDIP library matches the RNA-seq library with the same file stem (`08_MeDIP_mapping/results/genotype_check_library_match.png`), so the NCBI labels (sheet column `group`) are correct and the only labels used. The sheet column `medip_group_per_thesis` stays as a record and is no longer read.

| What | Where |
|---|---|
| `LABELLINGS = {"ncbi": "group"}`; the per-labelling loop in `analyse()` is unchanged and runs once. The assertion that the two labellings differ only by a VM/MV swap is removed (it needed the thesis column). File names keep the `_ncbi` suffix and the tables keep the `labelling` column (value `ncbi`), so the schemas of `summary_medip.tsv`, `summary_counts.tsv`, `medip_pair_correlation.tsv` and `medip_input_filter_comparison.tsv` stay stable; only the `thesis` rows are gone. | `medip_fold_change.py:4-5, 22-25, 49, 117-123` |
| New `remove_thesis_outputs()`: deletes stale `medip_fc_*_thesis.tsv` in `--outdir` and `--filtered-outdir` on every run (for standalone runs; `run.sh` already rebuilds `results/` from empty, which covers both variants and both input-filtered sets) | `medip_fold_change.py:157-162`; `run.sh:15-18` (comment only) |
| Test: comparison table 12 rows (was 24), `labelling` = `ncbi` only in all three summary tables, no `*thesis*` file written, planted stale thesis files deleted from both output dirs; the `OLD_SCRIPT=` check now compares unfiltered and input-filtered outputs with the earlier script's after dropping its thesis files and rows | `tests/test_medip_filter.sh` |
| README, `docs/INTERFACES.md` stage 11 row | |

**Evidence that the NCBI-labelled outputs are unchanged.**
- `PY=<pandas 3.1.2, scipy> OLD_SCRIPT=<HEAD medip_fold_change.py> tests/test_medip_filter.sh`: PASS, incl. "NCBI outputs byte-identical to OLD_SCRIPT (thesis files/rows removed)" for unfiltered and input-filtered sets.
- Real data: on the committed provisional `10_MeDIP_counts/results/{,dupkept/}medip_counts_*.tsv` with their `input_region_flags.tsv` (tag `provisional`), HEAD and new script, both variants: `diff -r` identical once HEAD's thesis files and rows are removed. Against the committed `11_contrasts/results/` (thesis files and rows removed): every `medip_fc_*_ncbi.tsv`, `medip_size_factors.tsv` and `summary_medip.tsv` in `results/`, `dupkept/` and both `input_filtered/` sets is byte-identical (29 + 31 files); the merged `medip_pair_correlation.tsv`, `medip_input_filter_comparison.tsv` and, through the `run.sh` merge code with the committed RNA/miRNA summaries, `summary_counts.tsv` are byte-identical too.
- `bash -n run.sh tests/test_medip_filter.sh`: OK. `run.sh` itself was not run locally (box envs).

**Effect on results:** none on the `ncbi` outputs. The committed `medip_fc_*_thesis.tsv` (48 files) are retired and are to be removed from git; the committed summary tables still hold the thesis rows until the next box run rewrites them.

## Change after response — 2026-12-21

Code changed after the round-1 ALL CLEAR, so the stage needs re-confirmation. `deseq_contrasts.R` and the RNA/miRNA path are untouched.

### 1. Input-region-filtered MeDIP sensitivity set (new; requested by Oliver, the PI)

| What | Where |
|---|---|
| `medip_fold_change.py`: the per-element loop is moved unchanged into `analyse(tables, maps, a, outdir)`; `main()` reads/validates all element tables first, then calls it for the unfiltered set (same files as before) | `medip_fold_change.py:122-133`, `174-202` |
| New options `--flags`, `--expect-tag`, `--filtered-outdir`. `load_flags()` returns None with a `NOTE` when the table is absent or its `annotation_tag` column is not exactly `--expect-tag` (never mixes tags); checks required columns and `flagged` ∈ {yes, no} | `medip_fold_change.py:107-109`, `155-171` |
| Filtered set: per element, drop the gene_ids flagged for that element, re-run `analyse` (size factors, mean ≥ 10 filter re-applied) into `--filtered-outdir` with the same file names; `medip_input_filter_comparison.tsv`: rows, tested, hits, discordant, pair Spearman unfiltered vs filtered, `features_dropped`, `flag_tag` | `medip_fold_change.py:135-152` |
| `run.sh`: each variant passes its own stage-10 `input_region_flags.tsv`, `MED_TAG` and `<outdir>/input_filtered`; NOTE lines echoed to the console; the comparison tables of both variants merged into `results/medip_input_filter_comparison.tsv`. `summary_counts.tsv` unchanged (unfiltered only) | `run.sh:8-12`, `93-106`, `143-148` |

Why: Oliver asked for the input to be used as an artefact-region filter (collapsed repeats / copy-number high bins, unmappable empty bins; rules in `10_MeDIP_counts/README.md`). It is a sensitivity check, not an input normalisation (one input cancels from every IP/IP ratio).

### 2. Confirmation round-1 minor finding (dupkept MeDIP annotation tag not checked): fixed

`run.sh:54-62`: when `10_MeDIP_counts/results/dupkept/medip_counts_*.tsv` exist, `dupkept/annotation_tag.txt` must exist (else "stage 10 incomplete") and equal the primary MeDIP tag (else stop: "re-run stage 10"). Stage 10 now also removes stale variant outputs (its own log).

### Evidence that pre-existing outputs are unchanged

- New `tests/test_medip_filter.sh`: unfiltered outputs identical with and without the filter options, with a wrong tag and with a missing flag table (`diff -r`); with `OLD_SCRIPT=` set to the committed script, unfiltered outputs byte-identical to it; filtered set identical (`diff -r`) to a run on counts with exactly the flagged rows removed by hand; flags applied per element; dropped counts in the comparison table as planted. PASS (pandas 3.1.2, scipy 1.18.1).
- Real data: on the committed provisional `10_MeDIP_counts/results/{,dupkept/}medip_counts_*.tsv`, the new and the committed script give byte-identical outputs for both variants, and these equal the committed `11_contrasts/results/{,dupkept/}medip_fc_*`, `medip_size_factors.tsv`, `summary_medip.tsv` (`cmp`).
- `bash -n run.sh tests/test_medip_filter.sh`: OK. `run.sh` itself was not run locally (needs the box envs).
- Expected effect on results: existing files unchanged; new `input_filtered/` directories and `medip_input_filter_comparison.tsv` once stage 10 has produced flag tables.

## Confirmation - 2026-12-21 - round 1

VERDICT: ALL CLEAR

### Judgement of earlier findings

| # | Earlier finding (short) | Judgement | Reason |
|---|---|---|---|
| 1 | major: `check_direction()` compares geometric-mean model `log2FC` against arithmetic-mean group ratio | confirmed fixed | `11_contrasts/deseq_contrasts.R:118-132` computes `lg <- log2(gm + 1)` and `ref <- rowMeans(lg[, cc$A, drop = FALSE]) - rowMeans(lg[, cc$B, drop = FALSE])` (log-scale average matching the model; also safe on 6-library subset fits because `cc$A`/`cc$B` select only the two present groups). Confirmed in `results/logs/deseq_mirna.log` (Spearman `0.999–1.000`, strong-hit sign agreement `1.000` across all 7 fits). |
| 2a | major: `size_factors()` silently produces NaN factors / empty tables when no all-positive rows exist | confirmed fixed | `11_contrasts/medip_fold_change.py:40, 48-55, 123, 138` asserts `pos.sum() >= 50` and finite positive size factors, and records `rows_used` in `medip_size_factors.tsv`. |
| 2b | major: independent size factors per element on sparse promoter tables | decline accepted | Matches the work plan's per-element design; reporting `rows_used` and per-element size factors in `medip_size_factors.tsv` makes any sparse promoter estimate transparent. |
| 2c | major: no discordant-sign noise floor / depth-aware floor for `listed` | confirmed fixed (discordant); decline accepted (depth-aware floor) | `11_contrasts/medip_fold_change.py:83, 135` computes `discordant = int(((r[0].abs() >= min_lfc) & (r[1].abs() >= min_lfc) & ~same).sum())` and reports it in `summary_medip.tsv` and `summary_counts.tsv`; preserving the plan's `mean >= 10, \|consistent\| >= 1` rule while adding the empirical noise floor is sound. |
| 2d | major: `log2FC_pooled` adds `+1` to the sum of 2 libraries | confirmed fixed | `11_contrasts/medip_fold_change.py:77` uses `np.log2((ng[A].mean(axis=1) + 1) / (ng[B].mean(axis=1) + 1))`. |
| 3a | major: skipped assay leaves stale contrast tables | confirmed fixed | `11_contrasts/run.sh:38-60, 132` validates stage 04 and stage 10 `annotation_tag.txt` before wiping `results/`, rebuilds `results/` fresh on every run, writes `input_tags.tsv`, and writes `results/annotation_tag.txt` last. |
| 3b | major: MeDIP failure orphans background R jobs | confirmed fixed | `11_contrasts/run.sh:63, 88` installs `trap 'jobs -p \| xargs -r kill 2>/dev/null \|\| true' EXIT` and dies with log path on MeDIP error. |
| 3c | major: `pd.concat` crashes when all assays are absent | confirmed fixed | `11_contrasts/run.sh:103-104` exits cleanly with an explicit message before `pd.concat`. |
| 4 | major: `compare_baselines.py` merges 12-library per-miRNA metrics onto 6-library subset rows | confirmed fixed | `11_contrasts/compare_baselines.py:47-59` computes per-miRNA metrics separately for `origin+destination+change`/`group_12lib` (`mirna_{c}.tsv`) and `group_6lib_subset` (`subset_fit/mirna_{c}.tsv`), matching `deseq_contrasts.R` fit names, and merges on `["assay", "contrast", "new_fit"]` with `validate="one_to_one"`. |
| 5a | minor: input library excluded by name not `group` | confirmed fixed | `11_contrasts/medip_fold_change.py:102` filters `(sh.assay == "MeDIP") & (sh.group != "Input")`. |
| 5b | minor: docs imply only OvO/DvD change under VM↔MV swap | confirmed fixed | `medip_fold_change.py:22-24` and `README.md:37` accurately state that `SvC` `log2FC_pooled` is invariant while matched pairs, `log2FC_consistent`, `listed`, and `pair_spearman` differ between `ncbi` and `thesis`. |
| 5c | minor: non-atomic writes; missing `na_rep="NA"` | confirmed fixed | `11_contrasts/medip_fold_change.py:43-45` writes every output via `write_tsv` (`.tmp` + `os.replace`, `na_rep="NA"`). |
| 6a | minor: bare `micromamba`, `lib.sh` not sourced | confirmed fixed | `11_contrasts/run.sh:22, 31` sources `00_setup/lib.sh` and uses `mrun`. |
| 6b | minor: non-atomic R writes; `normal` shrinkage instead of `apeglm` | confirmed fixed (atomic); decline accepted (shrinkage) | `11_contrasts/deseq_contrasts.R:42-45` writes all TSVs atomically via `wtsv()`. Keeping `type = "normal"` affects only display column `log2FC_shrunk` and maintains baseline parity. |
| 6c | minor: `r.yml` installs `apeglm` unnecessarily | decline accepted | Outside stage 11; harmless. |
| 6d | minor: stage 04 and stage 10 annotation tags not cross-checked | confirmed fixed | `11_contrasts/run.sh:40-55` checks both tags exist when their tables exist and dies if they differ (unless `ALLOW_MIXED_TAGS=1`). |

### Additional changes checked

- **MeDIP `dupkept` variant and strict `summary_counts.tsv`**: `run.sh:80-91, 98-125` runs `medip_variant` for both `primary` and `dupkept` (`results/dupkept/`), merges both into `summary_counts.tsv` (with `Int64` integer columns and no-whitespace assertion on string columns) and `results/medip_pair_correlation.tsv` (safe from double-appending because `results/` is wiped at line 58).

### New findings

| Severity | File & line | What is wrong | Concrete consequence | Suggested fix |
|---|---|---|---|---|
| minor | `11_contrasts/run.sh:45-49, 91` | Validates `$MED/annotation_tag.txt` (primary) but does not verify `$MED/dupkept/annotation_tag.txt` matches `$MED_TAG` before running `medip_variant dupkept`. | Cannot occur under stage 10's default `VARIANTS="primary dupkept"`. Only if stage 10 is manually run with `VARIANTS=primary` on a new annotation while stale `dupkept` tables remain from an earlier annotation would `dupkept` fold changes reflect the old annotation. | Check `$MED/dupkept/annotation_tag.txt` matches `$MED_TAG` whenever `$MED/dupkept/medip_counts_*.tsv` exists. |

### Verification of "Effect on results"

Accurate. Committed `11_contrasts/results/summary_counts.tsv`, `results/logs/deseq_mirna.log`, `results/input_tags.tsv`, `results/annotation_tag.txt`, and `results/mirna_design.tsv` confirm stage 11 has already been re-run on `07_miRNA_counts/results/mirna_counts.tsv` with the fixed code: all 7 fits pass the log-scale direction check (`spearman = 0.999–1.000`, sign agreement `1.000`) and reproduce the exact miRNA hit counts (`SvC 0, OvO 16, DvD 110, VMvVV 61/16 subset, MVvMM 44/66 subset`), with the new strict `summary_counts.tsv` schema (`variant`, `discordant`, `group_12lib`, `group_6lib_subset`).

## Response to audit — 2026-12-21

All findings were checked against the code first; all are correct as stated (the SvC labelling remark in 5b is right: the README was wrong).

| # | Finding (short) | Disposition | What was changed (file) | Why |
|---|---|---|---|---|
| 1 | `check_direction()` compares the model log2FC with a ratio of arithmetic group means; contrasts 1–3 are averages of log ratios, so the guard can flip sign and abort spuriously | fixed | `deseq_contrasts.R`: `ref` = mean of log2(group mean + 1) over A groups minus the same over B groups (log-scale average, as in the model) | The auditor's example (VV 1000, VM 900, MV 40, MM 10 → model SvC +0.92, old ref −0.10) is right. The guard only stops or passes a run, it never alters a table; Spearman now 0.998–1.000 and strong-hit sign agreement 1.000 for every contrast on the real miRNA and baseline RNA counts |
| 2a | `size_factors()` silently gives NaN factors and empty tables when no gene has all four IP counts > 0 | fixed | `medip_fold_change.py`: asserts ≥ 50 all-positive rows and finite positive factors; number of rows used written to `medip_size_factors.tsv` (`rows_used`) | Silent empty output. Tested: a 19-gene table stops with an error |
| 2b | Size factors estimated per element (possibly noisy for sparse promoter tables) | declined | – | The plan specifies median-of-ratios per gene and element type; each element table has its own composition. `rows_used` and the factors per element are now reported, so a noisy promoter estimate is visible |
| 2c | No noise floor for `listed`: report discordant-sign pairs | fixed (discordant count); declined (depth-aware floor) | `medip_fold_change.py`: `discordant` = both matched ratios ≥ min-lfc in magnitude with opposite signs, reported per contrast/element/labelling/variant in `summary_medip.tsv` and `summary_counts.tsv` | Under pure noise a discordant call is as likely as a concordant one, so it calibrates `hits` without changing any rule. A depth-aware threshold would change the plan's screening rule (mean ≥ 10, \|consistent\| ≥ 1); not changed |
| 2d | `log2FC_pooled` adds +1 to the sum of two libraries (half the pseudocount of the matched ratios) | fixed | `medip_fold_change.py`: `log2((mean A + 1)/(mean B + 1))` | Same pseudocount scale as the matched ratios. Display column only: `listed`, `hits` and the Spearman check do not use it |
| 3a | Skipped assay leaves stale contrast tables | fixed | `run.sh`: every run deletes `results/` and rebuilds it; inputs' annotation tags checked first (stop if stage 04/10 tables exist without `annotation_tag.txt`, or if 04 and 10 tags differ unless `ALLOW_MIXED_TAGS=1`); `input_tags.tsv` written; `results/annotation_tag.txt` written last, only after all steps succeed | Stale provisional-annotation tables can no longer sit in `results/` beside final ones; stage 11 has no expensive step worth caching |
| 3b | MeDIP failure leaves background R jobs running | fixed | `run.sh`: `trap` on EXIT kills background jobs; MeDIP failure reported with its log path | Orphaned processes |
| 3c | `pd.concat` crashes when all assays are absent | fixed | `run.sh`: explicit message and non-zero exit; no tag written | Clear failure instead of a traceback |
| 4 | `compare_baselines.py` merges 12-library per-miRNA metrics onto the 6-library subset rows | fixed | `compare_baselines.py`: per-miRNA metrics computed per fit (12-library tables for all 5 contrasts, `subset_fit/` tables for VMvVV and MVvMM — the like-for-like comparison with the baseline) and merged on `assay, contrast, new_fit` with `validate="one_to_one"` | Wrong values in `baseline_comparison.tsv` subset rows |
| 5a | Input library excluded by name, not `group` | fixed | `medip_fold_change.py`: `sh.group != "Input"` | Uses the sheet's design column, as everywhere else |
| 5b | README implies only OvO/DvD change under the ncbi/thesis swap, but SvC's matched pairs change too | fixed (docs) | `medip_fold_change.py` docstring and `README.md` state that SvC's pooled log2FC is invariant but its consistent log2FC, listed genes and pair Spearman differ | Code was already right (computes SvC under both). Note for the lead: `docs/WORK_PLAN.md` §3 "Change vs Static is unaffected" is true only for the pooled ratio |
| 5c | Non-atomic writes; `medip_pair_correlation.tsv` lacks `na_rep` | fixed | `medip_fold_change.py`: every table via `.tmp` + `os.replace` with `na_rep="NA"` | Consistency |
| 6a | Bare `micromamba`, `lib.sh` not sourced | fixed | `run.sh`: sources `00_setup/lib.sh`, uses `mrun` | As stage 04 |
| 6b | Non-atomic R writes; `normal` shrinkage instead of `apeglm` | fixed (atomic writes); declined (shrinkage) | `deseq_contrasts.R`: all TSVs via `wtsv()` (`.tmp` + `file.rename`) | Shrinkage type is fixed by the plan and README and affects only `log2FC_shrunk` (display), as the auditor notes |
| 6c | `r.yml` installs apeglm unnecessarily | declined | – | Outside this stage's directory; harmless |
| 6d | Stage 04 and stage 10 annotation tags not cross-checked | fixed | `run.sh` (see 3a) | Mixed provisional/final inputs now stop the run |

Also changed at the project owner's request (not audit findings): MeDIP duplicates-kept sensitivity variant (`10_MeDIP_counts/results/dupkept/` → `results/dupkept/`, `variant` column in `summary_counts.tsv`, `medip_pair_correlation.tsv`, `medip_size_factors.tsv`); `summary_counts.tsv` made strictly tab-separated with fixed columns and integer counts, `fit` labels without spaces (`group_12lib`, `group_6lib_subset`, `fold_change_only_pooled`).

**Effect on results.** Stage 11 has been run once, pre-fix, on the miRNA counts only; it will be re-run with the fixed code and nothing from the pre-fix run is kept. No fix changes a DESeq2 number: on identical input the fixed `deseq_contrasts.R` writes byte-identical contrast tables to the pre-fix version (checked on the baseline RNA counts), and a local end-to-end run on the real `07_miRNA_counts/results/mirna_counts.tsv` reproduces the pre-fix miRNA hit counts exactly (SvC 0, OvO 16, DvD 110, VMvVV 61/16 subset, MVvMM 44/66 subset; log2FC/p-values within 2e-6, DESeq2 1.42 locally vs 1.46 on the box). What changes in the files: `fit` labels in `summary_counts.tsv`, the new `variant` and `discordant` columns, and `baseline_comparison.tsv` subset rows (now their own per-miRNA metrics). MeDIP has not been run; when it is, `log2FC_pooled` uses the mean-based pseudocount (2d), which is the only numerical change in this response and affects no hit count.

## First audit — 2026-12-21

## Verdict

Stage 11 is mathematically solid and directly remedies every differential-analysis error of the 2018 pipeline: the design matrix `~ origin + destination + change` is provably full rank ($\det(X) = 2$, rank 4) and its three coefficients equal the exact Table 1 A-over-B orthogonal contrasts (`origin_V_vs_M`, `destination_V_vs_M`, `change_Change_vs_Static`), `VMvVV` and `MVvMM` have exact A-over-B orientation in both the 12-library and 6-library subset fits, design factors and count columns are matched strictly by library ID from `sample_sheet.tsv` with integer-count assertions, and `medip_fold_change.py` honestly avoids p-values on the four unreplicated pooled libraries while reporting matched-pair Spearman correlations under both `ncbi` and `thesis` labellings. No critical bugs were found; there are **four major issues** worth fixing: `deseq_contrasts.R`'s `check_direction()` compares geometric-mean model `log2FC` against an arithmetic-mean `ref` ratio (which can flip sign and spuriously abort when strong origin/destination effects coexist with weak `SvC` effects); `medip_fold_change.py` silently writes empty tables if `size_factors()` finds zero all-positive genes (and computes size factors independently on sparse `promoter` counts) while lacking an empirical discordant-pair FDR benchmark and depth-aware noise floor for `listed` hits; `run.sh` can crash if all assays are absent, leaves stale contrast TSVs when an assay is skipped, and orphans background R jobs if `medip_fold_change.py` fails; and `compare_baselines.py` merges 12-library per-miRNA metrics onto the 6-library `subset_fit` rows.

## Findings

| Severity | File & line | What is wrong | Concrete consequence | Suggested fix |
|---|---|---|---|---|
| major | `11_contrasts/deseq_contrasts.R:113-127` | `check_direction()` computes `ref` as the log ratio of **arithmetic** group means (`log2(rowMeans(gm[, cc$A]) + 1) - log2(rowMeans(gm[, cc$B]) + 1)`), whereas the `~ origin + destination + change` model coefficients (`SvC`, `OvO`, `DvD`) are the mean of the two **log** ratios (geometric mean). | When strong `OvO` or `DvD` effects exist alongside a small or asymmetric `SvC` effect (e.g. `VV=1000, VM=900, MM=10, MV=40` gives model `SvC = +0.92` but `ref = -0.10`), `ref` disagrees with `log2FC`, risking a spurious `stop("orientation check failed")` abort on `SvC` (especially given >2,000 `DvD` hits vs ~0 `SvC` hits in validation). | Compute `ref` on the log scale to match the model: `rowMeans(log2(gm[, cc$A, drop = FALSE] + 1)) - rowMeans(log2(gm[, cc$B, drop = FALSE] + 1))`. |
| major | `11_contrasts/medip_fold_change.py:32-36, 44-65` | (a) `size_factors()` does not check `pos.any()` (if 0 rows have all 4 IP counts > 0, `sf` is all `NaN` and the script silently writes empty 0-row tables with exit 0); (b) size factors are estimated independently per element (potentially noisy on sparse unmethylated `promoter` tables); (c) the `|log2FC_consistent| >= 1` rule at `min_mean = 10` applies no count-level noise floor and does not report the matched **discordant-sign** count (`|r0| >= 1 & |r1| >= 1 & sign(r0) != sign(r1)`), which equals the expected false-positive rate under pure noise; (d) `log2FC_pooled` adds `+1` to the sum of 2 libraries (half the shrinkage of `+1` per library). | Silent empty outputs on sparse tables; potential size-factor distortion on `promoter`; low-count genes near `baseMean = 10` inflate `listed` hits without an empirical null count to calibrate how many `listed` genes are noise. | Assert `pos.sum() >= 50` (or fall back / check consistency with `genebody` size factors); add a `discordant_hits` column (`|r0| >= min_lfc & |r1| >= min_lfc & sign(r0) != sign(r1)`) to `summary_medip.tsv` as a built-in noise floor alongside `pair_spearman`; use `+2` (or mean + 1) in `log2FC_pooled`. |
| major | `11_contrasts/run.sh:33-57, 60-67` | (a) When an assay is skipped, `run.sh` removes `summary_$a.tsv` but leaves stale `{rna,mirna}_*.tsv` or `medip_fc_*.tsv` in `results/`; (b) if `medip_fold_change.py` (line 49) fails, `set -e` exits immediately without waiting for or killing the background `deseq_contrasts.R` jobs; (c) line 64 crashes with `ValueError: No objects to concatenate` if all three assays are absent. | Stale contrast tables from an earlier annotation can remain in `results/` alongside a new `summary_counts.tsv`; background R processes are left orphaned on MeDIP error. | Clean stale assay tables when skipped (or write per-annotation), run `medip_fold_change.py` without stranding background PIDs (wait/trap all PIDs), and guard `fs` non-empty before `pd.concat`. |
| major | `11_contrasts/compare_baselines.py:45-55` | When `--mirna-map` is given, `ext` computes per-miRNA overlap and `lfc_r` only from the 12-library `mirna_{c}.tsv` files, then merges `on=["assay", "contrast"]` onto `S`, which has *two* rows for `VMvVV` and `MVvMM` (`12 libraries` and `6-library subset`). | The 12-library fit's `hits_both`, `sign_agree`, and `lfc_r` are erroneously duplicated onto the `6-library subset` rows in `baseline_comparison.tsv`. | Include `new_fit` in the merge key (and optionally also compare `subset_fit/mirna_{VMvVV,MVvMM}.tsv` against the baseline subset fit). |
| minor | `11_contrasts/medip_fold_change.py:25, 80, 96-97, 104, 113-118` | (a) Line 80 hard-codes `sh.library != "MeDIP_Input"` instead of `sh.group != "Input"`; (b) note a subtle interaction with `WORK_PLAN.md:61`: under the `ncbi` vs `thesis` VM↔MV swap, `SvC`'s `log2FC_pooled` is invariant, *but* `SvC`'s matched pairs change (`10F/6F, 6M/10M` vs `6M/6F, 10F/10M`, matching by origin vs by destination), so `SvC`'s `log2FC_consistent`, `listed`, and `pair_spearman` **do** differ between `ncbi` and `thesis` — `medip_fold_change.py` rightly computes `SvC` under both, though `README.md:35` implies only `OvO` and `DvD` change; (c) output TSVs are written non-atomically and `medip_pair_correlation.tsv` (line 114) omits `na_rep="NA"`. | Hard-coded input name breaks if renamed; readers may be surprised when `SvC` `listed` counts differ between `ncbi` and `thesis`; partial writes on interruption. | Filter by `sh.group != "Input"`, document that `SvC` matched pairs also change under the VM↔MV swap, pass `na_rep="NA"`, and write TSVs atomically. |
| minor | `11_contrasts/deseq_contrasts.R:16, 103, 106, 140, 155, 159`, `11_contrasts/run.sh:25` | (a) `run.sh` calls bare `micromamba` without sourcing `00_setup/lib.sh`; (b) `deseq_contrasts.R` writes output TSVs directly (non-atomic) and uses `lfcShrink(..., type = "normal")` rather than `apeglm` (deliberate for uniform `coef`/`contrast` handling and baseline parity, and only affects display column `log2FC_shrunk`, not Wald tests/padj); (c) `00_setup/envs/r.yml` installs `bioconductor-apeglm` unnecessarily if unused; (d) `deseq_contrasts.R` does not check `04_RNAseq_counts_isoforms/results/annotation_tag.txt` vs stage 10's `annotation_tag.txt`. | Non-interactive shell failure if `micromamba` is not on `PATH`; partial TSVs on interruption; running stage 11 while stage 04 is `final` and stage 10 is still `provisional` goes unflagged. | Source `00_setup/lib.sh`, write TSVs via `.tmp` + `file.rename()`, and log/compare stage 04 and stage 10 `annotation_tag.txt` in `run.sh`. |

## Checked and found correct

- **Design matrix rank and coefficient algebra**: For rows `[MM, MV, VM, VV]` and columns `[Intercept, origin_V_vs_M, destination_V_vs_M, change_Change_vs_Static]`, $X = \begin{pmatrix}1&0&0&0\\1&0&1&1\\1&1&0&1\\1&1&1&0\end{pmatrix}$ has $\det(X) = 2$ (full rank 4), and $X^{-1}$ yields exact orthogonal contrasts:
  - `origin_V_vs_M` $= \frac{1}{2}[(\mu_{VV} - \mu_{MV}) + (\mu_{VM} - \mu_{MM})]$ (`VV, VM` over `MV, MM`);
  - `destination_V_vs_M` $= \frac{1}{2}[(\mu_{VV} - \mu_{VM}) + (\mu_{MV} - \mu_{MM})]$ (`VV, MV` over `VM, MM`);
  - `change_Change_vs_Static` $= \frac{1}{2}[(\mu_{VM} - \mu_{VV}) + (\mu_{MV} - \mu_{MM})]$ (`VM, MV` over `VV, MM`).
- **All 5 contrasts' orientation (Table 1: A over B)**: `SvC` (Change over Static), `OvO` (origin V over M), `DvD` (destination V over M), `VMvVV` (`c("group", "VM", "VV")` and `relevel(ref = "VV")`), and `MVvMM` (`c("group", "MV", "MM")` and `relevel(ref = "MM")`) are all verified A over B; `resultsNames` are asserted explicitly.
- **Sample-sheet binding & input validation**: `deseq_contrasts.R` builds all factors exclusively from `sample_sheet.tsv`, verifies `group == paste0(origin, destination)` and 3 replicates per group, matches and reorders count columns strictly by library ID (`m[, rownames(cd)]`, asserting `identical(colnames(m), rownames(cd))`), rejects non-integer, negative, `NA`, or duplicate-ID inputs, saves `sessionInfo`, and falls back from `vst` to `varianceStabilizingTransformation` when `nrow(m) < 1000` (essential for miRNA).
- **MeDIP fold-change screen**: Correctly computes no p-values, maps all 4 IP libraries by ID from `sample_sheet.tsv` under both `ncbi` (`group`) and `thesis` (`medip_group_per_thesis`) with `VV`/`MM` invariance asserted, uses exact Table 1 matched pairs (`VM/VV` & `MV/MM`, `VV/MV` & `VM/MM`, `VV/VM` & `MV/MM`), and uses `pair_spearman` between disjoint library pairs as a sound honesty check.
- Output filenames and schemas match `docs/INTERFACES.md:41-42`; `bash -n` and Python `ast.parse` pass.

## Could not assess

- Live execution of `deseq_contrasts.R` (including R syntax parse and `DESeq2 1.46` behavior under R 4.4) and `medip_fold_change.py` on real counts (`Rscript`, `numpy`/`pandas`/`scipy`, and stage 04/07/10 outputs are not installed/present in this local WSL environment).
