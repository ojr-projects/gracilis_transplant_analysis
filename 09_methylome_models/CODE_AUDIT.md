# Code Audit: 09_methylome_models

**Status: ALL CLEAR** (Confirmation - 2026-12-21 - round 2)

_Entries are newest first. The first audit is at the bottom._

## Confirmation - 2026-12-21 - round 2

VERDICT: ALL CLEAR

### Judgement of post-response changes

| Item | Change (short) | Judgement | Reason |
|---|---|---|---|
| Change after response (2026-12-21, IP-over-Input) | Aggregate IP-over-Input enrichment (`log2((IP + f·IP_global)/(Input + f·Input_global))`) for 180-bin profiles and expression deciles (`renoo2.py:404-498, 545-586, 630-637, 685-728, 847-894`) | confirmed sound | Exact invariance (`IP = k·Input` → `log2 k`), shrinkage toward global ratio, clean handling when no Input library exists, and support/thin flags (`input_nonzero_genebins < 25`) reported in every row and marked in plots. Pre-existing raw profile and decile calculations (`tot`, `fac`, `sd`, `so`, `anchor`) still iterate exclusively over `libs` (excluding `extra_libs`). Independently verified against committed `results/models/mean_depth_profile_by_library{,_over_input}.tsv` and `over_input_settings.txt`: max formula deviation `9.21e-6` (within `%.6g` rounding), min support `11,759` (profiles) and `1,068` (deciles, 1,800 rows). |
| Change after response (2026-12-21, thesis removal) | `LABELLINGS = {'ncbi': 'group'}` (`renoo2.py:58`), stale `*_thesis*` deletion across `results/` (`run.sh:56-57`), and updated tests (`tests/test_renoo2.py`) | confirmed sound | `renoo2.py` no longer reads `medip_group_per_thesis` or writes `_thesis` outputs while keeping `_ncbi` file names and code paths intact; `run.sh:56-57` deletes stale `*_thesis.*` / `*_thesis_*` across both variants safely under `set -euo pipefail`. `bash -n run.sh` and `ast.parse` on `renoo2.py` and `tests/test_renoo2.py` pass. |

### New findings

None.

### Verification of "Effect on results"

Accurate. Commit `60167e8` has already regenerated stage 09 on the box: 0 thesis-labelled files remain among all 205 files in `results/`, `over_input_settings.txt` and `*_over_input.tsv` are present for both `primary` and `dupkept`, and the `mean_depth_profile_by_library_over_input.tsv` values match the documented formula exactly.

## Change after response — 2026-12-21 (thesis labelling removed)

Code changed again after the entry below; the stage still needs re-confirmation.

**Why:** decision by Oliver (PI), 2026-12-21: the MeDIP VM/MV label item is closed. A genotype check showed each MeDIP library matches the RNA-seq library with the same file stem (`08_MeDIP_mapping/results/genotype_check_library_match.png`), so the NCBI labels (sheet column `group`) are correct and the only labels used. The sheet column `medip_group_per_thesis` stays as a record and is no longer read.

| What | Where |
|---|---|
| `LABELLINGS = {'ncbi': 'group'}` (was also `'thesis': 'medip_group_per_thesis'`). The group-level loops in `cmd_models` (occurrence/mean-depth profiles, `_over_input`, odds ratios, intron 3') and `cmd_plot` are unchanged and now run once. Suffix `_ncbi` kept so surviving files keep their names and bytes. | `renoo2.py:55-58` (loops at l.562, l.811 untouched) |
| `run.sh` deletes any `*_thesis.*` / `*_thesis_*` file under `results/` (both variants, all model and figure dirs, whatever `VARIANTS` is) and logs each deletion | `run.sh:52-57` |
| Tests: thesis assertions (VM/MV swap of odds ratios, thesis over-Input columns) removed; part 2 asserts no thesis table and 9 figures (was 13); part 3 plants 5 stale thesis files in both variants, re-runs `run.sh` with `VARIANTS=primary` and checks all are deleted; part 4 checks the ncbi over-Input table only | `tests/test_renoo2.py:242-252, 321-352, 406-415` |
| README (labels paragraph, file names, tests) | `README.md` |

**Evidence that the NCBI-labelled outputs are unchanged.** The pre-change `renoo2.py` (HEAD) and the new one were run (`models` + `plot`, `SOURCE_DATE_EPOCH` fixed, pandas 3.1.2, matplotlib 3.11.2) and compared with `diff -r` after removing the old run's `_thesis` files: byte-identical on the part-2 fixtures (1 kb and 34 bp promoters, 32 files each), the part-4 fixtures (17 files) and the real primary profiles in `results/` (both promoters, 32 files each, incl. expression deciles on the committed `rna_counts.tsv`). The new `models` TSVs on the real primary profiles also equal the committed `results/models/` and `results/models_promoter34/` byte for byte (`library_depth_summary.tsv`: its primary rows; the committed one also holds the dupkept rows). Committed PDFs differ from local ones only through the matplotlib version on the box. Dupkept profiles are not held locally, so dupkept was not re-run; the code path is the same. `python tests/test_renoo2.py`: ALL PASS. `bash -n run.sh`: OK.

**Effect on results:** none on the `_ncbi` and label-free outputs. The committed `_thesis` tables and figures (36 files under `results/`) are retired and are to be removed from git; the next box run deletes them from the box copy.

## Change after response — 2026-12-21

**What:** added an IP-over-Input enrichment variant of the model outputs, alongside the raw ones. Requested by the PI (Oliver), who asked whether the gDNA input control should be used.

**Design**
- Aggregate level only. The Input has about 3.5 M usable reads (about 6 reads/kb), so per-gene, per-bin ratios would be noise. Each cell is `log2((IP + f·IP_global) / (Input + f·Input_global))` on CPM depth, after the same aggregation the raw model uses:
  - 180-bin profiles: mean over genes, per library and per group. The group value is the mean of its library means, as in `mean_depth_profile_*`.
  - Expression deciles: the same decile rows, by gene in `bygene` and own-rank aligned in `rankaligned`. IP is the mean of the 4 IP libraries' unscaled CPM, without the `max/total` rescaling.
- Pseudocount: `f = 0.05` (`--input-pseudo-frac`) of each track's own global mean depth over all genes × 180 bins. IP = k × Input therefore gives exactly log2 k, and thin cells shrink towards the global ratio, not towards 0.
- Input support is reported in every row: `input_mean_depth`, `input_nonzero_genebins`, `input_n_genes` or `n_genes`. `input_thin = 1` flags cells with fewer than 25 non-zero Input gene-bins (`--min-input-support`; Poisson relative SE about 20%). Thin cells are flagged, not dropped, and marked `x` in the figures.
- The single Input cancels in any between-group comparison. The variant is for the shape of the model, not for group differences (stated in the README).
- No Input library in the sheet: skipped with a log note.

**Files touched**
- `renoo2.py`
  - `decile_model` gains optional `per_lib`/`extra_libs` arguments (about l.401-420, 427-437, 490-494). The summed model is computed exactly as before; `extra_libs` are row-aligned but excluded from the sums.
  - `cmd_models`: over-Input block after the per-library profiles (l.542-557), per labelling (l.577-583) and per decile mode (l.628-634).
  - New `log2_enrichment`, `over_input_frame`, `decile_over_input` (l.682-727).
  - `cmd_plot`: 2 new figure types (l.843-860, 876-891).
  - CLI options `--input-pseudo-frac` and `--min-input-support` (l.938-941).
- `run.sh`: header comment only (l.18-23). Models and figures are rebuilt from the profiles on every run, so no new stamp is needed.
- `tests/test_renoo2.py`
  - New part 4: IP = k × Input with the Input depleted 10-fold over intron 1 gives a raw dip but a flat log2 k in every over-Input table and both labellings; thin flag; no-Input skip.
  - Part 2 figure count 9 → 13.
  - Part 3 checks the over-Input files in both variants.
- `README.md`; `docs/INTERFACES.md` (stage-09 models line).

**New outputs (per variant and per promoter window)**
- `mean_depth_profile_by_library_over_input.tsv`
- `mean_depth_profile_{ncbi,thesis}_over_input.tsv`
- `expr_decile_over_input_{rankaligned,bygene}.tsv`
- `over_input_settings.txt`
- Figures: `mean_depth_over_input_{ncbi,thesis}.pdf`, `expr_deciles_{rankaligned,bygene}_over_input.pdf`

**Pre-existing outputs unchanged (evidence):** the pre-change `renoo2.py` (a copy of HEAD) and the new one were each run (`models` + `plot`, with `SOURCE_DATE_EPOCH` fixed) on five inputs:
- the test part-2 fixtures, 1 kb and 34 bp promoters;
- the part-4 fixtures;
- the real local primary profiles (`results/`), both promoters.

Each run produced 31 pre-existing files (TSVs and PDFs); `cmp` found 0 differences in all 5 runs. The only additions are the 10 new over-Input files. Results already produced are therefore unaffected. On the real primary data no cell is thin: the minimum Input support is 11,759 gene-bins in the profiles and 1,068 in the decile cells.

**Tests:** `python tests/test_renoo2.py <workdir>`: parts 1-4 ALL PASS (about 20 s). `bash -n run.sh` OK.

## Confirmation - 2026-12-21 - round 1

VERDICT: ALL CLEAR

### Judgement of earlier findings

| # | Earlier finding (short) | Judgement | Reason |
|---|---|---|---|
| 1 | major: `rna_counts.tsv` used without checking stage 04's `annotation_tag.txt`; mismatched IDs give silent all-NaN deciles (`wid == 0`) | confirmed fixed | `09_methylome_models/run.sh:58-67` requires stage 04's `annotation_tag.txt` to equal `$TAG` before passing `--rna-counts` (unless `NO_DECILES=1`); `renoo2.py:453-455, 470-473` exits if `< 90%` of feature genes match `expr` and skips with a warning if `wid == 0`. Covered by `tests/test_renoo2.py:271-276, 344-347`. |
| 2 | major: `cpg_oe_profile.tsv` averages per-gene ratios with `N_C*N_G = 0` dropped, inflating short-bin o/e | confirmed fixed | `09_methylome_models/renoo2.py:254, 280-282, 289-300, 320-331, 611-635, 773` accumulates per-bin `sum_C`, `sum_G`, `sum_CpG`, `sum_len`, and `n_genes` across all feature-bearing genes into `cpg_bin_sums.tsv`, computes pooled `sum(N_CpG) * sum(len) / (sum(N_C) * sum(N_G))` as `cpg_oe` (handling `promoter34` via label-inclusive `.loc[:NB - 1]`), drops the biased per-gene mean, keeps per-gene median alongside, and plots `cpg_oe`. Verified unbiased (`~1.0` on random sequence including `promoter34`) in `tests/test_renoo2.py:256-269`. |
| 3 | minor: CpG weight on C base (1 bp shift between strands) and straddling 3′ end | decline accepted | At most a 1-bp shift / 1 boundary dinucleotide on a descriptive covariate that is not applied in any model. |
| 4 | minor: `rank` arrays from `feature_stats` not reindexed to common gene order | confirmed fixed | `09_methylome_models/renoo2.py:348-376, 506-509` verifies identical gene sets across libraries and between `feature_stats` and `depth`, reindexing all three to the first library's gene order before extracting `rank`. |
| 5 | minor: BED strand mismatch ignored; missing RNA libraries / `pos.any()` unguarded; `intron3p` overwritten per library | confirmed fixed | `09_methylome_models/renoo2.py:78-81` skips strand-mismatched BED pieces with a warning; lines 382–393 require all sample-sheet RNA libraries and `pos.any()`; lines 570–578 pool numerator and denominator across libraries in a group for `intron3p_occurrence`. |
| 6 | minor: bare `micromamba`, no `LIBS` check, incomplete completeness check; non-atomic `wtsv`; no versions | confirmed fixed | `09_methylome_models/run.sh:31, 49-50, 97-102, 123-129, 146-147` sources `lib.sh`, checks `${#LIBS[@]} > 0`, verifies all six profile files per library, builds models/figures in `.tmp` dirs and swaps them in (without `promoter1k`/`promoter34` figure collisions), and writes `results/versions.txt`; `renoo2.py:494-497` writes `wtsv` via `.tmp` + `os.replace`. |

### Additional changes checked

- **Stale-input stamps (`profile_inputs.txt`, `cpg_inputs.txt`)**: `run.sh:70-112` fingerprints annotation tag, feature BED MD5, genome size/mtime, and each bigWig's `.ext` content, size, and mtime (dying if `.ext` is missing), guaranteeing recomputation whenever stage 08 remakes bigWigs.
- **`dupkept` sensitivity variant, `depth_summary`, and `cmd_compare`**: `run.sh:53-55, 85-143` and `renoo2.py:642-698` cleanly separate `results/` (`primary`) and `results/dupkept/`, compute exact gene-body depth QC metrics, compare mean-depth/occurrence profiles per library and feature (`cmd_compare`), and combine `library_depth_summary.tsv` cleanly on each fresh `models` swap (verified by `test_renoo2.py` part 3).

### New findings

None.

### Verification of "Effect on results"

Accurate. Stage 09 has not been run on real data yet, `run.sh` passes `bash -n`, `renoo2.py` and `tests/test_renoo2.py` parse cleanly, and the only numerical change is the unbiased pooled `cpg_oe` in `cpg_oe_profile.tsv` (plus multi-library pooling in `intron3p`, identical for single-library groups).

## Response to audit — 2026-12-21

Every finding was checked against the code before acting; all six are correct as described. The project owner's standing instruction stands: the rank-aligned summation in `decile_model` (summing per-library tables by row position, not gene ID) is intentional and was not changed.

| # | Finding (short) | Disposition | What was changed (file) | Why |
|---|---|---|---|---|
| 1 | major: `rna_counts.tsv` used without checking stage 04's annotation tag; mismatched IDs give silent all-NaN decile tables (`wid == 0` unguarded) | fixed | `run.sh`: if `rna_counts.tsv` exists, `04_RNAseq_counts_isoforms/results/annotation_tag.txt` must equal the current `$ANNOT` tag, else the run stops (`NO_DECILES=1` to run without the decile model). `renoo2.py` `decile_model`: stops if fewer than 90% of the genes with a feature have an expression value ("different annotations?"); `wid == 0` now skipped with a warning instead of writing NaN deciles. | Provisional and final annotations must never be mixed; a silent all-NaN model would have looked like a result. Confirmed from the code: `keep` is checked only after the `len(idx) < 10` guard, so foreign IDs gave `wid = 0` and NaN tables with exit 0; the new test feeds `AgraG` counts to `AgraP` profiles and requires an error. |
| 2 | major: `cpg_oe_profile.tsv` is a mean of per-gene ratios with undefined (N_C·N_G = 0) bins dropped, inflating o/e on short bins | fixed | `renoo2.py` `cpg`: also accumulates, per bin, sum N_C, sum N_G, sum N_CpG, sum bin length and n genes over all genes with the feature -> new `cpg_bin_sums.tsv` (main 180 bins + 20 promoter34 bins). `models`: `cpg_oe` = sum(N_CpG) × sum(len) / (sum(N_C) × sum(N_G)) (`pooled_cpg_oe`), alongside the per-gene median and the sums; the mean of per-gene ratios is no longer written. Plot uses the pooled value. Per-gene `cpg_oe.tsv.gz` unchanged (NaN where undefined, which is correct per gene). | Ratio of sums is defined for every bin with any C and G, weights genes by bin length and is unbiased under the null. Reproduced the finding: on uniform random sequence the old mean over promoter34 bins was 1.63, the pooled value 0.99. |
| 3 | minor: CpG weight on the C base (1 bp shift between strands); a CpG straddling the feature 3' end counted | declined | none | At most one dinucleotide per feature end and a 1 bp positional shift; invisible at 50 bp bins and within noise at 1.7 bp bins for a covariate that is not applied in any model. |
| 4 | minor: `rank` arrays from `feature_stats` not reindexed to the common gene order | fixed | `renoo2.py` `load_profile(..., genes)`: depth, occurrence and feature_stats are reindexed to the first library's gene order together; a library whose gene set differs stops the run. | No effect on tables from one `profile` run (same sorted order), but the guard makes misalignment, or mixing tables from different runs/annotations, impossible. |
| 5 | minor: (a) BED strand mismatch ignored; (b) missing RNA libraries accepted, `pos.any()` unguarded; (c) `intron3p` group value overwritten per library | fixed | `renoo2.py`: (a) `read_features` skips a feature piece whose strand differs from the gene's, with a warning (as for chrom); (b) `expression_means` stops if any RNA library of the sheet is missing from `rna_counts.tsv` or no gene has counts in all libraries; (c) `intron3p_occurrence` pools numerator and denominator over the group's libraries. | Each could silently change results if inputs changed (replicate libraries, partial count tables). With one library per group and complete inputs, (c) and (b) give identical numbers. |
| 6 | minor: (a) bare `micromamba`, no `LIBS` check, incomplete completeness check; (b) `wtsv` not atomic; (c) no versions | fixed | `run.sh`: sources `00_setup/lib.sh` (`$MICROMAMBA`, `sheet_rows`, `die`), stops on an empty library list; completeness checks all six profile files per library; (b) `wtsv` writes `.tmp` + `os.replace`, and model/figure dirs are written as `.tmp` and swapped in; (c) `results/versions.txt` (python, numpy, pandas, matplotlib, pyBigWig, pysam). | Interrupted or partial runs could otherwise leave mixed outputs; the swap also removes stale files (e.g. decile tables from a run that had RNA counts). |

Further stale-output fix beyond the audit (same class as #1): profiles were reused whenever the annotation tag matched, even if stage 08 had remade the bigWigs with another extension. `run.sh` now writes `profile_inputs.txt` (variant, tag, md5 of the feature BEDs, each bigWig's `.ext`, size and mtime) and recomputes when it differs; CpG has `cpg_inputs.txt` (tag, feature md5, genome size/mtime). A bigWig without `.ext` is an error.

Also added at the project owner's request (not audit findings): the `dupkept` variant (`VARIANTS`, default `primary dupkept`; profiles/models/figures from `$GRAC_WORK/08/bw_dupkept/` under `results/dupkept/` with identical names), `renoo2.py compare` -> `results/models/variant_comparison.tsv` (per library and feature, Pearson r of the primary vs dupkept mean-depth and occurrence profiles, occurrence rate in each) and `library_depth_summary.tsv` (per library and variant: fraction of genes with any gene-body signal, mean non-zero gene-body bins, occurrence rate).

Tests (`tests/test_renoo2.py`, all pass): existing parts 1-2 plus pooled CpG o/e = 1.0 on random sequence including promoter34 (old mean 1.63) and exact bin lengths in `cpg_bin_sums.tsv`; refusal of RNA counts with foreign gene IDs; new part 3 runs `run.sh` end to end (both variants, comparison and depth tables, profile reuse on unchanged inputs and recomputation after a `.ext` change, refusal of a mismatched stage-04 `annotation_tag.txt`). `bash -n run.sh` passes.

**Effect on results.** Stage 09 has not been run on real data, so no result changes. Numerical behaviour changes only in `cpg_oe_profile.tsv` (pooled ratio of sums replaces the biased mean; column `cpg_oe_mean` is replaced by `cpg_oe`) and, in cases that do not arise with the current inputs, in the intron 3' pooling with replicate libraries. All other model outputs are numerically identical for the same inputs. The run needs `$GRAC_WORK/08/bw_dupkept/` (re-run stage 08) unless `VARIANTS=primary`.

## First audit — 2026-12-21

## Verdict

`renoo2.py` is a careful, mathematically clean rebuild of RENOO that avoids every historical bug from the 2018 analysis: minus-strand genes are reversed 5′→3′ across all features (including multi-piece spliced UTRs and the intron 3′-terminal 200 bp tail), `bin_integrals()` computes exact piecewise-constant fractional bin integrals (handling the 1.7 bp bins of the 34 bp legacy promoter cleanly), missing and short features stay `NaN` while zero-coverage scaffolds stay `0`, odds-ratio contrasts match Table 1 (A over B) under both `ncbi` and `thesis` labellings, and `decile_model` reproduces the intentional rank-aligned summation exactly as documented. There are **two major issues** to fix: `09_methylome_models/run.sh` reads `04_RNAseq_counts_isoforms/results/rna_counts.tsv` without verifying that stage 04's `annotation_tag.txt` matches `$TAG`, so a provisional/final mismatch (`AgraP` vs `AgraG` gene IDs) silently produces all-`NaN` expression-decile tables with no error; and `cpg_oe_profile.tsv` averages per-gene per-bin CpG O/E ratios (`np.nanmean`) after setting `N_C * N_G == 0` bins to `NaN`, which drops ~85% of zero-CpG bins on the 1.7 bp `promoter34` bins and inflates `cpg_oe_mean` by ~55% (e.g. `1.55` on a random 40% GC sequence whose true CpG O/E is `1.00`).

## Findings

| Severity | File & line | What is wrong | Concrete consequence | Suggested fix |
|---|---|---|---|---|
| major | `09_methylome_models/run.sh:32-33, 69-70`, `09_methylome_models/renoo2.py:393-415` | `run.sh` passes `04_RNAseq_counts_isoforms/results/rna_counts.tsv` to `renoo2.py models` without checking whether `04_RNAseq_counts_isoforms/results/annotation_tag.txt` matches `$TAG`. Inside `decile_model`, `len(idx) < 10` is checked *before* intersecting with `expr` (`keep = ~np.isnan(e)`), and `wid = len(ii) // 10` is not guarded against `wid == 0`. | If stage 09 runs on `final` (`AgraG...`) while stage 04's `rna_counts.tsv` is still `provisional` (`AgraP...`), `expr.reindex(anchor)` is 100% `NaN`, `wid == 0`, and `renoo2.py` silently writes all-`NaN` `expr_decile_*.tsv` tables and empty decile plots without failing. | In `run.sh`, check that stage 04's `annotation_tag.txt` matches `$TAG` before passing `--rna-counts`; in `decile_model`, assert/log the overlap fraction with `expr` and fail (or explicitly skip with an error) if `wid == 0`. |
| major | `09_methylome_models/renoo2.py:269-273, 548-552` | `cpg_worker` sets per-gene per-bin CpG O/E to `NaN` whenever `N_C * N_G == 0` (every bin lacking either C or G, all of which have 0 CpGs), and `cmd_models` aggregates via `np.nanmean(c.values, axis=0)`. | On short bins — especially `promoter34` (1.7 bp bins) and short UTRs/exons — bins containing a CpG always satisfy `N_C * N_G > 0` while ~85% of zero-CpG bins become `NaN` and are dropped from `nanmean`. On random 40% GC sequence (true CpG O/E = `1.00`), this inflates `cpg_oe_mean` to `~1.55` (verified numerically), creating a strong artificial spike in `promoter34` and short features. | For the aggregated `cpg_oe_profile.tsv`, pool `sum(N_CpG) * sum(w) / (sum(N_C) * sum(N_G))` across represented genes per bin (or also emit pooled CpG O/E alongside `nanmean`/`nanmedian`), and note that per-gene 1.7 bp CpG O/E is undefined in most genes. |
| minor | `09_methylome_models/renoo2.py:254-266` | `cpg_worker` marks each `CG` dinucleotide at the plus-strand `C` index `x` (so on minus-strand genes, reversing puts the CpG weight at the 3′ base of `5′-CG-3′`, a 1-bp shift), and includes a genomic `CG` spanning the 3′ boundary `e-1..e` into the flanking/intronic base `e`. | Negligible on 50 bp bins, slight 1-bp boundary shift on 1.7 bp `promoter34` bins between plus- and minus-strand genes. | Acceptable for genomic DNA CpG covariate; optionally weight `0.5` on `C` and `0.5` on `G` so CpG density is strictly strand-symmetric and stays inside `[s, e)`. |
| minor | `09_methylome_models/renoo2.py:318-324, 441-445` | `cmd_models` reindexes `P[l]['depth']` and `P[l]['occurrence']` to `genes` (line 444), but does not reindex `P[l]['rank'][f]` (which was extracted as numpy arrays from `feature_stats` in `load_profile` before reindexing to `genes`). | No effect when all profiles come from one `cmd_profile` run (same sorted `gorder`), but if libraries were ever profiled separately with differing gene orders, `rank` arrays would silently misalign with `depth`/`occurrence` rows in `decile_model`. | Pass `genes` into `load_profile` (or reindex `feature_stats` to `genes` inside `cmd_models`) and assert identical gene indices across libraries. |
| minor | `09_methylome_models/renoo2.py:74-78, 331-339, 503-512` | (a) `read_features` checks `rec['chrom'] != chrom` but not `rec['strand'] != st`; (b) `expression_means` silently accepts any subset of RNA libraries present in `rna_counts.tsv` and does not guard `pos.any()` in `mor` normalisation; (c) `intron3p_occurrence` overwrites `rows[g]` inside `for l in ls` instead of pooling (works only because each group has 1 MeDIP library). | Inconsistent strand in a BED is silently ignored; missing RNA libraries in `rna_counts.tsv` are not caught; `intron3p` loop would silently drop all but the last library if groups ever had replicates. | Warn/error on strand mismatch in `read_features`, assert all 12 RNA libraries exist in `expression_means` and `pos.any()`, and sum numerator/denominator over `ls` in `intron3p_occurrence`. |
| minor | `09_methylome_models/run.sh:27, 38, 50-51`, `09_methylome_models/renoo2.py:430-431` | (a) `run.sh` calls bare `micromamba` without sourcing `00_setup/lib.sh` (or `wait_env annot`), does not assert `${#LIBS[@]} > 0`, and its completeness check (lines 50-51) only checks `.depth.tsv.gz` and `cpg_oe.tsv.gz` (mitigated by `annotation_tag.txt` being removed first and written last); (b) `wtsv` writes model TSVs directly without temp-and-rename; (c) tool/package versions are not recorded in `results/`. | Non-interactive shells without `~/bin` on `PATH` fail; interrupted `models` writes leave partial TSVs. | Source `00_setup/lib.sh`, assert `${#LIBS[@]} -gt 0`, write `wtsv` atomically via `.tmp` + `os.replace`, and record versions. |

## Checked and found correct

- Strand handling is exact for both `+` and `-` genes: `read_features` sorts feature pieces in ascending genomic order, `extract()` concatenates pieces and reverses `v[:, ::-1]` for `strand == '-'`, placing distal promoter at bin 1 → TSS at bin 20, spliced UTRs in 5′→3′ transcription order, intron 3′-terminal 200 bp at `v[:, -200:]` with `dist_to_3ss = 200..1`, and `flank3` TES-adjacent at bin 1 → distal 3′ at bin 20. (Note: promoter/flank BED coordinates themselves are produced by stage 02.)
- `bin_integrals()` is exact at both boundaries (including `edges[-1] = L` via `i = min(floor(L), L-1) = L-1` so `edges - i = 1.0`), conserves total signal across the 20 bins for arbitrary lengths including `L = 34` (1.7 bp bins) and `L = 1`, and uses `integ[nl:] > 1e-6` to avoid floating-point leaks across exact integer boundaries while catching every genuine fractional overlap (`>= 0.05` for `NB = 20`).
- NaN vs zero semantics are consistent: missing features and features `< MIN_LEN` (`20 bp`, or `1 bp` for `promoter34`) stay `NaN` while keeping the gene row; scaffolds absent from the bigWig and bigWig missing intervals become `0.0` (not `NaN`) for present features.
- Odds-ratio contrasts match Table 1 (A over B): `SvC` (`VM,MV / VV,MM`), `OvO` (`VV,VM / MV,MM`), `DvD` (`VV,MV / VM,MM`), plus interaction `log2[(VV/VM)/(MV/MM)]`, with `0.5` continuity correction, zero-signal bins set to `NaN`, and both `ncbi` and `thesis` labellings written.
- `decile_model` implements the intentional rank-aligned summation faithfully per its comments (`lexsort` ascending by per-sample metric, row-position sum rescaled by `max(tot)/tot`, expression attached to the anchor library's gene IDs in `--anchor-order 6M,6F,10M,10F`, stable sort by gene ID then expression, `floor(n/10)` per decile), alongside `bygene` for comparison.
- Output paths and 180-column template layout match `docs/INTERFACES.md:38-39`; `bash -n` and `ast.parse` pass.

## Could not assess

- Live execution of `tests/test_renoo2.py` (`pyBigWig`/`pysam`/`numpy`/`pandas` are in the `annot` micromamba env on the box, not installed in local WSL Python).
- Stage 02 feature BED correctness (e.g. verifying stage 02 places minus-strand promoters upstream of the TSS and `flank3` downstream of the TES — outside stage 09's directory).
