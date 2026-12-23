# Code Audit: 07_miRNA_counts

**Status: ALL CLEAR** (Confirmation - 2026-12-21 - round 1); README corrected 2026-12-23, documentation only (entry below)

_Entries are newest first. The first audit is at the bottom._

## Change after response — 2026-12-23 (documentation only)

The README's status line said the stage had not yet been run; it now says the stage was run and where the outputs are. No code, parameter or result file was changed, so the ALL CLEAR verdict below is not affected and no re-confirmation is requested.

## Confirmation - 2026-12-21 - round 1

VERDICT: ALL CLEAR

### Judgement of earlier findings

| # | Earlier finding (short) | Judgement | Reason |
|---|---|---|---|
| 1 | major: map rows not validated against `mirnas.fa`; duplicate IDs unchecked | confirmed fixed | `07_miRNA_counts/count_mirnas.py:131-141, 176` (`check_arms`) exits with an error on duplicate `mirnas.fa` IDs, extra map IDs, unmapped curated miRNAs, or unknown precursors; verified by `Validation.test_map_must_match_mirnas`. |
| 2 | major: `Pool()` relies implicitly on `fork` start method | confirmed fixed | `07_miRNA_counts/count_mirnas.py:92-93, 190-191` explicitly uses `multiprocessing.get_context("fork").Pool(...)` and raises `RuntimeError` in `count_library` if `EXACT` is empty; verified by `Validation.test_worker_refuses_empty_keys`. |
| 3 | minor: `docs/INTERFACES.md` omits `precursors.fa` / `mature_precursor_map.tsv` | decline accepted | Documentation-only item outside stage 07's directory; both files exist in `05_miRNA_prediction/results/` and are verified by checksum in `07_miRNA_counts/results/inputs.tsv`. |
| 4 | minor: `build_keys` clamps bad coordinates silently; empty library list unchecked; no U→T on FASTQ reads | confirmed fixed (first two); decline accepted (third) | `07_miRNA_counts/count_mirnas.py:61-62, 183-184` raises `ValueError` unless `1 <= s1 <= e1 <= len(p)` (verified by `test_bad_coordinates`) and exits if no miRNA libraries exist in the sheet. Declining U→T on Illumina DNA FASTQs is acceptable because `^[ACGT]+$` already skips non-ACGT reads rather than miscounting them. |
| 5 | minor: no skip guard, bare `micromamba`, parameters not in structured file | confirmed fixed (env, provenance); decline accepted (skip guard) | `07_miRNA_counts/run.sh:12, 21-27` sources `00_setup/lib.sh`, calls `wait_env mirna`, uses `mrun`, and writes `results/inputs.tsv` (MD5s of `mirnas.fa`, `precursors.fa`, `mature_precursor_map.tsv`, `sample_sheet.tsv`, `n_mirnas`, libraries, parameters). Always recomputing (~2–4 min) avoids stale counts if stage 05 regenerates `mirnas.fa`. |

### New findings

None.

### Verification of "Effect on results"

Accurate. All 8 unit tests in `07_miRNA_counts/tests/test_count.py` pass locally and `run.sh` passes `bash -n`. Committed `results/inputs.tsv` confirms stage 07 has already been run with the fixed code: all four input MD5s match `05_miRNA_prediction/results/{mirnas.fa,precursors.fa,mature_precursor_map.tsv}` and `00_setup/sample_sheet.tsv`, every library's `reads_in` matches `00_setup/results/trim_summary.tsv` `reads_out`, and column sums in `results/mirna_counts.tsv` (830 miRNAs) equal `assigned` in `results/assignment_summary.tsv` across all 12 libraries.

## Response to audit — 2026-12-21

Every finding was first checked against the code. All were confirmed.

| # | Finding (short) | Disposition | What was changed (file) | Why |
|---|---|---|---|---|
| 1 | major: map rows not validated against `mirnas.fa` (extra ids absorb reads, missing ids give silent zeros); duplicate ids unchecked | fixed | `count_mirnas.py`: new `check_arms()` exits with an error if `mirnas.fa` has duplicate ids, or if the map has ids not in `mirnas.fa`, curated miRNAs not in the map, or precursors not in `precursors.fa`. The old warning-only path was removed. Unit test `Validation.test_map_must_match_mirnas`. | Confirmed. A silent mismatch would distort counts without any error. |
| 2 | major: `Pool()` relies on the default `fork` start method to share `EXACT`/`MM`; spawn/forkserver would give silent all-zero counts | fixed | `count_mirnas.py`: `multiprocessing.get_context("fork").Pool(...)`; `count_library` raises if `EXACT` is empty. Unit test `test_worker_refuses_empty_keys`. | Confirmed. Python 3.14 changes the Linux default to forkserver, which would produce silent zeros with exit 0. |
| 3 | minor: `docs/INTERFACES.md` does not declare `precursors.fa` / `mature_precursor_map.tsv` as stage-05 outputs | declined here, forwarded | none in this stage. `docs/INTERFACES.md` is maintained by the lead and is outside this stage's write scope; flagged to the lead. | The finding is valid, but it is documentation only: both files exist and are used. |
| 4 | minor: `build_keys` clamps bad coordinates silently; no check for an empty library list; no U→T on FASTQ reads | fixed (first two) / declined (third) | `count_mirnas.py`: `build_keys` raises `ValueError` unless `1 ≤ start ≤ end ≤ len(precursor)`; `main` exits if the sample sheet has no miRNA libraries. Unit test `test_bad_coordinates`. | Silent clamping could hide a 0-based or reversed map. U→T was declined: Illumina FASTQ is DNA, and a read with any non-ACGT base is already excluded by the `^[ACGT]+$` check, so it cannot be miscounted. |
| 5 | minor: `run.sh` has no skip guard, calls bare `micromamba`, and does not record parameters in a structured file | fixed (env, provenance) / declined (skip guard) | `run.sh` sources `00_setup/lib.sh`, calls `wait_env mirna` and uses `mrun`. New `--out-inputs results/inputs.tsv` records the md5 of `mirnas.fa`, `precursors.fa`, `mature_precursor_map.tsv` and the sample sheet, `n_mirnas`, the library list and `up`/`down`/`min_len`/`mismatches`. No skip guard, on purpose (comment in `run.sh`). | The run takes minutes. Always recomputing means counts can never be stale against a regenerated miRNA set, which a skip guard would risk. `inputs.tsv` ties the counts to the exact miRNA set they came from. |

**Effect on results.** Re-running stage 07 with the fixed code should give byte-identical `mirna_counts.tsv` and `assignment_summary.tsv` (40–52 % of trimmed reads assigned to the 830 curated miRNAs), as long as the stage-05 inputs are unchanged. This was checked locally on the committed `05_miRNA_prediction/results/{mirnas.fa,precursors.fa,mature_precursor_map.tsv}`:
- The map covers exactly the 830 miRNAs (993 arm–locus rows, no extra or missing ids, all precursors present).
- All coordinates pass the new bounds check.
- `build_keys` reproduces the 21,139 exact keys (401 shared) and 1,348,610 1-mismatch keys reported in `results/run.log`.
- The completed run used fork (its counts are non-zero).

So none of the fixes changes the lookup. The only new output is `results/inputs.tsv`. The pending stage-05 re-merge and re-curation (survey columns) does not change `mirnas.fa`: the miRDeep2 probability column is reported but never used for selection. If `mirnas.fa` does change, `inputs.tsv` will show it.

## First audit — 2026-12-21

## Verdict

`count_mirnas.py` is a clean, deterministic, well-tested replacement for `quantifier.pl`: collapsing each library to unique sequences and looking up `EXACT` before `MM` guarantees that a read can never be counted twice, identical mature sequences from multiple precursor loci map to a single miRNA ID and are counted once, ambiguous reads at either level are consistently excluded and tallied, output columns are tied directly to library IDs in `sample_sheet.tsv` order, and all 5 unit tests pass. There are **two major issues** to fix before production use: `arms` loaded from `mature_precursor_map.tsv` are neither filtered to `mirnas.fa` nor required to cover every curated miRNA (so an extra row in the map silently steals reads or creates spurious ambiguity while disappearing from `mirna_counts.tsv`, and a missing curated miRNA silently gets all zeros), and `Pool(...)` relies implicitly on the `fork` start method to share module globals `EXACT`/`MM` without asserting `EXACT` is populated (which would silently emit all-zero counts on any non-fork Python runtime).

## Findings

| Severity | File & line | What is wrong | Concrete consequence | Suggested fix |
|---|---|---|---|---|
| major | `07_miRNA_counts/count_mirnas.py:139-148, 161` | `arms` from `mature_precursor_map.tsv` are not validated against `mirnas.fa`: (a) extra miRNA IDs present in `mature_precursor_map.tsv` but absent from `mirnas.fa` are still inserted into `EXACT`/`MM`; (b) curated miRNAs in `mirnas.fa` absent from `mature_precursor_map.tsv` trigger only a warning (line 146) and proceed. | Extra IDs in the map can absorb reads (included in `assignment_summary.assigned` yet omitted from `mirna_counts.tsv`, breaking count-vs-summary reconciliation) or turn curated miRNA keys `ambiguous`; missing mappings silently yield all-zero rows in `mirna_counts.tsv`. | Assert `{m for m, *_ in arms} == set(mirnas)` (or filter `arms` to `set(mirnas)` with a hard error on missing curated miRNAs unless an explicit fallback to the mature sequence is desired), and check for duplicate IDs in `mirnas.fa` (line 139). |
| major | `07_miRNA_counts/count_mirnas.py:31, 158-159` | Relies on `multiprocessing.Pool` defaulting to `fork` so workers inherit globals `EXACT` and `MM` (comment line 158), without forcing `get_context("fork")` or checking `EXACT` inside `count_library`. | On any Python runtime defaulting to `forkserver` or `spawn` (e.g. Python 3.14 on Linux, or macOS/Windows), worker processes see empty `EXACT = {}` and `MM = {}` and silently write an all-zero `mirna_counts.tsv` with exit code 0. | Explicitly request `multiprocessing.get_context("fork").Pool(...)` (or pass `EXACT, MM` via a pool `initializer`) and `assert EXACT` inside `count_library`. |
| minor | `07_miRNA_counts/run.sh:3, 16-18` vs `docs/INTERFACES.md:32` | `run.sh` requires `05_miRNA_prediction/results/precursors.fa` and `mature_precursor_map.tsv`, but `docs/INTERFACES.md:32` only declares `mirnas.fa` and `mirna_info.tsv` as stage 05 outputs. | Interface contract drift: if stage 05 only implements `docs/INTERFACES.md`, stage 07 will fail with missing inputs. | Add `precursors.fa` and `mature_precursor_map.tsv` (with column schema `mirna, precursor_id, start, end`) to `docs/INTERFACES.md` under producer `05`. |
| minor | `07_miRNA_counts/count_mirnas.py:53-59, 153-159` | (a) `build_keys` clamps `s0`/`e0` silently with `max(0, ...)` / `min(len(p), ...)` without asserting `1 <= s1 <= e1 <= len(p)`; (b) `main()` does not assert `len(libs) > 0` before calling `Pool(min(a.threads, len(paths)))` (crashes with `ValueError` if empty); (c) `count_library` does not convert `U -> T` on FASTQ sequences (fine for Illumina DNA FASTQs, asymmetric with `build_keys`). | Bad 1-based coordinates from stage 05 (e.g. 0-based or reversed `start > end`) could be silently clamped into wrong windows; empty sheet lookup gives an obscure `Pool` error. | Assert `1 <= s1 <= e1 <= len(p)` in `build_keys` and `assert libs` before opening `Pool`. |
| minor | `07_miRNA_counts/run.sh:19-24` | No idempotency skip guard (`docs/INTERFACES.md:18`), calls bare `micromamba` without sourcing `00_setup/lib.sh` (or `wait_env mirna`), and does not record active `UP`/`DOWN`/`MISMATCHES` settings in a structured metadata file. | Re-running always recomputes (fast, ~2–4 min, but breaks idempotency convention); non-interactive shells without `~/bin` on `PATH` fail on `micromamba`. | Source `00_setup/lib.sh`, add an optional `[ -s "$RES/mirna_counts.tsv" ]` skip guard (overridable with `FORCE=1`), and log active parameter values to `$RES/run.log`. |

## Checked and found correct

- Exact lookup tolerances match specification: 1-based inclusive `(s1, e1)` converts cleanly to slice `(s1 - 1, e1)`; 5′ start varies within `±up` (`±2` nt) and 3′ end within `±down` (`±5` nt), requiring `e - s >= min_len` (18 nt).
- Read collapsing (`uniq[seq] += 1`) + single `assign(s)` call per unique sequence makes double-counting mathematically impossible.
- Identical mature sequences from multiple precursor loci add the same `mirna` ID to `exact[key]` (a `set`), so `len(ids) == 1` and reads from any locus (including locus-specific 3′/5′ isomiR extensions) are counted once for that miRNA.
- Ambiguity handling is consistent across both levels: `EXACT` always beats `MM` (`if v not in exact` on line 67 and lookup order in `assign()`), while any sequence matching `> 1` miRNA at its best tier (`exact` or `1mm`) is classified `ambiguous` and excluded from counts; paralogs differing by 1 nt are cleanly resolved at exact length and marked `ambiguous` if truncated to a shared prefix.
- Output columns are tied strictly to `library` IDs from `00_setup/sample_sheet.tsv` (`assay == "miRNA"`) in sheet order; `pool.starmap` preserves order; all output tables are written atomically via `.tmp` + `os.replace`; `mirna_counts.tsv` matches `docs/INTERFACES.md:35`.
- All 5 unit tests in `07_miRNA_counts/tests/test_count.py` and `bash -n` / `ast.parse` pass.

## Could not assess

- Actual assignment rate, ambiguity rate among closely related annelid miRNA paralogs, memory footprint of `EXACT`/`MM` dictionaries on the full curated miRNA set, and agreement with `05_miRNA_prediction/results/mature_precursor_map.tsv` (stage 05 outputs and trimmed miRNA FASTQs are not present locally).
