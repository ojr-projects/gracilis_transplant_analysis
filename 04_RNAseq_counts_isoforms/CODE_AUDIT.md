# Code Audit: 04_RNAseq_counts_isoforms

**Status: ALL CLEAR** (Confirmation - 2026-12-21 - round 1)

_Entries are newest first. The first audit is at the bottom._

## Confirmation - 2026-12-21 - round 1

VERDICT: ALL CLEAR

### Judgement of earlier findings

| # | Earlier finding (short) | Judgement | Reason |
|---|---|---|---|
| 1 | major: `quant_one` under `xargs bash -c` without `set -e`; partial `$o` not cleared | confirmed fixed | `04_RNAseq_counts_isoforms/run.sh:139-153` sets `set -euo pipefail` inside `quant_one` and its `xargs bash -c` wrapper, clears both `$o` and `$o.tmp` after the skip guard, asserts `[ -s "$o.tmp/quant.sf" ]` before `mv`, and exports all variables/helpers used in the subshell (`mrun`, `IDX`, `QD`, `W`, `GRAC_DATA`, `QT`). |
| 2 | major: `annotation_tag.txt` written before salmon; `SKIP_SALMON=1` leaves stale provisional isoform tables | confirmed fixed | `04_RNAseq_counts_isoforms/run.sh:38-44, 105-114, 161` deletes `annotation_tag.txt` at start, removes all six stage outputs in `results/` whenever `OLDTAG != TAG`, and writes `annotation_tag.txt` atomically last via `finish()` only after verifying every requested output exists. |
| 3 | major: salmon index path does not distinguish `SALMON_DECOY=0/1` | confirmed fixed | `04_RNAseq_counts_isoforms/run.sh:118-119, 155` keys both `IDX=$W/salmon/index_decoy$SALMON_DECOY` and `QD=$W/salmon/quant_decoy$SALMON_DECOY` on `SALMON_DECOY` and records the setting in `results/versions.txt`. |
| 4 | minor: bare `micromamba`, no `lib.sh`/`wait_env`; reshape runs in `annot` | confirmed fixed | `04_RNAseq_counts_isoforms/run.sh:22, 35, 57, 78, 144` sources `00_setup/lib.sh`, uses `mrun` and `wait_env map` (plus `annot` only when `SKIP_SALMON != 1`), and runs the featureCounts reshape in `map`. |
| 5a | minor: `featureCounts -T` > 64 fails | confirmed fixed | `04_RNAseq_counts_isoforms/run.sh:71` clamps `-T "$(( THREADS > 64 ? 64 : THREADS ))"`. |
| 5b | minor: `[:-4]` instead of `removesuffix(".bam")` | decline accepted | Every BAM path is constructed by `run.sh:65` as `$GRAC_WORK/01/bam/$l.bam` and line 84 immediately asserts `got == libs`, so silent mislabelling is impossible. |
| 5c | minor: summary columns renamed without checking order | confirmed fixed | `04_RNAseq_counts_isoforms/run.sh:91-92` asserts `sgot == libs` before renaming `.summary` columns. |
| 5d | minor: `rna_counts.summary.tsv` written non-atomically | confirmed fixed | `04_RNAseq_counts_isoforms/run.sh:98-99` writes via `.tmp` + `os.replace`. |
| 6a | minor: overall dominant uses mean fraction, per-group dominant uses summed TPM | decline accepted | Documented clearly in `04_RNAseq_counts_isoforms/isoform_tables.py:14-17` and `README.md:36`; `dominant_differs_between_groups` compares only per-group calls under a single consistent rule. |
| 6b | minor: non-atomic writes; sort by `gene_id` only | confirmed fixed | `04_RNAseq_counts_isoforms/isoform_tables.py:36-39, 74, 98-101` writes all three tables via `.tmp` + `os.replace`, sorts `isoform_fractions.tsv` by `["gene_id", "transcript_id"]`, and asserts `len(rates) == len(libs)` so missing `meta_info.json` cannot produce a silently short table. |
| 7 | minor: trimmed FASTQs not checked upfront; tool versions not saved | confirmed fixed | `04_RNAseq_counts_isoforms/run.sh:52-56, 103, 154-155` checks all 24 trimmed FASTQs before index build unless `SKIP_SALMON=1` and writes `featureCounts` and `salmon` versions + decoy setting to `results/versions.txt`. |

### New findings

None.

### Verification of "Effect on results"

Accurate. Stage 04 has not been run yet (no `results/` directory exists in the repo), `run.sh` passes `bash -n`, `isoform_tables.py` parses cleanly with LF line endings, and no `featureCounts` or `salmon` quantification parameters changed.

## Response to audit — 2026-12-21

All findings were checked against the code first; all seven are correct as stated.

| # | Finding (short) | Disposition | What was changed (file) | Why |
|---|---|---|---|---|
| 1 | `quant_one` under `xargs bash -c` without `set -e`; partial `$o` not cleared, so a failed `salmon quant` can be masked or nest `$o.tmp` inside `$o` | fixed | `run.sh`: `quant_one` runs `set -euo pipefail`, removes `$o` and `$o.tmp` after the skip guard, checks `quant.sf` exists before `mv`; called as `bash -c 'set -euo pipefail; quant_one "$1"' _ {}` so `xargs` (and the script) fail if any job fails | Silent failure / stale quant reuse. Tested with a mock salmon failing one library: script exits non-zero, no tag written, re-run re-quantifies only that library |
| 2 | `annotation_tag.txt` written before salmon; `SKIP_SALMON=1` after provisional→final leaves provisional isoform tables under a `final` tag | fixed | `run.sh`: tag file deleted at start; if the previous tag is missing or differs from `basename $(readlink -f $ANNOT)`, every stage output in `results/` is deleted before anything runs; tag written atomically by `finish()` at the very end, only after checking every requested output exists (counts only for `SKIP_SALMON=1`, all five tables otherwise) | This is exactly the provisional→final stale-output hazard. Tested: provisional full → final `SKIP_SALMON=1` leaves only counts + `final` tag; failed run leaves no tag |
| 3 | Salmon index path does not distinguish `SALMON_DECOY=0/1` | fixed | `run.sh`: index at `$GRAC_WORK/04/<tag>/salmon/index_decoy$SALMON_DECOY`, quant at `salmon/quant_decoy$SALMON_DECOY/` (quant must be keyed too, or decoy-free quants would be reused) | Silent reuse of the wrong index. Decoy setting also recorded in `results/versions.txt` |
| 4 | Does not source `00_setup/lib.sh` (bare `micromamba`, no `wait_env`); reshape step runs in `annot` | fixed | `run.sh`: sources `lib.sh`, uses `mrun` (also inside the exported `quant_one`), `wait_env map` (+ `annot` unless `SKIP_SALMON=1`); reshape runs in `map` (which has pandas) | Cheap; removes a failure mode and lets `SKIP_SALMON=1` run before `annot` exists |
| 5a | `featureCounts -T` > 64 fails | fixed | `run.sh`: `-T $(( THREADS > 64 ? 64 : THREADS ))` | Loud failure on the 96-core box if THREADS=96 |
| 5b | `[:-4]` instead of `removesuffix(".bam")` | declined | – | Every column is a `.bam` path built by this script and the next line asserts the names equal the sheet IDs; no case where the two differ |
| 5c | Summary columns renamed without checking order | fixed | `run.sh`: asserts the `.summary` column basenames equal the sheet order before renaming | featureCounts writes both files in the same order, but the assertion costs nothing and guards the assignment table |
| 5d | `rna_counts.summary.tsv` written non-atomically | fixed | `run.sh`: `.tmp` + `os.replace` | Consistency with the other outputs |
| 6a | Overall dominant uses mean fraction, per-group dominant uses summed TPM | declined (documented) | `isoform_tables.py` docstring now states the weighting difference and that `dominant_differs_between_groups` compares only per-group calls (one rule) | The two calls answer different questions and are never compared with each other, so no result is inconsistent; already in the README definitions |
| 6b | Non-atomic writes; sort by `gene_id` only | fixed | `isoform_tables.py`: all three tables via `.tmp` + `os.replace`; sort by `gene_id, transcript_id`; asserts `meta_info.json` exists for every library (no silently short mapping-rate table) | Partial tables can no longer look complete; deterministic row order |
| 7 | Trimmed FASTQs not checked before index build; tool versions not saved | fixed | `run.sh`: checks all 24 trimmed FASTQs up front unless `SKIP_SALMON=1`; writes featureCounts and salmon versions and decoy setting to `results/versions.txt` | Fails in seconds instead of after the index build; versions next to the tables |

**Effect on results.** Stage 04 has not been run, so no results exist and nothing is invalidated. None of the fixes changes any count, TPM or fraction: featureCounts and salmon options are unchanged; the changes are failure handling, stale-output guards, output paths in `$GRAC_WORK` (`index_decoy1`, `quant_decoy1`), row order of `isoform_fractions.tsv` within a gene, and the new `versions.txt`. Tests (local, mocked featureCounts/salmon, real `isoform_tables.py`): `isoform_tables.py` reproduces the earlier synthetic-test outputs exactly; `run.sh` scenarios provisional full run → final `SKIP_SALMON=1` (isoform tables removed, tag `final`) → final with one salmon job failing (exit ≠ 0, no tag) → final full (only the failed library re-quantified) → `SALMON_DECOY=0` (new index and quant dirs) → back to provisional all behaved as intended. Downstream stages must treat a `results/` without `annotation_tag.txt` as incomplete (stage 11 now does).

## First audit — 2026-12-21

## Verdict

Stage 04 gets the core RNA-seq quantification right: `featureCounts` uses the appropriate unstranded paired-end fragment options (`-p --countReadPairs -s 0 -C --primary`, excluding multi-mappers and chimeric pairs), count columns are explicitly asserted by library ID against `sample_sheet.tsv`, the salmon genome-decoy index orders `transcripts.fa` before `genome.fa` with proper accession decoys, and `isoform_tables.py` computes per-library isoform fractions and NaN-skipping `mean_frac` cleanly. However, there are **three major defects** to fix before production use: `quant_one` runs under `xargs bash -c` without `set -euo pipefail` and without clearing a partial `$o` directory, so a failed `salmon quant` can exit 0 or nest `$o.tmp` inside `$o` on re-runs; `annotation_tag.txt` is written before Salmon runs, so running `SKIP_SALMON=1` (or failing in Salmon) after switching from `provisional` to `final` leaves stale provisional `isoform_*.tsv` tables in `results/` while `annotation_tag.txt` claims `final`; and toggling `SALMON_DECOY=0` to `1` silently reuses a transcriptome-only index at the same `$W/salmon/index` path.

## Findings

| Severity | File & line | What is wrong | Concrete consequence | Suggested fix |
|---|---|---|---|---|
| major | `04_RNAseq_counts_isoforms/run.sh:111-122` | `quant_one` runs inside `xargs -P "$SALMON_JOBS" -I{} bash -c 'quant_one {}'` without `set -euo pipefail`, and line 114 removes `$o.tmp` but not an incomplete `$o` directory before `mv "$o.tmp" "$o"`. | If `salmon quant` fails after creating `$o.tmp`, execution falls through to `mv "$o.tmp" "$o"` and exits 0 (masking the failure in `xargs`); if `$o` already exists without `quant.sf`, `mv "$o.tmp" "$o"` silently nests `$o.tmp` inside `$o/$l.tmp` so `quant.sf` is never found on re-runs. | Invoke `bash -c 'set -euo pipefail; quant_one "$1"' _ {}` and run `rm -rf "$o" "$o.tmp"` before `salmon quant` (after the `[ -s "$o/quant.sf" ]` skip guard). |
| major | `04_RNAseq_counts_isoforms/run.sh:86, 89, 125-128` | `echo "$TAG" > "$RES/annotation_tag.txt"` is written right after `featureCounts` (line 86) rather than after all outputs match `$TAG`, and `SKIP_SALMON=1` (line 89) does not clear stale `isoform_*.tsv` / `salmon_mapping_rates.tsv` from `$RES/`. | After running `provisional` with Salmon, switching `$ANNOT` to `final` and running `SKIP_SALMON=1` (as documented in `README.md:11`) updates `rna_counts.tsv` and labels `annotation_tag.txt` as `final` while leaving stale `provisional` `isoform_fractions.tsv` and `isoform_summary.tsv` in `results/`. | If `OLDTAG != "$TAG"`, clear stale `isoform_fractions.tsv`, `isoform_summary.tsv`, and `salmon_mapping_rates.tsv` (or track separate tags for counts and isoforms), and write `annotation_tag.txt` atomically once all requested outputs for `$TAG` finish. |
| major | `04_RNAseq_counts_isoforms/run.sh:92-107` | The Salmon index path `$W/salmon/index` does not distinguish `SALMON_DECOY=1` from `SALMON_DECOY=0`. | Building a fast transcriptome-only index with `SALMON_DECOY=0` and later re-running with `SALMON_DECOY=1` sees `$IDX/versionInfo.json` already present and silently quantifies against the no-decoy index. | Include the decoy flag in the index path (e.g. `$W/salmon/index_decoy${SALMON_DECOY}`) or store and check a decoy marker inside `$IDX`. |
| minor | `04_RNAseq_counts_isoforms/run.sh:36, 65, 115` | Does not source `00_setup/lib.sh`: calls bare `micromamba` (which fails in non-interactive shells if `~/bin` is not on `PATH`), skips `wait_env`, and runs the post-featureCounts Python block (line 65) in `annot` env even though `map` already has Python/pandas. | Non-interactive runs can fail with `micromamba: command not found`, and `SKIP_SALMON=1` blocks or fails if `annot` env is not yet built. | Source `00_setup/lib.sh`, use `mrun` / `wait_env`, and run the featureCounts reshape step in `map` env. |
| minor | `04_RNAseq_counts_isoforms/run.sh:58, 70, 77-83` | (a) `featureCounts -T "$THREADS"` rejects values `> 64` (fails if `THREADS=96` on the 96-core box); (b) line 70 strips `.bam` via `[:-4]` instead of `removesuffix(".bam")`; (c) lines 77-78 rename `fc + ".summary"` columns without asserting BAM-header order against `libs`; (d) `rna_counts.summary.tsv` (line 83) is written non-atomically. | `THREADS > 64` crashes `featureCounts`; summary column order is unchecked; interrupted write truncates `rna_counts.summary.tsv`. | Clamp `-T $(( THREADS > 64 ? 64 : THREADS ))`, use `removesuffix(".bam")`, assert summary header order matches `libs`, and write `rna_counts.summary.tsv` via `.tmp` + `os.replace`. |
| minor | `04_RNAseq_counts_isoforms/isoform_tables.py:64, 72-79, 88, 90` | (a) Overall `dominant_transcript` maximizes `mean_frac` (equal weight per expressed library) while per-group `dominant_{g}` maximizes summed group TPM (weighted by library TPM); (b) `isoform_fractions.tsv`, `isoform_summary.tsv`, and `salmon_mapping_rates.tsv` are written directly without temp-and-rename, and line 64 sorts only by `gene_id` (not `["gene_id", "transcript_id"]`). | For genes with large replicate TPM differences, `dominant_{g}` can disagree with `dominant_transcript` even when all groups agree; interrupted writes leave partial tables. | Document the weighting difference clearly (or use group mean fraction for `dominant_{g}`), sort by `["gene_id", "transcript_id"]`, and write all TSVs atomically via `.tmp` + `os.replace`. |
| minor | `04_RNAseq_counts_isoforms/run.sh:40, 116` | Does not verify trimmed FASTQs (`_R1/_R2.fastq.gz`) exist before building the Salmon index, and does not record `featureCounts` / `salmon` versions into `results/`. | Missing trimmed reads are only discovered after spending minutes building the decoy index; tool versions are not saved alongside results. | Check trimmed FASTQs upfront when `SKIP_SALMON != 1` and write tool versions to `results/versions.txt`. |

## Checked and found correct

- `featureCounts` options `-p --countReadPairs -s 0 -C --primary -t exon -g gene_id` (without `-M`) correctly count unstranded paired-end fragments once per gene while excluding multi-mappers (STAR `NH > 1`), secondary alignments, and chimeric pairs, and intentionally keep single-mate-mapped pairs (`-B` off).
- `rna_counts.tsv` column order is explicitly asserted by library ID (`assert got == libs`) from `00_setup/sample_sheet.tsv` (`assay == "RNA"`), with non-negativity asserted and atomic `.tmp` + `os.replace` write; all paths match `docs/INTERFACES.md`.
- Salmon decoy index concatenates `transcripts.fa` before `genome.fa`, extracts bare scaffold accessions into `decoys.txt`, uses `-k 31` (appropriate for 2×99 bp), and quantifies with `-l A --validateMappings --gcBias`, recording detected library type (`expected_format`) in `salmon_mapping_rates.tsv`.
- `isoform_tables.py` aligns `quant.sf` columns by library ID from `sample_sheet.tsv`, checks that all Salmon transcripts appear in `tx2gene.tsv`, handles `gsum == 0` via `.replace(0, np.nan)` so silent libraries do not bias `mean_frac`, masks dominant-isoform fields for genes below `--min-tpm`, and sets silent per-group `dominant_{g}` to `NaN` (`where(gs.sum() > 0)`).
- `bash -n` and Python `ast.parse` pass with LF line endings.

## Could not assess

- Actual `featureCounts` assignment rates, Salmon mapping rates / detected library type (`IU`), decoy index build memory/runtime, and isoform counts on the real dataset (tools, BAMs, and annotations are on the EC2 box, not present locally).
