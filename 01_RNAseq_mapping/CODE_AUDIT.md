# Code Audit: 01_RNAseq_mapping

**Status: ALL CLEAR** (Confirmation - 2026-12-21 - round 1); README corrected 2026-12-23, documentation only (entry below)

_Entries are newest first. The first audit is at the bottom._

## Change after response — 2026-12-23 (documentation only)

The README's status line said the stage had not yet been run; it now says the stage was run and where the outputs are. No code, parameter or result file was changed, so the ALL CLEAR verdict below is not affected and no re-confirmation is requested.

## Confirmation - 2026-12-21 - round 1

VERDICT: ALL CLEAR

### Judgement of earlier findings

| # | Earlier finding (short) | Judgement | Reason |
|---|---|---|---|
| 1 | major: pass-1 junctions pooled by glob; empty `sj_pass1.tab` not caught | confirmed fixed | `01_RNAseq_mapping/run.sh:74-83` iterates strictly over `"${LIBS[@]}"`, dies if any `${l}_SJ.out.tab` is missing (propagated from the pipeline under `set -euo pipefail`), and checks `[ -s "$W/sj_pass1.tab.tmp" ]` before moving into place. Committed `01_RNAseq_mapping/results/sj_pass1_count.txt` confirms 204,690 junctions. |
| 2 | minor: `LIBS` may be empty; only `_R2` checked | confirmed fixed | `01_RNAseq_mapping/run.sh:32` dies if `${#LIBS[@]} == 0`; lines 35–40 check both `R1` and `R2` for libraries not yet aligned (`lib_done`). |
| 3 | minor: `--genomeChrBinNbits` left at 18; index stderr not captured | confirmed fixed (log); decline accepted (bin bits) | `01_RNAseq_mapping/run.sh:49` redirects both stdout and stderr to `$W/index.log` (`> "$W/index.log" 2>&1`). Leaving `--genomeChrBinNbits` at 18 is justified: it affects index RAM padding only, not alignments, and the index already fits in RAM on the box. |
| 4 | minor: `--alignIntronMax` unbounded, no intron-length filter on pooled junctions | decline accepted | Measured pass-1 counts (`150 > 100 kb`, `12 > 300 kb` out of `204,690` junctions, i.e. `< 0.07%` above 200 kb) do not warrant re-mapping; inspecting stage 02 gene models for rare ultra-long introns is faster and sufficient. |
| 5 | minor: skip guards check only `.bai` (`merged.bam` likewise) | confirmed fixed | `01_RNAseq_mapping/run.sh:33, 65, 89, 110, 122-127` require both `.bam` and `.bai` for per-library and merged BAMs, skip pass 1 once `sj_pass1.tab` exists, and fall back to `results/logs/${l}.Log.final.out` in `final_log()` if `$W/star/` was cleaned. |
| 6 | minor: no mismatch-unmapped column; summary not atomic; `column -t` unguarded | confirmed fixed | `01_RNAseq_mapping/run.sh:129-141, 157` adds `unmapped_mismatches_pct` (`% of reads unmapped: too many mismatches`), writes `mapping_summary.tsv` via `.tmp` + `mv`, and guards `column -t ... >&2 \|\| true`. |
| 7 | minor: no tool versions or parameters recorded | confirmed fixed | `01_RNAseq_mapping/run.sh:145-156` atomically writes `results/run_metadata.txt` with STAR and samtools versions (using SIGPIPE-safe `{ samtools --version \|\| true; } \| head -1`), thread/job settings, `SA_NBASES`, junction filter, pass-2 options, index `genomeParameters.txt` lines, and library list. |

### New findings

None.

### Verification of "Effect on results"

Accurate. `01_RNAseq_mapping/run.sh` passes `bash -n`, no STAR or samtools alignment/merging parameter changed, and re-running the fixed script after completion skips index generation, pass 1, junction pooling, pass 2, and merging, refreshing only `results/mapping_summary.tsv`, `results/logs/`, `results/sj_pass1_count.txt`, and `results/run_metadata.txt`.

## Response to audit — 2026-12-21

Fixes applied by the builder to `01_RNAseq_mapping/run.sh`; each finding was checked against the code first. STAR mapping is running on the box with the pre-audit script and will not be re-run, so no STAR parameter was changed: the fixes are robustness and reporting only.

| # | Finding (short) | Disposition | What was changed (file) | Why |
|---|---|---|---|---|
| 1 | major: pass-1 junctions pooled by glob; empty `sj_pass1.tab` not caught | fixed | `run.sh` step 3: concatenates `$W/pass1/${l}_SJ.out.tab` for each sample-sheet library only (dies if one is missing); dies if the filtered list is empty, before it is moved into place. | Confirmed. On the box `pass1/` holds only the 12 sheet libraries, and the pooled list has 204,690 junctions, so the completed run is unaffected. |
| 2 | minor: `LIBS` may be empty; only `_R2` checked | fixed | `run.sh`: dies if no RNA libraries; both `_R1` and `_R2` checked (only for libraries not yet aligned, so the summary-only re-run does not need the reads). | Confirmed. |
| 3 | minor: `--genomeChrBinNbits` left at 18 (STAR suggests 16 for 4,846 scaffolds); index stderr not captured | declined (bin bits); fixed (log) | `run.sh`: `genomeGenerate` stderr also goes to `$W/index.log`. No parameter change. | The index is built and the pass-2 run that uses it is in progress; it fits in RAM on the box. Changing it would mean re-indexing and re-mapping for a memory saving only (alignments do not depend on it). |
| 4 | minor: `--alignIntronMax` unbounded, no intron-length filter on pooled junctions | declined | none (STAR defaults recorded in `results/run_metadata.txt`) | Measured on the box: 204,690 pass-1 junctions; 1,869 > 20 kb, 150 > 100 kb, 12 > 300 kb. A 200 kb cap would touch about 0.07% of junctions, not worth re-mapping. Stage 02 gene models can be checked for the few very long introns instead. |
| 5 | minor: skip guards check only `.bai` (`merged.bam` likewise) | fixed | `run.sh`: a library is done only when its `.bam` and `.bai` exist (`lib_done`); same for `merged.bam(.bai)`. Pass 1 is skipped once `sj_pass1.tab` exists. If `$W/star/` was cleaned, the summary reads `Log.final.out` from the copy in `results/logs/`. | Confirmed. The box outputs have both files, so a re-run skips all alignment work (tested with STAR/samtools stubs that fail if called). |
| 6 | minor: no mismatch-unmapped column; summary not atomic; `column -t` unguarded | fixed | `run.sh`: `unmapped_mismatches_pct` (`% of reads unmapped: too many mismatches`) added after `too_many_loci_pct`; summary written to `.tmp` then renamed; `column -t ... \|\| true`. | Confirmed. No other script reads `mapping_summary.tsv`. |
| 7 | minor: no tool versions or parameters recorded | fixed | `run.sh`: `results/run_metadata.txt` (temp + rename): `STAR --version`, `samtools --version`, `THREADS`, `JOBS`, threads per job, `SA_NBASES`, junction filter, pass-2 parameters, index `genomeParameters` lines, library list. | Confirmed. Written on every run, including the summary-only re-run. |

**Effect on results.** The STAR index, pass-1 junctions, `sj_pass1.tab` and the per-library and merged BAMs come from the pre-audit script and are unaffected: no STAR or samtools parameter changed (finding 3's bin size and finding 4's intron cap were declined with the data above). Once the current run finishes, the fixed script is re-run once: every guard skips, and it only rewrites `results/mapping_summary.tsv` (now with the mismatch-unmapped column), `results/logs/`, `results/sj_pass1_count.txt` and the new `results/run_metadata.txt`.

## First audit — 2026-12-21

## Verdict

`01_RNAseq_mapping/run.sh` is scientifically sound for 2×99 bp unstranded poly-A RNA-seq on this 589 Mb genome and conforms cleanly to `docs/INTERFACES.md`: two-pass pooled junction discovery, canonical intron-motif `XS` tagging for StringTie, unique per-library `@RG` tags, `--genomeSAindexNbases 13`, and atomic moves for index, junction list, BAMs, and BAIs are all properly implemented. No critical bugs were found; there is one major issue (step 3 pools pass-1 junctions using a filesystem glob instead of `"${LIBS[@]}"` and does not guard against an empty `sj_pass1.tab`) plus several minor issues (default `--genomeChrBinNbits 18` doubling index RAM across 4,846 scaffolds, unbounded `--alignIntronMax`, unchecked empty `LIBS` / missing `_R1`, omitted mismatch-unmapped column in `mapping_summary.tsv`, unguarded `column -t`, and no per-stage version logging).

## Findings

| Severity | File & line | What is wrong | Concrete consequence | Suggested fix |
|---|---|---|---|---|
| major | `01_RNAseq_mapping/run.sh:63-69` | Step 3 concatenates `$W/pass1/*_SJ.out.tab` via glob instead of iterating over `"${LIBS[@]}"`, and never checks `[ -s "$W/sj_pass1.tab" ]` after filtering before proceeding to pass 2. | Any leftover or stray `*_SJ.out.tab` in `$W/pass1/` is silently included in the pooled junction database (breaking the single-source-of-truth rule with `sample_sheet.tsv`); if filtering produces 0 junctions, an empty `sj_pass1.tab` is moved into place and passed to STAR pass 2. | Iterate over `"${LIBS[@]}"` (`for l in "${LIBS[@]}"; do cat "$W/pass1/${l}_SJ.out.tab"; done`) and add `[ -s "$W/sj_pass1.tab" ] || die "no pass-1 junctions found"` after line 68. |
| minor | `01_RNAseq_mapping/run.sh:29-32` | Does not verify `[ ${#LIBS[@]} -gt 0 ]` after `mapfile -t LIBS < <(sheet_rows RNA library)` (process substitution failure does not trigger `set -e` in bash), and line 31 checks only `_R2.fastq.gz`, not `_R1.fastq.gz`. | If `sheet_rows` fails or returns 0 rows, pass 1/2 silently do nothing before failing later; a missing `_R1.fastq.gz` is only caught once STAR launches. | Add `[ ${#LIBS[@]} -gt 0 ] || die "no RNA libraries in $SHEET"` and check both `_R1.fastq.gz` and `_R2.fastq.gz`. |
| minor | `01_RNAseq_mapping/run.sh:39-41` | Sets `--genomeSAindexNbases 13` (exact for 589 Mb) but leaves `--genomeChrBinNbits` at default `18` instead of STAR's recommended `min(18, floor(log2(589e6 / 4846))) = 16` for 4,846 scaffolds; also does not capture STAR stderr into `$W/index.log`. | Pads the 4,846 scaffolds to ~1.27 Gb (~2.2× index RAM per concurrent STAR job; fits on 192 GiB `c7a.24xlarge` with `JOBS=4`, but risks OOM on smaller instances) and triggers STAR's bin-size warning. | Pass `--genomeChrBinNbits 16` to `genomeGenerate` and redirect `> "$W/index.log" 2>&1`. |
| minor | `01_RNAseq_mapping/run.sh:50-52, 64-66, 76-83` | Leaves `--alignIntronMax` at default `0` (~590 kb dynamic limit) and applies no max-intron-length filter in `sj_pass1.tab`. | On an unannotated 4,846-scaffold invertebrate genome, recurrent misaligned splice bridges up to ~590 kb can be promoted into pass 2 and cause StringTie/BRAKER3 (stage 02) to merge adjacent genes into chimeric models. | Inspect the upper tail of intron lengths in `sj_pass1.tab` before stage 02 and consider setting a biologically generous cap (e.g. `--alignIntronMax 200000`) if spurious ultra-long junctions occur. |
| minor | `01_RNAseq_mapping/run.sh:74, 95` | Skip guards check only `[ -s "$W/bam/$l.bam.bai" ]` (line 74) and `[ ! -s "$W/merged.bam.bai" ]` (line 95), without checking that the `.bam` file itself (or `$W/star/${l}_Log.final.out` for step 6) is present and non-empty. | If a `.bam` was deleted/moved while `.bai` remained, re-runs skip alignment/merge silently and fail downstream; if `$W/star/` was cleaned before a re-run, step 6 crashes. | Check `[ -s "$W/bam/$l.bam" ] && [ -s "$W/bam/$l.bam.bai" ]` (and likewise for `merged.bam`). |
| minor | `01_RNAseq_mapping/run.sh:105-119` | `mapping_summary.tsv` omits STAR's `% of reads unmapped: too many mismatches` field, writes directly without temp-and-rename, and line 119 runs `column -t` unguarded under `set -euo pipefail`. | Mismatch-unmapped reads are hidden from the summary percentages; a killed write truncates `mapping_summary.tsv`; a host without `bsdextrautils`/`column` exits 127 after all alignments succeed. | Include `unmapped_mismatches_pct`, write via `.tmp` + `mv`, and guard `column -t "$RES/mapping_summary.tsv" >&2 || true`. |
| minor | `01_RNAseq_mapping/run.sh` | Does not record `STAR --version`, `samtools --version`, or active parameters (`SA_NBASES`, `THREADS`, `JOBS`) into `$RES/`. | Tool versions and parameter overrides used for the run are not stored alongside `results/mapping_summary.tsv`. | Write tool versions and run parameters to `$RES/run_metadata.txt`. |

## Checked and found correct

- Interface paths match `docs/INTERFACES.md`: reads `$GRAC_DATA/genome/genome.fa` and `$GRAC_DATA/reads/trim/{library}_R{1,2}.fastq.gz`; writes `$GRAC_WORK/01/bam/{library}.bam(.bai)` and `$GRAC_WORK/01/merged.bam(.bai)`.
- `--genomeSAindexNbases 13` matches STAR's formula `min(14, floor(log2(589e6)/2 - 1)) = 13`.
- Pass-1 junction filter (`$5 > 0 && $7 >= 3` in `>= 2` libraries) accurately maps STAR `SJ.out.tab` strand (`1 -> "+"`, `2 -> "-"`, which is always defined when `$5 > 0`) to STAR's 4-column `--sjdbFileChrStartEnd` format (1-based intron start/end), retains group-specific junctions (2 of 3 replicates), and cannot double-count within a single library because genomic coordinates determine the splice motif uniquely.
- Pass-2 options are well matched to 2×99 bp unstranded RNA-seq: `--sjdbOverhang 100`, `--outSAMstrandField intronMotif` (required by StringTie for unstranded data), `--outFilterIntronMotifs RemoveNoncanonicalUnannotated`, `--outSAMattributes NH HI AS nM NM XS`, `--outSAMunmapped None`, and `--outSAMattrRGline ID:"$l" SM:"$l"` (which STAR automatically injects as `RG:Z:` on each read and avoids RG collisions during `samtools merge`).
- `samtools merge -f -@ "$THREADS" -o "$W/merged.tmp.bam" "${bams[@]}"` is valid for `samtools>=1.19` (`map.yml`) and uses atomic temp-and-rename; `Log.final.out` `awk` keys match STAR 2.7.11b; `raise_nofile` prevents `EMFILE` during STAR BAM sorting; `bash -n` passes.

## Could not assess

- Actual alignment rates, junction counts, intron length distribution, and RAM usage under `JOBS=4` with `--limitBAMsortRAM 12000000000` (STAR, genome, and reads are on the EC2 box, not in this local workspace).
