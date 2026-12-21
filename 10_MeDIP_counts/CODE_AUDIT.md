# Code Audit: 10_MeDIP_counts

**Status: ALL CLEAR** (Confirmation - 2026-12-21 - round 1)

_Entries are newest first. The first audit is at the bottom._

## Confirmation - 2026-12-21 - round 1

VERDICT: ALL CLEAR

### Judgement of earlier findings

| # | Earlier finding (short) | Judgement | Reason |
|---|---|---|---|
| 1 | major: missing `fragment_length.tsv` or library silently gives `FRAG_DEFAULT=0` | confirmed fixed | `10_MeDIP_counts/run.sh:45, 55-60, 75-77` removes `FRAG_DEFAULT`, requires `$FRAGTSV`, looks up `library` and `extend_used` strictly by header name, and dies on missing column, missing library, or non-positive/non-integer value. Verified by `tests/test_counts.sh:46-47`. |
| 2 | major: settings rewritten while existing counts reused without checking extension | confirmed fixed | `10_MeDIP_counts/run.sh:82-92, 98, 104-108` writes a `.params` sidecar (`variant`, `annotation`, `saf_md5`, BAM `size_mtime`, `ext`) last after moving `.summary` and `.txt`, reuses counts only when `.txt`, `.summary`, and `.params` all match, writes `featurecounts_settings.tsv` atomically after counting, and removes `annotation_tag.txt` before reshaping and writes it last. Verified by `tests/test_counts.sh:68-75`. |
| 3 | minor: fixed `--readExtension3 = fl - avg_spot_len` | decline accepted | Inherent to `featureCounts`; `00_setup/results/trim_summary.tsv` shows mean trimmed MeDIP read length is 49–50 bp, so any boundary shift on shorter adapter-trimmed reads is negligible on 200 bp fragments over kb-scale elements. |
| 4 | minor: scientific note on `-O` | decline accepted | Not applicable (confirms the required `-O` design, clearly documented in `run.sh` and `README.md`). |
| 5 | minor: `reshape_counts.py` BAM header unchecked, GeneIDs without `\|` dropped, non-atomic summary | confirmed fixed | `10_MeDIP_counts/reshape_counts.py:24-26, 32-34, 54-56` asserts `os.path.basename(fc.columns[1]) == f'{lib}.bam'`, exits if any `GeneID` lacks `\|`, and writes `medip_counts_assignment_summary.tsv` via `.tmp` + `os.replace`. |
| 6 | minor: bare `micromamba`, `NJ > 0` unchecked, `-T` uncapped at 64 | confirmed fixed | `10_MeDIP_counts/run.sh:30, 35, 50-51, 62-63` sources `00_setup/lib.sh`, asserts `(( NL > 0 ))`, and caps `(( T > 64 )) && T=64`. |

### Additional change checked

- **`dupkept` sensitivity variant**: `run.sh:34, 66-92, 99-108` runs `primary` (`--ignoreDup` -> `results/`) and `dupkept` (no `--ignoreDup` -> `results/dupkept/`) cleanly in parallel with separate work dirs (`fc`, `fc_dupkept`), separate logs, and verified duplicate counting in `tests/test_counts.sh:64-67`.

### New findings

| Severity | File & line | What is wrong | Concrete consequence | Suggested fix |
|---|---|---|---|---|
| minor | `10_MeDIP_counts/run.sh:98-108` | When `VARIANTS` is narrowed from `"primary dupkept"` to `"primary"` across an annotation switch (`provisional` → `final`), line 98 deletes `results/dupkept/annotation_tag.txt` but leaves stale `results/dupkept/medip_counts_*.tsv` on disk. | Cannot occur under the default `VARIANTS="primary dupkept"` (both variants always run together). If manually overridden to `VARIANTS=primary` after an earlier `dupkept` run on another annotation, stage 11 could pick up the stale `results/dupkept/medip_counts_*.tsv` (see also stage 11 minor finding). | Remove `$RES/dupkept` if `dupkept` is not in `$VARIANTS` when the annotation tag changes (or check `dupkept/annotation_tag.txt` in stage 11). |

### Verification of "Effect on results"

Accurate. Stage 10 has not been run on real data yet, `run.sh` and `tests/test_counts.sh` pass `bash -n`, `reshape_counts.py` parses cleanly, and primary counts are numerically unchanged for identical inputs.

## Response to audit — 2026-12-21

Every finding was checked against the code before acting; all are correct as described.

| # | Finding (short) | Disposition | What was changed (file) | Why |
|---|---|---|---|---|
| 1 | major: missing `fragment_length.tsv` or library silently gives `FRAG_DEFAULT=0` (unextended counts) | fixed | `run.sh`: `FRAG_DEFAULT` removed. `fragment_length.tsv` must exist; `library` and `extend_used` are read by header name (the fallback to "first column containing frag", which could pick `fraglen_est`, is gone); a missing column, missing library or non-positive/non-integer value stops the run. | Unextended counts would not match the stage-08 coverage tracks and would have been reused on later runs. |
| 2 | major: settings rewritten every run while existing counts are reused without checking their extension | fixed | `run.sh`: each featureCounts output has a `.params` sidecar (variant, annotation tag, SAF md5, BAM size/mtime, extension); counts are reused only if it matches and both `.txt` and `.summary` exist, otherwise recomputed. `.params` is written last, after both files are moved in. `featurecounts_settings.tsv` is written after counting, via `.tmp` + `mv`, and now records variant and duplicate handling. `annotation_tag.txt` is removed at the start and written last. | No count made with another extension, SAF, annotation or BAM can be reused, and the settings table always describes the tables next to it. |
| 3 | minor: fixed `--readExtension3` = fragment − avg read length, so trimmed reads are extended to less than the fragment length | declined | none (documented in README already: extension = fragment length − read length) | Inherent to featureCounts (no "extend to total length" option); affects only adapter-trimmed reads shorter than 49 bp, a boundary shift of a few bp on 200 bp fragments; counts per kb-scale element are essentially unchanged. |
| 4 | minor: note on `-O` (elements overlap, never sum tables) | not applicable | none | Confirms the existing design; the header comment and README already warn that element tables are not exclusive. |
| 5 | minor: `reshape_counts.py` (a) BAM column not checked against library, (b) GeneIDs without `|` silently dropped, (c) summary not atomic | fixed | `reshape_counts.py`: (a) stops unless the count column's BAM basename is `{lib}.bam`; (b) stops if any GeneID lacks `|`; (c) summary written via `.tmp` + `os.replace`. | (a)/(b) would silently mislabel or drop data; cheap guards. |
| 6 | minor: bare `micromamba`, `NJ > 0` unchecked, `-T` not capped at 64 | fixed | `run.sh`: sources `00_setup/lib.sh` (`$MICROMAMBA`, `sheet_rows`, `die`; `RUN_MAP=""` still uses tools on PATH); stops on an empty MeDIP library list; per-job threads capped at 64. | Avoids an obscure failure path; no effect on counts. |

Also added at the project owner's request (not an audit finding): a duplicates-kept sensitivity variant. One `run.sh` invocation (`VARIANTS`, default `primary dupkept`) produces the primary tables unchanged in `results/` (`--ignoreDup`) and `results/dupkept/medip_counts_{promoter,exon,intron,genebody}.tsv` + `medip_counts_assignment_summary.tsv` (same command without `--ignoreDup`; raw output in `$GRAC_WORK/10/<tag>/fc_dupkept/`).

Tests (`tests/test_counts.sh`, PASS, featureCounts 2.x): all previous count checks (with the real stage-08 header of `fragment_length.tsv`), plus: a library missing from `fragment_length.tsv` stops the run; the dupkept tables count the duplicate read; changing `extend_used` and re-running without `FORCE` recomputes both variants and updates the settings; an unchanged re-run reuses all four count files. `bash -n` passes.

**Effect on results.** Stage 10 has not been run on real data, so no result changes. For the same inputs the primary count tables are numerically identical to before (when `extend_used` exists for every library, which it does: all libraries currently `extend_used = 200`, `fallback_no_ok_estimate`). The only behavioural changes are failures instead of silent fallbacks, recomputation instead of stale reuse, and the new dupkept tables.

## First audit — 2026-12-21

## Verdict

Stage 10 configures `featureCounts` accurately for single-end MeDIP-seq (`-F SAF -s 0 -O -Q 10 --primary --ignoreDup --readExtension3`, extending reads at their 3′ end on both strands, excluding low-MAPQ, secondary, multi-mapping, and marked duplicate reads), correctly explains and handles `-O` across the nested `promoter`/`exon`/`intron`/`genebody` SAF meta-features, and separates element tables cleanly by library ID in `reshape_counts.py`. There are **two major silent-mismatch bugs** in `run.sh` to fix before relying on re-runs: if `$GRAC_WORK/08/fragment_length.tsv` is missing or lacks a library, `run.sh` silently falls back to `FRAG_DEFAULT=0` (unextended 49 bp reads, mismatched with stage 08's coverage tracks); and if `fragment_length.tsv` changes between runs without `FORCE=1`, `run.sh` overwrites `results/featurecounts_settings.tsv` with the *new* extension while skipping `featureCounts` and keeping the *old* counts, making the settings log contradict the count tables.

## Findings

| Severity | File & line | What is wrong | Concrete consequence | Suggested fix |
|---|---|---|---|---|
| major | `10_MeDIP_counts/run.sh:27, 46-51, 61-63` | `FRAG_DEFAULT` defaults to `0`: if `$GRAC_WORK/08/fragment_length.tsv` is absent or missing a library, `fraglen()` silently returns `0` and counts unextended ~49 bp reads with only a log warning. | Running stage 10 before stage 08 writes `fragment_length.tsv` (or with a mismatched library ID) silently produces unextended MeDIP counts inconsistent with stage 08's extended coverage tracks, and subsequent re-runs skip recomputation because `$out` already exists. | Require `$FRAGTSV` to exist and contain every MeDIP library by default (exit non-zero if missing, unless the user explicitly sets `ALLOW_UNEXTENDED=1` or an explicit positive `FRAG_DEFAULT`). |
| major | `10_MeDIP_counts/run.sh:55, 64-72` | `results/featurecounts_settings.tsv` is truncated and rewritten with current `fl`/`ext` on every invocation (lines 55, 64), whereas line 67 skips `featureCounts` whenever `[[ -s $out && $FORCE != 1 ]]` without verifying that `$out` was generated with the same `ext` (nor checking `$out.summary`). | If stage 08 is re-run with a different `FRAGLEN` and stage 10 is re-run without `FORCE=1`, `medip_counts_*.tsv` keeps counts from the old extension while `featurecounts_settings.tsv` reports the new extension. | Record the extension used alongside `$out` (e.g. `$out.ext` or encode `ext` in the work path `$W/fc/${lib}_ext${ext}.txt`), recompute when `ext` changes, check both `$out` and `$out.summary`, and write `featurecounts_settings.tsv` atomically via `.tmp` + `mv`. |
| minor | `10_MeDIP_counts/run.sh:58, 61-62` | Computes a single fixed `--readExtension3 = fl - avg_spot_len` (e.g. `200 - 49 = 151` bp) per library rather than extending each read to exact total length `fl` (as `bamCoverage --extendReads` does in stage 08). | Fastp-trimmed MeDIP reads shorter than 49 bp (down to 25 bp) are extended to 176–199 bp rather than 200 bp — a minor boundary difference for the small fraction of adapter-trimmed reads. | Inherent to `featureCounts --readExtension3`; acceptable for speed/consistency, just worth noting (or verify mean trimmed MeDIP read length from `00_setup/results/trim_summary.tsv`). |
| minor | `10_MeDIP_counts/run.sh:69` (scientific note on `-O`) | `-O` (without `--fraction`) is required because `exon` and `intron` are nested inside `genebody` in `elements.saf` (without `-O`, every intragenic read would be dropped as `Unassigned_Ambiguity`). | Extended (~200 bp) reads crossing an exon–intron boundary count once in `exon`, once in `intron`, and once in `genebody`; reads in overlapping/bidirectional promoters count once in each overlapping gene. This is appropriate when each element table is analysed independently in stage 11, provided downstream analyses never sum across the four element tables or assume disjoint counts. | Keep `-O` as implemented and preserve the warning against summing element tables; note that `featureCounts` `.summary` (`Assigned`) counts each read at most once regardless of `-O`, so `Assigned_fraction` is not inflated. |
| minor | `10_MeDIP_counts/reshape_counts.py:21-33, 48` | (a) Does not verify that column 7's BAM header in each `featureCounts` output matches `lib`; (b) if any SAF `GeneID` lacks `|`, `str.rsplit('|', n=1, expand=True)` silently drops it (or raises `KeyError: 1` if all lack `|`); (c) `medip_counts_assignment_summary.tsv` (line 48) is written non-atomically. | Potential silent drop of malformed SAF rows or truncated summary on interrupted write. | Assert `os.path.basename(fc.columns[1]).removesuffix(".bam") == lib`, assert all `GeneID`s contain `|`, and write `medip_counts_assignment_summary.tsv` via `.tmp` + `os.replace`. |
| minor | `10_MeDIP_counts/run.sh:28, 42, 53-54` | Calls bare `micromamba` without sourcing `00_setup/lib.sh` (though `RUN_MAP` override is supported), does not assert `NJ > 0` before `THREADS / NJ` (division by zero if `awk` returns 0 rows), and does not clamp `-T` to `<= 64` (harmless for `NJ=5` and `THREADS<=320`, fails if `NJ=1` and `THREADS>64`). | Non-interactive shell failure if `micromamba` is not on `PATH`; cryptic division-by-zero if `sample_sheet.tsv` lookup fails. | Source `00_setup/lib.sh` (when `RUN_MAP` unset), assert `(( NJ > 0 ))`, and cap `T <= 64`. |

## Checked and found correct

- `featureCounts` single-end MeDIP options (`-F SAF -s 0 -O -Q 10 --primary --ignoreDup --readExtension3 "$ext"`) correctly enforce MAPQ ≥ 10, ignore marked duplicates (`0x400`), exclude secondary/multi-mapping alignments, extend 3′ on the correct strand (rightward for `+`, leftward for `-`), and count each read at most once per meta-feature (even when spanning multiple exons of one gene).
- `reshape_counts.py` binds each library explicitly via `LIB=FC_TXT` from `sample_sheet.tsv` (`assay == "MeDIP"`), aligns rows by `GeneID`, splits `gene_id|element` using `rsplit('|', n=1)`, casts to `int64`, sorts by `gene_id`, and writes all four `medip_counts_{promoter,exon,intron,genebody}.tsv` tables atomically via `.tmp` + `os.replace`, matching `docs/INTERFACES.md:40`.
- `10_MeDIP_counts/run.sh` tracks `$ANNOT` tag (`$W = $GRAC_WORK/10/$TAG`), writes `annotation_tag.txt` and `featurecounts_version.txt`, and `bash -n` / `ast.parse` pass.

## Could not assess

- Live execution of `tests/test_counts.sh` and actual assignment rates on real MeDIP BAMs (`featureCounts` and `samtools` are in the `map` env on the box, not installed in local WSL).
