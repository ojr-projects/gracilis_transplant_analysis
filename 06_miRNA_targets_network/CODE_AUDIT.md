# Code Audit: 06_miRNA_targets_network

**Status: ALL CLEAR** (Confirmation - 2026-12-21 - round 3)

_Entries are newest first. The first audit is at the bottom._

## Confirmation - 2026-12-21 - round 3

VERDICT: ALL CLEAR

### Judgement of post-response change

| Item | Change (short) | Judgement | Reason |
|---|---|---|---|
| Change after response (2026-12-21, primary network: 8mer rule) | `build_network.py:255-261, 306-317` (`--primary-rule`, `--out-primary-edges`, `--out-primary-summary`), `run.sh:16, 107-108, 130` (`PRIMARY_RULE=8mer`, `inputs.tsv`), and `tests/test_stage06.py:284-297` | confirmed sound | `--primary-rule` draws strictly from `RULES` and requires `--out-primary-edges`; `prows` preserves exact row order and `EDGE_COLS` from `rows`, writes atomically via `write_table`, leaves the full edge table, site table, summaries and null untouched, and records `primary_rule` in both `network_summary_primary.tsv` and `inputs.tsv`. Independently verified on committed `results/` (commit `6018482`): `inputs.tsv` `mirnas_fa_md5` matches stage 05 (`885` miRNAs); `network_edges_primary.tsv.gz` has `477,476` strictly sorted edges, `885` miRNAs, `21,627` genes, `0` rows with `n_8mer < 1`, and matches every count in `network_summary_primary.tsv` and the `8mer` row of `network_summary_by_rule.tsv` (`199,438` miRanda-supported, `470,811` evidence-only, `523,328` 8mer / `115,243` 7mer-m8 / `120,263` 7mer-A1 sites). 20/20 unit tests and `bash -n` on both shell scripts pass. |

### New findings

None blocking publication; one minor cleanup omission that cannot affect any completed run:

| Severity | File & line | What is wrong | Concrete consequence | Suggested fix |
|---|---|---|---|---|
| minor | `06_miRNA_targets_network/run.sh:46-48` | The start-of-run `rm -f` cleanup list was not updated to include `network_edges_primary.tsv.gz` and `network_summary_primary.tsv`. | Cannot affect any completed run (both files are unconditionally overwritten atomically by `build_network.py`, and `inputs.tsv` is deleted at start and written last), but an aborted partial re-run could temporarily leave prior primary-network files alongside the missing `inputs.tsv`. | Add `network_edges_primary.tsv.gz` and `network_summary_primary.tsv` to the `rm -f` list at `run.sh:46-48`. |

### Verification of "Effect on results"

Accurate. Commit `6018482` added `network_edges_primary.tsv.gz`, `network_summary_primary.tsv`, and the `primary_rule` row in `inputs.tsv` without altering `network_summary.tsv`, `network_summary_by_rule.tsv`, or the null tables from commit `142678f`.

## Change after response — 2026-12-21 (primary network: 8mer rule)

| Change | Where | Why | Effect on results |
|---|---|---|---|
| New options `--primary-rule`, `--out-primary-edges`, `--out-primary-summary`: the edges of the full table that pass one of the existing `RULES` are written as a second table (same columns, same order) with its own summary. The two options must be given together. | `build_network.py` (argument block, check after `parse_args`, block after the by-rule summary) | Oliver chose the 8mer rule as the primary network on 2026-12-21, from `network_summary_by_rule.tsv`: real/null edge ratio 1.08 for 8mer against 1.04 for all canonical sites. | Adds `network_edges_primary.tsv.gz` and `network_summary_primary.tsv`. The full edge table, site table, summaries and null tables are computed exactly as before. |
| `run.sh` passes `PRIMARY_RULE` (default `8mer`) and the two output paths, and records `primary_rule` in `inputs.tsv`. | `run.sh` (header comment, `build_network.py` call, `inputs.tsv` block) | As above. | `inputs.tsv` gains one line. |
| Test: the primary table equals the full table filtered by the rule (8mer and ge2_sites), the full table and its summary are unchanged by the new options. | `tests/test_stage06.py` (`test_cli_end_to_end`) | Covers the change. 20/20 tests pass. | None. |

## Confirmation - 2026-12-21 - round 2

VERDICT: ALL CLEAR

### Judgement of post-response change

| Item | Change (short) | Judgement | Reason |
|---|---|---|---|
| Change after response (2026-12-21) | `run_miranda.sh:18-19, 32-34` calls `$MAMBA_ROOT_PREFIX/envs/mirna/bin/miranda` directly instead of `micromamba run -n mirna` inside parallel `xargs` workers | confirmed sound | `00_setup/lib.sh:13` exports `MAMBA_ROOT_PREFIX` (with `$HOME/mamba` fallback), `[ -x "$MIRANDA_BIN" ]` fails loudly if absent, `miranda` is a standalone compiled binary needing no conda activation hooks, and `set -o pipefail` plus exact arguments (`-sc $SC -en $EN -quiet ${MIRANDA_EXTRA:-}`) are preserved. `bash -n` passes on both shell scripts and 20/20 unit tests in `tests/test_stage06.py` pass. (Round-1 minor finding on `docs/INTERFACES.md:33` is also now resolved.) |

### New findings

None.

### Verification of "Effect on results"

Accurate. Stage 06 has no committed `results/` yet; the change runs the same `miranda` binary with the same options while avoiding `micromamba` lock contention across parallel workers.

## Change after response — 2026-12-21

| Change | Where | Why | Effect on results |
|---|---|---|---|
| miRanda is now called by its path in the `mirna` env (`$MAMBA_ROOT_PREFIX/envs/mirna/bin/miranda`, checked to exist) and no longer through `micromamba run -n mirna` | `run_miranda.sh` (the `RUN=` line and the worker command) | The first real run on the box failed: the parallel workers each started `micromamba run`, which contended for micromamba's process lock (`libmamba Could not set lock`, then a JSON parse error) and aborted the stage after the seed scan. | None on any produced result: the stage had produced no network before this change. Same binary, same arguments. |

## Confirmation - 2026-12-21 - round 1

VERDICT: ALL CLEAR

### Judgement of earlier findings

| # | Earlier finding (short) | Judgement | Reason |
|---|---|---|---|
| 1 | critical: untagged `$GRAC_WORK/06`; skip guards reuse provisional sites, miRanda hits, and null after `$ANNOT` switches to final | confirmed fixed | `06_miRNA_targets_network/run.sh:35-98, 114-129` keys `$GRAC_WORK/06/$KEY` on annotation tag + md5 prefixes of `mirnas.fa`, `utr3.fa`, and optional `utr5.fa`/`cds.fa`; keys scan outputs on `INCLUDE_6MER`, null dir on `NULL_N`, and miRanda hits on `sc`/`en`/hash of `MIRANDA_EXTRA`; clears prior `results/` outputs at start; guards null completion on atomic `mv` of `$NULLD/by_rule.tsv`; and writes full checksums/parameters to `results/inputs.tsv`. |
| 2 | major: miRanda hits joined by ≥ 6 nt overlap ignoring `mir_start`/`mir_end`; independent score/energy extrema | confirmed fixed | `06_miRNA_targets_network/build_network.py:66-107, 134-136, 140-144` retains `mir_start`/`mir_end`, requires seed coverage (`ms <= 2 and me >= 8`) and antiparallel nt-2 register match `abs((he - (2 - ms)) - site_nt2_pos(site_type, utr_end)) <= tol` (exact for 8mer/7mer-A1 `utr_end - 1` and 7mer-m8 `utr_end`), and selects a single coherent `(score, energy)` pair per site and per edge (`better()`). Verified by unit tests (`test_register_join`, `test_edges`, `test_cli_end_to_end`). |
| 3 | minor: `parse_miranda.py` does not normalise target IDs like scanner | confirmed fixed | `06_miRNA_targets_network/parse_miranda.py:33` normalises target IDs with `seedlib.gene_from_header(t[1])`; tested with `g1.t1`. |
| 4a | minor: whole-miRNA dinucleotide shuffle & with-replacement controls | decline accepted | Standard compromise for 7-nt seeds; all control sequences and seeds are preserved in `null_shuffled_seed_controls.tsv.gz` for downstream inspection. |
| 4b | minor: `n == 0` miRNAs give `p = 1.0`, `nan`, inconsistent `ALL` sums | confirmed fixed | `06_miRNA_targets_network/null_shuffled_seeds.py:241-265` emits `"NA"` for undefined stats and restricts every `ALL` column consistently to miRNAs with `n >= 1`. |
| 4c | minor: no evidence-only null | confirmed fixed | `06_miRNA_targets_network/null_shuffled_seeds.py:115, 170-172, 208-273` and `build_network.py:50-56, 220-237` compute per-rule targets/networks including `evidence_utr` and join them into `results/network_summary_by_rule.tsv` (verified to match `build_network.rule_summary` in `test_run_outputs`). |
| 5 | minor: IUPAC handling mismatch between scanner and null; `N` in seed could match separators | confirmed fixed | `06_miRNA_targets_network/seedlib.py:42-52, 123-134` converts all non-ACGT target bases to `N` for both scanner and null and raises `ValueError` on non-ACGT bases in miRNA nt 2–8; `UTRIndex` indexes positional 8-mer windows over `"N" + seq + "N"`. Verified by `test_iupac_and_duplicate_gene` and `test_random`. |
| 6 | minor: bare `micromamba`, orphaned background null, `null.log` hidden on failure, miRanda version unrecorded | confirmed fixed | `06_miRNA_targets_network/run.sh:18, 31-32, 74, 88-97, 125` and `run_miranda.sh:16` source `lib.sh`, call `wait_env mirna`, use `mrun`/`$MICROMAMBA`, trap `NULL_PID` on `EXIT`, print `$W/null.log` on wait failure, and record miRanda version in `results/inputs.tsv`. |

### New findings

| Severity | File & line | What is wrong | Concrete consequence | Suggested fix |
|---|---|---|---|---|
| minor | `06_miRNA_targets_network/run.sh:105` vs `docs/INTERFACES.md:33` | Stage 06 now writes `results/network_edges.tsv.gz` (with two extra columns `miranda_supported`, `utr3_length`), whereas `docs/INTERFACES.md:33` still lists `network_edges.tsv`. | Documentation drift only; stage 12 (the sole consumer) has not been written yet. | Update `docs/INTERFACES.md:33` to list `network_edges.tsv.gz` and the appended columns. |

### Verification of "Effect on results"

Accurate. Stage 06 has not been run yet; all 20 unit tests in `tests/test_stage06.py` pass locally, both shell scripts pass `bash -n`, and the Task B additions (streamed `sites.tsv.gz`, gzipped `network_edges.tsv.gz` with `miranda_supported`/`utr3_length`, and `network_summary_by_rule.tsv`) preserve the canonical edge rule while narrowing miRanda support to register-correct alignments.

## Response to audit — 2026-12-21

Every finding was first checked against the code. All were confirmed except where noted.

| # | Finding (short) | Disposition | What was changed (file) | Why |
|---|---|---|---|---|
| 1 | critical: untagged `$GRAC_WORK/06`; skip guards reuse provisional sites, miRanda hits and null after `$ANNOT` switches to final | fixed | `run.sh`: bulk dir is now `$GRAC_WORK/06/<KEY>/`, with `KEY` = annotation tag (basename of `readlink -f $ANNOT`) + md5 prefixes of `mirnas.fa`, `utr3.fa` and, if scanned, `utr5.fa`/`cds.fa`. Every skip guard (scan, null, miRanda) checks files inside that dir only. The scan file name carries `INCLUDE_6MER`, the null dir carries `NULL_N`, and the miRanda hits file name carries `sc`/`en`/a hash of `MIRANDA_EXTRA`. The null is now written to the keyed dir and copied to `results/`, so it is no longer guarded on `results/`. `results/` outputs of earlier runs are deleted at the start. New `results/inputs.tsv` records the annotation path and tag, full md5s, work dir, miRanda version and parameters, and `NULL_N`. `run_miranda.sh`: comment on why its guard is now safe. Tested end to end with stubs: a re-run with the same inputs reuses everything; switching `current` to another annotation creates a new key and rescans. | Confirmed. The plan runs stage 06 on the provisional and then the final annotation, and the miRNA set may be regenerated. Intermediates must be reusable only for byte-identical inputs. |
| 2 | major: miRanda hits joined to seed sites by ≥ 6 nt UTR overlap, ignoring `mir_start`/`mir_end`; score and energy are independent extrema | fixed | `build_network.py`: `load_miranda` keeps `mir_start`/`mir_end`. A hit supports a site only if (a) it covers miRNA nt 2–8 (`mir_start ≤ 2`, `mir_end ≥ 8`), and (b) the UTR position it pairs with miRNA nt 2, `utr_end − (2 − mir_start)` (antiparallel; miRanda numbers the miRNA from its 5′ end), is within `--register-tol` (default 1, env `REGISTER_TOL`) of the site's nt-2 position (`utr_end − 1` for 8mer/7mer-A1, `utr_end` for 7mer-m8). The 1 nt slack only absorbs a coordinate-convention or single-gap difference. Each site keeps its single best supporting hit (max score, then min energy), and each edge the best over its sites, so `best_miranda_score`/`best_energy` are one alignment. `--min-overlap` was removed. Unit tests (`tests/test_stage06.py`: `test_register_join`, `test_edges`, `test_cli_end_to_end`) cover in-register hits, nt-1-paired hits, the tolerance, out-of-register hits, 3′-half-only hits, hits not reaching nt 8 and the coherent score/energy pair. | Confirmed. The intent is that miRanda "supports" a canonical site only when its alignment actually pairs the seed with that site. The overlap rule would also count 3′-tail alignments. |
| 3 | minor: `parse_miranda.py` does not normalise target ids like the scanner | fixed | `parse_miranda.py`: `gene_id = seedlib.gene_from_header(t[1])`. Tested with a `g1.t1` header. | Cheap, and it removes a silent 0-support failure mode if `utr3.fa` ever carries transcript suffixes. |
| 4a | minor: whole-miRNA dinucleotide shuffle does not preserve seed-specific composition; controls drawn with replacement | declined | none | This is a standard and documented compromise for 7-nt seeds. `null_shuffled_seed_controls.tsv.gz` keeps every control seed, so composition can be checked downstream. Changing the null design is a method decision, not a bug. |
| 4b | minor: `n == 0` miRNAs give `p = 1.0`, `nan` strings and inconsistent `ALL` sums | fixed | `null_shuffled_seeds.py`: `NA` for undefined means, sds, p and ratios. The `ALL` row sums every column only over miRNAs with ≥ 1 control. Test asserts no `nan` in the output. | Confirmed. It only bites when every shuffle hits a real seed, which is rare, but the output should be consistent. |
| 4c | minor: no evidence-only null | fixed | `null_shuffled_seeds.py` now computes, per control, targets under each edge rule, including `evidence_utr` (≥ 1 site on an evidence 3′UTR). It writes them in the per-miRNA table, the controls table and a new network-level `--out-rules` table. `build_network.py --null-rules` joins it into `results/network_summary_by_rule.tsv`. | Needed anyway for choosing the edge rule (task B). It costs one pass. |
| 5 | minor: IUPAC bases handled differently by scanner and null; `N` in a seed could match separators | fixed | `seedlib.py`: `load_targets` turns every non-ACGT base into `N` (`target_dna`), shared by scanner and null. `site_keys` raises on a non-ACGT base in miRNA nt 2–8. The null index was rewritten (positional 8-mer windows) and treats all non-ACGT flanks as `N`. Tested. | Confirmed by reading. No effect on the real curated set (all 830 seeds are ACGT), but it guarantees scanner = null. |
| 6 | minor: bare `micromamba`, orphaned background null, `null.log` not shown on failure, miRanda version not recorded | fixed | `run.sh` sources `00_setup/lib.sh`, calls `wait_env mirna` and uses `mrun`. `run_miranda.sh` uses `$MICROMAMBA`. An EXIT trap kills the background null. On null failure its log is printed and the run dies. The null is waited for before the network, because the network now joins its output. The miRanda version (from `micromamba list`) goes into `results/inputs.tsv`. | Robustness and provenance. Cheap. |

Also changed (task B, not an audit finding): `network_edges.tsv` is now written gzipped as `results/network_edges.tsv.gz` (the network may reach tens of MB). Two columns were appended: `miranda_supported` (0/1) and `utr3_length`. `results/network_summary_by_rule.tsv` gives edges, miRNAs and genes for the rules all-canonical (default), 8mer, ≥ 2 sites, miRanda-supported and evidence-UTR, next to the shuffled-seed null's expectation and real/null ratios. The default edge rule is unchanged. Annotated sites are now streamed to `sites.tsv.gz` rather than held in memory. On a synthetic 20 Mb UTR set × 830 real miRNAs: 1.76 M edges, network step 20 s / 1.3 GB, null (10 controls) 9 s / 0.23 GB, and the real counts per rule from the null agree with `build_network.py`'s.

**Effect on results.** None on existing results: stage 06 has not been run yet. When it runs, fix 2 makes miRanda support strictly narrower than the overlap rule would have been. Only register-correct seed pairings count, so `n_sites_miranda`, `best_miranda_score`/`best_energy` and the `miranda_supported` rule will be smaller than under the old code. The default network (edge set and site counts) does not depend on miRanda and is unaffected by any of these fixes, apart from the IUPAC normalisation, which matters only if `utr3.fa` contains non-ACGTN codes. Fix 1 guarantees that the provisional and final runs each use their own sites, hits and null.

## First audit — 2026-12-21

## Verdict

The core canonical seed-site logic in `seedlib.py` and `scan_seed_sites.py` is biologically and algorithmically exact (reverse-complement, `m8`/`A1` offsets, 1-based inclusive coordinates, sense-strand-only scanning, no cross-gene sites across `'N'` separators, and exact mutual exclusivity among `8mer`/`7mer-m8`/`7mer-A1`/`6mer`), and all 18 stdlib unit tests pass. However, stage 06 has **one critical bug** and **one major bug** that must be fixed before running on provisional and final annotations: `run.sh` stores intermediate outputs in an untagged `$GRAC_WORK/06/` and skips `scan_seed_sites.py`, `run_miranda.sh`, and `null_shuffled_seeds.py` whenever prior outputs exist, so re-running stage 06 after switching `$ANNOT` from `provisional` to `final` will silently build the "final" network from stale **provisional** seed sites and miRanda hits; and `build_network.py` joins miRanda hits to seed sites purely by ≥ 6 nt UTR overlap while discarding `mir_start`/`mir_end` (with `-strict` off), allowing 3′-tail or out-of-register miRanda alignments to count as support for a canonical seed site.

## Findings

| Severity | File & line | What is wrong | Concrete consequence | Suggested fix |
|---|---|---|---|---|
| critical | `06_miRNA_targets_network/run.sh:20, 37, 43, 53` | Bulk directory is untagged (`W=$GRAC_WORK/06`), and skip guards check `$W/sites_raw.tsv.gz` (line 37), `$RES/null_shuffled_seed_counts.tsv` (line 43), and `$W/miranda_hits.tsv.gz` (`run_miranda.sh:18`) without checking which annotation (`provisional` vs `final`) produced them. | When `$ANNOT` switches from `provisional` to `final` (per `docs/WORK_PLAN.md:99`), re-running `06_miRNA_targets_network/run.sh` silently skips scanning, miRanda, and the null — rebuilding `results/network_edges.tsv` and `results/sites.tsv.gz` from **provisional** sites/hits while writing `final`'s `utr3.fa` totals into `network_summary.tsv` and logging `final` in `run.log`. | Tag the working directory by annotation (`TAG=$(basename "$(readlink -f "$ANNOT")"); W=$GRAC_WORK/06/$TAG`), record `results/annotation_tag.txt`, and recompute `$RES/null_shuffled_seed_counts.tsv` whenever `OLDTAG != "$TAG"` (or keep null outputs under `$W` before copying to `$RES`). |
| major | `06_miRNA_targets_network/build_network.py:48-49, 53-62`, `06_miRNA_targets_network/run_miranda.sh:9, 28` | `parse_miranda.py` extracts `mir_start` and `mir_end`, but `build_network.py:48-49` discards them, joining any miRanda hit (run with `-strict` off) whose 20–25 nt UTR span overlaps the 7–8 nt seed site by ≥ 6 nt (`--min-overlap 6`). | A miRanda alignment that pairs only the miRNA's 3′ tail (e.g. miRNA nt 10–22) or pairs out of register over the seed-site coordinates is accepted as miRanda support for that canonical seed site. Additionally, `best_score` and `best_energy` are optimized independently across hits (lines 60-61, 90-91), so an edge's `best_miranda_score` and `best_energy` can come from two different alignments. | Retain `mir_start`/`mir_end` in `load_miranda()` and require the miRanda hit to cover the seed region (`mir_start <= 2` and `utr_end` aligned near `site["utr_end"]`, e.g. within 2–3 nt); optionally report `(score, energy)` from the same top hit or document explicitly that they are independent extrema. |
| minor | `06_miRNA_targets_network/parse_miranda.py:26` | Uses raw `t[1]` as `gene_id` without applying `seedlib.gene_from_header(t[1])`, unlike `scan_seed_sites.py` (`seedlib.load_targets`). | Matches `docs/INTERFACES.md:53` when `utr3.fa` uses `>gene_id`, but if `utr3.fa` headers ever carry `.t1` transcript suffixes, `scan_seed_sites.py` strips `.t1` while `parse_miranda.py` keeps it, silently yielding 0 miRanda-supported edges. | Apply `seedlib.gene_from_header(t[1])` in `parse_miranda.py` so both scripts normalize target IDs identically. |
| minor | `06_miRNA_targets_network/null_shuffled_seeds.py:86-101, 145-177` | (a) Full-length (~22 nt) dinucleotide shuffling preserves whole-miRNA dinucleotides and nt 1 / last base, not the dinucleotide/CpG composition specifically within the 7-nt seed (nt 2–8), and draws controls with replacement; (b) when `n == 0` (all shuffles rejected), `p_t` returns `1.0` instead of `NA`, `round(float("nan"), 3)` prints `nan` while other columns use `NA`, and the `ALL` row's per-type counts (`r[2..4]`) include `n == 0` miRNAs while `tot_real_s` excludes them; (c) `run.sh:44` runs the null only with `--utr3-source all` (including inferred 500 bp windows), never writing an `evidence`-only null. | Control seeds can drift slightly in seed CpG/GC% if seed and 3′-tail composition differ (standard compromise for 7-nt seeds, worth verifying in `null_shuffled_seed_controls.tsv.gz`); rare `n == 0` miRNAs create inconsistent `ALL` sums and mixed `nan`/`NA` strings; stage 12 cannot directly compare an evidence-only network without re-running `null_shuffled_seeds.py --utr3-source evidence`. | Use consistent `"NA"` formatting and skip `n == 0` miRNAs consistently in `ALL` sums; optionally check seed CpG/GC balance and run `--utr3-source evidence` alongside `all`. |
| minor | `06_miRNA_targets_network/null_shuffled_seeds.py:124-125`, `06_miRNA_targets_network/seedlib.py:42-47` | `UTRIndex.site_counts` loops flanks only over `"ACGTN"`, whereas `scan_seed_sites.py` matches non-ACGTN IUPAC bases (e.g. `R`/`Y`) as non-`m8`/non-`A` flanks; and `seedlib.site_keys` does not reject miRNAs containing `N` in nt 2–8 (which would match `'N'` separators in `build_concat`). | If `utr3.fa` contains IUPAC ambiguity codes other than `N`, `UTRIndex` silently undercounts `7mer-m8`/`7mer-A1` relative to `scan_seed_sites.py`; an `N` inside a miRNA seed could match across gene boundaries. | Normalize non-`ACGT` UTR bases to `N` in both scripts (or reject/check non-ACGT bases in miRNA seeds). |
| minor | `06_miRNA_targets_network/run.sh:25, 43-48, 66`, `06_miRNA_targets_network/run_miranda.sh:16, 27-29` | Calls bare `micromamba` without sourcing `00_setup/lib.sh` (or `wait_env mirna`); if step 3 or 4 fails, the background `null_shuffled_seeds.py` job is orphaned; if `null_shuffled_seeds.py` fails, `wait "$NULL_PID"` exits before `cat "$W/null.log"`; no `miranda` version logged to `results/`. | Potential `micromamba: command not found` in non-interactive shells; hidden `null.log` error output on failure; tool version not recorded in `results/`. | Source `00_setup/lib.sh`, trap background `NULL_PID`, print `$W/null.log` on wait failure too, and record `miranda -v` into `results/`. |

## Checked and found correct

- `seedlib.py` canonical seed definitions match Bartel (2009) / TargetScan exactly: `core = revcomp(m[1:7])` (nt 2–7), `m8 = revcomp(m[7])` (5′ of core), `A1 = 'A'` (3′ of core); `8mer = m8+core+A`, `7mer-m8 = m8+core`, `7mer-A1 = core+A`, `6mer = core`; each `core` occurrence yields one mutually exclusive classification (no double-counting of an 8mer as a 7mer).
- `scan_seed_sites.py` scans only the given sense strand, isolates genes with `'N'` separators, handles empty target sequences cleanly, and converts 0-based half-open `(s, e)` to exact 1-based inclusive `(utr_pos, utr_end)`.
- `null_shuffled_seeds.py`'s Altschul–Erickson `dinuc_shuffle` samples `last_edge[v]` from the multiset `edges[v]` (which by the BEST theorem yields exact uniform sampling over distinct Eulerian sequences), excludes all curated real seeds (`real_seeds`), uses order-independent per-miRNA RNG seeding (`f"{base_seed}:{mid}"`), and its `UTRIndex` matches `scan_seed_sites.py` identically on `ACGTN` sequences (verified by the 18 passing unit tests).
- `build_network.py` builds one edge per `(mirna, gene_id)` with ≥ 1 canonical 3′UTR site (excluding 6mers from edges), separates 5′UTR/CDS sites into separate tables, writes outputs atomically via `.tmp` + `os.replace`, and preserves all required columns of `docs/INTERFACES.md:33-34`.
- `run_miranda.sh` uses `set -o pipefail` so `miranda` failures are not masked by `{ grep -a '^>[^>]' || [ $? -eq 1 ]; }`, and writes `$OUT` atomically.

## Could not assess

- Actual miRanda 3.3a runtime, hit rates, and output edge cases on the real curated miRNAs and stage 02 `utr3.fa` (miRanda and stage 02/05 outputs are not present locally).
