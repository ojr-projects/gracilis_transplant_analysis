# 10_MeDIP_counts

MeDIP read counts per gene and per element type (promoter, exon, intron, gene body).

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). **Status: run on the final annotation (2026-12-21; re-run 2026-12-22 on the final annotation with the rescued provisional genes; see Run record). Audit status is in `CODE_AUDIT.md`.**

## How to run

```bash
THREADS=40 bash 10_MeDIP_counts/run.sh            # env: map (subread, samtools, python+pandas)
RUN_MAP="" bash 10_MeDIP_counts/tests/test_counts.sh /tmp/medip_counts_test   # tools on PATH
RUN_MAP="" bash 10_MeDIP_counts/tests/test_input_bins.sh /tmp/medip_input_bins_test
```

Inputs: `$GRAC_WORK/08/bam/{library}.bam` for every MeDIP library in the sample sheet (4 IP + input), `$GRAC_WORK/08/fragment_length.tsv` (columns read by header name: `library`, `extend_used` = the single length stage 08 extended its bigWigs to; a missing file, column, library or non-positive value stops the run), and `$ANNOT/features/elements.saf`.

**Variants** (`VARIANTS`, default `primary dupkept`): `primary` = with `--ignoreDup` (outputs in `results/`, unchanged); `dupkept` = identical but duplicates kept (`results/dupkept/medip_counts_{element}.tsv` + its assignment summary), a sensitivity check because 63-71% of IP reads are flagged duplicates. Both come from one `run.sh` invocation.

**Variants not run.** If `VARIANTS` leaves out a variant, its earlier outputs are kept only if their `annotation_tag.txt` equals the current tag; otherwise they are deleted (so e.g. `VARIANTS=primary` after an annotation switch cannot leave stale `results/dupkept/` tables for stage 11). Only the variants run get a new `annotation_tag.txt`.

**Stale-output guard**: each featureCounts output in `$GRAC_WORK/10/<tag>/{fc,fc_dupkept}/` has a `.params` sidecar (variant, annotation tag, SAF md5, BAM size/mtime, extension); it is recomputed whenever any of these differs or the `.summary` is missing, so counts made with another extension, SAF, annotation or BAM are never reused.

## Method

`featureCounts -F SAF -s 0 -O -Q 10 --primary --ignoreDup --readExtension3 (fragment length − read length)` runs once per library, all libraries in parallel. The meta-features are `gene_id|element`. Read length is `avg_spot_len` from the sheet (49); `READ_LEN` overrides it. Extending reads to the fragment length makes the counts match the coverage tracks used in stage 09. A library without a fragment length is an error.

`-O` is used without `--fraction`, so a read that overlaps several meta-features counts once in each:
- the promoter of one gene and an exon of a neighbour;
- the exon and intron of the same gene;
- the gene body as well.

The element tables therefore overlap and do not sum to the library total. Within one meta-feature, such as several exons of one gene, a read counts once.

## Input region flags (added 2026-12-21 at the PI's request)

**What.** The gDNA input library (the MeDIP row with `group` = `Input`; at most one) is counted in fixed genomic bins (`INPUT_BIN`, default 10 kb, from the BAM header; the last bin of each scaffold is the partial remainder) with `featureCounts -F SAF -s 0 -Q 10 --primary --read2pos 5` (+ `--ignoreDup` in the primary variant), i.e. each read once, at its 5' base, same MAPQ and duplicate handling as the counts of that variant. `input_bins.py` then flags anomalous bins and the features that lie in them.

**Why.** Collapsed repeats and copy-number differences inflate read counts in every library, IP and input alike; unmappable sequence gives near-zero counts. Features in such regions can produce spurious or unmeasurable IP/IP ratios. The flags let stage 11 report a sensitivity set with those features dropped.

**Not normalisation.** The input is never used to normalise per-gene counts: with ~3.5 M usable reads (~6 reads/kb) it is far too thin per gene, and a single input shared by all four IPs cancels from every IP/IP ratio anyway. The filter only removes artefact regions.

**Rules** (defaults; override with `INPUT_OPTS`, e.g. `INPUT_OPTS="--high-k 6"`):

| Item | Rule |
|---|---|
| rate | median of count/length over full-length bins with count > 0 (zero bins are mostly unmappable and would pull it down); `expected = rate × bin length`, so partial bins get a pro-rata expectation |
| unjudged | `expected < 20` reads (`--min-expected`): too short to call (e.g. scaffolds < ~3.3 kb at 6 reads/kb); never flagged |
| low | `count ≤ 0.1 × expected` (`--low-frac`) **and** Poisson P(X ≤ count \| expected) < 1e-6 (`--p`). At ~60 reads per 10 kb, an empty bin has P ≈ e^-60 |
| high | `ratio = count/expected > max(2, median + 5 × MAD×1.4826)` (`--high-min-fold`, `--high-k`; median and MAD of the ratio over judged, non-low bins) **and** Poisson P(X ≥ count \| expected) < 1e-6 |
| feature | SAF intervals of each `gene_id\|element` merged; flagged when `frac_high + frac_low ≥ 0.5` of its length (`--feature-min-frac`) |

If the sheet has no Input library the step is skipped with a note (old flag tables are removed). If fewer than 10 full-length bins have reads (only on tiny test genomes) `input_bins.py` writes no flag tables and warns. Bin counts are cached in `$GRAC_WORK/10/<tag>/{fc,fc_dupkept}/<input>.bins<size>.txt` with a `.params` sidecar, like the counts.

## Outputs (`results/`)

- `medip_counts_{promoter,exon,intron,genebody}.tsv`: `gene_id` plus one integer column per MeDIP library, input included. A gene appears only if it has that element in the SAF; intronless genes are absent from the intron table.
- `medip_counts_assignment_summary.tsv`: the featureCounts status counts per library, plus `Assigned_fraction`.
- `featurecounts_settings.tsv`: the read length, fragment length, extension and duplicate handling used for each library and variant (written after the counts).
- `featurecounts_version.txt`, `annotation_tag.txt`.
- `input_bins.tsv.gz`: `chr start end length count expected ratio flag` (`flag` ∈ ok, high, low, unjudged), per variant.
- `input_bins_summary.tsv`: bins and Mb per flag class, rate, thresholds used, flagged features per element.
- `input_region_flags.tsv`: `gene_id element length_bp frac_high frac_low flagged annotation_tag`, one row per SAF meta-feature. Same three files under `dupkept/` for that variant.
- Raw featureCounts output is kept at `$GRAC_WORK/10/<annotation tag>/fc/`.

**Labels (2026-12-21).** Count tables have one column per library ID and carry no group labels, so the close of the VM/MV label item (NCBI labels only; the `thesis` labelling removed from stages 09 and 11) changes nothing here; the sheet columns read are `library`, `avg_spot_len` and `group` (only to find the Input library); `medip_group_per_thesis` was never read here.

## Run record

- 2026-12-21: run on the provisional annotation (24,817 genes), both variants.
- 2026-12-21: re-run on the final annotation (`final`, 27,176 genes) with `run_downstream.sh` from the repo root (`THREADS=10`, default `VARIANTS=primary dupkept`, default `INPUT_BIN` and `INPUT_OPTS`). featureCounts v2.1.1; read length 49, fragment length 200, `--readExtension3 151` (`results/featurecounts_settings.tsv`). `results/annotation_tag.txt` and `results/dupkept/annotation_tag.txt` = `final`.
- 2026-12-22: re-run on the final annotation with the 3,253 rescued provisional genes (30,429 genes; stage 02 README) with `run_downstream.sh` (`T10=16`), same settings. The BRAKER-only work directory was moved aside to `$GRAC_WORK/10/final_braker_only`. The numbers below are from this run.

## Results (final annotation)

- Features per table: 30,429 genes in the exon and gene-body tables, 30,217 promoters, 27,329 genes with an intron (BRAKER-only final: 27,176, 27,018 and 24,394).
- `Assigned_fraction` (`medip_counts_assignment_summary.tsv`, duplicates count as unassigned in the primary variant): 0.228–0.298 for the four IP libraries and 0.616 for the Input (BRAKER-only final: 0.206–0.268 and 0.557; provisional annotation: 0.221–0.288 and 0.565). Duplicates kept: 0.802–0.809 for the IPs and 0.684 for the Input.
- Input region flags (`input_bins_summary.tsv`, primary): 75 high bins (0.72 Mb) and 132 low bins (1.12 Mb) of 10 kb; 3,495,803 Input reads in bins, 5.8 reads/kb. The bins do not depend on the annotation. Flagged features: 87 promoters, 86 exon sets, 60 introns, 83 gene bodies. Duplicates kept: 143, 149, 102 and 134.

## Tests

`tests/test_counts.sh` builds a tiny BAM. The reads cover: a dropped MAPQ 5 read, a duplicate and a secondary alignment; 3' extension on both strands; and a promoter of one gene overlapping the exons and intron of another. It checks every count, plus: a library missing from `fragment_length.tsv` is an error; the duplicates-kept tables count the duplicate; a changed `extend_used` without `FORCE` recomputes the counts; unchanged inputs are reused. Result: PASS (featureCounts 2.x from bioconda).

`tests/test_input_bins.sh` (1 kb bins on a 50 kb + 4.5 kb + 200 bp genome): a planted 400-read bin is `high`, a planted empty bin `low`, a 500 bp scaffold-end bin with pro-rata reads `ok`, the 200 bp scaffold `unjudged`; features in them are flagged, one with 500/3000 bp in the high bin is not; a 500-read duplicate stack is `high` only in `dupkept`; bin counts are reused when inputs are unchanged; `VARIANTS=primary` after an annotation switch removes the stale `dupkept/` tables (and keeps them when the tag is the same); no Input library → skipped with a note, counts still written. Result: PASS (featureCounts 2.1.1). Re-running `test_counts.sh` with the code before and after this change gives byte-identical `results/` (`diff -r`).
