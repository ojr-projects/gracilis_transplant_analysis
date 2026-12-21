# 10_MeDIP_counts

MeDIP read counts per gene and per element type (promoter, exon, intron, gene body).

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). **Status: scripts written and tested on synthetic data, not yet run on real data.**

## How to run

```bash
THREADS=40 bash 10_MeDIP_counts/run.sh            # env: map (subread, samtools, python+pandas)
RUN_MAP="" bash 10_MeDIP_counts/tests/test_counts.sh /tmp/medip_counts_test   # tools on PATH
```

Inputs: `$GRAC_WORK/08/bam/{library}.bam` for every MeDIP library in the sample sheet (4 IP + input), `$GRAC_WORK/08/fragment_length.tsv` (columns read by header name: `library`, `extend_used` = the single length stage 08 extended its bigWigs to; a missing file, column, library or non-positive value stops the run), and `$ANNOT/features/elements.saf`.

**Variants** (`VARIANTS`, default `primary dupkept`): `primary` = with `--ignoreDup` (outputs in `results/`, unchanged); `dupkept` = identical but duplicates kept (`results/dupkept/medip_counts_{element}.tsv` + its assignment summary), a sensitivity check because 63-71% of IP reads are flagged duplicates. Both come from one `run.sh` invocation.

**Stale-output guard**: each featureCounts output in `$GRAC_WORK/10/<tag>/{fc,fc_dupkept}/` has a `.params` sidecar (variant, annotation tag, SAF md5, BAM size/mtime, extension); it is recomputed whenever any of these differs or the `.summary` is missing, so counts made with another extension, SAF, annotation or BAM are never reused.

## Method

`featureCounts -F SAF -s 0 -O -Q 10 --primary --ignoreDup --readExtension3 (fragment length − read length)` runs once per library, all libraries in parallel. The meta-features are `gene_id|element`. Read length is `avg_spot_len` from the sheet (49); `READ_LEN` overrides it. Extending reads to the fragment length makes the counts match the coverage tracks used in stage 09. A library without a fragment length is an error.

`-O` is used without `--fraction`, so a read that overlaps several meta-features counts once in each:
- the promoter of one gene and an exon of a neighbour;
- the exon and intron of the same gene;
- the gene body as well.

The element tables therefore overlap and do not sum to the library total. Within one meta-feature, such as several exons of one gene, a read counts once.

## Outputs (`results/`)

- `medip_counts_{promoter,exon,intron,genebody}.tsv`: `gene_id` plus one integer column per MeDIP library, input included. A gene appears only if it has that element in the SAF; intronless genes are absent from the intron table.
- `medip_counts_assignment_summary.tsv`: the featureCounts status counts per library, plus `Assigned_fraction`.
- `featurecounts_settings.tsv`: the read length, fragment length, extension and duplicate handling used for each library and variant (written after the counts).
- `featurecounts_version.txt`, `annotation_tag.txt`.
- Raw featureCounts output is kept at `$GRAC_WORK/10/<annotation tag>/fc/`.

## Tests

`tests/test_counts.sh` builds a tiny BAM. The reads cover: a dropped MAPQ 5 read, a duplicate and a secondary alignment; 3' extension on both strands; and a promoter of one gene overlapping the exons and intron of another. It checks every count, plus: a library missing from `fragment_length.tsv` is an error; the duplicates-kept tables count the duplicate; a changed `extend_used` without `FORCE` recomputes the counts; unchanged inputs are reused. Result: PASS (featureCounts 2.x from bioconda).
