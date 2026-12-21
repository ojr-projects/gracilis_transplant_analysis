# 10_MeDIP_counts

MeDIP read counts per gene and per element type (promoter, exon, intron, gene body).

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). **Status: scripts written and tested on synthetic data, not yet run on real data.**

## How to run

```bash
THREADS=40 bash 10_MeDIP_counts/run.sh            # env: map (subread, samtools, python+pandas)
RUN_MAP="" bash 10_MeDIP_counts/tests/test_counts.sh /tmp/medip_counts_test   # tools on PATH
```

Inputs: `$GRAC_WORK/08/bam/{library}.bam` for every MeDIP library in the sample sheet (4 IP + input), `$GRAC_WORK/08/fragment_length.tsv` (header with `library`; the length is taken from `extend_used`, the single length stage 08 extended its bigWigs to, else the first column whose name contains `frag`), and `$ANNOT/features/elements.saf`.

## Method

`featureCounts -F SAF -s 0 -O -Q 10 --primary --ignoreDup --readExtension3 (fragment length − read length)` runs once per library, all libraries in parallel. The meta-features are `gene_id|element`. Read length is `avg_spot_len` from the sheet (49); `READ_LEN` overrides it. Extending reads to the fragment length makes the counts match the coverage tracks used in stage 09. A library with no fragment length is counted unextended, with a warning.

`-O` is used without `--fraction`, so a read that overlaps several meta-features counts once in each:
- the promoter of one gene and an exon of a neighbour;
- the exon and intron of the same gene;
- the gene body as well.

The element tables therefore overlap and do not sum to the library total. Within one meta-feature, such as several exons of one gene, a read counts once.

## Outputs (`results/`)

- `medip_counts_{promoter,exon,intron,genebody}.tsv`: `gene_id` plus one integer column per MeDIP library, input included. A gene appears only if it has that element in the SAF; intronless genes are absent from the intron table.
- `medip_counts_assignment_summary.tsv`: the featureCounts status counts per library, plus `Assigned_fraction`.
- `featurecounts_settings.tsv`: the read length, fragment length and extension used for each library.
- `featurecounts_version.txt`, `annotation_tag.txt`.
- Raw featureCounts output is kept at `$GRAC_WORK/10/<annotation tag>/fc/`.

## Tests

`tests/test_counts.sh` builds a tiny BAM. The reads cover: a dropped MAPQ 5 read, a duplicate and a secondary alignment; 3' extension on both strands; and a promoter of one gene overlapping the exons and intron of another. It checks every count. Result: PASS (featureCounts 2.x from bioconda).
