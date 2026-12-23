# 07_miRNA_counts

Per-library abundance of the curated miRNAs. Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md).

**Status: run on the real data (final annotation, 2026-12-22); outputs are in `results/`. Audit status is in `CODE_AUDIT.md`.**

## Run

```bash
bash 07_miRNA_counts/run.sh      # ~2-4 min, one process per library
```
Inputs:
- `05_miRNA_prediction/results/{mirnas.fa,precursors.fa,mature_precursor_map.tsv}`
- `$GRAC_DATA/reads/trim/{library}_R1.fastq.gz`, for every `miRNA` library in the sample sheet

The Python is standard library only.

## Counting route

This replaces miRDeep2 `quantifier.pl` with an exact lookup that uses the same tolerances. It is faster, deterministic and unit-tested, and it needs no bowtie run.

- **Keys.** Each curated arm on each precursor locus that carries it gets a set of keys: every precursor substring whose 5′ end is within ±2 nt of the arm start (`UP`) and whose 3′ end is within ±5 nt of the arm end (`DOWN`), with length ≥ 18. Every 1-mismatch variant of those substrings is also a key (`MISMATCHES=1`, quantifier's default).
- **Lookup.** Each library is collapsed to unique sequences and looked up. An exact hit beats a 1-mismatch hit. A sequence that points to more than one miRNA at its best level counts as `ambiguous` and is not counted.
- **Duplicate loci.** Stage 05 has already merged identical matures from several loci into one miRNA. Every locus feeds keys for that one ID, so each read is counted once.
- **Stricter than quantifier.** quantifier accepts any read inside [start−2, end+5]. This route also requires the 5′ end within ±2 nt, so seed-shifting fragments are not counted.

## Outputs (`results/`)

| File | Content |
|---|---|
| `mirna_counts.tsv` | `mirna` + one integer column per miRNA library, in sample-sheet order |
| `assignment_summary.tsv` | library, reads_in, reads_valid, assigned, assigned_exact, assigned_1mm, ambiguous, fraction_assigned |
| `unassigned_top.tsv` | most abundant unassigned sequences (QC: rRNA/tRNA fragments, missed miRNAs) |
| `inputs.tsv` | md5 of `mirnas.fa`, `precursors.fa`, `mature_precursor_map.tsv` and the sample sheet, number of miRNAs, parameters: which miRNA set these counts belong to |

The run always recomputes (no skip guard), so counts are never stale against a regenerated miRNA set. `mature_precursor_map.tsv` must cover exactly the miRNAs in `mirnas.fa` (hard error otherwise), and workers are forked explicitly so they inherit the lookup keys.

## Tests

`cd 07_miRNA_counts && python3 -m unittest discover -s tests -v`
