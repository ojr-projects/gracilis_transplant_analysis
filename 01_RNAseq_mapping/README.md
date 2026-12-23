# 01_RNAseq_mapping

STAR two-pass mapping of the 12 RNA-seq libraries to the genome.

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). Status: run on the box (2026-12-21); outputs are in `results/`. Audit status is in `CODE_AUDIT.md`.

## Run
`bash 01_RNAseq_mapping/run.sh` after `00_setup/trim.sh RNA`. Env `map`. `THREADS` (default 64, leaving room for the miRNA/MeDIP tracks), `JOBS` (4 libraries at once, 16 threads each).

1. STAR index of `genome.fa`, no annotation, `--genomeSAindexNbases 13` -> `$GRAC_WORK/01/star_index`.
2. Pass 1 per library (`--outSAMtype None`), junctions only.
3. Pooled junctions: canonical motif, >= 3 unique reads in >= 2 libraries -> `$GRAC_WORK/01/sj_pass1.tab`.
4. Pass 2 per library with those junctions inserted (`--sjdbFileChrStartEnd`, `--sjdbOverhang 100`), unstranded, `--outSAMstrandField intronMotif` (XS for StringTie), `--outFilterIntronMotifs RemoveNoncanonicalUnannotated`, attributes `NH HI AS nM NM XS`, read group = library, unmapped not written -> `$GRAC_WORK/01/bam/{library}.bam(.bai)`.
5. `$GRAC_WORK/01/merged.bam(.bai)` (samtools merge).
6. `results/mapping_summary.tsv` (from Log.final.out; includes `unmapped_mismatches_pct`), `results/sj_pass1_count.txt`, `results/logs/`, `results/run_metadata.txt` (STAR/samtools versions, `THREADS`, `JOBS`, `SA_NBASES`, parameters).

Idempotent: finished steps are skipped; a library is done when its `.bam` and `.bai` both exist, pass 1 is skipped once `sj_pass1.tab` exists, and pooled junctions come only from the sample-sheet libraries (an empty list stops the run). Re-running after completion does no alignment work and only rewrites the summary, the copied logs and `run_metadata.txt` (Log.final.out is read from `results/logs/` if `$GRAC_WORK/01/star/` was cleaned).

STAR defaults kept deliberately: `--genomeChrBinNbits 18` and `--alignIntronMax 0` (see `CODE_AUDIT.md` response: 1,869 of 204,690 pass-1 junctions are > 20 kb, 12 > 300 kb). The box run used the pre-audit script; the audit fixes change robustness and reporting only, no STAR parameter.
