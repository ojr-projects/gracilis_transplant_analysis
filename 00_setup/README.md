# 00_setup

Box bootstrap, tool environments, genome and read download, trimming. Holds `sample_sheet.tsv`, the single source of library labels.

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). Status: scripts written, not yet run.

## Scripts (run from the repo clone on the box, in tmux)

| Script | What it does |
|---|---|
| `lib.sh` | Sourced by every stage script: `GRAC_*` defaults from docs/INTERFACES.md, `mrun <env>`, `use_env <env>` (env bin first on PATH), `wait_env <env>` (waits for bootstrap's `.ready` marker), `sheet_rows <assay> <cols>` (sample-sheet columns by name). |
| `bootstrap.sh` | apt basics, nofile limits, Docker + background `docker pull teambraker/braker3:latest`, micromamba (`~/bin`, root `~/mamba`), all `envs/*.yml` created in parallel (serial retry on failure), lock files to `envs/lock/`, versions to `envs/lock/versions.txt`. `SKIP_DOCKER=1` to skip Docker. |
| `download.sh [genome RNA miRNA MeDIP]` | Genome from NCBI (headers cut to the accession, faidx); reads from the sheet's `fastq_urls`, `JOBS=8` parallel, resumable, MD5-checked against `fastq_md5`. miRNA: `_1` only. Files with a `.md5ok/` marker or a `<file>.ok` marker are skipped. |
| `trim.sh [RNA miRNA MeDIP]` | RNA: fastp paired, light (`--detect_adapter_for_pe -l 30`). MeDIP: fastp SE (`-l 25`). miRNA read 1: `mirna_adapter_check.py` on 200k reads/library, then cutadapt `-a $MIRNA_ADAPTER --nextseq-trim 20 --trim-n -m 18 -M 30`. Default adapter TGGAATTCTCGGGTGCCAAGG; if it is in < 5% of reads while reads are > 30 nt, miRNA trimming stops (override `MIRNA_ADAPTER=...` or `MIRNA_FORCE=1`). `THREADS` (default nproc), `PER_JOB` (8). |
| `mask.sh` | Red soft-masking -> `genome.sm.fa`. Skips if `genome.sm.fa` exists. The GenBank genome is already soft-masked (~38% lower case), so on the box `genome.sm.fa` is a symlink to `genome.fa` and this is not run. |

Order: `bootstrap.sh` (download can run alongside) -> `trim.sh RNA` (unblocks 01) and `trim.sh miRNA MeDIP` in parallel.

## Environments (`envs/*.yml`, unpinned except STAR >= 2.7.11a)

| Env | Used by | Main tools |
|---|---|---|
| `map` | 00 trim/faidx, 01, 04 counts, 08, 10 | STAR, samtools, bcftools, fastp, bowtie2, subread, deepTools 4, bedtools, seqkit, pysam |
| `annot` | 00 mask, 02, 04 isoforms, 09 | Red, StringTie 3, TransDecoder, gffread, gffcompare, AGAT, gffutils, salmon, miniprot, python stack (pandas, scipy, pysam, pyBigWig, pyfaidx, matplotlib) |
| `busco` | 02 checks | BUSCO (own env: its dependencies clash with AGAT/TransDecoder) |
| `mirna` | 00 trim, 05, 06, 07 | miRDeep2, bowtie, miRanda, ViennaRNA, cutadapt, seqkit |
| `r` | 11 | R 4.4, DESeq2, apeglm, tximport, data.table, ggplot2 |

All five solved in a dry run on 2026-12-21 (STAR 2.7.11b, samtools 1.24, StringTie 3.0.3, miRDeep2 2.0.1.3, DESeq2 1.46).

## Outputs
`$GRAC_DATA/genome/genome.fa(.fai)`, `genome.sm.fa`; `$GRAC_DATA/reads/raw/`, `$GRAC_DATA/reads/trim/{library}_R1/_R2.fastq.gz`; reports in `$GRAC_WORK/00/trim_reports/`; committed: `results/trim_summary.tsv`, `results/mirna_adapter_check.{tsv,txt,top_kmers.tsv}`, `envs/lock/`.
