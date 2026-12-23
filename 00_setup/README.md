# 00_setup

Box bootstrap, tool environments, genome and read download, trimming. Holds `sample_sheet.tsv`, the single source of library labels.

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). Status: run on the box (2026-12-21); outputs are in `results/`. Audit status is in `CODE_AUDIT.md`.

## Scripts (run from the repo clone on the box, in tmux)

| Script | What it does |
|---|---|
| `lib.sh` | Sourced by every stage script: `GRAC_*` and `ANNOT` defaults from docs/INTERFACES.md, `mrun <env>`, `use_env <env>` (env bin first on PATH; requires the env's `.ready`), `wait_env <env>` (waits for bootstrap's `.ready` marker), `sheet_rows <assay> <cols>` (sample-sheet columns by name). |
| `bootstrap.sh` | apt basics, nofile limits, Docker + background `docker pull teambraker/braker3:latest`, micromamba (`~/bin`, root `~/mamba`), all `envs/*.yml` created in parallel (serial retry on failure), lock files to `envs/lock/` (temp + rename, written before `.ready`), versions to `envs/lock/versions.txt`. `SKIP_DOCKER=1` to skip Docker. |
| `braker_digest.sh` | Records the pulled BRAKER3 image digest (`braker3_image ...` line) in `envs/lock/versions.txt`. Never pulls; re-run once the background pull has finished. |
| `download.sh [genome RNA miRNA MeDIP]` | Genome from NCBI (MD5 against NCBI `md5checksums.txt` and `gzip -t` before use; headers cut to the accession, faidx). If `genome.sm.fa` is absent and `genome.fa` is >= 10% lower case (GenBank: ~38%), `genome.sm.fa` becomes a symlink to `genome.fa` and `results/mask_summary.txt` records it; otherwise run `mask.sh`. Reads from the sheet's `fastq_urls`, `JOBS=8` parallel, resumable, MD5-checked against `fastq_md5` (a complete leftover `.part` is accepted without re-download). miRNA: `_1` only. Files with a `.md5ok/` marker or a `<file>.ok` marker are skipped. |
| `trim.sh [RNA miRNA MeDIP]` | RNA: fastp paired, light (`--detect_adapter_for_pe -l 30`). MeDIP: fastp SE (`-l 25`). miRNA read 1: `mirna_adapter_check.py` on 200k reads/library, then cutadapt `-a $MIRNA_ADAPTER --nextseq-trim 20 --trim-n -m 18 -M 30`. Default adapter TGGAATTCTCGGGTGCCAAGG; checked per library: if any library has 0 reads, or the adapter in < 5% of its reads while its reads are > 30 nt, miRNA trimming stops and the libraries are listed (override `MIRNA_ADAPTER=...` or `MIRNA_FORCE=1`; a check runtime error is not overridable). Parallel invocations are safe (per-run job file, atomic summary). `results/trim_summary.tsv` has a `unit` column: RNA `reads_in`/`reads_out` count both mates (2 x pairs). `THREADS` (default nproc), `PER_JOB` (8). |
| `mask.sh` | Red soft-masking -> `genome.sm.fa`. Skips if `genome.sm.fa` is non-empty. The GenBank genome is already soft-masked (~38% lower case), so on the box `genome.sm.fa` is a symlink to `genome.fa` (made by hand on the box; `download.sh` now does it) and this is not run. |

Audit: `CODE_AUDIT.md` (external audit and the response to it, 2026-12-21). The download and trimming on the box ran with the pre-audit scripts; the fixes change robustness and reporting only, no trimming parameter.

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
