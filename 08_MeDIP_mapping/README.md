# 08_MeDIP_mapping

bowtie2 mapping of the 4 MeDIP libraries and the input control.

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). Status: scripts written, not yet run.

## run.sh
`bash 08_MeDIP_mapping/run.sh` after `00_setup/trim.sh MeDIP`. Env `map`. `THREADS` (default 40), `JOBS` (5), `BW_BINSIZE` (1), `FRAGLEN` (force extension).

1. `bowtie2-build` of `genome.fa` -> `$GRAC_WORK/08/bt2/genome`.
2. bowtie2 `--end-to-end` SE, `samtools view -q 10 -F 0x904`, sort, `samtools markdup` (marks only) -> `$GRAC_WORK/08/bam/{library}.bam(.bai)`.
3. `fraglen.py`: strand cross-correlation (pairs of plus/minus 5' ends, exact, sparse), phantom peak, NSC/RSC, per library -> `$GRAC_WORK/08/fragment_length.tsv`. One common extension length for all libraries: median of the IP libraries' `ok` estimates (fallback 200), column `extend_used`.
4. deepTools `bamCoverage --normalizeUsing CPM --extendReads <len> --samFlagExclude 1024 --minMappingQuality 10 --binSize 1` -> `$GRAC_WORK/08/bw/{library}.cpm.bw` (deepTools 4 dropped `--ignoreDuplicates`; the markdup flag is used instead).
5. `results/mapping_summary.tsv`, `results/fragment_length.tsv`, `results/cc/*.cc.tsv.gz` (curves).

## origin_genotype_check.sh (optional, for the VM/MV label question)
Run after 01 and 08. `THREADS` (48). Pooled allele-frequency comparison, since MeDIP libraries are pools, probably of the same individuals as the RNA libraries:
1. bcftools mpileup/call on the 12 RNA BAMs, per genome chunk -> biallelic SNPs, QUAL >= 30 (exonic, so intragenic where MeDIP piles up).
2. `genotype_check.py select`: every RNA library depth >= 8, pooled AF 0.05-0.95, library AF range >= 0.25.
3. Allelic depths of the 4 IP libraries + input at those sites (any depth).
4. `genotype_check.py score`: per stratum (all sites; summed IP depth >= 8; top 20,000 sites by summed IP depth), for each MeDIP library and, as calibration, each RNA library (leave-one-out pools, full and thinned to MeDIP depth): binomial log-likelihood, mean agreement and correlation against every RNA library, group pool (VV/VM/MV/MM) and origin pool (F/M); F-origin-allele fraction at origin-discriminating sites.
Outputs: `results/genotype_check.tsv`, `genotype_check_origin.tsv`, `genotype_check_verdict.txt` (best group per library with margins, sites/reads, calibration). VV and MM are the positive controls.
