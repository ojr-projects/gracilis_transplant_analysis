#!/bin/bash
# DNA reads for the Rh depth check (05_rh_depth.py). Not part of the pipeline: it downloads public reads and
# maps them to the whole genome, so that reads compete between the two Rh copies. Run once, by hand.
#   WGS   SRR36865213  genome-sequencing reads of the assembly's own sample (SAMN54623215, isolate S729, Furnas);
#                      read 1 only, the first 13,000,000 reads (about 3.4x)
#   Input SRR8450109   MeDIP input control (all four groups mixed), all reads
# Needs bowtie2 and samtools:  micromamba create -n depth -c conda-forge -c bioconda bowtie2 samtools
# Usage: 05_rh_depth_map.sh <work dir>     then     RH_DEPTH_DIR=<work dir> python3 05_rh_depth.py
set -euo pipefail
W=$1; G=$(cd "$(dirname "$0")/../../.." && pwd)/handoff/genome/genome.fa
mkdir -p "$W" && cd "$W"
E=https://ftp.sra.ebi.ac.uk/vol1/fastq
curl -sS -C - -o input.fastq.gz $E/SRR845/009/SRR8450109/SRR8450109.fastq.gz     # md5 in 00_setup/sample_sheet.tsv
curl -sS $E/SRR368/013/SRR36865213/SRR36865213_1.fastq.gz | zcat 2>/dev/null | head -n 52000000 | gzip -1 > wgs.fastq.gz || true
bowtie2-build --threads 16 -q "$G" genome
for s in wgs input; do
  bowtie2 -p 20 --very-fast -x genome -U $s.fastq.gz 2> $s.bt2.log | samtools sort -@4 -m 500M -o $s.bam -
  samtools index $s.bam
done
