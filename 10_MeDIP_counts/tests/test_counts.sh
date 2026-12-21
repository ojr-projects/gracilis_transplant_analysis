#!/usr/bin/env bash
# Synthetic test for stage 10. Needs featureCounts, samtools and python3+pandas on PATH
# (or in the env given by RUN_MAP). Usage: tests/test_counts.sh [workdir]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
W=${1:-${TMPDIR:-/tmp}/medip_counts_test}
rm -rf "$W"; mkdir -p "$W/repo/00_setup" "$W/work/08/bam" "$W/work/02/annotation/t1/features"
cp -r "$REPO/10_MeDIP_counts" "$W/repo/"
rm -rf "$W/repo/10_MeDIP_counts/results"
# sample sheet: two MeDIP libraries, 49 bp reads
printf 'library\tassay\tgroup\tavg_spot_len\nMeDIP_A\tMeDIP\tVV\t49\nMeDIP_B\tMeDIP\tInput\t49\nRNA_X\tRNA\tVV\t198\n' \
  > "$W/repo/00_setup/sample_sheet.tsv"
ln -s t1 "$W/work/02/annotation/current"
# gene g1 (+): promoter 1001-2000, exons 2001-2200 and 2501-2700, intron 2201-2500, body 2001-2700.
# gene g2 (-): single exon 1501-1700, so its promoter (upstream = higher coordinates) is
# 1701-2700 and overlaps g1's promoter, exons and intron. g2 has no intron.
S=$W/work/02/annotation/t1/features/elements.saf
printf 'GeneID\tChr\tStart\tEnd\tStrand\n' > "$S"
printf 'g1|promoter\tchr1\t1001\t2000\t+\ng1|exon\tchr1\t2001\t2200\t+\ng1|exon\tchr1\t2501\t2700\t+\n' >> "$S"
printf 'g1|intron\tchr1\t2201\t2500\t+\ng1|genebody\tchr1\t2001\t2700\t+\n' >> "$S"
printf 'g2|promoter\tchr1\t1701\t2700\t-\ng2|exon\tchr1\t1501\t1700\t-\ng2|genebody\tchr1\t1501\t1700\t-\n' >> "$S"
printf 'library\tfraglen_est\textend_used\nMeDIP_A\t180\t200\n' > "$W/work/08/fragment_length.tsv"
Q=$(printf 'I%.0s' $(seq 49)); SQ=$(printf 'A%.0s' $(seq 49))
mk() {  # name flag pos mapq
  printf '%s\t%s\tchr1\t%s\t%s\t49M\t*\t0\t0\t%s\t%s\n' "$1" "$2" "$3" "$4" "$SQ" "$Q"
}
for L in MeDIP_A MeDIP_B; do
  { printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:10000\n'
    mk r1 0 1500 30      # g1 promoter + g2 exon (1500-1548; extended to 1699, still not g2 promoter)
    mk r2 0 2120 30      # g1 exon1 + g2 promoter (2120-2168); extended to 2319 -> also g1 intron
    mk r3 0 1600 5       # MAPQ 5 -> dropped
    mk r4 1024 1700 30   # duplicate -> dropped
    mk r5 256 1800 30    # secondary -> dropped
    mk r6 16 2600 30     # reverse, g1 exon2 + g2 promoter (2600-2648); 3' extension leftwards to 2449 -> g1 intron
  } | sort -t$'\t' -k4,4n | samtools view -b -o "$W/work/08/bam/$L.bam" -
  samtools index "$W/work/08/bam/$L.bam"
done
GRAC_REPO=$W/repo GRAC_WORK=$W/work THREADS=2 RUN_MAP="${RUN_MAP-}" bash "$W/repo/10_MeDIP_counts/run.sh"
R=$W/repo/10_MeDIP_counts/results
cat "$R"/medip_counts_*.tsv "$R/featurecounts_settings.tsv"
get() { awk -F'\t' -v g="$2" -v c="$3" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $1==g{print $h[c]}' "$R/medip_counts_$1.tsv"; }
fail=0
chk() { local got; got=$(get "$1" "$2" "$3"); if [[ $got != "$4" ]]; then echo "FAIL $1 $2 $3: got '$got' want $4"; fail=1; fi; }
# A: extended by 151 bp. -O: a read counts once per overlapping meta-feature
chk promoter g1 MeDIP_A 1; chk exon g1 MeDIP_A 2; chk intron g1 MeDIP_A 2; chk genebody g1 MeDIP_A 2
chk promoter g2 MeDIP_A 2; chk exon g2 MeDIP_A 1; chk genebody g2 MeDIP_A 1
# B: no fragment length -> not extended
chk promoter g1 MeDIP_B 1; chk exon g1 MeDIP_B 2; chk intron g1 MeDIP_B 0; chk genebody g1 MeDIP_B 2
chk promoter g2 MeDIP_B 2; chk exon g2 MeDIP_B 1
[[ $(get intron g2 MeDIP_A) == "" ]] || { echo "FAIL: g2 has no intron row expected"; fail=1; }
[[ $fail == 0 ]] && echo "stage 10 test: PASS" || { echo "stage 10 test: FAIL"; exit 1; }
