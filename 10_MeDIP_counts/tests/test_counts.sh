#!/usr/bin/env bash
# Synthetic test for stage 10. Needs featureCounts, samtools and python3+pandas on PATH
# (or in the env given by RUN_MAP). Usage: tests/test_counts.sh [workdir]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
W=${1:-${TMPDIR:-/tmp}/medip_counts_test}
rm -rf "$W"; mkdir -p "$W/repo/00_setup" "$W/work/08/bam" "$W/work/02/annotation/t1/features"
cp -r "$REPO/10_MeDIP_counts" "$W/repo/"
cp "$REPO/00_setup/lib.sh" "$W/repo/00_setup/"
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
# real stage-08 header; columns read by name. B: extend_used 49 = read length -> no extension
H='library\tfraglen_est\tphantom_peak\tcc_frag\tcc_phantom\tcc_min\tnsc\trsc\treads\tflag\tpeak_z\tprom_z\tis_input\textend_source\textend_used'
FT=$W/work/08/fragment_length.tsv
printf "$H\nMeDIP_A\t180\t49\t.1\t.1\t.1\t1\t1\t9\tlow\t1\t1\tno\tfallback_no_ok_estimate\t200\n" > "$FT"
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
RUNIT() { GRAC_REPO=$W/repo GRAC_WORK=$W/work THREADS=2 RUN_MAP="${RUN_MAP-}" bash "$W/repo/10_MeDIP_counts/run.sh"; }
fail=0
# a library without a fragment length is an error, not a silent unextended count
if RUNIT > "$W/nofrag.log" 2>&1; then echo "FAIL: missing fragment length accepted"; fail=1; fi
grep -q 'no extend_used fragment length for MeDIP_B' "$W/nofrag.log" || { echo "FAIL: wrong error"; cat "$W/nofrag.log"; fail=1; }
printf "MeDIP_B\t0\t49\t.1\t.1\t.1\t1\t1\t9\tlow\t1\t1\tyes\tfallback_no_ok_estimate\t49\n" >> "$FT"
RUNIT
R=$W/repo/10_MeDIP_counts/results
D=dupkept
cat "$R"/medip_counts_*.tsv "$R/featurecounts_settings.tsv"
get() {   # element may carry a variant dir prefix, e.g. dupkept/promoter
  local f=$R/medip_counts_$1.tsv; [[ $1 == */* ]] && f=$R/${1%/*}/medip_counts_${1#*/}.tsv
  awk -F'\t' -v g="$2" -v c="$3" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $1==g{print $h[c]}' "$f"; }
chk() { local got; got=$(get "$1" "$2" "$3"); if [[ $got != "$4" ]]; then echo "FAIL $1 $2 $3: got '$got' want $4"; fail=1; fi; }
# A: extended by 151 bp. -O: a read counts once per overlapping meta-feature
chk promoter g1 MeDIP_A 1; chk exon g1 MeDIP_A 2; chk intron g1 MeDIP_A 2; chk genebody g1 MeDIP_A 2
chk promoter g2 MeDIP_A 2; chk exon g2 MeDIP_A 1; chk genebody g2 MeDIP_A 1
# B: no fragment length -> not extended
chk promoter g1 MeDIP_B 1; chk exon g1 MeDIP_B 2; chk intron g1 MeDIP_B 0; chk genebody g1 MeDIP_B 2
chk promoter g2 MeDIP_B 2; chk exon g2 MeDIP_B 1
[[ $(get intron g2 MeDIP_A) == "" ]] || { echo "FAIL: g2 has no intron row expected"; fail=1; }
# duplicates-kept variant: r4 (1700-1748, duplicate) now counts. A: extended to 1899 ->
#   g1 promoter, g2 promoter, g2 exon/genebody; B unextended: the same features
chk $D/promoter g1 MeDIP_A 2; chk $D/promoter g2 MeDIP_A 3; chk $D/exon g2 MeDIP_A 2; chk $D/exon g1 MeDIP_A 2
chk $D/promoter g1 MeDIP_B 2; chk $D/promoter g2 MeDIP_B 3; chk $D/exon g2 MeDIP_B 2
# re-run with another extension and no FORCE: counts must be recomputed, not reused
sed -i 's/\t200$/\t49/' "$FT"
RUNIT > "$W/rerun.log" 2>&1
chk intron g1 MeDIP_A 0; chk $D/intron g1 MeDIP_A 0
grep -qP 'MeDIP_A\tprimary\t49\t49\t0' "$R/featurecounts_settings.tsv" || { echo "FAIL: settings not updated"; fail=1; }
# re-run unchanged: reused
RUNIT > "$W/rerun2.log" 2>&1
[[ $(grep -c '\]: counts exist for the same inputs' "$W/rerun2.log") == 4 ]] || { echo "FAIL: unchanged inputs not reused"; fail=1; }
[[ $fail == 0 ]] && echo "stage 10 test: PASS" || { echo "stage 10 test: FAIL"; exit 1; }
