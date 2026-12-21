#!/usr/bin/env bash
# Synthetic test for the stage-10 input region flags. Needs featureCounts, samtools and
# python3+pandas on PATH (or in the env given by RUN_MAP). Usage: tests/test_input_bins.sh [workdir]
#
# Genome: chr1 50 kb, chr2 4.5 kb (last bin a 500 bp partial), chr3 200 bp (too short to judge).
# INPUT_BIN=1000. Input reads: 55-65 per 1 kb bin (5' ends spread evenly), partial bin pro rata, except
#   chr1 bin 10 (9001-10000)  : 400 reads            -> high
#   chr1 bin 20 (19001-20000) : 0 reads              -> low
#   chr1 bin 40 (39001-40000) : +500 duplicate reads -> high only when duplicates are kept
#   chr3                      : 0 reads, expected ~12 -> unjudged, never flagged
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
W=${1:-${TMPDIR:-/tmp}/medip_input_bins_test}
rm -rf "$W"; mkdir -p "$W/repo/00_setup" "$W/work/08/bam" "$W/work/02/annotation/t1/features"
cp -r "$REPO/10_MeDIP_counts" "$W/repo/"
cp "$REPO/00_setup/lib.sh" "$W/repo/00_setup/"
rm -rf "$W/repo/10_MeDIP_counts/results"
SH=$W/repo/00_setup/sample_sheet.tsv
printf 'library\tassay\tgroup\tavg_spot_len\nMeDIP_A\tMeDIP\tVV\t49\nMeDIP_In\tMeDIP\tInput\t49\n' > "$SH"
ln -s t1 "$W/work/02/annotation/current"
S=$W/work/02/annotation/t1/features/elements.saf
{ printf 'GeneID\tChr\tStart\tEnd\tStrand\n'
  printf 'gHigh|exon\tchr1\t9101\t9400\t+\ngHigh|exon\tchr1\t9301\t9900\t+\n'   # overlapping: merged to 800 bp
  printf 'gLow|promoter\tchr1\t19101\t19900\t+\n'
  printf 'gOk|genebody\tchr1\t30001\t31000\t+\n'
  printf 'gEdge|genebody\tchr1\t9501\t12500\t+\n'     # 500/3000 bp in the high bin -> not flagged
  printf 'gHalf|intron\tchr1\t9501\t10500\t+\n'       # 500/1000 bp -> flagged (>= 0.5)
  printf 'gDup|exon\tchr1\t39001\t40000\t+\n'         # flagged only in dupkept
  printf 'gShort|exon\tchr3\t1\t200\t+\n'             # unjudged bin -> not flagged
  printf 'gTail|exon\tchr2\t4001\t4500\t+\n'          # judged partial bin, normal coverage
} > "$S"
FT=$W/work/08/fragment_length.tsv
printf 'library\textend_used\nMeDIP_A\t49\nMeDIP_In\t49\n' > "$FT"
Q=$(printf 'I%.0s' $(seq 49)); SQ=$(printf 'A%.0s' $(seq 49))
reads() {  # SAM body: uniform coverage plus the planted bins
  awk -v Q="$Q" -v SQ="$SQ" 'BEGIN { OFS = "\t"; id = 0
    split("chr1 chr2 chr3", cn, " "); split("50000 4500 200", cl, " ")
    for (c = 1; c <= 3; c++) {
      if (cn[c] == "chr3") continue
      for (b = 0; b * 1000 < cl[c]; b++) {
        n = 55 + (b * 7) % 11; len = cl[c] - b * 1000; if (len > 1000) len = 1000
        n = int(n * len / 1000)
        if (cn[c] == "chr1" && b == 9)  n = 400
        if (cn[c] == "chr1" && b == 19) n = 0
        for (j = 0; j < n; j++) {
          p = b * 1000 + 1 + int(j * (len - 49) / n)
          print "r" (++id), 0, cn[c], p, 30, "49M", "*", 0, 0, SQ, Q }
        if (cn[c] == "chr1" && b == 39)
          for (j = 0; j < 500; j++) print "d" (++id), 1024, cn[c], 39500, 30, "49M", "*", 0, 0, SQ, Q } } }'
}
for L in MeDIP_A MeDIP_In; do
  { printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:50000\n@SQ\tSN:chr2\tLN:4500\n@SQ\tSN:chr3\tLN:200\n'
    reads | sort -t$'\t' -k3,3 -k4,4n; } | samtools view -b -o "$W/work/08/bam/$L.bam" -
  samtools index "$W/work/08/bam/$L.bam"
done
RUNIT() { GRAC_REPO=$W/repo GRAC_WORK=$W/work THREADS=2 INPUT_BIN=1000 RUN_MAP="${RUN_MAP-}" "$@" \
            bash "$W/repo/10_MeDIP_counts/run.sh"; }
fail=0; R=$W/repo/10_MeDIP_counts/results
RUNIT env > "$W/run1.log" 2>&1 || { cat "$W/run1.log"; exit 1; }
bin() {  # variant-dir chr start -> flag
  zcat "$R/$1input_bins.tsv.gz" | awk -F'\t' -v c="$2" -v s="$3" '$1==c && $2==s {print $8}'; }
fl() {   # variant-dir gene element -> flagged
  awk -F'\t' -v g="$2" -v e="$3" '$1==g && $2==e {print $6}' "$R/$1input_region_flags.tsv"; }
want() { if [[ $1 != "$2" ]]; then echo "FAIL $3: got '$1' want '$2'"; fail=1; fi; }
for D in "" dupkept/; do
  want "$(bin "$D" chr1 9001)" high "${D}high bin"
  want "$(bin "$D" chr1 19001)" low "${D}empty bin"
  want "$(bin "$D" chr1 30001)" ok "${D}normal bin"
  want "$(bin "$D" chr2 4001)" ok "${D}partial bin (500 bp, ~30 reads)"
  want "$(bin "$D" chr3 1)" unjudged "${D}short scaffold"
  want "$(fl "$D" gHigh exon)" yes "${D}gHigh"; want "$(fl "$D" gLow promoter)" yes "${D}gLow"
  want "$(fl "$D" gHalf intron)" yes "${D}gHalf"; want "$(fl "$D" gEdge genebody)" no "${D}gEdge"
  want "$(fl "$D" gOk genebody)" no "${D}gOk"; want "$(fl "$D" gShort exon)" no "${D}gShort"
  want "$(fl "$D" gTail exon)" no "${D}gTail"
  want "$(awk -F'\t' '$1=="gHigh"{print $3}' "$R/${D}input_region_flags.tsv")" 800 "${D}gHigh merged length"
  want "$(awk -F'\t' 'NR>1{print $7}' "$R/${D}input_region_flags.tsv" | sort -u)" t1 "${D}tag column"
  # every bin other than the planted ones and chr3 is ok
  want "$(zcat "$R/${D}input_bins.tsv.gz" | awk -F'\t' 'NR>1 && $8!="ok"' | wc -l)" \
       "$([[ $D == "" ]] && echo 3 || echo 4)" "${D}number of non-ok bins"
done
want "$(bin "" chr1 39001)" ok "duplicate stack ignored in primary"
want "$(bin dupkept/ chr1 39001)" high "duplicate stack counted in dupkept"
want "$(fl "" gDup exon)" no "gDup primary"; want "$(fl dupkept/ gDup exon)" yes "gDup dupkept"
grep -qP '^bins_high\t1$' "$R/input_bins_summary.tsv" || { echo "FAIL: summary bins_high"; fail=1; }
# unchanged inputs: bin counts reused
RUNIT env > "$W/run2.log" 2>&1
want "$(grep -c 'input bin counts exist' "$W/run2.log")" 2 "bin counts reused"
# stale variant: switch annotation, run only primary -> old dupkept tables are removed
cp -r "$W/work/02/annotation/t1" "$W/work/02/annotation/t2"; ln -sfn t2 "$W/work/02/annotation/current"
RUNIT env VARIANTS=primary > "$W/run3.log" 2>&1
[[ -z $(ls "$R/dupkept" 2>/dev/null) ]] || { echo "FAIL: stale dupkept outputs survive: $(ls "$R/dupkept")"; fail=1; }
want "$(cat "$R/annotation_tag.txt")" t2 "primary tag"
# same annotation, primary only: dupkept outputs of that annotation are kept
RUNIT env > "$W/run4.log" 2>&1; RUNIT env VARIANTS=primary > "$W/run5.log" 2>&1
want "$(cat "$R/dupkept/annotation_tag.txt" 2>/dev/null)" t2 "same-tag dupkept kept"
# no Input library: skipped with a note, counts still produced, old flag tables removed
printf 'library\tassay\tgroup\tavg_spot_len\nMeDIP_A\tMeDIP\tVV\t49\n' > "$SH"
RUNIT env > "$W/run6.log" 2>&1 || { echo "FAIL: run without input failed"; cat "$W/run6.log"; fail=1; }
grep -q 'input region flags skipped' "$W/run6.log" || { echo "FAIL: no skip note"; fail=1; }
[[ ! -e $R/input_region_flags.tsv && ! -e $R/dupkept/input_bins.tsv.gz ]] || { echo "FAIL: flag tables left"; fail=1; }
[[ -s $R/medip_counts_exon.tsv ]] || { echo "FAIL: counts missing"; fail=1; }
[[ $fail == 0 ]] && echo "stage 10 input bins test: PASS" || { echo "stage 10 input bins test: FAIL"; exit 1; }
