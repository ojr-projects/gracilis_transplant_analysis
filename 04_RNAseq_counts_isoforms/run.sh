#!/usr/bin/env bash
# Stage 04: per-gene fragment counts (featureCounts) and isoform details (salmon).
#
# Inputs : $GRAC_WORK/01/bam/{library}.bam, $ANNOT/{genes.gtf,transcripts.fa,tx2gene.tsv,gene_info.tsv},
#          $GRAC_DATA/genome/genome.fa, $GRAC_DATA/reads/trim/{library}_R{1,2}.fastq.gz
# Outputs: 04_RNAseq_counts_isoforms/results/{rna_counts.tsv, rna_counts.summary.tsv,
#          isoform_fractions.tsv, isoform_summary.tsv, salmon_mapping_rates.tsv, annotation_tag.txt}
#          Bulk: $GRAC_WORK/04/<annotation tag>/
#
# The committed results/ always describe the annotation $ANNOT points at. results/annotation_tag.txt
# is removed at the start and written only at the very end, once every output requested for that
# tag is complete; if the tag differs from the previous run (or is missing) all old outputs in
# results/ are deleted first, so stale provisional tables can never sit next to a 'final' tag.
# Bulk work is kept per tag (and per salmon decoy setting), so switching provisional -> final
# re-runs everything and switching back is instant.
#
# Env vars: GRAC_REPO GRAC_DATA GRAC_WORK ANNOT THREADS (default 48)
#           SALMON_DECOY=1 (0 = transcriptome-only index, much faster to build)
#           SALMON_JOBS=4 (concurrent salmon quant jobs; each gets THREADS/SALMON_JOBS threads)
#           SKIP_SALMON=1 to run featureCounts only.
set -euo pipefail
source "$(dirname "$0")/../00_setup/lib.sh"   # GRAC_REPO GRAC_DATA GRAC_WORK ANNOT SHEET, mrun, wait_env

THREADS=${THREADS:-48}
SALMON_DECOY=${SALMON_DECOY:-1}
SALMON_JOBS=${SALMON_JOBS:-4}
SKIP_SALMON=${SKIP_SALMON:-0}

STAGE=$GRAC_REPO/04_RNAseq_counts_isoforms
RES=$STAGE/results
TAG=$(basename "$(readlink -f "$ANNOT")")
W=$GRAC_WORK/04/$TAG
mkdir -p "$RES" "$W"/fc "$W"/logs

mm() { mrun "$@"; }

# Stale-output guard: outputs are only trusted if annotation_tag.txt names the current tag.
OUTS=(rna_counts.tsv rna_counts.summary.tsv isoform_fractions.tsv isoform_summary.tsv salmon_mapping_rates.tsv versions.txt)
OLDTAG=$(cat "$RES/annotation_tag.txt" 2>/dev/null || echo none)
rm -f "$RES/annotation_tag.txt"
if [ "$OLDTAG" != "$TAG" ]; then
  log "results/ were for '$OLDTAG', now '$TAG': removing old outputs"
  for f in "${OUTS[@]}"; do rm -f "$RES/$f" "$RES/$f.tmp"; done
fi

# RNA libraries in sample-sheet order (never hard-coded)
mapfile -t LIBS < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["assay"]=="RNA"{print $h["library"]}' "$SHEET")
[ "${#LIBS[@]}" -eq 12 ] || { echo "expected 12 RNA libraries, got ${#LIBS[@]}" >&2; exit 1; }
for f in "$ANNOT/genes.gtf" "$ANNOT/transcripts.fa" "$ANNOT/tx2gene.tsv"; do
  [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }
done
if [ "$SKIP_SALMON" != 1 ]; then   # fail before the (slow) index build, not after
  for l in "${LIBS[@]}"; do for r in 1 2; do
    [ -s "$GRAC_DATA/reads/trim/${l}_R$r.fastq.gz" ] || { echo "missing $GRAC_DATA/reads/trim/${l}_R$r.fastq.gz" >&2; exit 1; }
  done; done
fi
wait_env map; [ "$SKIP_SALMON" = 1 ] || wait_env annot
log "annotation tag: $TAG ($ANNOT); ${#LIBS[@]} RNA libraries; THREADS=$THREADS"

# ---------------------------------------------------------------- featureCounts
FC=$W/fc/rna.featureCounts.txt
if [ ! -s "$FC" ]; then
  BAMS=()
  for l in "${LIBS[@]}"; do
    b=$GRAC_WORK/01/bam/$l.bam; [ -s "$b" ] || { echo "missing $b" >&2; exit 1; }; BAMS+=("$b")
  done
  log "featureCounts"
  # -p --countReadPairs: count fragments; -s 0 unstranded; -C drop chimeric pairs;
  # --primary + default (no -M): only uniquely placed primary alignments; -B off so a pair
  # with one mate mapped still counts (STAR keeps few of these anyway).
  mm map featureCounts -T "$(( THREADS > 64 ? 64 : THREADS ))" -p --countReadPairs -s 0 -C --primary \
     -t exon -g gene_id -a "$ANNOT/genes.gtf" -o "$FC.tmp" "${BAMS[@]}" \
     > "$W/logs/featureCounts.log" 2>&1
  mv "$FC.tmp" "$FC"; mv "$FC.tmp.summary" "$FC.summary"
fi

# Rename BAM-path columns to library IDs and check they line up with the sheet order.
mm map python3 - "$FC" "$RES" "${LIBS[@]}" <<'PY'
import sys, os, pandas as pd
fc, res, libs = sys.argv[1], sys.argv[2], sys.argv[3:]
d = pd.read_csv(fc, sep="\t", comment="#")
cols = d.columns[6:]
got = [os.path.basename(c)[:-4] for c in cols]
assert got == libs, f"featureCounts column order {got} != sample sheet {libs}"
out = d[["Geneid"] + list(cols)]
out.columns = ["gene_id"] + libs
assert (out[libs] >= 0).all().all()
out.to_csv(os.path.join(res, "rna_counts.tsv.tmp"), sep="\t", index=False)
os.replace(os.path.join(res, "rna_counts.tsv.tmp"), os.path.join(res, "rna_counts.tsv"))
s = pd.read_csv(fc + ".summary", sep="\t")
sgot = [os.path.basename(c)[:-4] for c in s.columns[1:]]
assert sgot == libs, f"featureCounts summary column order {sgot} != sample sheet {libs}"
s.columns = ["status"] + libs
s = s[(s[libs] > 0).any(axis=1)]
tot = s[libs].sum()
s = pd.concat([s, pd.DataFrame([["fraction_assigned"] + list((s.loc[s.status == "Assigned", libs].sum() / tot).round(4))],
                               columns=s.columns)])
s.to_csv(os.path.join(res, "rna_counts.summary.tsv.tmp"), sep="\t", index=False)
os.replace(os.path.join(res, "rna_counts.summary.tsv.tmp"), os.path.join(res, "rna_counts.summary.tsv"))
print(s.to_string(index=False))
PY
log "rna_counts.tsv written"
mm map featureCounts -v 2>&1 | grep -m1 -i featurecounts | sed 's/^ *//' > "$RES/versions.txt" || true

finish() {   # the tag is written last, only when every requested output for $TAG exists
  for f in "$@"; do [ -s "$RES/$f" ] || { echo "expected output $RES/$f missing" >&2; exit 1; }; done
  echo "$TAG" > "$RES/annotation_tag.txt.tmp"; mv "$RES/annotation_tag.txt.tmp" "$RES/annotation_tag.txt"
}
if [ "$SKIP_SALMON" = 1 ]; then
  # isoform tables left from an earlier full run are valid only if the tag did not change;
  # on a tag change they were removed above
  finish rna_counts.tsv rna_counts.summary.tsv
  log "SKIP_SALMON=1: done ($TAG)"; exit 0
fi

# ---------------------------------------------------------------- salmon index
# index and quant are keyed on the decoy setting so a decoy-free index is never reused as a decoy one
IDX=$W/salmon/index_decoy$SALMON_DECOY
QD=$W/salmon/quant_decoy$SALMON_DECOY
mkdir -p "$QD"
if [ ! -s "$IDX/versionInfo.json" ]; then
  log "salmon index (decoy=$SALMON_DECOY)"
  rm -rf "$IDX" "$IDX.tmp"
  if [ "$SALMON_DECOY" = 1 ]; then
    grep '^>' "$GRAC_DATA/genome/genome.fa" | cut -c2- | cut -d' ' -f1 > "$W/salmon/decoys.txt"
    cat "$ANNOT/transcripts.fa" "$GRAC_DATA/genome/genome.fa" > "$W/salmon/gentrome.fa"
    mm annot salmon index -t "$W/salmon/gentrome.fa" -d "$W/salmon/decoys.txt" -k 31 \
       -p "$THREADS" -i "$IDX.tmp" > "$W/logs/salmon_index.log" 2>&1
    rm -f "$W/salmon/gentrome.fa"
  else
    mm annot salmon index -t "$ANNOT/transcripts.fa" -k 31 -p "$THREADS" -i "$IDX.tmp" \
       > "$W/logs/salmon_index.log" 2>&1
  fi
  mv "$IDX.tmp" "$IDX"
fi

# ---------------------------------------------------------------- salmon quant
QT=$(( THREADS / SALMON_JOBS )); [ "$QT" -ge 1 ] || QT=1
quant_one() {
  set -euo pipefail
  local l=$1 o=$QD/$1
  [ -s "$o/quant.sf" ] && return 0
  rm -rf "$o" "$o.tmp"
  mrun annot salmon quant -i "$IDX" -l A \
     -1 "$GRAC_DATA/reads/trim/${l}_R1.fastq.gz" -2 "$GRAC_DATA/reads/trim/${l}_R2.fastq.gz" \
     --validateMappings --gcBias -p "$QT" -o "$o.tmp" > "$W/logs/salmon_$l.log" 2>&1
  [ -s "$o.tmp/quant.sf" ] || { echo "salmon quant $l produced no quant.sf" >&2; return 1; }
  mv "$o.tmp" "$o"
}
export -f quant_one; export IDX QD W GRAC_DATA QT
log "salmon quant: $SALMON_JOBS jobs x $QT threads"
# xargs exits non-zero (and set -e stops the script) if any quant_one fails
printf '%s\n' "${LIBS[@]}" | xargs -P "$SALMON_JOBS" -I{} bash -c 'set -euo pipefail; quant_one "$1"' _ {}
mm annot salmon --version >> "$RES/versions.txt" 2>&1
echo "salmon index: decoy=$SALMON_DECOY" >> "$RES/versions.txt"

# ---------------------------------------------------------------- isoform tables
log "isoform tables"
mm annot python3 "$STAGE/isoform_tables.py" --sheet "$SHEET" --quant-dir "$QD" \
   --tx2gene "$ANNOT/tx2gene.tsv" --gene-info "$ANNOT/gene_info.tsv" --outdir "$RES"
finish rna_counts.tsv rna_counts.summary.tsv isoform_fractions.tsv isoform_summary.tsv salmon_mapping_rates.tsv
log "done ($TAG)"
