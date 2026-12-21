#!/usr/bin/env bash
# Stage 04: per-gene fragment counts (featureCounts) and isoform details (salmon).
#
# Inputs : $GRAC_WORK/01/bam/{library}.bam, $ANNOT/{genes.gtf,transcripts.fa,tx2gene.tsv,gene_info.tsv},
#          $GRAC_DATA/genome/genome.fa, $GRAC_DATA/reads/trim/{library}_R{1,2}.fastq.gz
# Outputs: 04_RNAseq_counts_isoforms/results/{rna_counts.tsv, rna_counts.summary.tsv,
#          isoform_fractions.tsv, isoform_summary.tsv, salmon_mapping_rates.tsv, annotation_tag.txt}
#          Bulk: $GRAC_WORK/04/<annotation tag>/
#
# The committed results/ always describe the annotation $ANNOT points at (tag written to
# results/annotation_tag.txt). Bulk work is kept per tag, so switching provisional -> final
# re-runs everything and switching back is instant.
#
# Env vars: GRAC_REPO GRAC_DATA GRAC_WORK ANNOT THREADS (default 48)
#           SALMON_DECOY=1 (0 = transcriptome-only index, much faster to build)
#           SALMON_JOBS=4 (concurrent salmon quant jobs; each gets THREADS/SALMON_JOBS threads)
#           SKIP_SALMON=1 to run featureCounts only.
set -euo pipefail

GRAC_REPO=${GRAC_REPO:-$HOME/gracilis_transplant_analysis}
GRAC_DATA=${GRAC_DATA:-$HOME/data}
GRAC_WORK=${GRAC_WORK:-$HOME/work}
ANNOT=${ANNOT:-$GRAC_WORK/02/annotation/current}
THREADS=${THREADS:-48}
SALMON_DECOY=${SALMON_DECOY:-1}
SALMON_JOBS=${SALMON_JOBS:-4}
SKIP_SALMON=${SKIP_SALMON:-0}

STAGE=$GRAC_REPO/04_RNAseq_counts_isoforms
RES=$STAGE/results
SHEET=$GRAC_REPO/00_setup/sample_sheet.tsv
TAG=$(basename "$(readlink -f "$ANNOT")")
W=$GRAC_WORK/04/$TAG
mkdir -p "$RES" "$W"/fc "$W"/salmon/quant "$W"/logs

mm() { micromamba run -n "$@"; }
log() { echo "[$(date '+%F %T')] $*"; }

# RNA libraries in sample-sheet order (never hard-coded)
mapfile -t LIBS < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["assay"]=="RNA"{print $h["library"]}' "$SHEET")
[ "${#LIBS[@]}" -eq 12 ] || { echo "expected 12 RNA libraries, got ${#LIBS[@]}" >&2; exit 1; }
for f in "$ANNOT/genes.gtf" "$ANNOT/transcripts.fa" "$ANNOT/tx2gene.tsv"; do
  [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }
done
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
  mm map featureCounts -T "$THREADS" -p --countReadPairs -s 0 -C --primary \
     -t exon -g gene_id -a "$ANNOT/genes.gtf" -o "$FC.tmp" "${BAMS[@]}" \
     > "$W/logs/featureCounts.log" 2>&1
  mv "$FC.tmp" "$FC"; mv "$FC.tmp.summary" "$FC.summary"
fi

# Rename BAM-path columns to library IDs and check they line up with the sheet order.
mm annot python3 - "$FC" "$RES" "${LIBS[@]}" <<'PY'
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
s.columns = ["status"] + libs
s = s[(s[libs] > 0).any(axis=1)]
tot = s[libs].sum()
s = pd.concat([s, pd.DataFrame([["fraction_assigned"] + list((s.loc[s.status == "Assigned", libs].sum() / tot).round(4))],
                               columns=s.columns)])
s.to_csv(os.path.join(res, "rna_counts.summary.tsv"), sep="\t", index=False)
print(s.to_string(index=False))
PY
echo "$TAG" > "$RES/annotation_tag.txt"
log "rna_counts.tsv written"

[ "$SKIP_SALMON" = 1 ] && { log "SKIP_SALMON=1: done"; exit 0; }

# ---------------------------------------------------------------- salmon index
IDX=$W/salmon/index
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
  l=$1; o=$W/salmon/quant/$l
  [ -s "$o/quant.sf" ] && return 0
  rm -rf "$o.tmp"
  micromamba run -n annot salmon quant -i "$IDX" -l A \
     -1 "$GRAC_DATA/reads/trim/${l}_R1.fastq.gz" -2 "$GRAC_DATA/reads/trim/${l}_R2.fastq.gz" \
     --validateMappings --gcBias -p "$QT" -o "$o.tmp" > "$W/logs/salmon_$l.log" 2>&1
  mv "$o.tmp" "$o"
}
export -f quant_one; export IDX W GRAC_DATA QT
log "salmon quant: $SALMON_JOBS jobs x $QT threads"
printf '%s\n' "${LIBS[@]}" | xargs -P "$SALMON_JOBS" -I{} bash -c 'quant_one {}'

# ---------------------------------------------------------------- isoform tables
log "isoform tables"
mm annot python3 "$STAGE/isoform_tables.py" --sheet "$SHEET" --quant-dir "$W/salmon/quant" \
   --tx2gene "$ANNOT/tx2gene.tsv" --gene-info "$ANNOT/gene_info.tsv" --outdir "$RES"
log "done"
