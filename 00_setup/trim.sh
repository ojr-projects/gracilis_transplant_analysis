#!/usr/bin/env bash
# QC and trimming of all libraries.
#     bash 00_setup/trim.sh               # RNA miRNA MeDIP
#     bash 00_setup/trim.sh RNA           # one assay (so STAR can start before the rest is trimmed)
# Env: THREADS (total, default nproc), PER_JOB (threads per library, default 8),
#      MIRNA_ADAPTER (default TGGAATTCTCGGGTGCCAAGG, TruSeq small RNA 3'),
#      MIRNA_FORCE=1 (trim miRNA even if the adapter check fails).
# Outputs: $GRAC_DATA/reads/trim/{library}_R1.fastq.gz (+ _R2 for RNA);
#   per-library fastp/cutadapt reports in $GRAC_WORK/00/trim_reports/;
#   00_setup/results/trim_summary.tsv, mirna_adapter_check.tsv (+ .top_kmers.tsv).
# RNA:   fastp, paired, light (submitter already trimmed): adapter auto-detect, length >= 30.
# MeDIP: fastp, single-end ~49 bp: adapter auto-detect, length >= 25.
# miRNA: read 1 only. Adapter check on the first 200k reads per library, then cutadapt:
#        3' adapter, NextSeq quality trim (2-colour, poly-G aware), keep 18-30 nt.
set -euo pipefail
source "$(dirname "$0")/lib.sh"
THREADS=${THREADS:-$(nproc)}
PER_JOB=${PER_JOB:-8}
JOBS=$(( THREADS / PER_JOB > 0 ? THREADS / PER_JOB : 1 ))
MIRNA_ADAPTER=${MIRNA_ADAPTER:-TGGAATTCTCGGGTGCCAAGG}
WHAT=("$@"); [ ${#WHAT[@]} -eq 0 ] && WHAT=(RNA miRNA MeDIP)
REP="$GRAC_WORK/00/trim_reports"
RES="$GRAC_REPO/00_setup/results"
mkdir -p "$TRIM" "$REP" "$RES"
wait_env map; wait_env mirna
export PER_JOB MIRNA_ADAPTER REP

trim_one() {   # trim_one <library> <assay> <run>
  local lib=$1 assay=$2 run=$3
  case $assay in
    RNA)
      [ -s "$TRIM/${lib}_R2.fastq.gz" ] && return 0
      "$MAMBA_ROOT_PREFIX/envs/map/bin/fastp" -w "$PER_JOB" \
        -i "$RAW/${run}_1.fastq.gz" -I "$RAW/${run}_2.fastq.gz" \
        -o "$TRIM/${lib}_R1.tmp.fastq.gz" -O "$TRIM/${lib}_R2.tmp.fastq.gz" \
        --detect_adapter_for_pe --length_required 30 --dont_eval_duplication \
        -j "$REP/$lib.fastp.json" -h "$REP/$lib.fastp.html" 2> "$REP/$lib.fastp.log"
      mv "$TRIM/${lib}_R1.tmp.fastq.gz" "$TRIM/${lib}_R1.fastq.gz"
      mv "$TRIM/${lib}_R2.tmp.fastq.gz" "$TRIM/${lib}_R2.fastq.gz" ;;
    MeDIP)
      [ -s "$TRIM/${lib}_R1.fastq.gz" ] && return 0
      "$MAMBA_ROOT_PREFIX/envs/map/bin/fastp" -w "$PER_JOB" \
        -i "$RAW/${run}.fastq.gz" -o "$TRIM/${lib}_R1.tmp.fastq.gz" \
        --length_required 25 --dont_eval_duplication \
        -j "$REP/$lib.fastp.json" -h "$REP/$lib.fastp.html" 2> "$REP/$lib.fastp.log"
      mv "$TRIM/${lib}_R1.tmp.fastq.gz" "$TRIM/${lib}_R1.fastq.gz" ;;
    miRNA)
      [ -s "$TRIM/${lib}_R1.fastq.gz" ] && return 0
      "$MAMBA_ROOT_PREFIX/envs/mirna/bin/cutadapt" -j "$PER_JOB" -a "$MIRNA_ADAPTER" \
        --nextseq-trim 20 --trim-n -m 18 -M 30 \
        --json "$REP/$lib.cutadapt.json" \
        -o "$TRIM/${lib}_R1.tmp.fastq.gz" "$RAW/${run}_1.fastq.gz" > "$REP/$lib.cutadapt.log"
      mv "$TRIM/${lib}_R1.tmp.fastq.gz" "$TRIM/${lib}_R1.fastq.gz" ;;
  esac
  log "trimmed $lib"
}
export -f trim_one

jobs_file="$REP/jobs.tsv"
: > "$jobs_file"
for w in "${WHAT[@]}"; do
  case $w in RNA|miRNA|MeDIP) ;; *) die "unknown assay '$w'";; esac
  sheet_rows "$w" library,assay,run >> "$jobs_file"
done

# miRNA adapter check first (seconds); stops the miRNA trimming only, if it fails
mirna_ok=1
if grep -q $'\tmiRNA\t' "$jobs_file"; then
  args=()
  while IFS=$'\t' read -r lib assay run; do
    [ "$assay" = miRNA ] && args+=("$lib=$RAW/${run}_1.fastq.gz")
  done < "$jobs_file"
  if ! mrun mirna python -I "$GRAC_REPO/00_setup/mirna_adapter_check.py" "$MIRNA_ADAPTER" \
        "$RES/mirna_adapter_check.tsv" "${args[@]}" | tee "$RES/mirna_adapter_check.txt"; then
    if [ -n "${MIRNA_FORCE:-}" ]; then log "adapter check failed; MIRNA_FORCE set, trimming anyway"
    else log "adapter check FAILED: miRNA libraries not trimmed (see $RES/mirna_adapter_check.*)"; mirna_ok=0; fi
  fi
fi
[ $mirna_ok -eq 1 ] || sed -i $'/\tmiRNA\t/d' "$jobs_file"

log "trimming $(wc -l < "$jobs_file") libraries, $JOBS at a time x $PER_JOB threads"
# shellcheck disable=SC2016
tr '\t' '\n' < "$jobs_file" | xargs -r -d '\n' -n 3 -P "$JOBS" bash -c 'set -euo pipefail; trim_one "$1" "$2" "$3"' _

# summary table over every report present
mrun map python -I - "$REP" "$RES/trim_summary.tsv" <<'EOF'
import json, sys, glob, os
rep, out = sys.argv[1], sys.argv[2]
rows = []
for f in sorted(glob.glob(os.path.join(rep, "*.fastp.json"))):
    d = json.load(open(f)); s = d["summary"]
    lib = os.path.basename(f).split(".")[0]
    b, a = s["before_filtering"], s["after_filtering"]
    rows.append((lib, "fastp", b["total_reads"], a["total_reads"], a["total_reads"] / max(b["total_reads"], 1),
                 a.get("q30_rate", ""), round(a.get("read1_mean_length", 0), 1),
                 d.get("adapter_cutting", {}).get("adapter_trimmed_reads", "")))
for f in sorted(glob.glob(os.path.join(rep, "*.cutadapt.json"))):
    d = json.load(open(f)); c = d["read_counts"]
    lib = os.path.basename(f).split(".")[0]
    rows.append((lib, "cutadapt", c["input"], c["output"], c["output"] / max(c["input"], 1), "", "",
                 c["read1_with_adapter"]))
with open(out, "w") as fh:
    fh.write("library\ttool\treads_in\treads_out\tfrac_kept\tq30_after\tmean_len_after\treads_with_adapter\n")
    for r in rows:
        fh.write("\t".join(f"{x:.4f}" if isinstance(x, float) else str(x) for x in r) + "\n")
print(f"trim summary: {len(rows)} libraries -> {out}")
EOF
[ $mirna_ok -eq 1 ] || die "miRNA trimming skipped: adapter check failed"
log "trim done"
