# Shared settings and helpers for the stage scripts. Source it, do not run it:
#     source "$(dirname "$0")/../00_setup/lib.sh"
# Defaults follow docs/INTERFACES.md; every variable can be overridden from the environment.
# shellcheck shell=bash

: "${GRAC_REPO:=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
: "${GRAC_DATA:=$HOME/data}"
: "${GRAC_WORK:=$HOME/work}"
: "${MAMBA_ROOT_PREFIX:=$HOME/mamba}"
: "${MICROMAMBA:=$HOME/bin/micromamba}"
: "${ANNOT:=$GRAC_WORK/02/annotation/current}"
SHEET="$GRAC_REPO/00_setup/sample_sheet.tsv"
export GRAC_REPO GRAC_DATA GRAC_WORK MAMBA_ROOT_PREFIX MICROMAMBA ANNOT SHEET

GENOME="$GRAC_DATA/genome/genome.fa"
RAW="$GRAC_DATA/reads/raw"
TRIM="$GRAC_DATA/reads/trim"
export GENOME RAW TRIM

log() { echo "[$(date '+%F %T')] $*" >&2; }
die() { log "ERROR: $*"; exit 1; }

# mrun <env> <cmd...>: run a tool inside a micromamba env (full activation).
mrun() { local e=$1; shift; "$MICROMAMBA" run -n "$e" "$@"; }

# use_env <env>: put an env's bin/ first on PATH. Cheaper than `micromamba run`
# inside pipelines and xargs workers; fine for the plain binaries used here (no activation
# hooks are run: use mrun for tools that need them). Requires the env's .ready marker.
use_env() {
  local d="$MAMBA_ROOT_PREFIX/envs/$1/bin"
  [ -e "$MAMBA_ROOT_PREFIX/envs/$1/.ready" ] || die "micromamba env '$1' not ready (run 00_setup/bootstrap.sh)"
  export PATH="$d:$PATH"
}

# wait_env <env> [minutes]: block until bootstrap.sh has finished creating the env.
wait_env() {
  local f="$MAMBA_ROOT_PREFIX/envs/$1/.ready" n=0 max=${2:-120}
  while [ ! -e "$f" ]; do
    [ $n -eq 0 ] && log "waiting for env '$1' (bootstrap.sh still running?)"
    n=$((n + 1)); [ $n -gt $((max * 2)) ] && die "env '$1' not ready after $max min"
    sleep 30
  done
}

# sheet_rows <assay|all> <col1,col2,...>: tab-separated columns of the sample
# sheet for one assay (RNA, miRNA, MeDIP) or all rows. Header names, not positions.
sheet_rows() {
  awk -F'\t' -v a="$1" -v cols="$2" '
    NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i
              n = split(cols, c, ",")
              for (j = 1; j <= n; j++) if (!(c[j] in h)) { print "sample sheet: no column " c[j] > "/dev/stderr"; exit 1 }
              next }
    $0 != "" && (a == "all" || $h["assay"] == a) {
      o = $h[c[1]]; for (j = 2; j <= n; j++) o = o "\t" $h[c[j]]; print o }' "$SHEET"
}

# raise the open-file limit (STAR's BAM sort opens threads x 50 files)
raise_nofile() { ulimit -n 65536 2>/dev/null || ulimit -n "$(ulimit -Hn)" 2>/dev/null || true; }

export -f log die mrun use_env sheet_rows
