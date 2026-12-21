#!/usr/bin/env bash
# One-time box setup on a fresh Ubuntu 24.04 x86_64 instance, run as ubuntu from the repo clone:
#     bash 00_setup/bootstrap.sh            # everything
#     SKIP_DOCKER=1 bash 00_setup/bootstrap.sh
# 1. apt basics (tmux, pigz, ...), open-file limits
# 2. Docker + background pull of teambraker/braker3:latest (log: $GRAC_WORK/logs/docker_pull.log)
# 3. micromamba in ~/bin, root ~/mamba
# 4. all envs from 00_setup/envs/*.yml created in parallel; each solved env is exported to
#    00_setup/envs/lock/ (temp + rename) and only then gets its .ready marker
#    (download.sh and others wait on it)
# 5. tool versions to envs/lock/versions.txt, plus the BRAKER3 image digest once the pull has
#    finished (bash 00_setup/braker_digest.sh records it later; re-runnable, never pulls)
# Idempotent: re-running skips whatever is already in place.
# download.sh can be started in another tmux window at the same time as this script.
set -euo pipefail
source "$(dirname "$0")/lib.sh"
HERE="$GRAC_REPO/00_setup"
mkdir -p "$GRAC_DATA" "$GRAC_WORK/logs" "$HERE/envs/lock"

# ---- 1. apt basics -----------------------------------------------------------
if [ ! -e "$HOME/.grac_apt_done" ]; then
  log "apt packages"
  sudo DEBIAN_FRONTEND=noninteractive apt-get update -qq
  sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -qq \
    tmux pigz bzip2 curl ca-certificates unzip git htop jq parallel time \
    bsdextrautils build-essential > /dev/null
  touch "$HOME/.grac_apt_done"
fi
if [ ! -e /etc/security/limits.d/90-grac.conf ]; then
  printf '* soft nofile 65536\n* hard nofile 1048576\n' | sudo tee /etc/security/limits.d/90-grac.conf > /dev/null
fi

# ---- 2. Docker + BRAKER3 image (background) -----------------------------------
if [ -z "${SKIP_DOCKER:-}" ]; then
  if ! command -v docker > /dev/null; then
    log "installing docker.io"
    sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -qq docker.io > /dev/null
    sudo systemctl enable --now docker
  fi
  sudo usermod -aG docker "$USER" || true    # takes effect at next login; use sudo docker until then
  if pgrep -f 'docker pull teambraker/braker3' > /dev/null; then
    log "BRAKER3 image pull already running"
  elif ! sudo docker image inspect teambraker/braker3:latest > /dev/null 2>&1; then
    log "pulling teambraker/braker3:latest in background -> $GRAC_WORK/logs/docker_pull.log"
    nohup sudo docker pull teambraker/braker3:latest > "$GRAC_WORK/logs/docker_pull.log" 2>&1 &
  fi
fi

# ---- 3. micromamba -------------------------------------------------------------
if [ ! -x "$MICROMAMBA" ]; then
  log "installing micromamba"
  mkdir -p "$(dirname "$MICROMAMBA")"
  t=$(mktemp -d)
  curl -fsSL https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C "$t" bin/micromamba
  mv "$t/bin/micromamba" "$MICROMAMBA"; rm -rf "$t"
fi
"$MICROMAMBA" config set channel_priority strict > /dev/null 2>&1 || true
grep -q 'MAMBA_ROOT_PREFIX' "$HOME/.bashrc" || cat >> "$HOME/.bashrc" <<'EOF'
export MAMBA_ROOT_PREFIX=~/mamba
eval "$(~/bin/micromamba shell hook -s bash)"
export GRAC_DATA=~/data GRAC_WORK=~/work
EOF

# ---- 4. environments, in parallel ---------------------------------------------
export_lock() {   # export_lock <name>: env lock file via temp + rename (never a truncated lock)
  local lock="$HERE/envs/lock/$1.lock.yml"
  "$MICROMAMBA" env export -n "$1" > "$lock.tmp.$$" && [ -s "$lock.tmp.$$" ] \
    && mv "$lock.tmp.$$" "$lock" || { rm -f "$lock.tmp.$$"; log "lock export failed for $1"; return 1; }
}
make_env() {   # make_env <yml>: create (if missing), export lock, then mark ready
  local yml=$1 name; name=$(awk '/^name:/{print $2; exit}' "$yml")
  local pre="$MAMBA_ROOT_PREFIX/envs/$name"
  if [ ! -e "$pre/.ready" ]; then
    rm -rf "$pre"
    log "creating env $name"
    "$MICROMAMBA" create -y -q -f "$yml" > "$GRAC_WORK/logs/env_$name.log" 2>&1 || return 1
    export_lock "$name" || return 1
    touch "$pre/.ready"
    log "env $name ready"
  else
    export_lock "$name" || return 1
  fi
}
export HERE
export -f make_env export_lock
fail=()
for yml in "$HERE"/envs/*.yml; do
  make_env "$yml" &
done
wait || true
# retry any failures one at a time (parallel creates can trip on the shared package cache)
for yml in "$HERE"/envs/*.yml; do
  name=$(awk '/^name:/{print $2; exit}' "$yml")
  [ -e "$MAMBA_ROOT_PREFIX/envs/$name/.ready" ] && continue
  log "retrying env $name serially"
  make_env "$yml" || fail+=("$name")
done
[ ${#fail[@]} -eq 0 ] || die "env creation failed: ${fail[*]} (see $GRAC_WORK/logs/env_*.log)"

# tool versions for the stage READMEs
{
  for e in map annot busco mirna r; do
    echo "## $e"
    # "  - [channel::]name=version=build"
    sed -n 's/^  - \([^=:]*::\)\{0,1\}\([^=]*\)=\([^=]*\)=.*/\2 \3/p' "$HERE/envs/lock/$e.lock.yml" 2>/dev/null \
      | grep -E '^(star|samtools|bcftools|fastp|bowtie2?|subread|deeptools|bedtools|seqkit|red|stringtie|transdecoder|gffread|gffcompare|agat|salmon|miniprot|busco|mirdeep2|miranda|viennarna|cutadapt|r-base|bioconductor-deseq2|bioconductor-apeglm|bioconductor-tximport|python) ' || true
  done
} > "$HERE/envs/lock/versions.txt.tmp"
mv "$HERE/envs/lock/versions.txt.tmp" "$HERE/envs/lock/versions.txt"
[ "$(grep -vc '^##' "$HERE/envs/lock/versions.txt")" -gt 0 ] || log "WARNING: versions.txt has no tool versions (lock format?)"
# BRAKER3 image digest, if the pull has finished (re-run braker_digest.sh later otherwise)
[ -n "${SKIP_DOCKER:-}" ] || bash "$HERE/braker_digest.sh" || true
log "bootstrap done. Versions: 00_setup/envs/lock/versions.txt. Docker pull: $GRAC_WORK/logs/docker_pull.log"
