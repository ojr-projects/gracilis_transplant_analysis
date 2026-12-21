#!/usr/bin/env bash
# One-time box setup on a fresh Ubuntu 24.04 x86_64 instance, run as ubuntu from the repo clone:
#     bash 00_setup/bootstrap.sh            # everything
#     SKIP_DOCKER=1 bash 00_setup/bootstrap.sh
# 1. apt basics (tmux, pigz, ...), open-file limits
# 2. Docker + background pull of teambraker/braker3:latest (log: $GRAC_WORK/logs/docker_pull.log)
# 3. micromamba in ~/bin, root ~/mamba
# 4. all envs from 00_setup/envs/*.yml created in parallel; each gets a .ready marker
#    (download.sh and others wait on it); solved envs exported to 00_setup/envs/lock/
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
    build-essential > /dev/null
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
  if ! sudo docker image inspect teambraker/braker3:latest > /dev/null 2>&1; then
    log "pulling teambraker/braker3:latest in background -> $GRAC_WORK/logs/docker_pull.log"
    nohup sudo docker pull teambraker/braker3:latest > "$GRAC_WORK/logs/docker_pull.log" 2>&1 &
  fi
fi

# ---- 3. micromamba -------------------------------------------------------------
if [ ! -x "$MICROMAMBA" ]; then
  log "installing micromamba"
  mkdir -p "$(dirname "$MICROMAMBA")"
  curl -fsSL https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C "$HOME" bin/micromamba
fi
"$MICROMAMBA" config set channel_priority strict > /dev/null 2>&1 || true
grep -q 'MAMBA_ROOT_PREFIX' "$HOME/.bashrc" || cat >> "$HOME/.bashrc" <<'EOF'
export MAMBA_ROOT_PREFIX=~/mamba
eval "$(~/bin/micromamba shell hook -s bash)"
export GRAC_DATA=~/data GRAC_WORK=~/work
EOF

# ---- 4. environments, in parallel ---------------------------------------------
make_env() {   # make_env <yml>: create (if missing), mark ready, export lock
  local yml=$1 name; name=$(awk '/^name:/{print $2; exit}' "$yml")
  local pre="$MAMBA_ROOT_PREFIX/envs/$name"
  if [ ! -e "$pre/.ready" ]; then
    rm -rf "$pre"
    log "creating env $name"
    "$MICROMAMBA" create -y -q -f "$yml" > "$GRAC_WORK/logs/env_$name.log" 2>&1 || return 1
    touch "$pre/.ready"
    log "env $name ready"
  fi
  "$MICROMAMBA" env export -n "$name" > "$HERE/envs/lock/$name.lock.yml"
}
export -f make_env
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
    sed -n 's/^  - \([^=]*\)=\([^=]*\)=.*/\1 \2/p' "$HERE/envs/lock/$e.lock.yml" 2>/dev/null \
      | grep -E '^(star|samtools|bcftools|fastp|bowtie2?|subread|deeptools|bedtools|seqkit|red|stringtie|transdecoder|gffread|gffcompare|agat|salmon|miniprot|busco|mirdeep2|miranda|viennarna|cutadapt|r-base|bioconductor-deseq2|bioconductor-apeglm|bioconductor-tximport|python) ' || true
  done
} > "$HERE/envs/lock/versions.txt"
log "bootstrap done. Versions: 00_setup/envs/lock/versions.txt. Docker pull: $GRAC_WORK/logs/docker_pull.log"
