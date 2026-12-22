#!/usr/bin/env bash
# Stage 12: network signal test (part A) and enrichment per data type (part B). Local run, no box needed.
#
# Inputs : results of stages 03, 04 (counts, for the variance-stabilised sensitivity), 06 and 11, and
#          gene_info.tsv, proteins.faa, utr3.fa of the annotation in GENOME_DIR (default: handoff/genome,
#          the verified copy in the transfer archive).
# Outputs: 12_functional_enrichment/results/ (see README).
#
# Everything is built in results.tmp.<pid> and renamed to results/ only after every step succeeded. The envs,
# the inputs and the gene sets (with the pinned GO file) come first; if one of these fails, earlier results are
# left as they were. Once they are in order the earlier results/ is deleted, so a run that fails in the
# analysis itself leaves no results at all.
#
# Env vars: GENOME_DIR, SEED (default 20261222; GSEA only), THREADS (default 8), CONTROL_SHA256 (expected
#           sha256 of control_networks.tsv.gz), ENV_PY (analysis), ENV_R (enrich_r)
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$HERE/../00_setup/lib.sh"
GENOME_DIR=${GENOME_DIR:-$GRAC_REPO/handoff/genome}
SEED=${SEED:-20261222}
THREADS=${THREADS:-8}
CONTROL_SHA256=${CONTROL_SHA256-99adfd9a1c90ac90c652e89dc37d75a33b6158d78c746b84f58e72b0b7c29feb}
ENV_PY=${ENV_PY:-analysis}
ENV_R=${ENV_R:-enrich_r}
S11=$GRAC_REPO/11_contrasts/results
S06=$GRAC_REPO/06_miRNA_targets_network/results
RES=$GRAC_REPO/12_functional_enrichment/results
TMP=$RES.tmp.$$
WORK=$TMP/_work
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
py() { mrun "$ENV_PY" python3 "$HERE/$1" "${@:2}"; }

for e in "$ENV_PY" "$ENV_R"; do
  [ -e "$MAMBA_ROOT_PREFIX/envs/$e/.ready" ] || die "micromamba env '$e' not ready in $MAMBA_ROOT_PREFIX (see README, Local environments)"
done
mkdir -p "$WORK"
trap 'rm -rf "$TMP"' EXIT
START=$SECONDS

log "checking inputs"
py check_inputs.py --repo "$GRAC_REPO" --genome-dir "$GENOME_DIR" --control-sha256 "$CONTROL_SHA256" --out "$TMP/inputs.tsv"
log "gene sets"
py build_gene_sets.py --eggnog "$GRAC_REPO/03_functional_annotation/results/AgraG.emapper.annotations.gz" \
  --gene-info "$GENOME_DIR/gene_info.tsv" --ref "$HERE/ref" --work "$WORK" --outdir "$TMP"
rm -rf "$RES"      # inputs are in order: from here on a failure must not leave old results looking current
log "network test and miRNA-target enrichment"
py network_analysis.py --s11 "$S11" --s06 "$S06" --utr3 "$GENOME_DIR/utr3.fa" --work "$WORK" --outdir "$TMP"
log "RNA enrichment"
py rna_enrichment.py prepare --s11 "$S11" --work "$WORK"
mrun "$ENV_R" Rscript "$HERE/enrich_rna.R" --counts "$GRAC_REPO/04_RNAseq_counts_isoforms/results/rna_counts.tsv" \
  --sheet "$SHEET" --work "$WORK" --seed "$SEED" --cores "$THREADS"
py rna_enrichment.py finish --s11 "$S11" --work "$WORK" --outdir "$TMP"
log "MeDIP over-representation (exploratory)"
py medip_ora.py --s11 "$S11" --work "$WORK" --outdir "$TMP"
py summarise.py --outdir "$TMP"

{ printf 'seed\t%s\tNA\tNA\n' "$SEED"
  mrun "$ENV_PY" python3 -c 'import sys, numpy, pandas, scipy
print("python", sys.version.split()[0], "NA", "NA", sep="\t")
for m in (numpy, pandas, scipy): print(m.__name__, m.__version__, "NA", "NA", sep="\t")'
  sed 's/^R version \([0-9.]*\).*/R \1/; s/ /\t/; s/$/\tNA\tNA/' "$WORK/r_versions.txt"
} >> "$TMP/inputs.tsv"
rm -rf "$WORK"
mv "$TMP" "$RES"
log "done in $((SECONDS - START)) s"
