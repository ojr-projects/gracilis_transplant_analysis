# 12_functional_enrichment

Next phase: enrichment per data type and propagation of miRNA differentials over the network.

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). Status: not started.

## Local environments (2026-12-22)

Stages 11 and 12 run on the local machine; the EC2 box is no longer needed for them. With micromamba 2.10.0 at `~/bin/micromamba` and `MAMBA_ROOT_PREFIX=~/mamba` (the defaults of `00_setup/lib.sh`):

```bash
micromamba create -y -n r -f 00_setup/envs/lock/r.lock.yml                  # R 4.4, DESeq2 1.46.0: the box's exact stage 11 environment
micromamba create -y -n analysis -f 12_functional_enrichment/env_analysis.yml   # Python 3.12.16, numpy 2.5.5, pandas 3.1.2, scipy 1.18.1, matplotlib 3.11.2, statsmodels 0.15.0
touch ~/mamba/envs/r/.ready ~/mamba/envs/analysis/.ready
```

Check run on 2026-12-22: `ENV_PY=analysis bash 11_contrasts/run.sh` on the local machine reproduced the committed stage 11 results. The miRNA and MeDIP tables and every summary table were byte-identical. The RNA tables had the same hits in every contrast and differed only in floating-point noise (largest relative difference 2 × 10⁻⁵ in a p-value, below 10⁻⁶ in log2 fold change). The committed tables remain the ones produced on the box.
