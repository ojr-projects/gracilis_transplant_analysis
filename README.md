# gracilis_transplant_analysis

All scripts and analysis code for the *Amynthas gracilis* Azores transplant re-analysis (RNA-seq, miRNA-seq, MeDIP-seq) from raw reads.

- Plan: [docs/WORK_PLAN.md](docs/WORK_PLAN.md)
- Samples: [00_setup/sample_sheet.tsv](00_setup/sample_sheet.tsv)
- Stages run in directory order, `00_setup` to `12_functional_enrichment`.

## Transfer archive

`bash extract_handoff.sh` builds `handoff/` (untracked) for the independent analysis from counts onwards: the fixed starting files of stages 11 and 12 at the top level of `genome/`, `rnaseq/`, `isoforms/`, `mirna/`, `medip/`, `methylome/` and `network/`, background files in each `run_details/`, plus [docs/handoff/ANALYSIS_PLAN.md](docs/handoff/ANALYSIS_PLAN.md), `docs/handoff/METHODS.md` (required; `--allow-missing-docs` for trial builds only), a file-by-file README (from [docs/handoff/README_TEMPLATE.md](docs/handoff/README_TEMPLATE.md)), `MANIFEST.tsv` (SHA-256 per file) and `VERSION` (commit, annotation, audit status of each stage).
It only copies files (verifying each copy's SHA-256 against its source), never includes anything from stages 11 or 12, and refuses to build if annotation tags or gene ids disagree, a required file is missing, or the README and the contents are out of step. Annotation, salmon and large stage 06 files are fetched read-only from the box (`$AWS_BOX_HOST`); `--no-box` leaves them out. `bash extract_handoff.sh --self-test` runs its tests. `bash pack_handoff.sh` verifies the manifest and packs the archive into `gracilis_transfer_archive_<version>.tar.gz` with a `.sha256` beside it (both untracked).
