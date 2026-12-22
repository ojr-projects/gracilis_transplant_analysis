# gracilis_transplant_analysis

Re-analysis of the *Amynthas gracilis* Azores transplant experiment from raw reads. The plan is [docs/WORK_PLAN.md](docs/WORK_PLAN.md); read it first.

## Rules

- Never commit anything in `source_data/`. Never commit keys, hostnames, IPs or AWS identifiers.
- Commit and push the rest regularly, at least at the end of each stage. Commits must use the repo-local GitHub noreply email (already set in `.git/config`); the account rejects pushes that expose a personal email.
- Speed first: pick the faster route when effective accuracy is the same. Do not chase byte-level determinism of external tools.
- The lead session directs; Opus agents build and run stages. Run independent tracks in parallel.
- Stage directories are numbered in pipeline order (`00_setup` … `12_functional_enrichment`). Each has a README recording the commands, versions and parameters actually run.
- Library labels come only from `00_setup/sample_sheet.tsv`.
- Contrast orientation is Table 1 everywhere: log2FC = group A over group B.
- External code audit, every stage. Log is `<stage>/CODE_AUDIT.md`, **newest entry at the top** so a reader sees the current verdict first. Layout: title, a `**Status: ...**` line, then entries newest first, with the first audit at the bottom under `## First audit`. Never edit the text of an existing entry; update only the Status line.
  1. As soon as a stage starts being run, give Oliver a prompt for an external model to audit it. Never wait for an audit before proceeding.
  2. When the audit is back, act on it and insert a dated `## Response to audit` entry at the top: one row per finding with disposition (fixed / declined / not applicable), what was changed, and why, plus the effect on results already produced. Any later code change to a stage gets a `## Change after response` entry.
  3. Tell Oliver the stage is ready for confirmation. A fresh external model verifies and inserts a `## Confirmation` entry at the top: ALL CLEAR, or further fixes (another round).
  4. A stage's results are final only once its Status is ALL CLEAR.
- Numbered stage directories are the final, audited runs. Manuscript analysis lives under `analysis/<topic>/` (for example `analysis/methylome/`): plotting and final-table scripts and their plots and tables, in a flat directory with no subdirectories. Intermediate files there are named with a leading underscore and are not committed. `analysis/` is free to change and is not audited; it only reads the numbered stages' results and never writes into them. Stage 12 ends where the enrichments are arrived at; co-enrichment and anything else downstream of them goes in `analysis/`.
- Bulk outputs (reads, BAMs, indexes) stay on the box. Commit scripts, environment specs, small result tables, logs and figures.

## Compute

- EC2 box in eu-west-2, user `ubuntu`, key `~/.ssh/motif-claude.pem` (never read, print or copy it into a repo). Oliver launches the box and supplies the host; use `$AWS_BOX_HOST`.
- No AWS credentials are available and none should be created. Never stop or terminate the box unless Oliver says to.
- Long jobs run in `tmux` on the box.

## Prior work (read-only)

`/mnt/c/Users/gAmEr/Documents/Spyder/gracilis` holds the old analysis, the error audit, the original RENOO code and the December isoform trial. See section 9 of the plan.

## MeDIP labels (closed)

The MeDIP VM/MV label question is closed (2026-12-21): the NCBI labels are correct and are the only ones used. The genotype check that settled it is in section 3 of the plan.
