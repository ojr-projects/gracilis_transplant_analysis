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
- External code audit: as soon as a stage starts being run, give Oliver a prompt for an external model to audit that stage's code. The prompt asks the auditor to write its log to `<stage>/CODE_AUDIT.md` and not to change code. Never wait for an audit before proceeding; act on its findings when the log appears. After acting, append a dated `## Response to audit` entry to the same `CODE_AUDIT.md` (auditor's text left untouched): one row per finding with disposition (fixed / declined / not applicable), what was changed, and why, plus the effect on results already produced. Then tell Oliver the stage is ready for confirmation: a fresh external model verifies the fixes and appends a top-level `## Confirmation` entry to the same file, either ALL CLEAR or a list of further fixes (which start another round). A stage's results are final only once its log ends in ALL CLEAR. Every stage gets this treatment.
- Bulk outputs (reads, BAMs, indexes) stay on the box. Commit scripts, environment specs, small result tables, logs and figures.

## Compute

- EC2 box in eu-west-2, user `ubuntu`, key `~/.ssh/motif-claude.pem` (never read, print or copy it into a repo). Oliver launches the box and supplies the host; use `$AWS_BOX_HOST`.
- No AWS credentials are available and none should be created. Never stop or terminate the box unless Oliver says to.
- Long jobs run in `tmux` on the box.

## Prior work (read-only)

`/mnt/c/Users/gAmEr/Documents/Spyder/gracilis` holds the old analysis, the error audit, the original RENOO code and the December isoform trial. See section 9 of the plan.

## Open item

MeDIP VM/MV library labels: NCBI and the thesis statistics table disagree. See section 3 of the plan. Do not resolve it by assumption.
