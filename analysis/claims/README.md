# analysis/claims

The claims the project supports, stated plainly for the people writing the manuscript. Not an audited pipeline stage: it runs no new tests and reads results only.

**Read [plots_and_tables/CLAIMS.md](plots_and_tables/CLAIMS.md).**

## Run

From this directory (under a minute):

```bash
export MAMBA_ROOT_PREFIX=~/mamba
~/bin/micromamba run -n analysis python3 analysis_scripts/build_claims.py
~/bin/micromamba run -n analysis python3 analysis_scripts/check_claims.py
```

| File | Content |
|---|---|
| `analysis_scripts/claims_text.md` | the text, with a placeholder such as `{de_DvD}` for every number and `[[slug]]` for references between claims. **Edit this file, not CLAIMS.md** |
| `analysis_scripts/claim_numbers.py` | looks up or computes each placeholder from the result tables, and stops if a statement made in words (for example "significant in both single transplants") is not true of the tables |
| `analysis_scripts/build_claims.py` | numbers the claims, fills in the values, writes the three outputs |
| `analysis_scripts/check_claims.py` | the consistency check |
| `plots_and_tables/CLAIMS.md` | the document |
| `plots_and_tables/claims.tsv` | the same claims as a table: id, section, claim, evidence, strength, caveat, source_table, figure |
| `outputs_raw/claim_numbers.tsv` | every number quoted: claim id, quantity, value, text shown, source file. Rows with an empty `shown` are the statements in words |

`plotting_scripts/` is empty; the figures cited belong to other topics.

## What the check covers

`check_claims.py` fails if CLAIMS.md contains a digit that is not a number stored for that claim, if a stored number differs from a fresh computation, if `claims.tsv` and `CLAIMS.md` differ, or if a cited file is missing. Names that contain digits (gene names, identifiers, "2-fold", "95% interval") are listed in the script and skipped. It cannot judge wording, and numbers written as words in the template ("about ten times") are not checked.

## Notes

- **Fixed settings** (thresholds, set-size limit, window lengths) are constants in `claim_numbers.py`, with the README or plan that states them as the source.
- **Methylated share.** The range over alternative choices leaves out one variant, the class boundary from CpG content of introns 1 and 2 (60.0%), because its method did not work there; see `analysis/methylome/README.md`.
- **Near-identical gene copies** (claim on the number of Origin genes): the counts come from a single search recorded only in `analysis/functional/plots_and_tables/OPEN_LEADS.md`. There is no table or script for them.
- Claim numbers change if claims are added or removed in the middle of the text.
