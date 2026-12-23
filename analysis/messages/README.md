# analysis/messages

Exploratory summary of the differential expression and enrichment results, made to choose the content of the functional figures. The document to read is [BRIEFING.md](BRIEFING.md). Not an audited stage; no manuscript figures are made here.

| Directory | Holds |
|---|---|
| `analysis_scripts/` | `common.py` (paths and readers) and scripts `01` to `09`, run in number order |
| `outputs_raw/` | joined gene and enrichment tables, cluster membership, module scores |
| `plotting_scripts/` | `exploratory_plots.py` |
| `plots_and_tables/` | tables cited in the briefing, and two exploratory plots |

```bash
cd analysis/messages/analysis_scripts
for f in 0*.py ../plotting_scripts/exploratory_plots.py; do micromamba run -n analysis python3 $f; done
```

| Script | Does |
|---|---|
| `01_gene_master.py` | joins the five stage 11 RNA contrasts, annotation and group means; counts response classes |
| `02_enrichment_clusters.py` | joins the stage 12 tests, adds the G−2 estimated-correlation version, groups overlapping sets |
| `03_module_scores.py` | scores selected gene sets per library and tests the group means |
| `04_claims_check.py` | follows the repair attempt's genes into the new annotation; Rh-family table |
| `05_manuscript_themes.py` | the manuscript's themes, and the candidate new ones, in every contrast |
| `06_mirna.py` | miRNA counts by class, family and direction |
| `07_gene_highlights.py` | top genes per contrast, origin-only and soil-tracking genes, checks |
| `08_metal_gas_genes.py` | metal, gas-exchange, hypoxia and related genes |
| `09_robustness_summary.py` | how many CAMERA calls pass each other test; genes behind the P450 and ketone-body sets |

## Notes

- Inputs are the results of stages 11 and 12, the handoff annotation and `../gene_id_liftover/`. `04_claims_check.py` also reads the old repair attempt's gene lists, outside this repository, read-only.
- Overlapping sets are grouped by average linkage on 1 − (Jaccard + overlap coefficient)/2, cut at 0.75.
- A module score is the mean across genes of the per-gene z score of log2(normalised count + 1). Its test is a linear model on the four group means (8 residual df). The modules were chosen after seeing the results, so its p values are descriptive.
- The G−2 version uses stage 12's estimated inter-gene correlations with a larger reference df. It was added after the results were seen.
