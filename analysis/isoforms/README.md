# analysis/isoforms

Supplementary figure and gene table for differential transcript usage (DTU). All tests are stage 13's ([13_isoform_usage](../../13_isoform_usage/README.md)); nothing is re-tested here. Not an audited pipeline stage.

**Stage 13 has had its first-audit findings fixed and is awaiting audit confirmation; its results, and so this figure, are final only once its status is ALL CLEAR.**

## Run

From this directory, in this order (seconds):

```bash
export MAMBA_ROOT_PREFIX=~/mamba
~/bin/micromamba run -n analysis python3 analysis_scripts/build_tables.py
~/bin/micromamba run -n analysis python3 plotting_scripts/fig_isoform_usage.py
```

`build_tables.py` recomputes the counts, empirical p, hypergeometric p, odds ratios, overlap and example-gene usage changes from the gene and transcript tables, and stops if any differs from stage 13's summaries. It adds one statistic: the exact (conditional) 95% interval of the odds ratios. The odds ratios themselves are stage 13's sample odds ratios.

## Inputs

| Input | Used for |
|---|---|
| `13_isoform_usage/results/` `summary`, `dtu_genes`, `dtu_transcripts`, `calibration_runs`, `calibration_summary`, `splicing_hypothesis`, `overlap_with_expression` | everything |
| `12_functional_enrichment/results/gene_sets.tsv.gz` | splicing sets, annotated background |
| `11_contrasts/results/rna_DvD.tsv` | differential expression |
| `04_RNAseq_counts_isoforms/results/isoform_fractions.tsv`, `00_setup/sample_sheet.tsv` | usage per library |
| `03_functional_annotation/results/AgraG.emapper.annotations.gz` | names and descriptions |

## Outputs

| File | Content |
|---|---|
| `outputs_raw/dtu_calibration.tsv`, `splicing_destination.tsv`, `overlap_destination.tsv`, `example_genes_usage.tsv` | numbers drawn in panels a, c, d, e |
| `plots_and_tables/Supplementary_isoform_usage.{png,pdf}` | figure |
| `plots_and_tables/FIGURE_LEGENDS.md` | legend |
| `plots_and_tables/dtu_genes_destination.tsv` | the 51 Destination DTU genes (also panel b) |

Columns of `dtu_genes_destination.tsv`: usage is the isoform's share of the gene (0–1); `top_isoform` has the smallest p (ties, always the case with two isoforms: the first id); `usage_change` = Furnas minus Macela soil **for that isoform**, and `_furnas_origin` (VV − VM) and `_macela_origin` (MV − MM) are its two components; `padj` is gene-level; `log2FC_expression` is Furnas over Macela soil; `splicing_annotated` separates "no" from "no GO/KEGG annotation".

## Key numbers

- DTU genes: Destination 51, MV vs MM 3, VM vs VV 1, Origin 0, Change vs Static 0, of 7,964 tested. Mock labels: 0 or 1 in every run.
- Stage 13 also flags MV vs MM as `supported`, by the weakest margin: no mock run has a call, but with nine mock runs p is 0.1 at best. The figure treats only Destination (p = 0.02) as established.
- satuRn's empirical null keeps 1 of the 51 (AgraG002949) and none of the splicing genes.
- Splicing genes: 6 of 38 annotated DTU genes, 1.7 expected, odds ratio 4.0 (95% interval 1.3–9.7), p = 0.0072, Holm p = 0.036.
- All 51 top isoforms change in the same direction in both origins. This is largely expected, because the genes were selected on the average of the two.
- 21 of 51 are also differentially expressed (7.3 expected); 30 are not significant.
- 13 of the 51 have no GO or KEGG annotation.
- In all six example genes the six Furnas-soil libraries do not overlap the six Macela-soil libraries.
