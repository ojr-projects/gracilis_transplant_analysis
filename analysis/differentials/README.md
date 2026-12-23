# analysis/differentials

Manuscript figures and the supplementary data file for the differential analyses: Figure 1d, Supplementary Figures S2–S4. Not an audited pipeline stage. All statistics are stage 11's ([11_contrasts](../../11_contrasts/README.md)); nothing is re-fitted here.

## Run

From this directory, in this order:

```bash
micromamba run -n analysis python3 analysis_scripts/count_features.py     # counts, checked against stage 11's summary
micromamba run -n analysis python3 plotting_scripts/fig1d_counts.py
micromamba run -n analysis python3 plotting_scripts/figS2_S3_ma.py
micromamba run -n analysis python3 plotting_scripts/figS4_medip.py
micromamba run -n analysis python3 analysis_scripts/build_data_file.py    # one TSV per sheet
micromamba create -f analysis_scripts/xlsx_env.yml                        # once; openpyxl is not in `analysis`
micromamba run -n xlsx python3 analysis_scripts/write_xlsx.py             # about 45 s
```

`analysis_scripts/contrasts.py` holds the contrast definitions and table loading used by the other scripts.

## Inputs

| Input | Used for |
|---|---|
| `11_contrasts/results/{rna,mirna}_*.tsv`, `medip_fc_*_ncbi.tsv`, `summary_counts.tsv` | everything; contrasts 4–5 are the 12-library fits, MeDIP is the duplicates-excluded variant |
| `03_functional_annotation/results/AgraG.emapper.annotations.gz` | gene annotation |
| `05_miRNA_prediction/results/mirna_info.tsv`, `07_miRNA_counts/results/mirna_counts.tsv` | miRNA annotation, raw counts |
| `analysis/gene_id_liftover/outputs_raw/maker_to_AgraG.tsv` | old MAKER ids (untracked; run that topic's script if absent) |
| `00_setup/sample_sheet.tsv` | sample sheet |

## Outputs

| File | Content |
|---|---|
| `outputs_raw/de_counts.tsv`, `medip_counts.tsv` | the counts drawn and quoted |
| `plots_and_tables/Figure_1d`, `Supplementary_Figure_S2`, `_S3`, `_S4` | figures, PNG and PDF |
| `plots_and_tables/FIGURE_LEGENDS.md` | legends |
| `plots_and_tables/Supplementary_Data_File/` | 18 sheets as TSV (gzipped above 5,000 rows); `00_README.tsv` defines the columns |
| `plots_and_tables/Supplementary_Data_File.xlsx` | the same 18 sheets in one workbook (28 MB, not committed) |

## What the figures show

Adjusted p < 0.05, up / down in group A; in brackets, those with |log2FC| ≥ 1 (unshrunken).

| | Change vs Static | Origin | Destination | V→M vs V→V | M→V vs M→M |
|---|---|---|---|---|---|
| RNA genes | 2 / 1 (2 / 1) | 144 / 198 (66 / 59) | 1,718 / 1,604 (284 / 276) | 598 / 720 (215 / 250) | 603 / 498 (233 / 164) |
| miRNAs | 0 / 0 | 11 / 9 (2 / 0) | 73 / 65 (26 / 36) | 32 / 33 (24 / 17) | 25 / 27 (15 / 17) |

- Destination has the most differential features in both assays, Origin about a tenth as many genes, and Change vs Static almost none. Most Destination genes change less than 2-fold.
- MeDIP lists (gene body, same direction against opposite direction): 48 / 40, 42 / 46 and 40 / 48 for contrasts 1–3. The matched pairs are uncorrelated (Spearman −0.019, 0.022, 0.019), so the lists carry no evidence of differential methylation.
- MeDIP contrasts 1 and 3 are not independent: their pairs are the same with one ratio inverted, so the listed genes of one are exactly the opposite-direction genes of the other, in all four elements.

## Differences from the published figures

- Adjusted p < 0.05 replaces unadjusted p, and shading shows effect size (2-fold) instead of p tiers.
- Contrasts 1 and 4 are group A over group B like the rest; the published S2 and S3 had them reversed.
- MeDIP has no p-values, and its panels show the opposite-direction counts and the pair agreement. S4 covers gene bodies, exons, introns and one promoter window, as in stage 11, not the 100 bp and 1 kb promoters.
- The bar summaries inside S2–S4 are dropped: Figure 1d and the numbers in each panel give the counts.

The MA plots use stage 11's `log2FC_shrunk` (`lfcShrink`, type `normal`). This prior shrinks hard where a contrast has little signal: AgraG017240 in Change vs Static goes from −2.58 to −0.37. Quote effect sizes from the unshrunken `log2FC` with its standard error.
