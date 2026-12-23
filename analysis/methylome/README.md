# analysis/methylome

Manuscript analysis, not an audited pipeline stage. Plots of the stage 09 gene-model methylome tables; free to change.

Scripts read `09_methylome_models/results/models/` (duplicates excluded, 1 kb promoter; tables defined in the [stage 09 README](../../09_methylome_models/README.md)), figure 7 also reads library sizes from stage 08, and figure 8 reads the inputs listed for `cpg_deciles.py`. The manuscript figures (next section) also read stage 10 counts and `../medip_vs_rna/outputs_raw/medip_table.tsv.gz`. They write only in this directory, and run from any working directory.

| Directory | Holds |
|---|---|
| `analysis_scripts/` | `depth_adjusted_differences.py`, `cpg_deciles.py`, `occurrence_at_common_depth.py`, `methylation_threshold.py`, `methylation_classes_by_expression.py` |
| `outputs_raw/` | their tables; `cpg_counts.npz` (52 MB, not committed, rebuilt by `cpg_deciles.py` if absent) |
| `plotting_scripts/` | one script per figure, and the composite |
| `plots_and_tables/` | the figures; `FIGURE_LEGENDS.md` for the manuscript ones |

The palette, type, template axis and table loading are in `../common/style.py`.

```bash
cd analysis/methylome
for f in cpg_deciles depth_adjusted_differences occurrence_at_common_depth methylation_threshold methylation_classes_by_expression; do
  micromamba run -n analysis python analysis_scripts/$f.py; done
for f in plotting_scripts/fig*.py; do micromamba run -n analysis python $f; done
```

`methylation_threshold.py` takes about 2 minutes and needs `cpg_counts.npz` and the `medip_vs_rna` table.

## Manuscript figures

Legends are in [plots_and_tables/FIGURE_LEGENDS.md](plots_and_tables/FIGURE_LEGENDS.md). Figures 1 to 8 and the composite, described further down, are the exploratory builds behind them.

| File | Script | Is |
|---|---|---|
| `fig3a_expression_deciles`, `fig3b_occurrence_profile` | `fig3ab_main_panels.py` | main Figure 3a and 3b, separately |
| `fig3_main_ab`, `fig3_main_abc` | `fig3ab_main_panels.py` | 3a and 3b with room below for c; all three. Panel c is drawn by `../mirna_network/plotting_scripts/fig_target_network.py` (`degree`), imported here, so rerun this script if that panel changes |
| `figS10_intron_3prime_occurrence` | same name | S10 |
| `figS12_depth_effect` | same name | S12, and the library-depth supplementary |
| `figS14_methylation_threshold` | same name | S14 |

**Occurrence at a common depth (3b, S10, S12).** The observed curves are shown beside curves adjusted to the geometric mean depth (1.59 M reads), rather than with depth in the legend alone, because the reader then sees that the offsets go while the shape stays. The adjustment is the fitted slope described under figure 7 (0.625), turned back into a fraction. S10 uses the template's slope; a slope fitted to the intron positions alone is 0.631. The mean gap between the highest and lowest library falls from 0.075 to 0.012 on the template and from 0.084 to 0.008 in the introns.

**Read thinning (S12f).** The slope is fitted to the same four libraries, so it cannot by itself show that depth is the cause. Thinning can: from the stage 10 counts, the expected fraction of genes that keep at least one read when a random part of a library is retained is the mean of 1 − (1 − q)^n. It has no fitted parameter. It is calculated, not a down-sampling of reads; no such series exists. MM thinned to the VV depth gives 0.473 of promoters and 0.892 of gene bodies, against 0.475 and 0.889 observed in VV.

**What is left after adjustment.** Origin and Destination average an odds ratio of 1.01. Change vs Static goes from 0.89 to 0.97 and the interaction from 1.24 to 1.07, with 1.18 on average in the 5′ UTR. Thinning shows the same: at the VV depth the VM and MV libraries have slightly fewer promoters with a read (0.456) than VV and MM (0.475, 0.473). Over Input the interaction is 1.02. With one library per group this remainder cannot be told from differences between libraries in enrichment or duplication.

## Scripts

| Script | Reads | Draws |
|---|---|---|
| `fig1_occurrence_profile.py` | `occurrence_profile_ncbi.tsv` | figure 1 |
| `fig2_depth_over_input.py` | `mean_depth_profile_ncbi_over_input.tsv` | figure 2 |
| `fig3_group_differences.py` | `odds_ratios_ncbi.tsv` | figure 3 |
| `fig4_expression_deciles.py` | `expr_decile_over_input_{bygene,rankaligned}.tsv`, `expr_decile_depth_rankaligned.tsv` | figure 4 and its companion |
| `fig5_cpg_oe.py` | `cpg_oe_profile.tsv` | figure 5 |
| `fig6_intron_3prime.py` | `intron3p_occurrence_ncbi.tsv` | figure 6 |
| `depth_adjusted_differences.py` | `occurrence_profile_by_library.tsv`, `mean_depth_profile_ncbi_over_input.tsv` (printed cross-check), `08_MeDIP_mapping/results/mapping_summary.tsv` (`nondup_reads`) | nothing; writes `depth_adjusted_differences.tsv` and prints the summaries |
| `fig7_group_differences_depth_adjusted.py` | through `depth_adjusted_differences.py` (unrounded values of the same table) | figure 7 |
| `cpg_deciles.py` | per-gene depth profiles (`handoff/methylome/run_details/per_gene_profiles/`), genome and feature BEDs (`handoff/genome/`), `rna_counts.tsv`, stage 09 CpG tables and `renoo2.py` (binning functions) | nothing; rebuilds the per-gene decile model and CpG counts for figure 8 and stops if they do not match stage 09 |
| `fig8_expression_deciles_cpg_normalised.py` | through `cpg_deciles.py` | figure 8 and its stratified companion; prints the descriptive tables |
| `fig_composite.py` | through the scripts of figures 1, 2, 4 and 5 | composite |

## Figures (PNG at 300 dpi and PDF)

| Figure | Shows |
|---|---|
| `fig1_occurrence_profile` | Fraction of genes with any MeDIP signal in each bin, per group. |
| `fig2_depth_over_input` | log2 MeDIP over Input depth per group. Cells with thin Input would carry a small `x`; none is flagged. |
| `fig3_group_differences` | Per-bin log2 odds ratios of occurrence, group A over group B, for Origin, Destination, Change vs Static, and the interaction. |
| `fig4_expression_deciles` | log2 MeDIP over Input by expression decile: a, per gene; b, the rank-aligned construction of the original publication. |
| `fig4_expression_deciles_as_published` | The rank-aligned construction as summed depth, not divided by Input: the quantity in the original Fig. 3a. |
| `fig5_cpg_oe` | CpG observed/expected from the genome; same x axis and width as figures 1 and 2. |
| `fig6_intron_3prime` | Per-base occurrence over the last 200 bp of introns longer than 200 bp; introns 1 and 2 are pooled in the table. |
| `fig7_group_differences_depth_adjusted` | The contrasts of figure 3 on the complementary log-log scale: unadjusted, with library depth as a fixed offset, and with one fitted depth slope. |
| `fig8_expression_deciles_cpg_normalised` | log2 MeDIP over Input by expression decile (per gene): a, as in figure 4a; b, divided by CpG density. Same y scale. |
| `fig8_expression_deciles_cpg_stratified` | log2 MeDIP over Input against expression decile within tertiles of local CpG density, one panel per feature. |
| `fig_composite` | a, figure 1; b, figure 2; c, figure 4a; d, figure 5. 180 mm wide. |

## Reading them

- The template has 9 features of 20 proportional bins each. Features are binned separately and not every gene has all of them, so lines are broken at feature boundaries.
- Group colour is origin (V blue, M vermillion); line style is destination (V solid, M dashed).
- Everything is descriptive. There is one pooled MeDIP library per group, so no replication, no error bars and no significance marks.
- **Occurrence depends on library depth** (figures 1, 3 and 6). Usable reads are VV 1.27 M, MV 1.49 M, VM 1.54 M and MM 2.18 M (`08_MeDIP_mapping/results/mapping_summary.tsv`), the same order as the occurrence curves. The odds ratios are close to constant along the template and have the signs that read numbers alone would give. They should not be read as treatment effects; figure 7 adjusts for depth. Figure 2 uses depth-normalised coverage, and there the groups nearly coincide.
- One Input library is shared by all groups, so dividing by it corrects the shape of a profile, not the differences between groups.

## Depth adjustment (figure 7)

With occurrence p per library and bin, y = ln(−ln(1 − p)); under a Poisson model of reads falling in a bin, y = ln(rate) + ln(depth). Depth is `nondup_reads`. The fixed offset subtracts ln(depth). The fitted slope subtracts β·ln(depth), with one β for all 180 bins and one intercept per bin; β = 0.625. A β below 1 means occurrence rises more slowly than reads, as expected when coverage is uneven across genes. Contrasts are differences of group means of y in log2 units, and the interaction is (VV − VM) − (MV − MM).

**What can be identified.** With one library per group, a uniform difference between groups cannot be separated from library depth, and the fitted slope absorbs any true global difference that is collinear with depth. Only structure along the template is informative, and both adjustments subtract one constant per library, so they shift each contrast as a whole and leave its shape and its across-bin SD unchanged.

On this scale the interaction is exactly −2 × Change vs Static, so panels c and d carry the same information.

`depth_adjusted_differences.tsv`: one row per bin; columns are `{contrast}_{unadjusted,fixed_offset,fitted_slope}` in log2 units, with OvO = Origin, DvD = Destination and SvC = Change vs Static.

## CpG normalisation (figure 8)

The stage 09 per-gene CpG table holds observed/expected ratios only, so CpG counts and bin lengths are recounted from the genome with stage 09's binning functions. They reproduce its pooled sums and per-gene ratios.

- **Normalised profile.** log2 of the over-Input ratio (stage 09 pseudocount rule) minus log2 of the cell's CpG density (CpGs per bp, summed over the decile's genes) relative to the whole template. This assumes signal is proportional to CpG density. MeDIP enrichment is not linear in CpG density, and here signal does not rise steadily with density in any feature, so the panel is an approximation: read it as signal per CpG, not as corrected methylation.
- **Stratified view.** Makes no such assumption. Gene-bins are split into tertiles of local CpG density, with cut points per feature pooled over deciles. Local density is the density in the 201 bp around each base, averaged over the bin, because CDS bins are only about 7-10 bp long and roughly half or more hold no CpG. Each point is a ratio of mean depths over its cell, with the stage 09 pseudocount, not a mean of per-bin ratios.
- **Thin cells.** A stratified cell is left out if it has fewer than 25 gene-bins (the stage 09 threshold) or fewer than 25 distinct genes with Input coverage. None is: the smallest has 3,336 gene-bins and 346 genes.

## Gene-body methylation threshold (figure S14): method

Written 2026-12-23, before the classes were compared with expression and before any threshold was computed on the new data. Already known: MeDIP over Input is bimodal and falls with CpG o/e (`../medip_vs_rna`). Descriptive; no treatment contrast.

- **Genes.** Gene body at least 500 bp, not flagged by the stage 10 Input filter, at least 10 Input reads in the gene body. Counts and base composition are read from `../medip_vs_rna/outputs_raw/medip_table.tsv.gz` (stage 10 counts, genome sequence).
- **MeDIP level (primary).** log2 of mean reads per million over the four IP libraries, over Input reads per million; 0.5 reads are added to every count. Reads per million use the usable reads of stage 08. **MeDIP density (as in the old figure)**: log10 of the same mean, times the mean library size, per kb of gene body. The level is primary because dividing by Input removes copy number and mappability, which density keeps.
- **Reference.** CpG o/e over all introns of a gene, (CpG x length) / (C x G), for genes with at least 200 bp of intron. It uses the genome sequence only.
- **Reference classes.** Gaussian mixtures with 1 to 3 components, chosen by BIC. The boundary is the minimum of the fitted density between its two highest modes; if the fitted density has one mode, it is the point where the two components of the two-component fit are equally likely. Genes below it are CpG-depleted.
- **Threshold.** The MeDIP value with the largest Youden's J (sensitivity + specificity - 1) for the CpG-depleted class. Genes at or above it are called methylated.
- **Check from MeDIP alone.** The same mixture and minimum rule applied to the MeDIP level, without CpG.
- **Sensitivity.** Bootstrap over blocks of 50 neighbouring genes; CpG boundary moved by 0.05 either way and replaced by the two-component crossing; minimum Input 20 and 50 reads; Input density within 0.5 to 2 times the median (the old filter); duplicates kept; each IP library alone; CpG o/e from introns 1 and 2 only (the stage 09 features); density instead of level.

### Result

- 26,264 genes pass the filters and 25,472 of them have an intronic CpG o/e. Three components are selected for both measures, and both have two clear modes. For CpG o/e the third component is a broad 3.5% holding outliers.
- CpG o/e boundary 0.676; 48% of genes are CpG-depleted.
- **Threshold: log2 MeDIP over Input = −0.39** (bootstrap 95% interval −0.43 to −0.30), a ratio of 0.76. **54.0% of genes are called methylated** (52.2 to 54.6%).
- Against the CpG classes: AUC 0.835, sensitivity 0.87, specificity 0.76, agreement 81.7%, kappa 0.64. 12% of genes are methylated without CpG depletion and 6% the reverse.
- MeDIP alone puts the boundary at −0.47 (55.4% methylated).
- Over the variants the fraction runs from 52.6% to 58.5%; the highest is for genes with at least 50 Input reads, a different gene set. 9% of genes lie within 0.25 log2 of the threshold, and 85% get the same call from all four libraries taken alone at the primary threshold.
- As read density the threshold is 2.39 reads per kb (53.4% methylated). It is not comparable with the old 12.8 per kb, which counted aligned bases including duplicates.

Two things did not go as written. In the two-component fits one component can lie inside the other, so the crossing is searched above the lower mean, not only between the means. For CpG o/e of introns 1 and 2 only, the boundary rule fails: outliers pull a mode to 1.49 and nearly all genes fall below it. That row is kept in the sensitivity table, and a row with the primary boundary was added after seeing this; the figure shows the latter.

Looked at afterwards (`methylation_classes_by_expression.tsv`): the methylated fraction rises from 19% in expression decile 1 to 72% in deciles 8 and 9, then falls to 62% in decile 10.
