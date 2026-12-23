# analysis/methylome

Manuscript analysis, not an audited pipeline stage. Plots of the stage 09 gene-model methylome tables; free to change.

Scripts read `09_methylome_models/results/models/` (duplicates excluded, 1 kb promoter; tables defined in the [stage 09 README](../../09_methylome_models/README.md)), figure 7 also reads library sizes from stage 08, and figure 8 reads the inputs listed for `cpg_deciles.py`. They write only in this directory, and run from any working directory.

| Directory | Holds |
|---|---|
| `analysis_scripts/` | `depth_adjusted_differences.py`, `cpg_deciles.py` |
| `outputs_raw/` | `depth_adjusted_differences.tsv`; `cpg_counts.npz` (52 MB, not committed, rebuilt by `cpg_deciles.py` if absent) |
| `plotting_scripts/` | one script per figure, and the composite |
| `plots_and_tables/` | the figures |

The palette, type, template axis and table loading are in `../common/style.py`.

```bash
cd analysis/methylome && for f in analysis_scripts/*.py plotting_scripts/fig*.py; do micromamba run -n analysis python $f; done
```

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
