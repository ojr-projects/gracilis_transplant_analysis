# analysis/methylome

Manuscript analysis, not an audited pipeline stage. Plots of the stage 09 gene-model methylome tables; free to change.

Scripts read `09_methylome_models/results/models/` (duplicates excluded, 1 kb promoter; tables defined in the [stage 09 README](../../09_methylome_models/README.md)), and figure 7 also reads library sizes from stage 08. They write only here. No subdirectories; intermediates would be named `_*` and are not committed (there are none at present).

```bash
cd analysis/methylome && for f in fig*.py; do micromamba run -n analysis python $f; done
```

## Scripts

| Script | Reads | Draws |
|---|---|---|
| `style.py` | – | nothing; shared palette, type, template axis, table loading and checks |
| `fig1_occurrence_profile.py` | `occurrence_profile_ncbi.tsv` | figure 1 |
| `fig2_depth_over_input.py` | `mean_depth_profile_ncbi_over_input.tsv` | figure 2 |
| `fig3_group_differences.py` | `odds_ratios_ncbi.tsv` | figure 3 |
| `fig4_expression_deciles.py` | `expr_decile_over_input_{bygene,rankaligned}.tsv`, `expr_decile_depth_rankaligned.tsv` | figure 4 and its companion |
| `fig5_cpg_oe.py` | `cpg_oe_profile.tsv` | figure 5 |
| `fig6_intron_3prime.py` | `intron3p_occurrence_ncbi.tsv` | figure 6 |
| `fig7_group_differences_depth_adjusted.py` | `occurrence_profile_by_library.tsv`, `mean_depth_profile_ncbi_over_input.tsv` (printed cross-check), `08_MeDIP_mapping/results/mapping_summary.tsv` (`nondup_reads`) | figure 7; writes `depth_adjusted_differences.tsv` and prints the summaries |
| `fig_composite.py` | through scripts 1, 2, 4 and 5 | composite |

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
