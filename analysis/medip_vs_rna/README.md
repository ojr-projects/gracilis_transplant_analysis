# analysis/medip_vs_rna

Is a gene's methylation (MeDIP level, or its variation between libraries) related to how variable its expression is? Manuscript analysis, not an audited pipeline stage. Definitions, tests, controls and the reading rule were fixed in [design_note.md](design_note.md) before the joint tests were run; `exploratory.py` came after.

"Flux" is the variance of a gene's VST expression over the 12 RNA libraries. "Level" is log2 MeDIP over Input. Tests are partial Spearman correlations adjusted for expression, lengths, Input density, CpG density and GC.

## Run order

From the repo root; the scripts work from any directory. Python uses the `analysis` environment and R uses `r`.

```bash
A=analysis/medip_vs_rna/analysis_scripts
for f in build_medip_table medip_noise medip_split_gene; do micromamba run -n analysis python $A/$f.py; done
micromamba run -n r Rscript $A/rna_flux.R
for f in power_sim run_tests exploratory; do micromamba run -n analysis python $A/$f.py; done
micromamba run -n analysis python analysis/medip_vs_rna/plotting_scripts/fig_level_vs_flux.py
```

`analysis_scripts/common.py` holds the shared loading, adjustment, nulls and MeDIP noise model. The figure script takes its palette and type from `../common/style.py`.

## Outputs

| In `outputs_raw/` | Written by | Holds |
|---|---|---|
| `medip_table.tsv.gz` (not committed) | `build_medip_table.py` | per gene and element: MeDIP and Input counts, length, CpG, GC, flags |
| `medip_noise.tsv`, `medip_reliability.tsv`, `medip_trends.tsv` | `medip_noise.py` | between-library MeDIP variance beyond counting noise; read-split reliability; library-specific efficiency trends |
| `medip_split_gene.tsv` | `medip_split_gene.py` | agreement of the deviations between introns 1 and 2, and between neighbouring genes |
| `rna_flux.tsv.gz` (not committed) | `rna_flux.R` | per gene: expression level, flux (total, between and within groups), dispersions, simulated control |
| `power_variance_test.tsv` | `power_sim.py` | power of the variance-against-variance test |
| `results_tests.tsv`, `results_signed.tsv`, `results_grid.tsv` | `run_tests.py` | registered tests and controls; signed co-variation; 10 x 10 decile grids |
| `results_exploratory.tsv`, `results_flux_by_level.tsv`, `signed_nulls.npz` | `exploratory.py` | exploratory tests; flux by methylation quintile; re-pairing nulls for the figure |

| In `plots_and_tables/` | Shows |
|---|---|
| `medip_vs_rna_level_flux` | main result: decile grid, size of the difference, tests and controls |
| `medip_vs_rna_variance_signed` | what four libraries can and cannot show: MeDIP noise, variance against variance, signed co-variation |

## Main result

Genes with higher gene-body methylation have less variable expression (P1: partial rho = -0.33, 21,955 genes, Holm p = 0.0015). The sign holds in all five expression quintiles and the simulated-expression control is null (-0.003). After adjustment, expression variance in the most methylated fifth is about 2.8 times lower than in the least methylated fifth (log2 difference -1.48). The relation is much weaker for the 1 kb promoter (-0.04).

## Caveats

- It is a correlation between genes. The null does not protect against unmeasured gene properties such as age, function or tissue specificity.
- The Input-density control is not zero (-0.15). P1 passes the registered rule (more than twice the control) only narrowly.
- It is mostly about variability in general, not response to the transplant: between-group flux given within-group flux gives -0.10.
- Variance against variance (P2) is very small (rho = 0.04). The raw comparison of CVs gives 0.43, but noise-only simulated MeDIP gives 0.40, so that figure is counting noise and should not be quoted as biology.
- Signed co-variation of the paired libraries (P3) is small (r = 0.06) and its p is the smallest that 24 re-pairings allow (1/24). It is as strong in genes with IP at background, so it cannot be put down to methylation rather than DNA copy number.
- There is one MeDIP library per group, each a pool of three worms matching one RNA library.
