# analysis/functional

Functional figures for the gene expression results: Figure 4, three supplementary figures, and an overview intended for a response to reviewers. Not an audited pipeline stage. Gene statistics are stage 11's and set statistics stage 12's; the only further tests are listed under Notes.

## Run

From this directory, in this order (about a minute in total):

```bash
export MAMBA_ROOT_PREFIX=~/mamba
for f in analysis_scripts/0*.py plotting_scripts/fig*.py; do ~/bin/micromamba run -n analysis python3 $f; done
```

`04_rh_loci.py` also needs `blastp` and `blastn` on the PATH (NCBI BLAST+ 2.12.0 was used). If `analysis/messages/outputs_raw/` is empty, run that topic's scripts `01` to `03` first.

| Script | Does |
|---|---|
| `analysis_scripts/common.py` | paths, readers, definition of the chaperone families |
| `analysis_scripts/01_gene_tables.py` | gene tables for Figure 4a, c, d, the body-surface and the polyamine/SAM figures; checks the gene master against stage 11 |
| `analysis_scripts/02_set_support.py` | which tests support each set of Figure 4b, overlaps between the sets, the polyamine/SAM genes tested as one set |
| `analysis_scripts/03_set_scores.py` | set scores per library, variance shares, numbers for `OPEN_LEADS.md` |
| `analysis_scripts/04_rh_loci.py` | Rh gene models: counts, protein and scaffold alignments, assembly gaps, summed counts |
| `analysis_scripts/05_rh_depth_map.sh`, `05_rh_depth.py` | DNA read depth over the two Rh copies. The shell script is run once by hand: it downloads public reads (first 13 M of SRR36865213 read 1; MeDIP input SRR8450109) and maps them to the whole genome with bowtie2 (`--very-fast`; bowtie2 and samtools from bioconda, env `depth`). The Python script reads the BAMs (`RH_DEPTH_DIR`) and writes `rh_depth_summary.tsv` and `rh_depth_windows.tsv`, which are committed, so the figure does not need the BAMs |
| `plotting_scripts/panels.py` | shared panel elements (markers, one-gene panels) |
| `plotting_scripts/figure4.py`, `figS_body_surface.py`, `figS_rh_genes.py`, `figS_polyamine_sam.py`, `fig_overview_sets.py` | the figures |

## Inputs

| Input | Used for |
|---|---|
| `11_contrasts/results/rna_*.tsv`, `rna_normalised_counts.tsv` | fold changes, standard errors, p-values, counts |
| `12_functional_enrichment/results/gene_sets.tsv.gz`, `rna_camera.tsv.gz`, and `lib12.py` | set members, check of the primary test, the CAMERA function |
| `analysis/messages/outputs_raw/gene_master.tsv.gz`, `enrichment_joined.tsv.gz`, `module_scores_by_library.tsv` | joined gene and set tables; check of the scores |
| `analysis/messages/plots_and_tables/candidate_groups.tsv`, `polyamine_SAM_by_KO.tsv` | members of the candidate families and enzymes |
| `handoff/genome/` (`genome.fa`, `genes.gtf`, `proteins.faa`) | Rh loci |

## Outputs

In `plots_and_tables/`, each figure as PNG and PDF: `Figure_4`, `Supplementary_body_surface_genes`, `Supplementary_Rh_genes`, `Supplementary_polyamine_SAM`, `Overview_gene_sets_by_library`; `FIGURE_LEGENDS.md`; `OPEN_LEADS.md`. The tables behind every panel are in `outputs_raw/`.

## Key numbers

| Panel | Numbers | Table |
|---|---|---|
| 4a | 571 genes significant in both single transplants, all with the same response to soil (333 higher, 238 lower in Furnas soil); r = 0.96 between origins among them; median ratio of response, Furnas over Macela origin, 1.03; 26 chaperones, 24 higher. Drawn with shrunken fold changes (stage 11 `log2FC_shrunk`); 1,277 genes significant in one transplant only; r = 0.60 over all genes | `two_transplants_counts.tsv` |
| 4b | HSP70 and HSP90 pass all four tests for Destination; HSP70 also in both single transplants; small HSPs pass all but over-representation. Glutathione, RIG-I-like and SOX/HMG-box sets (lower) and EGR (higher) pass three and fail the estimated correlation. P450 passes three for Origin | `set_support.tsv` |
| 4c | Significant for Destination: HSP70 8 of 11, HSP90 4 of 5, DNAJ 12 of 60, small HSPs 8 of 30, co-chaperones 14 of 30, chaperonins 5 of 13; 47 of these 51 are higher in Furnas soil | `chaperones_destination.tsv` |
| 4d | HSC70 AgraG018919 (+1.45), HSP90 AgraG018933 (+2.49), P4HA2-like AgraG021196 (+3.95), Rh channel AgraG013891 (+2.86), ISYNA1 AgraG012575 (+3.20), C-type lectin AgraG023131 (−2.05) | `shown_genes_by_library.tsv` |
| Body surface | 12 picked genes; significant members per family: Rh 1 of 6, aquaporins 3 of 32, pump 6 of 16, prolyl hydroxylases 3 of 9, ferritins 2 of 6, globins 3 of 17, ZIP 6 of 24 | `body_surface_families.tsv` |
| Rh | AgraG013891 +2.86 (7.2-fold), same in both origins (+2.75, +2.96); origin ratios 2.01, 0.28 and 0.32 for the three other models, 0.93 for their sum | `rh_genes.tsv`, `rh_near_identical_origin.tsv` |
| Polyamine/SAM | 13 of 28 significant (12 higher, 1 lower), largest +0.77 | `polyamine_SAM_destination.tsv`, `polyamine_SAM_set_test.tsv` |
| Overview | share of variance with soil 49–83% for the eight soil sets; P450 47% with origin; 48–76% between libraries of a treatment for the sets that follow neither | `set_scores_by_library.tsv` |

## Notes

- **Sample size.** Three libraries per treatment, and the mesocosm is the unit of replication. A gene that is not significant has not been shown to be unchanged.
- **Whole-worm RNA.** A change can reflect a different mix of tissues as well as regulation.
- **Several stressors at once.** Furnas soil is warm, rich in CO₂ and metals and low in oxygen. Chaperones respond to several of these, so the figures speak of a chaperone response, not a heat response.
- **CAMERA rests on a fixed inter-gene correlation of 0.01.** With the correlation estimated per set and 8 residual degrees of freedom, one primary call in the whole analysis survives (HSP70, V→M vs V→V). The version in Figure 4b uses G − 2 degrees of freedom and was added after the results were seen.
- **Selection.** The sets and genes shown were chosen after seeing the results. Figure 4c draws significant genes only and gives the number tested.
- **Chaperone families** use Pfam domains, plus names for co-chaperones and chaperonins (`common.py`). Thirteen HSPA12-type genes lack the HSP70 domain and are not counted as HSP70.
- **Rh genes and origin.** The three models that differ between origins are two copies of one gene on two scaffolds (the second split into two models by assembly gaps), and their sum does not differ. DNA read depth in the sequenced Furnas worm (0.99 and 0.63 of flank depth) shows two places in the genome, the second at reduced dosage; a copy-number difference between populations is suggested, not shown. The figure does not claim an origin effect on Rh regulation. See `plots_and_tables/OPEN_LEADS.md`.
- **Tests made here:** CAMERA on the 28 polyamine/SAM genes (stage 12's function, p not adjusted), and a t-test between origins on the summed Rh counts. Both are descriptive.
