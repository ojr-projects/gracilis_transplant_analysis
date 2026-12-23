# analysis/mirna_network

Manuscript figures on miRNA discovery, the predicted miRNA-target network, its expression test and co-enrichment. Not an audited stage; reads the results of stages 05, 06, 07, 11 and 12 and `handoff/genome/` (`gene_info.tsv`, `utr3.fa`, md5-checked against stage 06) and writes only here.

## Run

```bash
cd analysis/mirna_network && export MAMBA_ROOT_PREFIX=~/mamba
for f in analysis_scripts/0*.py plotting_scripts/fig_*.py; do ~/bin/micromamba run -n analysis python3 $f; done    # 01 takes 30 s, 02 about 3 min
```

`01_stream_networks.py` needs stage 06's `control_networks.tsv.gz` (gitignored, 181 MB, sha256 in the stage 12 README). Nothing is random.

| Script | Writes |
|---|---|
| `analysis_scripts/netlib.py` | nothing: paths and loaders; imports stage 12's `lib12.py` |
| `analysis_scripts/01_stream_networks.py` | `gene_degree.tsv.gz`, `degree_histograms.tsv`, `target_masks.npz` (3 MB, not committed), `network_target_totals.tsv`, `mirna_opposite.tsv`, `mirna_opposite_pooled.tsv`. Stops if edge counts differ from stage 06 or target totals differ from stage 12 |
| `analysis_scripts/02_coenrichment.py` | `coenrichment.tsv`, `coenrichment_controls.tsv`, `coenrichment_sets.tsv`, `coenrichment_sets_by_direction.tsv` |
| `plotting_scripts/nstyle.py` | nothing: colours of this topic (real network magenta, control networks grey) |
| `plotting_scripts/fig_mirna_discovery.py` | `supp_mirna_discovery` |
| `plotting_scripts/fig_target_network.py` | `supp_target_network`, `fig3c_network_degree` |
| `plotting_scripts/fig_network_signal.py` | `supp_network_signal`, the consolidated figure; imports panels from the scripts of the detailed figures below |
| `plotting_scripts/fig_network_test.py` | `supp_network_test` (detailed) |
| `plotting_scripts/fig_differential_mirnas.py` | `supp_origin_mirna_targets`, `supp_destination_mirna_targets` (detailed), `differential_mirna_targets.tsv` |
| `plotting_scripts/fig_coenrichment.py` | `supp_coenrichment` (detailed), `coenrichment.tsv` (copy of the result table) |

Legends: `plots_and_tables/FIGURE_LEGENDS.md`.

## Figures for the manuscript

`supp_mirna_discovery`, `supp_target_network` (its panel e alone is `fig3c_network_degree`, also imported by `analysis/methylome`) and `supp_network_signal`. The last one reports the null result in one figure; `supp_network_test`, `supp_origin_mirna_targets`, `supp_destination_mirna_targets` and `supp_coenrichment` are its detailed versions.

| Panel of `supp_network_signal` | Shows | Result |
|---|---|---|
| a | pre-registered network test, five contrasts | p 0.10-0.87 |
| b | targets of significant miRNAs against non-targets | p 0.12-0.95 |
| c | targets changing opposite to the miRNA, pooled, real / control mean | Origin up 1.11, down 0.99 (p 0.26, 0.54); Destination up 0.99, down 0.92 (p 0.69, 1.00) |
| d | GO co-enrichment, primary test | Holm p 1 in all four contrasts |
| e | GO sets called without correction against target number, eight blocks overlaid | ρ 0.93-0.96 within blocks; the predicted network follows the trend |
| f | exploratory: GO co-enrichment, opposite directions only | Destination 50 against 29.8 (p 0.0099), VM vs VV 12 against 6.0 (p 0.020) |

Panel f is included, shaded and labelled exploratory, because it is the one count above its controls and a null figure that left it out would report selectively. The reasons for caution are in its legend and at the end of this file.

## Key numbers

- **Discovery.** 1,145 candidate loci, 1,137 after the rRNA/tRNA screen, 732 kept (724 at score >= 4, 8 conserved at score >= 1), 591 distinct mature arms (264 conserved in 70 families, 327 novel) and 379 star arms: 970. miRDeep2 estimates 85% true positives at the cut-off. Conserved mature arms take 97.8% of miRNA reads, novel 1.3%, star 0.9%; the ten most abundant arms take 58% (54-61% by library), Mir-2685-P1-3p alone 25%. 53% of small-RNA reads are assigned to the set.
- **Network.** 343,667 miRNA-gene pairs against 290,458 in the control networks (278,494-305,190), ratio 1.18. The typical miRNA is barely above its controls (median ratio 1.05; 51 of 591 at p < 0.05, about 30 expected). Median edges per gene 8 (controls 7), per miRNA 485 (397). Edges per gene follow 3'UTR length, equally in the control networks.
- **Signal test (stage 12).** No contrast passes (p 0.10-0.87).
- **Opposite-direction targets.** Of the significant mature arms, 2 of 19 (Origin) and 2 of 92 (Destination) have more targets changing in the opposite direction than their control seeds at p < 0.05, none after BH (smallest 0.28 and 0.65). Pooled: no excess; for the 29 miRNAs higher in Macela soil the fraction is below all 100 controls (6.4% against 7.0%), the wrong way for repression.
- **Co-enrichment.** Below.

The degree plot in stage 06 was drawn on the provisional annotation; use the one here. Panel d of `supp_target_network` redraws stage 06's `network_enrichment_by_class` table (final annotation).

## Co-enrichment: design (written 2026-12-23, before the co-enrichment was computed)

**Exploratory.** The stage 12 network signal test failed in all five contrasts, so under the pre-registered design (docs/WORK_PLAN.md, stage 12) co-enrichment is reported as a negative or descriptive result and is not interpreted as regulation, whatever it shows.

**What was known when this was written.** All stage 12 results, including the miRNA-target tables, and the stage 12 audit's finding that dividing the overlaps by the total number of targets removes every GO set at BH < 0.05 in the two blocks with most hits (MVvMM down, VMvVV up). No co-enrichment count had been computed.

**Question.** Are more gene sets enriched both among RNA-seq differential genes and among predicted targets of differential miRNAs than when the miRNAs' seeds are replaced by composition-matched control seeds?

- **Sets:** `12_functional_enrichment/results/gene_sets.tsv.gz` with stage 12's size bounds and backgrounds (`lib12.GeneSets.restrict`).
- **RNA side (fixed):** sets at adjusted p < 0.05 in stage 12's over-representation of the differential genes, both directions together (`rna_ora.tsv.gz`, `tested_direction = both`).
- **Target side:** genes with an edge from any mature-arm miRNA at adjusted p < 0.05 in the contrast, up and down together. Background: genes tested in the RNA contrast, with a scanned 3'UTR and at least one annotation from the source. A set is enriched if its one-sided hypergeometric p, conditional on the number of targets in the background, is < 0.01 with at least 3 target genes. The same rule is applied to the real network and to each of the 100 control networks, each with its own number of targets.
- **Statistic:** number of sets enriched on both sides, among the sets tested on both.
- **Null:** the same count in each control network. The RNA side does not change. One-sided empirical p = (1 + controls with a count >= the real one) / 101.
- **Primary family:** GO in the four contrasts that have significant miRNAs (OvO, DvD, VMvVV, MVvMM), Holm-adjusted over the four. SvC has no significant miRNA and is not testable. KEGG, COG and Pfam are secondary, Benjamini-Hochberg over the 12.
- **Sensitivity (reported, not part of the decision):** target side at BH < 0.05 within network and source; RNA side from CAMERA at adjusted p < 0.05 (stage 12's primary RNA test); opposite directions only (RNA down with targets of up miRNAs, RNA up with targets of down miRNAs).
- **Residual dependence on target number.** The hypergeometric test conditions on the number of targets, but targets are biased to genes with long 3'UTRs in every network, and more targets give more power to see that bias. So the Spearman correlation between target number and count over the control networks is reported, and the empirical p is repeated against the 25 control networks closest to the real one in target number (smallest possible value 1/26).

## Co-enrichment: result (2026-12-23)

**Primary and secondary tests: no excess.** Every adjusted p is 1.

| Contrast | RNA sets | GO sets on both sides | control mean (range up to) | p | Holm p |
|---|---|---|---|---|---|
| OvO | 7 | 1 | 2.1 (3) | 0.88 | 1 |
| DvD | 78 | 10 | 10.2 (17) | 0.55 | 1 |
| VMvVV | 42 | 7 | 5.5 (11) | 0.26 | 1 |
| MVvMM | 118 | 10 | 11.5 (22) | 0.70 | 1 |

Smallest unadjusted p over KEGG, COG and Pfam: 0.17. The dependence on target number is gone (Spearman between -0.09 and 0.23 for GO, against 0.93-0.96 for the stage 12 statistic), and the 25 nearest controls give the same answer.

**One sensitivity definition is above its controls.** With opposite directions only, GO gives 50 sets in DvD (controls 29.8, maximum 44; p = 0.0099, the smallest possible) and 12 in VMvVV (controls 6.0; p = 0.020); with the 25 nearest controls both are 0.038. OvO (0.45) and MVvMM (0.71) show nothing. A control added after seeing this, not in the design: the same count for matching directions is not raised (DvD 35 against 29.0, p = 0.23; VMvVV 4 against 7.1, p = 0.94). It does not change the conclusion: the definition was declared as not part of the decision, it is one of several looks (Holm over its own four contrasts: 0.040 and 0.059), 25 of the 50 DvD sets (largely immune, signalling and transcription terms) also appear in at least half of the control networks, KEGG does not repeat it, and at the level of genes targets do not move the opposite way more often than control targets do. It is a lead at most.
