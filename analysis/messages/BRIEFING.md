# What the new expression and enrichment results say, and what the functional figures could show

Briefing for the PI and co-authors, prepared 23 December 2026. No manuscript figure has been drawn. Two exploratory plots accompany the text.

## The short version

1. **The soil a worm lived in for the experiment dominates its RNA. Where it came from matters much less, and there is almost no sign of a general cost of being moved.** At adjusted p < 0.05 there are 3,322 genes for Destination, 342 for Origin and 3 for Change versus Static.
2. **All 571 genes that respond significantly in both single transplants change in opposite directions, which means they follow the soil.** None changes in the same direction.
3. **The best supported functional message is a chaperone (heat-shock protein) response in Furnas soil.** It appears in worms of both origins and passes more of our checks than any other result.
4. **Several of the largest single-gene changes fit the body-surface and gas-exchange story:** an Rh-family gas/ammonium channel, an aquaporin, a sodium pump and a collagen-modifying enzyme all rise at Furnas.
5. **Glutathione and detoxification genes fall at Furnas**, along with some innate-immune and developmental-regulator genes. This side is less certain than the chaperones.
6. **The long list of Origin enrichments (cilium, meiosis, proteasome) should not be a headline.** It probably reflects how much reproductive tissue was in a few of the samples.
7. **The old Figure 4 themes (circulatory system, epithelium, neuron development, ion transport) are not supported** in any contrast by our main test.

**Recommendation:** build the new Figure 4 around messages 1 to 3 (design A in section 6), keep the Rh-family supplementary figure but change its message to soil, and replace S7–S9 with one overview figure or drop them.

## How to read the evidence

**Groups.** Each group is origin then destination; V is Furnas (degassing) and M is Macela (reference). Each has three RNA and three miRNA libraries. Fold changes are log2 of the first-named group over the second, so +1 is a doubling.

| Contrast | Compares | Question |
|---|---|---|
| Destination (DvD) | worms living at Furnas over worms living at Macela | What does the soil do? |
| Origin (OvO) | worms from Furnas over worms from Macela | What does the source population do? |
| Change versus Static (SvC) | moved worms over worms kept in their own soil | Is there a general effect of moving? |
| VMvVV | Furnas worms moved to Macela over those that stayed | What happens on leaving Furnas? |
| MVvMM | Macela worms moved to Furnas over those that stayed | What happens on arriving at Furnas? |

Change versus Static is, arithmetically, also the test of whether the response to soil differs between origins. Its three genes therefore answer both questions.

**Tests.** "Significant" for a gene means adjusted p < 0.05. For gene sets we use three methods:

- **CAMERA** is the primary test. It asks whether a set shifts more than other genes do. It assumes genes in a set are only weakly correlated with each other (a fixed value of 0.01).
- **GSEA** asks a similar question but gives false positives when genes are co-regulated, so its agreement adds little.
- **Over-representation analysis (ORA)** asks whether a set holds more individually significant genes than expected.

**The CAMERA calls rest on the 0.01 assumption.** If the correlation is estimated from our own 12 libraries, only 1 of 899 calls survives: HSP70 in VMvVV. A more lenient version of that check, added after the results were seen, keeps 45 of the 899. I call it the *estimated-correlation check* below. About half of the 45 are chaperone or closely related sets, and no other theme comes close.

I also scored selected sets in each library and compared the groups with 12 data points (the *library-level test*). The sets were chosen after seeing the results, so these p values are descriptive.

| Contrast | Direction | CAMERA sets | also ORA | also estimated-correlation check | with no significant gene in that direction |
|---|---|---|---|---|---|
| Destination | up / down | 64 / 21 | 36 / 9 | 11 / 1 | 0 / 0 |
| Origin | up / down | 369 / 181 | 0 / 14 | 1 / 4 | 230 / 51 |
| Change versus Static | up / down | 50 / 6 | 0 / 0 | 1 / 1 | 50 / 6 |
| VMvVV | up / down | 42 / 49 | 9 / 13 | 4 / 13 | 1 / 0 |
| MVvMM | up / down | 97 / 20 | 54 / 2 | 8 / 1 | 0 / 0 |

Origin has by far the most sets and some of the weakest support. The number of enriched sets is not a measure of importance here.

*Tables: `robustness_counts.tsv`, `sets_passing_estimated_correlation_G2.tsv`, `enrichment_clusters.tsv` (overlapping sets grouped), `module_library_tests.tsv`.*

## 1. Messages by contrast

Gene names below come from similarity to genes in other animals. They indicate a family, not a proven function in *A. gracilis*. "Mean counts" are normalised counts averaged over all 12 libraries.

### 1a. Destination: worms in Furnas soil switch on chaperones

**Up at Furnas: chaperones. Strong support.**

| Set | CAMERA adjusted p | Genes significant and up | ORA adjusted p | Estimated-correlation check |
|---|---|---|---|---|
| HSP70 family | 3.6e-14 | 8 of 11 | 4.9e-5 | 2e-12 |
| Protein refolding | 2.9e-6 | 9 of 23 | 0.0018 | 3.4e-6 |
| HSP90 family | 1.3e-6 | 4 of 5 | 0.022 | 1.9e-4 |
| Regulation of cellular response to heat | 9.4e-5 | 15 of 65 | 0.0028 | 0.032 |
| Protein folding (broad set) | 4.0e-6 | 62 of 270 | 9.3e-15 | 0.58 (fails) |

| Gene | log2 change | Adjusted p | Mean counts | V→V / M→V / V→M / M→M |
|---|---|---|---|---|
| HSC70 (HSP70 family), AgraG018919 | +1.45 | 1.5e-28 | 16,500 | 30,200 / 18,600 / 9,160 / 8,190 |
| HSC70, AgraG002338 | +6.12 | 1.2e-17 | 2,570 | 9,470 / 746 / 27 / 54 |
| HSP90, AgraG018933 | +2.49 | 2.8e-31 | 5,120 | 12,600 / 5,000 / 1,520 / 1,320 |
| DNAJB1 (HSP40), AgraG003279 | +2.92 | 2.3e-22 | 2,840 | 7,750 / 2,450 / 625 / 529 |
| BAG3-like co-chaperone, AgraG024944 | +5.33 | 1.0e-15 | 1,570 | 5,580 / 596 / 46 / 45 |
| CHORDC1 co-chaperone, AgraG018299 | +1.97 | 2.8e-48 | 510 | 1,030 / 607 / 201 / 202 |

One V→V library (VV_3F) has extreme values for the most inducible genes: 23,519 for AgraG002338, against 2,911 and 1,977 in the other two. The family-level result does not depend on it: every library at Furnas is above every library at Macela for the HSP70 family score.

Furnas worms seem to respond more strongly than Macela worms (44 of the 62 protein-folding genes). None of the 62 shows a significant difference in response, so this is only a hint.

**Up at Furnas: single genes related to exchange across the body surface. Strong for each gene, but not a set-level result.**

| Gene | log2 change | Adjusted p | Mean counts |
|---|---|---|---|
| Collagen prolyl 4-hydroxylase (P4HA2-like), AgraG021196 | +3.95 | 1.5e-71, the smallest in the contrast | 508 |
| Rh-family channel, AgraG013891 | +2.86 | 5.8e-37 | 1,060 |
| Aquaporin, AgraG006364 | +3.56 | 1.7e-18 | 145 |
| Aquaporin, AgraG008889 | +0.98 | 8.2e-11 | 3,900 |
| Inositol-3-phosphate synthase (ISYNA1), AgraG012575 | +3.20 | 2.0e-14 | 4,710 |
| Sodium/potassium pump (ATP1A1), AgraG012329 | +1.73 | 2.9e-8 | 1,080 |

- The first two respond by the same amount in worms of both origins.
- The collagen enzyme needs oxygen and can respond to hypoxia in other animals. The usual hypoxia markers (HIF1A, VHL, lactate dehydrogenase) do not change, so we should not claim a general hypoxia response.

**Metal-related genes change in a mixed pattern.** A metallothionein-like gene (AgraG005375) rises modestly (+0.89, p 6e-10) and one ferritin rises (AgraG019712, +1.10, p 4.9e-7). Two zinc importers fall (AgraG026289, −2.96; AgraG001960, −2.58), as do two copper/zinc superoxide dismutases (−1.30 and −1.15). I identified the metallothionein by its sequence, because the annotation missed it.

**Early-response and energy-balance genes rise.** The EGR transcription-factor family is up (7 of 11 genes; CAMERA 2.0e-7), with JUN, FOXO, SIK1 and CPT1A. The energy-related genes would fit the manuscript's finding that worms lost mass in Furnas soil. That link is a hypothesis, not a set-level result.

**Down at Furnas. Moderate support.** All of these fail the estimated-correlation check.

| Theme | Evidence for | Evidence against | Leading genes |
|---|---|---|---|
| Glutathione metabolism and detoxification | CAMERA 0.022; ORA 0.0082; 14 genes down, 4 up; library-level p 0.003 | Small effects | HPGDS-type glutathione transferases AgraG012756 (−1.54) and AgraG024433 (−1.67) |
| Innate immunity | RIG-I-like pathway CAMERA 0.041, ORA 0.003; Toll-like pathway ORA 5.6e-5 | Toll-like pathway CAMERA 0.13 | C-type lectin AgraG023131 (−2.05, mean counts 14,500); NFKBIA (−1.04) |
| SOX/HMG-box regulators | CAMERA 3.3e-5; ORA 0.014; 7 of 15 down | Small set | SOX2-like AgraG005388 (−1.01, p 1.3e-32) |
| Collagens | ORA 0.019; 21 genes down, 4 up | CAMERA 0.34; library-level p 0.29 | COL4A2-like AgraG013108 (−2.23) |

- The collagens could relate to the thinner epidermis at Furnas, but the evidence is too weak to say so in the text without a histological or protein link.
- The histone methyltransferase DOT1L is a clean single-gene result (−1.23, p 1.1e-46). It may interest readers of the methylation section.
- Three highly expressed blood globin genes fall by about 35–40% (−0.63 to −0.71). This is unexpected in low-oxygen soil.

*Tables: `enrichment_clusters.tsv`, `top_genes_by_contrast.tsv`, `destination_genes_by_library.tsv`, `candidate_groups.tsv`, `module_library_tests.tsv`. Plot: `exploratory_module_scores.png`.*

### 1b. Origin: real single-gene differences, but no secure functional theme

**The genes are more convincing than the sets.** Of the 342 genes, 341 have the same direction in both soils and 256 do not respond significantly to soil. Origin genes are slightly more likely than chance to sit near each other in the genome (12.9% against 5.4%). That fits inherited differences between the populations but does not prove them.

**Higher in Macela-origin worms: cytochrome P450 genes. The best supported Origin set, but only moderate.**

- 14 of 144 P450 genes are significant, all in this direction (CAMERA 3.7e-6, ORA 7.7e-10, library-level p 0.005).
- They also produce the "steroid hormone biosynthesis", "arachidonic acid" and "linoleic acid" results: 14 of the 17 significant steroid genes are these same P450s. We should say "cytochrome P450", not "steroid hormones".
- The score is low mainly in V→V worms. It may be a feature of that group rather than of origin.

**Higher in Furnas-origin worms: cilium, meiosis, chromosome segregation and proteasome. Do not headline.**

- The CAMERA p values are very small (axoneme assembly 2.1e-8), but these sets contain 0 to 4 significant genes each and none passes ORA.
- The sets rise and fall together across libraries, driven by VV_6F, VV_3F and VM_12F, while VV_1F is among the lowest. The library-level p values are 0.11 to 0.17.
- The simplest explanation is a varying amount of sperm-producing tissue in the samples. We cannot test this from the RNA alone.

**Single genes worth knowing**

| Gene | log2 change (Furnas over Macela origin) | Adjusted p |
|---|---|---|
| Carbonic anhydrase, AgraG009607 | +1.25 | 1.2e-4 |
| RIG-I-like (DDX58), AgraG030209 | −2.15 | 4.7e-9 |
| Potassium channel KCNMA1, AgraG020883 | −0.90 | 2.0e-5 |
| Rh-family genes | both directions | section 3 |

No functional description is available for 101 of the 342.

*Tables: `origin_only_genes.tsv`, `p450_ketone_set_composition.tsv`, `module_score_correlation.tsv` (in `outputs_raw/`), `module_tests_germline_adjusted.tsv`.*

### 1c. Change versus Static: almost nothing

**We find no general response to being moved, and very little evidence that the two populations respond differently to soil.** Three genes are significant:

| Gene | log2 change | Adjusted p | V→V / M→V / V→M / M→M |
|---|---|---|---|
| Hemicentin-like (HMCN1), AgraG020178 | +3.89 | 1.3e-4 | 0.3 / 169 / 99 / 186 |
| No annotation, AgraG017240 | −2.58 | 3.2e-7 | 143 / 3 / 141 / 108 |
| Secreted CAP-domain protein (Glipr1l1-like), AgraG000156 | +1.26 | 0.025 | 55 / 92 / 94 / 28 |

The first two are cases of one group having almost no expression. A sequence or gene-copy difference that stops reads mapping could cause that, so it needs checking before any biological reading.

CAMERA reports 56 sets, led by ribosomal protein and protein-targeting sets, but none contains a significant gene and none passes ORA. Three libraries per group also give little power for this kind of test, so "not detected" is the right wording.

*Tables: `interaction_and_origin_genes_by_library.tsv`, `robustness_counts.tsv`.*

### 1d. Leaving Furnas (VMvVV): the chaperone response goes away

**This is the Destination result seen in Furnas worms.** There are 1,318 significant genes, 598 up and 720 down.

- **Down on leaving:** HSP70 (CAMERA 3.2e-16; the only call to survive the strictest check, p 0.043), HSP90 (3.7e-7) and protein refolding (1.4e-7).
- **Up on leaving:** glutathione metabolism (CAMERA 0.001, ORA 1.1e-4) and P450 genes (CAMERA 0.017; ORA 0.085, not significant).

### 1e. Arriving at Furnas (MVvMM): chaperones, plus the protein-making machinery

**Macela worms mount the same chaperone response.** There are 1,101 significant genes, 603 up and 498 down.

- **Up on arrival:** HSP70 (CAMERA 5.6e-8, ORA 3.0e-5) and the EGR family (2.1e-10, ORA 9.3e-7). Both pass the estimated-correlation check.
- **Also up, less certain:** ribosomal proteins (7.8e-5, ORA 5.4e-4), which fail the estimated-correlation check and change by small amounts.
- **Down on arrival:** SOX/HMG-box genes, Toll signalling and PARP-domain genes, by CAMERA. Only 2 of the 20 sets also pass ORA.

*Tables for 1d and 1e: `enrichment_clusters.tsv`, `sets_passing_estimated_correlation_G2.tsv`, `themes_all_contrasts.tsv`.*

## 2. How genes divide between soil, origin and their combination

**Genes that respond in both transplants always follow the soil.**

| Pattern | Genes |
|---|---|
| Significant in both single transplants, opposite direction (follow the soil) | 571: 333 higher at Furnas, 238 lower |
| Significant in both, same direction (general response to moving) | 0 |
| Significant only on leaving Furnas | 747, of which 94% lean the soil-following way in the other transplant |
| Significant only on arriving at Furnas | 530, of which 92% lean the soil-following way |
| Differ by origin, same direction in both soils, no significant Destination effect | 256 |
| Significant for both Origin and Destination | 85 |
| Response to soil differs by origin | 3 |

- The two transplants share no libraries, so their agreement is not built in.
- "Significant only in one" mostly reflects limited power. It should not be described as a population-specific response.
- For the 571 genes, the response is about equal in size in both origins (median ratio of Furnas-origin to Macela-origin fold change 1.03; regression slope 1.11). *Corrected 2026-12-23: 1.10 was the slope, not the median ratio.*
- Most differences are small. Among reasonably expressed genes the median change is 0.17 log2 units for Destination and 0.13 for Origin.

*Tables: `response_classes.tsv`, `destination_tracking_genes.tsv`, `origin_only_genes.tsv`. Plot: `exploratory_two_transplants.png`.*

## 3. Do the earlier claims hold?

### Repair attempt

**All three claims hold in some form. The chaperone claim is strongest, and the Rh claim needs a different emphasis.** The libraries are the same, so agreement shows that the results do not depend on the genome annotation or pipeline. It is not independent replication.

| Claim | Result now | Verdict |
|---|---|---|
| Chaperones respond to Destination | 54 of 57 genes could be matched; 52 are significant again, all in the same direction; fold changes correlate at 0.996 | **Holds** |
| Polyamine and SAM-cycle genes respond to Destination | 29 of 32 matched; all 11 previously significant genes are significant again; 14 now (12 up, 2 down) | **Holds, but small**: most changes are below 0.6 log2 units and no polyamine set is enriched |
| Rh-family genes and Origin | See below | **Holds for some copies**, but the largest and clearest effect is Destination |

Rh-family genes, log2 fold change (bold = significant):

| Gene | SvC | Origin | Destination | VMvVV | MVvMM | Mean counts |
|---|---|---|---|---|---|---|
| AgraG013891 | −0.11 | −0.20 | **+2.86** (5.8e-37) | **−2.96** (3.7e-19) | **+2.75** (5.6e-16) | 1,060 |
| AgraG013604 | −0.83 | **−2.08** (1.2e-5) | +0.91 (0.07) | **−1.74** (0.022) | +0.09 | 139 |
| AgraG028749 | −0.94 | **−1.95** (0.018) | +0.87 | −1.81 (0.16) | −0.08 | 37 |
| AgraG007575 | −0.29 | **+0.98** (0.017) | +0.26 | −0.56 | −0.03 | 248 |

- Of four more Rh-family models, two show no significant change and two have too few reads to test.
- AgraG013604 and AgraG028749 lie on the same short scaffold and may be pieces of one gene. The Origin result could therefore rest on two loci, not three.
- **Update 2026-12-23 (from `analysis/functional`): the Origin differences in these three models are probably not expression differences.** AgraG013604 and AgraG028749 are near-identical partial copies of AgraG007575 (99.4% and 96.6% amino-acid identity) on a second scaffold that aligns to the first at 92% DNA identity. The Furnas/Macela-origin ratios are 2.01, 0.28 and 0.32, and 0.93 for the three counts added together. The likely reading, not verified, is two haplotypes or a recent duplication, with each population's reads matching one copy better. No origin effect on Rh expression is shown; the Destination effect of AgraG013891 is unaffected. The same issue may touch other Origin genes: see `analysis/functional/plots_and_tables/OPEN_LEADS.md`.

*Tables: `repair_claims_summary.tsv`, `repair_chaperones_genes_new_data.tsv`, `repair_polyamine_SAM_genes_new_data.tsv`, `polyamine_SAM_by_KO.tsv`, `rh_genes.tsv`, `rh_genes_by_library.tsv`.*

### Original manuscript

| Claim in the manuscript | Now |
|---|---|
| Destination has a larger effect than Origin | **Survives**: 3,322 against 342 genes (was 2,528 against 115) |
| Many genes respond in each single transplant | **Survives**: 1,318 and 1,101 (was 1,424 and 993) |
| Change versus Static is a small effect | **Survives, and is smaller**: 3 genes (was 115) |
| Circulatory system, epithelium, neuron development, ion transport and signal transduction are enriched | **Does not survive**: no CAMERA or ORA support in any contrast |
| Heat-shock response is not among the most enriched | **Reversed**: chaperone sets are the strongest result. The broad "response to heat" term is still not significant for Destination (CAMERA 0.85, ORA 0.26), though it passes ORA in VMvVV (0.0083) |
| Origin is stronger in miRNA than in mRNA | **Does not survive**: 20 miRNAs against 342 genes |
| miRNA, methylation and expression are enriched for the same functions, with opposing miRNA and mRNA directions | **Not supportable**: miRNA target predictions failed our quality check and there are no significant methylation differences to enrich |

*Tables: `themes_all_contrasts.tsv`, `response_classes.tsv`, `mirna_summary.tsv`.*

## 4. What is new

I checked each candidate on the list of new results. Several do not deserve a headline.

| Candidate | Verdict |
|---|---|
| Chaperones as the leading Destination result | **New relative to the manuscript**, solid |
| P4HA2-like collagen enzyme, aquaporin, ISYNA1, DOT1L at Furnas | **New**, solid as single genes |
| Glutathione/detoxification lower at Furnas | **New**, moderate |
| EGR family higher at Furnas | **New**, moderate; passes the stricter check in MVvMM only |
| Cytochrome P450 lower in Furnas-origin worms | **New**, moderate |
| "Steroid hormone biosynthesis" by origin | The P450 result under another name |
| "Ketone body metabolism" (map00072) by origin | **Set aside**: its three significant genes are all RDH5-type dehydrogenases, probably misassigned to this pathway |
| Cilium/axoneme and proteasome by origin | **Set aside**: probably sample composition |
| Ribosome in Change versus Static | **Set aside**: no significant genes |

*Tables: `themes_all_contrasts.tsv`, `p450_ketone_set_composition.tsv`, `module_library_tests.tsv`.*

## 5. miRNA

**miRNAs tell the same overall story as the genes: soil matters most, origin matters less, and moving has no detectable effect.** Of 904 tested, the number significant is 138 for Destination (73 up, 65 down), 20 for Origin (11 up, 9 down), 65 for VMvVV, 52 for MVvMM and 0 for Change versus Static. All 29 significant in both single transplants follow the soil.

**Conserved miRNAs mostly rise at Furnas.** Among conserved mature miRNAs, 50 rise and 13 fall. Novel mature miRNAs are balanced (13 up, 16 down).

| Direction at Furnas | Families (significant loci) |
|---|---|
| Up | Mir-10 (9 of 24), Mir-184 (all 5, about +1.2), Bantam (3 of 4), Let-7 (3 of 8), Mir-96 (2 of 3), Mir-193-P3, Mir-124 |
| Down | Mir-22 (P3: −0.84, p 2e-13), Mir-1997 (3 of 6), Mir-190 (2 of 8), Mir-317-P5 |

- **By origin:** several Mir-10 members are lower in Furnas-origin worms, while Mir-133 and two Mir-317 members are higher. The remainder includes seven novel mature miRNAs.
- **Star strands** (the less used strand of each precursor) mostly fall at Furnas: 36 down, 10 up. This could be faster turnover or a technical effect, so it should not be interpreted yet.
- **Mir-210**, the classic hypoxia miRNA, does not change (+0.09). This agrees with the lack of a general hypoxia signature in the genes.
- **One caution:** Mir-2685 makes up a large share of all miRNA reads (about 290,000 per million), so changes in it can shift the apparent level of others.

**What these miRNAs regulate is not known.** The target predictions did not pass our quality check. No statement here depends on them, and none should be made in the text.

*Tables: `mirna_summary.tsv`, `mirna_counts_by_class.tsv`, `mirna_families.tsv`, `mirna_significant.tsv`.*

## 6. Recommendations for figures

### Replacement Figure 4

**Design A (recommended): "Furnas soil triggers a chaperone-led response in worms of either origin."**

| Panel | Shows | Message |
|---|---|---|
| a | Each gene's response to Furnas soil in Furnas worms against Macela worms | All 571 genes significant in both follow the soil |
| b | About ten non-overlapping gene sets across the contrasts, marked by which tests each passes | Chaperones lead; the support for each theme is visible |
| c | Fold changes of individual chaperones, grouped by family (HSP70, HSP90, HSP40, small HSPs, co-chaperones) | The response covers the whole folding machinery |
| d | Library-level points for six genes: HSC70, HSP90, P4HA2-like, Rh channel, ISYNA1, C-type lectin | The key effects are visible in the individual samples |

**Design B: "Genes for exchange across the body surface change with the soil."** Library-level points for the Rh channel, aquaporins, sodium pump, collagen enzyme, globins, metallothionein, ferritin and zinc importers, beside the epidermal thickness data. It links best to the physiology, but the genes were hand-picked and no set-level test supports the group. It would work better as a panel or a supplementary figure.

**Design C: "Protein protection goes up while detoxification and immune genes go down."** Set scores by library for chaperones and EGR genes against glutathione, innate immunity and SOX/HMG genes. It gives a fuller picture of the response, but the "down" half is only moderately supported, and "trade-off" would be an interpretation.

My preference is A as the main figure and B as a supplementary figure. The polyamine/SAM result fits as a small supplementary panel.

### Replacement Rh-family supplementary figure (SRh)

**Keep it, with the message "One Rh-family gene rises about sevenfold in Furnas soil, whatever the worm's origin; other copies differ between origins."** Panels: (a) AgraG013891 in all 12 libraries, (b) a heat map of the Rh-family genes across the five contrasts, (c) the three Origin-associated genes by library, (d) the scaffold positions, showing that two may be one gene.

### One figure to replace S7–S9

**If one is wanted: "What follows the soil, what follows origin, and what does neither."** A single heat map with the 12 libraries as columns and about 15 gene-set scores as rows, in three blocks:

- sets that follow the soil (chaperones, EGR, glutathione);
- the P450 set, which differs by origin;
- sets that do neither: the old Figure 4 themes, which are flat, and the cilium/meiosis group, which varies between individual samples.

It would show reviewers openly why the earlier themes were removed. If that is better handled in the response letter, S7–S9 can simply be dropped.

## 7. Caveats and questions

### Caveats

- **Small sample.** There are three libraries per group and the mesocosm is the unit of replication. A gene that is not significant has not been shown to be unchanged.
- **Whole-worm RNA.** A change can reflect a different mix of tissues as well as regulation.
- **Combined stressors.** Heat, high CO₂, low oxygen and metals occur together at Furnas. Chaperones respond to several of them, so "heat response" is not established.
- **Origin is not the same as genetics.** It combines ancestry, earlier life in the source soil and any mapping differences between populations.
- **RNA is not protein.** No result here has been confirmed by qPCR or at the protein level.

### Questions for the PI

1. Are you happy for the main functional message to become chaperones, given that the manuscript said heat shock was not prominent?
2. Do records exist of size, sexual maturity or tissue sampled for VV_1F, VV_3F, VV_6F and VM_12F? They could confirm or rule out the reproductive-tissue explanation.
3. Should Origin get a panel in the main figure, or only a sentence and a supplementary table?
4. Is there RNA left for qPCR on a few genes? I would choose HSC70 (AgraG018919), HSP90, the P4HA2-like gene and the Rh channel.
5. Should S7–S9 be replaced by the single overview, or dropped?
