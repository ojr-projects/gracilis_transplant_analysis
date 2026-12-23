# What the *Amynthas gracilis* transplant data show: claims and evidence

This document lists what the data support, for the people writing the manuscript. Each claim is one sentence, followed by its evidence, how strong that evidence is, any caveat that must travel with it, and where to find the numbers. Negative and unresolved results are claims too, in section 8.

## Summary

- **Destination soil is the main influence on gene expression.** It changes 3,322 genes, against 342 for origin and 3 for having been moved (claims 10, 20 and 60). All 571 genes that respond in both transplants follow the soil (claim 11).
- **The clearest functional response to Furnas soil is a rise in chaperones**, the proteins that help other proteins fold. It occurs in worms of both origins (claims 27 and 28).
- **Some of the largest changes are in genes for transport and collagen processing**: an ammonium channel, two aquaporins, a sodium pump and a collagen-modifying enzyme all rise at Furnas (claims 13, 14 and 15).
- **MicroRNAs show the same pattern**: 138 respond to destination, 20 to origin and none to being moved (claim 38). Their predicted targets show no matching change, so we cannot say what they regulate here (claim 66).
- **The genome has a mosaic methylome.** About half of genes carry gene-body methylation, and those genes are more stably expressed (claims 51 and 57). We detect no difference in methylation between treatments, but the design had little power to find one (claim 69).
- **Isoform usage changes with destination in 51 genes** (claim 46).

## How to read this document

**Groups.** V is Furnas, the degassing volcanic site; M is Macela, the reference site. Groups are written origin then destination: VV, VM, MV and MM. Each has 3 RNA-seq and 3 microRNA-seq libraries, one per mesocosm.

**Contrasts.** Log2 fold changes are the first group over the second, so +1 is a doubling.

| Contrast | Compares | Code in the tables |
|---|---|---|
| Destination | worms living at Furnas (VV, MV) over worms living at Macela (VM, MM) | DvD |
| Origin | worms from Furnas (VV, VM) over worms from Macela (MV, MM) | OvO |
| Change vs Static | moved worms (VM, MV) over unmoved worms (VV, MM) | SvC |
| Leaving Furnas | VM over VV | VMvVV |
| Arriving at Furnas | MV over MM | MVvMM |

The last two are the single-transplant contrasts. They share no libraries, so agreement between them is a real check.

**Tests.** A gene or microRNA is "significant" at adjusted p < 0.05 (DESeq2, Benjamini–Hochberg adjustment). Gene sets come from Gene Ontology (GO), KEGG pathways and Pfam protein families, and are tested in two ways:

- **CAMERA**, the primary test, asks whether a set shifts more than other genes do. It assumes that genes in a set are only weakly correlated (a fixed value of 0.01).
- **Over-representation** asks whether a set holds more significant genes than expected.

**Strength of evidence.**

| Label | What it requires |
|---|---|
| Strong | Passes its primary test and is confirmed by a check that could have contradicted it, such as the separate libraries of the two single transplants. No check contradicts it. |
| Moderate | Passes its primary test and at least one further check, but fails a stricter one, or lacks full confirmation in separate libraries. |
| Weak | Rests on one test, or on a list or estimate that is itself uncertain, or the checks disagree. |
| Negative result | We looked with a stated test and found nothing. This does not show that there is no effect. |
| Descriptive | A count or measurement with no hypothesis test. This includes every comparison between single methylation libraries. |

**Cautions that apply throughout.**

- There are three libraries per group, and the mesocosm is the unit of replication. A result that is not significant has not been shown to be absent.
- RNA came from whole worms, so a change can reflect a different mix of tissues as well as regulation.
- Heat, high CO₂, low oxygen and metals occur together at Furnas, so no response can be assigned to one of them.
- Origin combines ancestry with earlier life in the source soil. It is not a measure of genetic difference.
- Methylation was measured by MeDIP-seq (sequencing of DNA captured by an antibody to methylated cytosine), with one library per group from one mesocosm, and one uncaptured Input library for reference.
- Gene names come from similarity to genes in other animals. They indicate a family, not a proven function. Nothing here has been confirmed at the protein level.

## 1. Data and annotation

**The genome, gene set and microRNA set are complete enough to support the analyses below.** About one conserved gene in seven is missing from the gene set, and target prediction relies partly on inferred 3′ untranslated regions (3′UTRs).

**1. The reference is a 589 Mb genome assembly in 4,846 scaffolds, with half of the sequence in scaffolds of at least 426 kb.**

- **Evidence:** Scaffold lengths of GenBank assembly `GCA_056882515.1`.
- **Strength:** descriptive
- **Source:** `10_MeDIP_counts/results/input_bins.tsv.gz`

**2. We annotate 30,429 protein-coding genes with 52,883 transcripts, and 12,172 genes have more than one transcript.**

- **Evidence:** 27,176 genes were predicted by BRAKER3 from RNA-seq and protein evidence. A further 3,253 were added from assembled transcripts at loci where BRAKER3 had no gene. The added genes hold 8.6% of the read pairs assigned to genes (7.9% to 9.2% by library).
- **Strength:** descriptive
- **Source:** `02_gene_calling/results/annotation_summary.tsv`, `02_gene_calling/results/rescue_stats.tsv`, `04_RNAseq_counts_isoforms/results/rna_counts.tsv`

**3. The gene set contains 81.0% of conserved animal genes in complete form.**

- **Evidence:** BUSCO search for 672 genes expected in all animals: 4.9% are fragmented and 14.1% missing.
- **Strength:** descriptive
- **Caveat:** Absence of a gene from this annotation is not evidence that the species lacks it.
- **Source:** `02_gene_calling/results/busco_final.tsv`

**4. 24,523 genes (81%) have a functional annotation by similarity to other species.**

- **Evidence:** eggNOG-mapper: 17,418 genes have GO terms and 16,984 have a KEGG orthologue.
- **Strength:** descriptive
- **Caveat:** Search thresholds were permissive because few close relatives are in the database, so individual assignments should be checked before a gene is discussed by name.
- **Source:** `03_functional_annotation/results/run_metadata.tsv`

**5. Between 75.7% and 77.3% of RNA-seq read pairs map to one place in the genome, and 78.0% to 81.2% of the counted alignments fall in annotated genes.**

- **Evidence:** Range over 12 libraries. The second figure uses all alignments given to the gene counter as its denominator, including those that map to several places.
- **Strength:** descriptive
- **Source:** `01_RNAseq_mapping/results/mapping_summary.tsv`, `04_RNAseq_counts_isoforms/results/rna_counts.summary.tsv`, `00_setup/sample_sheet.tsv`

**6. 7,028 genes express more than one transcript isoform at an appreciable level.**

- **Evidence:** Of 11,274 quantified genes with several transcripts. Quantification by salmon; an isoform counts if it averages at least one transcript per million and a tenth of its gene's expression.
- **Strength:** descriptive
- **Source:** `04_RNAseq_counts_isoforms/results/isoform_summary.tsv`

**7. We identify 591 mature microRNAs (miRNAs), of which 264 belong to 70 conserved families and 327 are novel.**

- **Evidence:** miRDeep2 on pooled small-RNA reads: 732 of 1,145 candidate loci were kept. 379 star strands (the usually less abundant strand of a precursor) are also reported, giving 970 sequences.
- **Strength:** descriptive
- **Caveat:** miRDeep2 estimates that 85% of loci at the score threshold used are real, so some novel miRNAs will be false.
- **Source:** `05_miRNA_prediction/results/curation_summary.tsv`, `06_miRNA_targets_network/results/mirna_classes.tsv`
- **Figure:** `analysis/mirna_network/plots_and_tables/supp_mirna_discovery.png`

**8. Conserved mature miRNAs take 97.8% of all miRNA reads, and one of them, Mir-2685-P1-3p, takes 25%.**

- **Evidence:** Mean share over 12 libraries. The ten most abundant miRNAs take 58%. Between 46% and 58% of small-RNA reads are assigned to a miRNA.
- **Strength:** descriptive
- **Caveat:** Abundances are relative, so a change in one very abundant miRNA can shift the apparent level of others.
- **Source:** `07_miRNA_counts/results/mirna_counts.tsv`, `00_setup/sample_sheet.tsv`, `07_miRNA_counts/results/assignment_summary.tsv`
- **Figure:** `analysis/mirna_network/plots_and_tables/supp_mirna_discovery.png`

**9. The 4 MeDIP-seq libraries each match the RNA-seq library of the same mesocosm by genotype, so their treatment labels are secure.**

- **Evidence:** Allele frequencies at 439,979 variable sites called from RNA-seq; the best match is the expected library in all 4 cases. After removing duplicates the libraries hold 1.27 million (VV) to 2.18 million (MM) usable reads, and the Input 3.50 million.
- **Strength:** descriptive
- **Caveat:** 63% to 71% of mapped MeDIP reads were duplicates, and usable depth differs between groups (claim 56).
- **Source:** `00_setup/sample_sheet.tsv`, `08_MeDIP_mapping/results/genotype_check_verdict.txt`, `08_MeDIP_mapping/results/genotype_check.tsv`, `08_MeDIP_mapping/results/mapping_summary.tsv`
- **Figure:** `08_MeDIP_mapping/results/genotype_check_library_match.png`

## 2. Gene expression

**The soil a worm lived in during the experiment affects about ten times as many genes as the soil it came from.** Having been moved affects almost none (claim 60).

### 2.1 Destination

**10. Destination changes the expression of 3,322 genes, 1,718 higher and 1,604 lower at Furnas.**

- **Evidence:** DESeq2, 12 libraries, 29,244 genes tested, adjusted p < 0.05. On the first axis of a principal component analysis, all libraries from Furnas soil lie on one side and all from Macela soil on the other. The separate single transplants agree (claim 11).
- **Strength:** strong
- **Source:** `11_contrasts/results/rna_DvD.tsv`, `00_setup/sample_sheet.tsv`, `11_contrasts/README.md`, `11_contrasts/results/rna_pca.tsv`
- **Figure:** `analysis/differentials/plots_and_tables/Figure_1d.png`

**11. All 571 genes that respond significantly in both single transplants change in opposite directions in the two, which means that they follow the soil.**

- **Evidence:** 333 are higher at Furnas and 238 lower; none changes in the same direction. The two transplants share no libraries. The response is about the same size in both origins: the median ratio of Furnas-origin to Macela-origin fold changes is 1.03, and the correlation is 0.96.
- **Strength:** strong
- **Source:** `11_contrasts/results/rna_VMvVV.tsv`, `11_contrasts/results/rna_MVvMM.tsv`, `analysis/functional/outputs_raw/two_transplants_counts.tsv`
- **Figure:** `analysis/functional/plots_and_tables/Figure_4.png`

**12. Most destination effects are small: 560 of the 3,322 significant genes change at least 2-fold.**

- **Evidence:** Among genes with a mean count of at least 50, the median absolute log2 fold change is 0.17 for Destination and 0.13 for Origin.
- **Strength:** descriptive
- **Source:** `11_contrasts/results/rna_DvD.tsv`, `11_contrasts/results/rna_OvO.tsv`
- **Figure:** `analysis/differentials/plots_and_tables/Supplementary_Figure_S2.png`

**13. A collagen prolyl 4-hydroxylase gene (P4HA2-like, AgraG021196) rises 15-fold at Furnas, the most significant change of any gene.**

- **Evidence:** Log2 fold change +3.95, adjusted p 1.5 × 10⁻⁷¹. The response is the same size in worms of both origins (−3.98 on leaving Furnas, +3.91 on arriving). Every Furnas-soil library is above every Macela-soil library.
- **Strength:** strong
- **Caveat:** The enzyme needs oxygen and can respond to hypoxia in other animals, but we find no general hypoxia signature (claim 62).
- **Source:** `11_contrasts/results/rna_DvD.tsv`, `11_contrasts/results/rna_VMvVV.tsv`, `11_contrasts/results/rna_MVvMM.tsv`, `11_contrasts/results/rna_normalised_counts.tsv`
- **Figure:** `analysis/functional/plots_and_tables/Figure_4.png`

**14. A gene of the Rh ammonium-channel family (AgraG013891) rises 7.2-fold at Furnas, whatever the worm's origin.**

- **Evidence:** Log2 fold change +2.86, adjusted p 5.8 × 10⁻³⁷; −2.96 on leaving Furnas and +2.75 on arriving, both significant. Origin has no significant effect on this gene (adjusted p 0.72).
- **Strength:** strong
- **Caveat:** Rh proteins carry ammonia and, in some animals, CO₂. Which of these this channel carries is not known.
- **Source:** `11_contrasts/results/rna_DvD.tsv`, `11_contrasts/results/rna_VMvVV.tsv`, `11_contrasts/results/rna_MVvMM.tsv`, `11_contrasts/results/rna_OvO.tsv`
- **Figure:** `analysis/functional/plots_and_tables/Supplementary_Rh_genes.png`

**15. Two aquaporins, a sodium/potassium pump subunit and inositol-3-phosphate synthase also rise at Furnas.**

- **Evidence:** Aquaporin AgraG006364 +3.56 (adjusted p 1.7 × 10⁻¹⁸); aquaporin AgraG008889 +0.98 (8.2 × 10⁻¹¹); ATP1A1-like AgraG012329 +1.73 (2.9 × 10⁻⁸); ISYNA1-like AgraG012575 +3.20 (2.0 × 10⁻¹⁴). Each is also significant in both single transplants.
- **Strength:** strong
- **Caveat:** These genes were picked by hand for their link to water, ion and solute balance. No set-level test supports the group as a whole.
- **Source:** `11_contrasts/results/rna_DvD.tsv`, `11_contrasts/results/rna_VMvVV.tsv`, `11_contrasts/results/rna_MVvMM.tsv`
- **Figure:** `analysis/functional/plots_and_tables/Supplementary_body_surface_genes.png`

**16. The histone methyltransferase gene DOT1L (AgraG025167) falls by more than half at Furnas.**

- **Evidence:** Log2 fold change −1.23, adjusted p 1.1 × 10⁻⁴⁶; significant in both single transplants.
- **Strength:** strong
- **Caveat:** This is a change in RNA. Histone methylation was not measured.
- **Source:** `11_contrasts/results/rna_DvD.tsv`, `11_contrasts/results/rna_VMvVV.tsv`, `11_contrasts/results/rna_MVvMM.tsv`

**17. Genes for handling metals respond to Furnas soil in a mixed pattern, not as a uniform rise.**

- **Evidence:** A metallothionein-like gene rises (AgraG005375, +0.89, adjusted p 6.0 × 10⁻¹⁰). One ferritin rises (AgraG019712, +1.10, 4.9 × 10⁻⁷) and another falls (AgraG024120, −1.02, 0.0032). Of 24 ZIP-family zinc importers, 4 fall and 2 rise. Two highly expressed copper/zinc superoxide dismutases fall (−1.30 and −1.15).
- **Strength:** moderate
- **Caveat:** The groups were chosen by hand. The metallothionein was identified from its sequence, because the automatic annotation gave it no name.
- **Source:** `11_contrasts/results/rna_DvD.tsv`, `analysis/messages/plots_and_tables/candidate_groups.tsv`
- **Figure:** `analysis/functional/plots_and_tables/Supplementary_body_surface_genes.png`

**18. The three most responsive globin genes, all highly expressed, fall by 35% to 39% at Furnas.**

- **Evidence:** Adjusted p 8.5 × 10⁻⁴ to 0.017 for Destination.
- **Strength:** moderate
- **Caveat:** Only one of the three is significant on leaving Furnas and none on arriving there.
- **Source:** `analysis/messages/plots_and_tables/candidate_groups.tsv`, `11_contrasts/results/rna_VMvVV.tsv`, `11_contrasts/results/rna_MVvMM.tsv`
- **Figure:** `analysis/functional/plots_and_tables/Supplementary_body_surface_genes.png`

**19. Some genes of polyamine synthesis and the linked S-adenosylmethionine (SAM) cycle rise slightly at Furnas.**

- **Evidence:** 13 of 28 genes are significant, 12 of them higher at Furnas. The largest significant change is 0.77 log2 units. Tested together as one hand-assembled set, the genes shift upwards (CAMERA p 6.3 × 10⁻⁵, not adjusted).
- **Strength:** weak
- **Caveat:** The set was assembled after seeing the results. None of the five closest standard gene sets passes the primary test (smallest adjusted p 0.30).
- **Source:** `analysis/functional/outputs_raw/polyamine_SAM_destination.tsv`, `analysis/functional/outputs_raw/polyamine_SAM_set_test.tsv`, `12_functional_enrichment/results/rna_camera.tsv.gz`
- **Figure:** `analysis/functional/plots_and_tables/Supplementary_polyamine_SAM.png`

### 2.2 Origin

**20. Origin affects the expression of 342 genes, 144 higher and 198 lower in worms from Furnas.**

- **Evidence:** DESeq2, adjusted p < 0.05. 341 of them differ in the same direction in both soils, and 256 of these have no significant response to destination.
- **Strength:** moderate
- **Caveat:** Genes are selected on their average over the two soils, which favours agreement between them, so this is not independent confirmation. Some differences may reflect how reads are shared between near-identical gene copies, and not expression (claim 22): one quick search, not yet repeated, found a near-identical protein elsewhere in the annotation for 30 of 342 Origin genes (8.8%), against 28 of 700 random genes without an Origin effect (4.0%).
- **Source:** `11_contrasts/results/rna_OvO.tsv`, `11_contrasts/README.md`, `11_contrasts/results/rna_SvC.tsv`, `11_contrasts/results/rna_DvD.tsv`, `analysis/functional/plots_and_tables/OPEN_LEADS.md`
- **Figure:** `analysis/differentials/plots_and_tables/Figure_1d.png`

**21. Single genes that differ by origin include a carbonic anhydrase, higher in Furnas-origin worms, and a RIG-I-like immune receptor and a potassium channel, both lower.**

- **Evidence:** Carbonic anhydrase AgraG009607 +1.25 (adjusted p 1.2 × 10⁻⁴); RIG-I-like AgraG030209 −2.15 (4.7 × 10⁻⁹); potassium channel KCNMA1, AgraG020883 −0.90 (2.0 × 10⁻⁵).
- **Strength:** moderate
- **Caveat:** The RIG-I-like gene also responds to destination (−1.48, adjusted p 2.9 × 10⁻⁵). Sequence differences between populations could affect read mapping.
- **Source:** `11_contrasts/results/rna_OvO.tsv`, `11_contrasts/results/rna_DvD.tsv`

**22. We have no evidence that expression of Rh-family genes differs by origin, although three gene models are individually significant.**

- **Evidence:** AgraG007575 has 2.01 times the counts in Furnas-origin worms; AgraG013604 and AgraG028749 have 0.28 and 0.32 times. The last two are partial models, 99.4% and 96.6% identical in protein sequence to parts of the first: they are one second copy of the gene, split into two models by gaps in the assembly. The summed counts of the three do not differ (ratio 0.93, p 0.51). The two copies are separate places in the genome and not one locus assembled twice: in DNA reads of the sequenced Furnas worm the first copy is at 0.99 of the depth of its flank and the second at 0.63, 1.6 together, where two versions of one locus would add up to a single flank's depth.
- **Strength:** negative result
- **Caveat:** The reduced depth of the second copy in a Furnas worm, and its lower expression in Furnas-origin worms, suggest that the second copy is carried at lower copy number in the Furnas population. This is not shown: the depth comes from one worm at about 3.4-fold coverage, and no DNA of Macela worms is available. A difference in copy number would be a genetic difference between the populations, not a difference in regulation.
- **Source:** `analysis/functional/outputs_raw/rh_near_identical_origin.tsv`, `analysis/functional/outputs_raw/rh_protein_alignment.tsv`, `analysis/functional/outputs_raw/rh_depth_summary.tsv`, `analysis/functional/README.md`
- **Figure:** `analysis/functional/plots_and_tables/Supplementary_Rh_genes.png`

**23. Genes that differ by origin tend to lie near each other in the genome, as inherited differences between the populations would produce.**

- **Evidence:** 12.9% of them have another within 50 kb, against 5.4% on average in 500 random gene sets (largest 11.4%).
- **Strength:** weak
- **Caveat:** Neighbouring genes can also share regulation or be fragments of one gene, so this does not show a genetic basis.
- **Source:** `analysis/messages/plots_and_tables/gene_checks.tsv`, `analysis/messages/analysis_scripts/07_gene_highlights.py`

### 2.3 Transplant status

**24. Only 3 genes differ between moved and unmoved worms.**

- **Evidence:** A hemicentin-like gene (AgraG020178, +3.89, adjusted p 1.3 × 10⁻⁴), a gene without annotation (AgraG017240, −2.58, 3.2 × 10⁻⁷) and a secreted protein of the CAP family (AgraG000156, +1.26, 0.025).
- **Strength:** weak
- **Caveat:** For the first two, one group has almost no reads. A sequence or copy-number difference that stops reads mapping could cause this and should be ruled out first.
- **Source:** `11_contrasts/results/rna_SvC.tsv`, `analysis/messages/plots_and_tables/interaction_and_origin_genes_by_library.tsv`

### 2.4 The two single transplants

**25. Moving worms from Furnas to Macela changes 1,318 genes, 598 up and 720 down.**

- **Evidence:** VM against VV, 3 libraries each, in a model of all 12 libraries. Of the 747 genes significant only in this transplant, 94% change in the soil-following direction in the other.
- **Strength:** strong
- **Caveat:** Being significant in only one transplant mostly reflects limited power. It should not be described as a response specific to one population (claim 61).
- **Source:** `11_contrasts/results/rna_VMvVV.tsv`, `00_setup/sample_sheet.tsv`, `11_contrasts/results/rna_MVvMM.tsv`
- **Figure:** `analysis/differentials/plots_and_tables/Figure_1d.png`

**26. Moving worms from Macela to Furnas changes 1,101 genes, 603 up and 498 down.**

- **Evidence:** MV against MM, tested as in claim 25. Of the 530 genes significant only in this transplant, 92% change in the soil-following direction in the other.
- **Strength:** strong
- **Caveat:** As for claim 25.
- **Source:** `11_contrasts/results/rna_MVvMM.tsv`, `11_contrasts/results/rna_VMvVV.tsv`
- **Figure:** `analysis/differentials/plots_and_tables/Figure_1d.png`

## 3. Functional themes

**Chaperones are the best-supported theme: they stand out as gene sets, gene by gene, and in worms of both origins.** The other themes depend on the assumption that genes within a set are only weakly correlated (claim 37).

**27. Chaperone gene families of the heat-shock protein classes HSP70 and HSP90 are expressed more highly in Furnas soil, in worms of both origins.**

- **Evidence:** HSP70 family: CAMERA adjusted p 3.6 × 10⁻¹⁴, over-representation 4.9 × 10⁻⁵, 8 of 11 genes significant and higher. HSP90 family: 1.3 × 10⁻⁶ and 0.022, 4 of 5. HSP70 is enriched in both single transplants (CAMERA 3.2 × 10⁻¹⁶ on leaving Furnas, 5.6 × 10⁻⁸ on arriving). The average HSP70 score of every Furnas-soil library is above that of every Macela-soil library.
- **Strength:** strong
- **Caveat:** In the strictest set-level check, HSP70 passes only on leaving Furnas (claim 37). We rate the claim strong because the response also holds gene by gene in both transplants (claim 28). Chaperones respond to several kinds of stress, so this should not be called a heat response (claim 63).
- **Source:** `12_functional_enrichment/results/rna_camera.tsv.gz`, `12_functional_enrichment/results/rna_ora.tsv.gz`, `analysis/messages/outputs_raw/module_scores_by_library.tsv`
- **Figure:** `analysis/functional/plots_and_tables/Figure_4.png`

**28. The chaperone response is visible in individual genes of several chaperone families.**

- **Evidence:** Of 149 chaperone genes tested, 26 are significant in both single transplants, and 24 of these are higher at Furnas. Examples, as log2 fold change for Destination: HSP70-family AgraG018919 +1.45 (adjusted p 1.5 × 10⁻²⁸) and AgraG002338 +6.12 (1.2 × 10⁻¹⁷); HSP90 AgraG018933 +2.49 (2.8 × 10⁻³¹); DNAJB1-like AgraG003279 +2.92 (2.3 × 10⁻²²); BAG3-like AgraG024944 +5.33 (1.0 × 10⁻¹⁵); CHORDC1-like AgraG018299 +1.97 (2.8 × 10⁻⁴⁸). All six are significant in both single transplants.
- **Strength:** strong
- **Caveat:** One VV library (mesocosm 3F) has extreme values for the most inducible genes, so average fold changes for AgraG002338 and AgraG024944 are inflated. The direction does not depend on it.
- **Source:** `analysis/functional/outputs_raw/two_transplants_counts.tsv`, `11_contrasts/results/rna_DvD.tsv`, `11_contrasts/results/rna_VMvVV.tsv`, `11_contrasts/results/rna_MVvMM.tsv`
- **Figure:** `analysis/functional/plots_and_tables/Figure_4.png`

**29. The wider set of protein-folding genes is also higher in Furnas soil.**

- **Evidence:** 62 of 270 genes are significant and higher, 9 lower. CAMERA adjusted p 4.0 × 10⁻⁶, over-representation 9.3 × 10⁻¹⁵. The narrower set "protein refolding" agrees (2.9 × 10⁻⁶ and 0.0018).
- **Strength:** moderate
- **Caveat:** The wider set does not pass when gene correlation is estimated from the data; protein refolding passes the more lenient version of that check (claim 37).
- **Source:** `12_functional_enrichment/results/rna_ora.tsv.gz`, `12_functional_enrichment/results/rna_camera.tsv.gz`

**30. Transcription factors of the EGR family, which respond early to many stimuli, are higher in Furnas soil.**

- **Evidence:** 7 of 11 genes are significant and higher. CAMERA adjusted p 2.0 × 10⁻⁷, over-representation 7.4 × 10⁻⁴. The set is also enriched on arriving at Furnas (2.1 × 10⁻¹⁰) and falls on leaving (0.0022).
- **Strength:** moderate
- **Caveat:** The genes are strongly correlated with each other, so the primary test overstates the evidence. These genes can also respond to handling.
- **Source:** `12_functional_enrichment/results/rna_ora.tsv.gz`, `12_functional_enrichment/results/rna_camera.tsv.gz`
- **Figure:** `analysis/functional/plots_and_tables/Figure_4.png`

**31. Ribosomal protein genes rise in Macela worms moved to Furnas.**

- **Evidence:** Cytosolic ribosome, arriving at Furnas: CAMERA adjusted p 7.8 × 10⁻⁵, over-representation 5.4 × 10⁻⁴, 14 of 130 genes significant and higher.
- **Strength:** moderate
- **Caveat:** The changes are small, and the set is not enriched for Destination overall by the primary test (adjusted p 0.39).
- **Source:** `12_functional_enrichment/results/rna_camera.tsv.gz`, `12_functional_enrichment/results/rna_ora.tsv.gz`
- **Figure:** `analysis/functional/plots_and_tables/Figure_4.png`

**32. Genes of glutathione metabolism, which includes detoxification enzymes, are lower in Furnas soil.**

- **Evidence:** 14 of 56 genes are significant and lower, 4 higher. CAMERA adjusted p 0.022, over-representation 0.0082. The set rises on leaving Furnas (0.001). Two glutathione transferases lead: AgraG012756 (−1.54) and AgraG024433 (−1.67).
- **Strength:** moderate
- **Caveat:** The set is not significant on arriving at Furnas (adjusted p 0.38).
- **Source:** `12_functional_enrichment/results/rna_ora.tsv.gz`, `12_functional_enrichment/results/rna_camera.tsv.gz`, `11_contrasts/results/rna_DvD.tsv`
- **Figure:** `analysis/functional/plots_and_tables/Figure_4.png`

**33. SOX-type and related HMG-box genes, which regulate development, are lower in Furnas soil.**

- **Evidence:** 7 of 15 genes are significant and lower. CAMERA adjusted p 3.3 × 10⁻⁵, over-representation 0.014. Both single transplants agree (CAMERA 9.7 × 10⁻⁵ on leaving Furnas, 5.1 × 10⁻⁴ on arriving). The clearest gene is SOX2-like AgraG005388 (−1.01, adjusted p 1.3 × 10⁻³²).
- **Strength:** moderate
- **Caveat:** The set is small and does not pass when gene correlation is estimated from the data.
- **Source:** `12_functional_enrichment/results/rna_ora.tsv.gz`, `12_functional_enrichment/results/rna_camera.tsv.gz`, `11_contrasts/results/rna_DvD.tsv`
- **Figure:** `analysis/functional/plots_and_tables/Figure_4.png`

**34. Some innate-immune genes are lower in Furnas soil.**

- **Evidence:** RIG-I-like receptor pathway: CAMERA adjusted p 0.041, over-representation 0.003. Toll-like receptor pathway: over-representation 5.6 × 10⁻⁵. A highly expressed C-type lectin falls (AgraG023131, −2.05, adjusted p 3.5 × 10⁻¹²).
- **Strength:** weak
- **Caveat:** The Toll-like pathway does not pass the primary test (adjusted p 0.13), and the RIG-I-like pathway passes narrowly.
- **Source:** `12_functional_enrichment/results/rna_camera.tsv.gz`, `12_functional_enrichment/results/rna_ora.tsv.gz`, `11_contrasts/results/rna_DvD.tsv`

**35. Several collagen genes are lower in Furnas soil.**

- **Evidence:** 21 of 134 genes are significant and lower, 4 higher; over-representation adjusted p 0.019. The strongest named gene is COL4A2-like AgraG013108 (−2.23).
- **Strength:** weak
- **Caveat:** The set does not pass the primary test (adjusted p 0.34) or a comparison of library averages (p 0.29). This is not enough to claim a change in the body wall or cuticle.
- **Source:** `12_functional_enrichment/results/rna_ora.tsv.gz`, `12_functional_enrichment/results/rna_camera.tsv.gz`, `11_contrasts/results/rna_DvD.tsv`, `analysis/messages/plots_and_tables/module_library_tests.tsv`

**36. Cytochrome P450 genes are expressed less in Furnas-origin worms.**

- **Evidence:** 14 of 144 genes are significant for Origin, all lower. CAMERA adjusted p 3.7 × 10⁻⁶, over-representation 7.7 × 10⁻¹⁰, comparison of library averages p 0.0046.
- **Strength:** moderate
- **Caveat:** The average is lowest in VV worms, so this may be a feature of that group and not of origin. Enriched "steroid hormone" sets reflect these same genes (14 of 17) and should not be reported as hormone results. None of the 14 P450 genes has a near-identical copy of the kind described in claim 20.
- **Source:** `12_functional_enrichment/results/rna_ora.tsv.gz`, `12_functional_enrichment/results/rna_camera.tsv.gz`, `analysis/messages/plots_and_tables/module_library_tests.tsv`, `analysis/messages/plots_and_tables/p450_ketone_set_composition.tsv`, `analysis/messages/outputs_raw/module_scores_by_library.tsv`, `analysis/functional/plots_and_tables/OPEN_LEADS.md`
- **Figure:** `analysis/functional/plots_and_tables/Figure_4.png`

**37. Almost none of the gene-set results survive when the correlation between genes is estimated from our own data.**

- **Evidence:** CAMERA with the fixed correlation of 0.01 gives 899 significant sets over five contrasts. With the correlation estimated per set, one remains (HSP70, on leaving Furnas). A more lenient version, added after the results were seen, keeps 45; chaperone sets are the most consistent among them.
- **Strength:** descriptive
- **Caveat:** The estimates are themselves noisy with 12 libraries. Treat all themes except chaperones as provisional, and do not use the number of enriched sets as a measure of importance.
- **Source:** `12_functional_enrichment/README.md`, `12_functional_enrichment/results/rna_camera.tsv.gz`, `analysis/messages/plots_and_tables/robustness_counts.tsv`, `00_setup/sample_sheet.tsv`, `analysis/messages/plots_and_tables/sets_passing_estimated_correlation_G2.tsv`

## 4. MicroRNAs

**miRNAs respond to destination more than to origin, as genes do.** What the responding miRNAs regulate is not known (claim 66).

**38. Destination changes the abundance of 138 miRNAs, 73 higher and 65 lower at Furnas.**

- **Evidence:** DESeq2, 12 libraries, 904 sequences tested (mature and star strands), adjusted p < 0.05; 62 change at least 2-fold. On leaving Furnas 65 change and on arriving 52. The 29 significant in both change in opposite directions, so they follow the soil.
- **Strength:** strong
- **Source:** `11_contrasts/results/mirna_DvD.tsv`, `00_setup/sample_sheet.tsv`, `11_contrasts/README.md`, `11_contrasts/results/mirna_VMvVV.tsv`, `11_contrasts/results/mirna_MVvMM.tsv`
- **Figure:** `analysis/differentials/plots_and_tables/Supplementary_Figure_S3.png`

**39. At Furnas, Mir-184 and several members of the Mir-10, Bantam and Let-7 families rise, while Mir-22 and part of the Mir-1997 family fall.**

- **Evidence:** Significant mature miRNAs over those tested: Mir-184 5 of 5 (+1.13 to +1.30), Mir-10 9 of 24, Bantam 3 of 4, Let-7 3 of 8, Mir-1997 3 of 6 (lower). Mir-22-P3-3p: −0.84, adjusted p 2.1 × 10⁻¹³, significant in both single transplants.
- **Strength:** moderate
- **Caveat:** Members of a family have similar sequences and are not independent of each other.
- **Source:** `analysis/messages/plots_and_tables/mirna_families.tsv`, `11_contrasts/results/mirna_DvD.tsv`, `11_contrasts/results/mirna_VMvVV.tsv`, `11_contrasts/results/mirna_MVvMM.tsv`
- **Figure:** `analysis/mirna_network/plots_and_tables/supp_destination_mirna_targets.png`

**40. Conserved mature miRNAs that respond to destination mostly rise at Furnas, whereas star strands mostly fall.**

- **Evidence:** Conserved mature: 50 higher, 13 lower. Novel mature: 13 and 16. Star strands: 10 and 36. Fisher's exact test of strand type against direction, p 2.3 × 10⁻⁷.
- **Strength:** weak
- **Caveat:** The test treats miRNAs as independent and was made after seeing the data. The pattern could come from faster turnover, or from the relative nature of the counts, and should not be interpreted yet.
- **Source:** `11_contrasts/results/mirna_DvD.tsv`, `06_miRNA_targets_network/results/mirna_classes.tsv`, `analysis/messages/plots_and_tables/mirna_summary.tsv`, `analysis/messages/plots_and_tables/mirna_counts_by_class.tsv`

**41. Origin changes the abundance of 20 miRNAs, 11 higher and 9 lower in Furnas-origin worms.**

- **Evidence:** Adjusted p < 0.05. Of the mature Mir-10 members, four are lower (−0.45 to −0.81). Mir-133-P1-5p (+0.73) and two Mir-317 members (+0.58 and +0.63) are higher.
- **Strength:** moderate
- **Caveat:** One abundant Mir-10 member moves the other way (+0.54), so the family should not be described as lower overall.
- **Source:** `11_contrasts/results/mirna_OvO.tsv`, `11_contrasts/README.md`
- **Figure:** `analysis/mirna_network/plots_and_tables/supp_origin_mirna_targets.png`

## 5. The predicted miRNA–target network

**The predicted network holds slightly more connections than chance, but nothing in our expression data shows that it is active.** The test of the network is claim 66.

A connection (edge) joins a miRNA to a gene whose 3′UTR has at least one perfect 8-nucleotide seed site, the strongest class of predicted site. Each comparison is with 100 control networks, in which every miRNA's seed is shuffled but keeps its base composition.

**42. The predicted network has 343,667 edges between 591 mature miRNAs and 27,264 genes, 1.18 times as many as expected from seed composition.**

- **Evidence:** Control networks have 290,458 edges on average, and none has more than 305,190 (range 278,494 to 305,190).
- **Strength:** moderate
- **Caveat:** A ratio this close to one means that most individual edges are expected by chance. 8,735 of the scanned 3′UTRs are inferred windows of up to 500 nucleotides, not observed ones.
- **Source:** `06_miRNA_targets_network/results/null_shuffled_seed_by_rule_working.tsv`, `05_miRNA_prediction/results/curation_summary.tsv`, `06_miRNA_targets_network/results/control_network_edge_counts.tsv`, `02_gene_calling/results/final_stats.tsv`, `02_gene_calling/README.md`
- **Figure:** `analysis/mirna_network/plots_and_tables/supp_target_network.png`

**43. The typical miRNA has almost no more predicted targets than its shuffled controls.**

- **Evidence:** The median ratio of real to control targets is 1.05. 51 of 591 miRNAs exceed their controls at p < 0.05 without adjustment, where about 30 are expected by chance.
- **Strength:** descriptive
- **Source:** `06_miRNA_targets_network/results/null_shuffled_seed_counts.tsv`, `05_miRNA_prediction/results/curation_summary.tsv`, `11_contrasts/README.md`
- **Figure:** `analysis/mirna_network/plots_and_tables/supp_target_network.png`

**44. The excess of predicted targets is larger for mature miRNAs than for star strands.**

- **Evidence:** Ratio of real to control edges 1.18 for mature miRNAs (range over controls 1.15 to 1.23) and 1.07 for star strands (1.03 to 1.13).
- **Strength:** descriptive
- **Caveat:** The ranges reflect the control networks only, not variation between miRNAs.
- **Source:** `06_miRNA_targets_network/results/network_enrichment_by_class.tsv`
- **Figure:** `analysis/mirna_network/plots_and_tables/supp_target_network.png`

**45. How many miRNAs are predicted to target a gene depends mainly on the length of its 3′UTR.**

- **Evidence:** Spearman correlation between 3′UTR length and edges per gene is 0.81 in the predicted network and 0.95 in the controls. The median gene has 8 edges (controls 7) and the median miRNA 485 (controls 397).
- **Strength:** descriptive
- **Caveat:** Highly connected genes should not be presented as regulatory hubs.
- **Source:** `analysis/mirna_network/outputs_raw/gene_degree.tsv.gz`, `analysis/mirna_network/outputs_raw/degree_histograms.tsv`
- **Figure:** `analysis/mirna_network/plots_and_tables/fig3c_network_degree.png`

## 6. Isoform usage

**Destination changes which isoforms some genes use, and splicing genes are over-represented among them.**

Isoform usage is the share of a gene's expression carried by each of its transcripts. We tested 7,964 genes with 20,275 transcripts.

**46. Isoform usage differs between destinations in 51 genes.**

- **Evidence:** satuRn, adjusted p < 0.05 at gene level. In 45 of them an isoform's share changes by at least 0.1. With treatment labels shuffled 50 times, at most one gene is called (empirical p 0.02). A second method, DEXSeq, finds all 51 among its 384.
- **Strength:** moderate
- **Caveat:** The list depends on the choice of null distribution. The test specified in advance gives 51 genes; satuRn's alternative, estimated from the data, leaves one. DEXSeq's longer list is not usable alone, because it calls a median of 57.5 genes with shuffled labels.
- **Source:** `13_isoform_usage/results/summary.tsv`, `11_contrasts/README.md`, `13_isoform_usage/results/calibration_summary.tsv`
- **Figure:** `analysis/isoforms/plots_and_tables/Supplementary_isoform_usage.png`

**47. 30 of the 51 genes change isoform usage without a detected change in overall expression.**

- **Evidence:** The other 21 are also differentially expressed, against 7.3 expected by chance (Fisher's exact test, p 2.5 × 10⁻⁶).
- **Strength:** descriptive
- **Source:** `13_isoform_usage/results/summary.tsv`, `13_isoform_usage/results/overlap_with_expression.tsv`
- **Figure:** `analysis/isoforms/plots_and_tables/Supplementary_isoform_usage.png`

**48. In some genes the main isoform switches between soils, including the splicing factor TRA2B.**

- **Evidence:** Change in the share of expression carried by one of the two isoforms: TRA2B (AgraG013594) 0.52, MTA1-like (AgraG016374) 0.47, NNT-like (AgraG013360) 0.42, PPIB-like (AgraG022559) 0.38. In each, a different isoform is dominant at Furnas and at Macela.
- **Strength:** moderate
- **Caveat:** Taken from the list in claim 46, with the same dependence on the null. The effect of these isoforms on the proteins has not been examined.
- **Source:** `13_isoform_usage/results/dtu_genes.tsv.gz`, `13_isoform_usage/results/dtu_transcripts.tsv.gz`
- **Figure:** `analysis/isoforms/plots_and_tables/Supplementary_isoform_usage.png`

**49. Genes whose isoform usage changes with destination are enriched for splicing and mRNA-processing genes.**

- **Evidence:** The one functional hypothesis set in advance: six of 38 annotated genes, against 1.7 expected from 256 of 5,559; odds ratio 4.0, adjusted p 0.036. The result holds after allowing for isoform number, expression and transcript length (odds ratio 4.2, p 9.3 × 10⁻⁴). A rank test that needs no gene list agrees (p 2.2 × 10⁻⁶).
- **Strength:** weak
- **Caveat:** It rests on six genes (HNRNPAB, TRA2B, RBM5, LUC7L, HNRNPA1 and the unnamed AgraG014519), drawn from a list that depends on the choice of null.
- **Source:** `13_isoform_usage/results/splicing_hypothesis.tsv`
- **Figure:** `analysis/isoforms/plots_and_tables/Supplementary_isoform_usage.png`

**50. The single transplants show few isoform changes, three genes on arriving at Furnas and one on leaving, and neither list is established.**

- **Evidence:** Same test. Only nine shuffles of the labels are possible, so the empirical p cannot fall below 0.1.
- **Strength:** weak
- **Caveat:** These contrasts have less power, so few calls do not mean few effects.
- **Source:** `13_isoform_usage/results/summary.tsv`, `13_isoform_usage/results/calibration_summary.tsv`
- **Figure:** `analysis/isoforms/plots_and_tables/Supplementary_isoform_usage.png`

## 7. The methylome

**About half of the genes carry methylation along the gene body, and these genes are expressed at higher and steadier levels.** The pattern is nearly identical in all four libraries, so these claims describe the species and not the treatments.

Methylation level below means the log2 ratio of MeDIP to Input signal. CpG depletion means fewer CG dinucleotides than base composition predicts. It builds up over generations where DNA is methylated in the germline, so it is an independent sign of methylation, read from the genome sequence alone.

**51. Genes fall into two classes of gene-body methylation, and 54.0% are classed as methylated.**

- **Evidence:** 26,264 genes; the methylation level has two clear modes, and the threshold (−0.39) was calibrated against CpG depletion. The 95% bootstrap interval for the share is 52.2% to 54.6%, and it ranges from 52.6% to 58.5% over alternative choices. MeDIP signal alone gives 55.4%.
- **Strength:** descriptive
- **Caveat:** The share depends on where the threshold is set. MeDIP measures enrichment over a region, not the methylation of single cytosines.
- **Source:** `analysis/methylome/outputs_raw/methylation_threshold_sensitivity.tsv`
- **Figure:** `analysis/methylome/plots_and_tables/figS14_methylation_threshold.png`

**52. Methylated genes are depleted of CpG, as expected from long-term methylation in the germline.**

- **Evidence:** Classes based on MeDIP and on intronic CpG content agree for 82% of 25,472 genes (Cohen's kappa 0.64; area under the ROC curve 0.84).
- **Strength:** descriptive
- **Caveat:** The MeDIP threshold was chosen to match the CpG classes, which raises the agreement. The area under the curve does not depend on the threshold.
- **Source:** `analysis/methylome/outputs_raw/methylation_threshold_sensitivity.tsv`
- **Figure:** `analysis/methylome/plots_and_tables/figS14_methylation_threshold.png`

**53. Methylation is concentrated within genes: it is lowest in the promoter and 5′UTR and highest in the second and third coding exons.**

- **Evidence:** Mean methylation level: promoter (1 kb upstream) −0.89, 5′UTR −1.17, first to third coding segments −0.02, +0.52 and +0.66, first and second introns −0.50 and +0.05. The correlation between any two libraries' profiles is at least 0.998.
- **Strength:** descriptive
- **Source:** `02_gene_calling/README.md`, `09_methylome_models/results/models/mean_depth_profile_by_library_over_input.tsv`
- **Figure:** `analysis/methylome/plots_and_tables/fig2_depth_over_input.png`

**54. Methylation rises with expression level and then dips in the most highly expressed genes.**

- **Evidence:** The share of methylated genes is 19% in the lowest tenth of expression, 72% in the eighth and ninth tenths and 62% in the highest. In the third coding segment the level goes from −1.04 (lowest tenth) to +0.98 (eighth) and +0.81 (highest). In promoters it falls, from −0.74 to −1.11.
- **Strength:** descriptive
- **Caveat:** This is a pattern between genes. It does not show that methylation raises expression.
- **Source:** `analysis/methylome/outputs_raw/methylation_classes_by_expression.tsv`, `09_methylome_models/results/models/expr_decile_over_input_bygene.tsv`
- **Figure:** `analysis/methylome/plots_and_tables/fig3a_expression_deciles.png`

**55. MeDIP signal rises towards the 3′ end of introns, more than the Input does.**

- **Evidence:** Over the last 200 bases of the first two introns the read rate rises 1.5- to 1.6-fold in the four MeDIP libraries and 1.3-fold in the Input.
- **Strength:** descriptive
- **Caveat:** Reads were extended to 200 bases, so signal near the junction includes fragments centred in the next exon.
- **Source:** `09_methylome_models/README.md`, `analysis/methylome/outputs_raw/intron_3prime_common_depth.tsv`
- **Figure:** `analysis/methylome/plots_and_tables/figS10_intron_3prime_occurrence.png`

**56. How many genes show any MeDIP signal depends on sequencing depth, and depth accounts for nearly all of the difference between the groups.**

- **Evidence:** Randomly thinning the deepest library (MM) to the depth of the shallowest (VV) would leave 47.3% of promoters with a read; 47.5% is observed in VV and 60.0% in unthinned MM. For gene bodies the values are 89.1%, 88.9% and 92.4%. After adjustment to a common depth, the mean gap between the highest and lowest library falls from 0.075 to 0.012.
- **Strength:** descriptive
- **Caveat:** Do not present the raw curves, or odds ratios made from them, as treatment effects. Gene bodies are close to saturation, so occurrence says little about them.
- **Source:** `analysis/methylome/outputs_raw/occurrence_vs_reads.tsv`, `analysis/methylome/outputs_raw/occurrence_common_depth.tsv`
- **Figure:** `analysis/methylome/plots_and_tables/figS12_depth_effect.png`

**57. Genes with higher gene-body methylation have less variable expression.**

- **Evidence:** Partial Spearman correlation −0.33 (95% interval −0.34 to −0.31) over 21,955 genes, allowing for expression level, gene length, Input density and base composition; adjusted p 0.0015. It holds in every fifth of expression level (−0.21 to −0.35). After adjustment, expression variance is 2.8 times lower in the most methylated fifth than in the least. CpG content, read from the sequence alone, agrees (+0.23, so CpG-depleted genes vary less).
- **Strength:** moderate
- **Caveat:** This is an association between genes, not evidence that methylation stabilises expression; gene age, function or tissue specificity could explain it. One control was not null: Input density in place of methylation gives −0.15. Simulated expression gives −0.003, as it should.
- **Source:** `analysis/medip_vs_rna/outputs_raw/results_tests.tsv`, `analysis/medip_vs_rna/outputs_raw/results_flux_by_level.tsv`
- **Figure:** `analysis/medip_vs_rna/plots_and_tables/medip_vs_rna_level_flux.png`

**58. The link with methylation mostly concerns the general stability of a gene's expression, not its response to the transplant.**

- **Evidence:** The correlation is −0.32 for variation within groups. For variation between groups, once variation within groups is allowed for, it is −0.10.
- **Strength:** moderate
- **Source:** `analysis/medip_vs_rna/outputs_raw/results_tests.tsv`
- **Figure:** `analysis/medip_vs_rna/plots_and_tables/medip_vs_rna_level_flux.png`

**59. The link is present for methylation of exons and introns but almost absent for promoters.**

- **Evidence:** Partial correlations −0.37 (exons), −0.27 (introns) and −0.04 (promoters, 4,875 genes).
- **Strength:** moderate
- **Caveat:** Far fewer promoters had enough reads to test.
- **Source:** `analysis/medip_vs_rna/outputs_raw/results_tests.tsv`
- **Figure:** `analysis/medip_vs_rna/plots_and_tables/medip_vs_rna_level_flux.png`

## 8. What the data do not support

**We find no general response to being moved, no detectable effect of the predicted miRNA targets, and no detectable treatment difference in methylation.** These limits should be stated in the paper wherever the topic comes up.

**60. We detect no general response to being transplanted.**

- **Evidence:** Change vs Static gives 3 genes (claim 24), no miRNAs and no genes with changed isoform usage. No gene responds in the same direction in both transplants (claim 11). CAMERA calls 56 gene sets, but none contains a significant gene.
- **Strength:** negative result
- **Caveat:** Say "not detected". All worms were handled and kept in mesocosms, so effects of handling common to all groups cannot be seen.
- **Source:** `11_contrasts/results/rna_SvC.tsv`, `analysis/messages/plots_and_tables/robustness_counts.tsv`, `11_contrasts/results/mirna_SvC.tsv`, `13_isoform_usage/results/summary.tsv`
- **Figure:** `analysis/differentials/plots_and_tables/Figure_1d.png`

**61. We find almost no evidence that the two populations respond differently to soil.**

- **Evidence:** In this design Change vs Static is also the test of whether the response to soil differs with origin, and it finds 3 genes.
- **Strength:** negative result
- **Caveat:** This kind of test has low power with 3 libraries per group.
- **Source:** `11_contrasts/results/rna_SvC.tsv`, `00_setup/sample_sheet.tsv`

**62. We find no general hypoxia signature in worms at Furnas.**

- **Evidence:** None of 3 HIF1A-like genes, the VHL gene or 4 lactate dehydrogenase genes responds to destination (smallest adjusted p 0.20). The mature strand of Mir-210, a hypoxia-responsive miRNA in other animals, does not change (+0.09, adjusted p 0.66).
- **Strength:** negative result
- **Caveat:** Two related signals do change. The HIF prolyl hydroxylase gene EGLN1 (AgraG009611), itself a target of HIF in other animals, rises slightly (+0.40, adjusted p 0.004), and the scarce star strand of Mir-210 falls (−1.74). HIF is controlled mainly at the protein level, which we did not measure.
- **Source:** `analysis/messages/plots_and_tables/candidate_groups.tsv`, `11_contrasts/results/mirna_DvD.tsv`, `11_contrasts/results/rna_DvD.tsv`

**63. The chaperone response cannot be attributed to heat.**

- **Evidence:** The broad set "response to heat" is not enriched for Destination (CAMERA adjusted p 0.85, over-representation 0.26).
- **Strength:** negative result
- **Caveat:** The set is over-represented among genes that fall on leaving Furnas (adjusted p 0.0083), and the narrower set "regulation of cellular response to heat", which is largely chaperones and their regulators, is enriched for Destination (9.4 × 10⁻⁵). Heat remains one of several possible causes.
- **Source:** `12_functional_enrichment/results/rna_camera.tsv.gz`, `12_functional_enrichment/results/rna_ora.tsv.gz`

**64. Circulatory system development, blood circulation, blood vessel development and ion transport are not enriched in any contrast.**

- **Evidence:** Smallest adjusted p over the four sets and five contrasts: CAMERA 0.34, over-representation 0.79.
- **Strength:** negative result
- **Caveat:** Broader sets of more than 2,000 genes, such as epithelium or neuron development, were too large to be tested. GSEA, a second set test used only for comparison, does call ion transport for Origin (adjusted p 2.0 × 10⁻⁶). Single transport genes do respond (claim 15).
- **Source:** `12_functional_enrichment/results/rna_camera.tsv.gz`, `12_functional_enrichment/results/rna_ora.tsv.gz`, `docs/WORK_PLAN.md`, `12_functional_enrichment/results/rna_gsea.tsv.gz`

**65. Apart from cytochrome P450 genes, no functional theme is established for origin.**

- **Evidence:** CAMERA calls 550 sets, more than any other contrast, but 281 contain no significant gene in the direction called, and over-representation confirms only 14.
- **Strength:** negative result
- **Caveat:** Many of these sets rise together in a few libraries (see Open leads).
- **Source:** `analysis/messages/plots_and_tables/robustness_counts.tsv`

**66. The predicted miRNA–target network carries no detectable expression signal.**

- **Evidence:** Test specified in advance: do predicted targets of rising miRNAs fall, more than targets of shuffled seeds do? Spearman correlation between miRNA change and target expression, with the control mean and p in brackets: Change vs Static 0.006 (0.010; 0.32), Origin −0.020 (−0.011; 0.099), Destination −0.009 (−0.014; 0.83), leaving Furnas 0.005 (−0.001; 0.87), arriving −0.019 (−0.021; 0.63). 28,958 genes, 573 miRNAs; smallest adjusted p 0.50.
- **Strength:** negative result
- **Caveat:** No statement about what these miRNAs regulate should be made from the predictions. The test sees only effects on RNA level, not on translation.
- **Source:** `12_functional_enrichment/results/network_test.tsv`
- **Figure:** `analysis/mirna_network/plots_and_tables/supp_network_signal.png`

**67. No single responding miRNA has more oppositely changing targets than expected by chance.**

- **Evidence:** Unadjusted p < 0.05 for two of 19 mature miRNAs for Origin and two of 92 for Destination. None remains after adjustment (smallest 0.28 and 0.65).
- **Strength:** negative result
- **Source:** `11_contrasts/README.md`, `analysis/mirna_network/outputs_raw/mirna_opposite.tsv`
- **Figure:** `analysis/mirna_network/plots_and_tables/supp_destination_mirna_targets.png`

**68. Responding genes and predicted targets of responding miRNAs do not share more enriched functions than chance predicts.**

- **Evidence:** GO sets enriched on both sides, with the control mean in brackets: Origin 1 (2.1), Destination 10 (10.2), leaving Furnas 7 (5.5), arriving 10 (11.5). All adjusted p values are 1.
- **Strength:** negative result
- **Source:** `analysis/mirna_network/outputs_raw/coenrichment.tsv`
- **Figure:** `analysis/mirna_network/plots_and_tables/supp_coenrichment.png`

**69. We find no consistent treatment difference in MeDIP signal.**

- **Evidence:** Each contrast compares two independent pairs of libraries. Of 18,304 gene bodies, the number changing at least 2-fold in the same direction in both pairs, with the number changing in opposite directions in brackets, is 48 (40) for Change vs Static, 42 (46) for Origin and 40 (48) for Destination. The two pairs are uncorrelated in every gene region tested (largest absolute correlation 0.055). No gene set is enriched (smallest adjusted p 0.20).
- **Strength:** negative result
- **Caveat:** With one library per group no p value can be given for a gene, and only large, consistent changes could have been seen. This is not evidence that methylation is unaffected by treatment.
- **Source:** `analysis/differentials/outputs_raw/medip_counts.tsv`, `11_contrasts/results/medip_pair_correlation.tsv`, `12_functional_enrichment/results/medip_ora_exploratory.tsv.gz`
- **Figure:** `analysis/differentials/plots_and_tables/Supplementary_Figure_S4.png`

**70. A small difference between moved and unmoved groups in how many genes show MeDIP signal remains after depth adjustment, and it cannot be interpreted.**

- **Evidence:** Mean odds ratio for Change vs Static 0.97 after adjustment (0.89 before); for the origin-by-destination interaction, which carries the same information, 1.07 (1.24 before). Origin and Destination are both 1.01. At equal depth, 45.6% of promoters have a read in VM and 45.6% in MV, against 47.5% in VV and 47.3% in MM.
- **Strength:** descriptive
- **Caveat:** With one library per group, a treatment effect cannot be separated from differences between libraries in enrichment or duplication.
- **Source:** `analysis/methylome/outputs_raw/occurrence_odds_ratios_common_depth.tsv`, `analysis/methylome/outputs_raw/occurrence_vs_reads.tsv`
- **Figure:** `analysis/methylome/plots_and_tables/figS12_depth_effect.png`

**71. Differences in methylation between libraries are at most faintly related to differences in expression.**

- **Evidence:** The variances correlate at 0.04 over 16,560 genes. In the four matched library pairs, deviations in MeDIP and in expression correlate at 0.06 (p 0.042, the smallest that 24 re-pairings allow).
- **Strength:** weak
- **Caveat:** The second correlation is as large in unmethylated genes (0.07) as in methylated ones (0.06), so it may reflect DNA copy number and not methylation. An uncorrected comparison of variability gives 0.43, but simulated noise gives 0.40; it must not be quoted as biology.
- **Source:** `analysis/medip_vs_rna/outputs_raw/results_tests.tsv`, `analysis/medip_vs_rna/outputs_raw/results_signed.tsv`, `analysis/medip_vs_rna/outputs_raw/results_exploratory.tsv`
- **Figure:** `analysis/medip_vs_rna/plots_and_tables/medip_vs_rna_variance_signed.png`

**72. We detect no change in isoform usage with origin or with being moved.**

- **Evidence:** Of 7,964 genes tested, none is significant for Origin and none for Change vs Static (adjusted p < 0.05).
- **Strength:** negative result
- **Caveat:** The test is slightly conservative.
- **Source:** `13_isoform_usage/results/summary.tsv`, `11_contrasts/README.md`
- **Figure:** `analysis/isoforms/plots_and_tables/Supplementary_isoform_usage.png`

## 9. Open leads

These are observations to follow up, not claims. They should not appear as findings.

**L1. Gene sets for cilia, meiosis and the proteasome rise together in a few libraries, possibly because those samples held more reproductive tissue.**

- **Evidence:** They are highest in VV mesocosms 6F and 3F and VM mesocosm 12F, and their average scores correlate at 0.85 or more over the 12 libraries. CAMERA calls them for Origin (axoneme assembly 2.1 × 10⁻⁸, intraciliary transport 5.9 × 10⁻⁸, meiosis I 2.4 × 10⁻⁴, proteasome 2.4 × 10⁻⁵), but they contain almost no significant genes (3, 1, 1 and 0 higher). A comparison of library averages gives p 0.11 to 0.17.
- **Strength:** lead, not a claim
- **Caveat:** The tissue explanation is unverified. Records of size, maturity or tissue sampled for these mesocosms could test it.
- **Source:** `analysis/messages/outputs_raw/module_score_correlation.tsv`, `00_setup/sample_sheet.tsv`, `12_functional_enrichment/results/rna_camera.tsv.gz`, `12_functional_enrichment/results/rna_ora.tsv.gz`, `analysis/messages/plots_and_tables/module_library_tests.tsv`
- **Figure:** `analysis/messages/plots_and_tables/exploratory_module_scores.png`

**L2. For Destination, more GO sets than expected combine genes changing in one direction with predicted targets of miRNAs changing in the other.**

- **Evidence:** 50 sets against 29.8 in control networks (maximum 44, unadjusted p 0.0099). Leaving Furnas gives 12 against 6.0 (p 0.02). Matching directions show no excess for Destination (35 against 29.0, p 0.23).
- **Strength:** lead, not a claim
- **Caveat:** This was one of several exploratory looks, and the main test of the same question is negative (claim 68). 25 of the 50 sets also appear in at least half of the control networks, and KEGG pathways show no excess (13 against 12.3).
- **Source:** `analysis/mirna_network/outputs_raw/coenrichment.tsv`, `analysis/mirna_network/outputs_raw/coenrichment_sets_by_direction.tsv`
- **Figure:** `analysis/mirna_network/plots_and_tables/supp_coenrichment.png`
