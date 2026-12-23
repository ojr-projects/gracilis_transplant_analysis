# What the *Amynthas gracilis* transplant data show: claims and evidence

This document lists what the data support, for the people writing the manuscript. Each claim is one sentence, followed by its evidence, how strong that evidence is, any caveat that must travel with it, and where to find the numbers. Negative and unresolved results are claims too, in section 8.

## Summary

- **Destination soil is the main influence on gene expression.** It changes {de_DvD} genes, against {de_OvO} for origin and {de_SvC} for having been moved ([[de_main]], [[origin]], [[no_move]]). All {both} genes that respond in both transplants follow the soil ([[tracks]]).
- **The clearest functional response to Furnas soil is a rise in chaperones**, the proteins that help other proteins fold. It occurs in worms of both origins ([[chap]], [[chapgenes]]).
- **Some of the largest changes are in genes for transport and collagen processing**: an ammonium channel, two aquaporins, a sodium pump and a collagen-modifying enzyme all rise at Furnas ([[p4h]], [[rh]], [[transport]]).
- **MicroRNAs show the same pattern**: {mi_DvD} respond to destination, {mi_OvO} to origin and none to being moved ([[mi_main]]). Their predicted targets show no matching change, so we cannot say what they regulate here ([[no_net]]).
- **The genome has a mosaic methylome.** About half of genes carry gene-body methylation, and those genes are more stably expressed ([[mosaic]], [[flux]]). We detect no difference in methylation between treatments, but the design had little power to find one ([[no_meth]]).
- **Isoform usage changes with destination in {dtu_DvD} genes** ([[dtu]]).

## How to read this document

**Groups.** V is Furnas, the degassing volcanic site; M is Macela, the reference site. Groups are written origin then destination: VV, VM, MV and MM. Each has {pergroup} RNA-seq and {pergroup} microRNA-seq libraries, one per mesocosm.

**Contrasts.** Log2 fold changes are the first group over the second, so +1 is a doubling.

| Contrast | Compares | Code in the tables |
|---|---|---|
| Destination | worms living at Furnas (VV, MV) over worms living at Macela (VM, MM) | DvD |
| Origin | worms from Furnas (VV, VM) over worms from Macela (MV, MM) | OvO |
| Change vs Static | moved worms (VM, MV) over unmoved worms (VV, MM) | SvC |
| Leaving Furnas | VM over VV | VMvVV |
| Arriving at Furnas | MV over MM | MVvMM |

The last two are the single-transplant contrasts. They share no libraries, so agreement between them is a real check.

**Tests.** A gene or microRNA is "significant" at adjusted p < {alpha} (DESeq2, Benjamini–Hochberg adjustment). Gene sets come from Gene Ontology (GO), KEGG pathways and Pfam protein families, and are tested in two ways:

- **CAMERA**, the primary test, asks whether a set shifts more than other genes do. It assumes that genes in a set are only weakly correlated (a fixed value of {cor}).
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

=== genome | Descriptive
claim: The reference is a {genome_mb} Mb genome assembly in {scaffolds} scaffolds, with half of the sequence in scaffolds of at least {n50} kb.
evidence: Scaffold lengths of GenBank assembly `GCA_056882515.1`.

=== genes | Descriptive
claim: We annotate {genes} protein-coding genes with {transcripts} transcripts, and {multi} genes have more than one transcript.
evidence: {braker} genes were predicted by BRAKER3 from RNA-seq and protein evidence. A further {rescued} were added from assembled transcripts at loci where BRAKER3 had no gene. The added genes hold {resc_all} of the read pairs assigned to genes ({resc_lo} to {resc_hi} by library).

=== busco | Descriptive
claim: The gene set contains {busco_c} of conserved animal genes in complete form.
evidence: BUSCO search for {busco_n} genes expected in all animals: {busco_f} are fragmented and {busco_m} missing.
caveat: Absence of a gene from this annotation is not evidence that the species lacks it.

=== function | Descriptive
claim: {annot} genes ({annot_pc}) have a functional annotation by similarity to other species.
evidence: eggNOG-mapper: {annot_go} genes have GO terms and {annot_ko} have a KEGG orthologue.
caveat: Search thresholds were permissive because few close relatives are in the database, so individual assignments should be checked before a gene is discussed by name.

=== reads | Descriptive
claim: Between {map_lo} and {map_hi} of RNA-seq read pairs map to one place in the genome, and {asg_lo} to {asg_hi} of the counted alignments fall in annotated genes.
evidence: Range over {libs} libraries. The second figure uses all alignments given to the gene counter as its denominator, including those that map to several places.

=== isoforms | Descriptive
claim: {iso_expr} genes express more than one transcript isoform at an appreciable level.
evidence: Of {iso_multi} quantified genes with several transcripts. Quantification by salmon; an isoform counts if it averages at least one transcript per million and a tenth of its gene's expression.

=== mirnas | Descriptive
claim: We identify {mi_mature} mature microRNAs (miRNAs), of which {mi_cons} belong to {mi_fam} conserved families and {mi_novel} are novel.
evidence: miRDeep2 on pooled small-RNA reads: {mi_loci} of {mi_cand} candidate loci were kept. {mi_star} star strands (the usually less abundant strand of a precursor) are also reported, giving {mi_all} sequences.
caveat: miRDeep2 estimates that {mi_tp} of loci at the score threshold used are real, so some novel miRNAs will be false.
figure: analysis/mirna_network/plots_and_tables/supp_mirna_discovery.png

=== mirna_reads | Descriptive
claim: Conserved mature miRNAs take {mi_cons_reads} of all miRNA reads, and one of them, Mir-2685-P1-3p, takes {mi_top1}.
evidence: Mean share over {milibs} libraries. The ten most abundant miRNAs take {mi_top10}. Between {mi_asg_lo} and {mi_asg_hi} of small-RNA reads are assigned to a miRNA.
caveat: Abundances are relative, so a change in one very abundant miRNA can shift the apparent level of others.
figure: analysis/mirna_network/plots_and_tables/supp_mirna_discovery.png

=== medip_libs | Descriptive
claim: The {iplibs} MeDIP-seq libraries each match the RNA-seq library of the same mesocosm by genotype, so their treatment labels are secure.
evidence: Allele frequencies at {snps} variable sites called from RNA-seq; the best match is the expected library in all {geno_ok} cases. After removing duplicates the libraries hold {vv_reads} million (VV) to {mm_reads} million (MM) usable reads, and the Input {input_reads} million.
caveat: {dup_lo} to {dup_hi} of mapped MeDIP reads were duplicates, and usable depth differs between groups ([[depth]]).
figure: 08_MeDIP_mapping/results/genotype_check_library_match.png

## 2. Gene expression

**The soil a worm lived in during the experiment affects about ten times as many genes as the soil it came from.** Having been moved affects almost none ([[no_move]]).

### 2.1 Destination

=== de_main | Strong
claim: Destination changes the expression of {de_DvD} genes, {de_DvD_up} higher and {de_DvD_down} lower at Furnas.
evidence: DESeq2, {libs} libraries, {de_tested} genes tested, adjusted p < {alpha}. On the first axis of a principal component analysis, all libraries from Furnas soil lie on one side and all from Macela soil on the other. The separate single transplants agree ([[tracks]]).
figure: analysis/differentials/plots_and_tables/Figure_1d.png
extra: 11_contrasts/results/rna_pca.tsv {pca}

=== tracks | Strong
claim: All {both} genes that respond significantly in both single transplants change in opposite directions in the two, which means that they follow the soil.
evidence: {both_up} are higher at Furnas and {both_down} lower; {both_same} changes in the same direction. The two transplants share no libraries. The response is about the same size in both origins: the median ratio of Furnas-origin to Macela-origin fold changes is {tw_med}, and the correlation is {tw_r}.
figure: analysis/functional/plots_and_tables/Figure_4.png

=== small | Descriptive
claim: Most destination effects are small: {de_DvD_fold} of the {de_DvD} significant genes change at least 2-fold.
evidence: Among genes with a mean count of at least {basemin}, the median absolute log2 fold change is {med_dvd} for Destination and {med_ovo} for Origin.
figure: analysis/differentials/plots_and_tables/Supplementary_Figure_S2.png

=== p4h | Strong
claim: A collagen prolyl 4-hydroxylase gene (P4HA2-like, AgraG021196) rises {g AgraG021196 DvD fold}-fold at Furnas, the most significant change of any gene.
evidence: Log2 fold change {g AgraG021196 DvD lfc}, adjusted p {g AgraG021196 DvD padj}. The response is the same size in worms of both origins ({g AgraG021196 VMvVV lfc} on leaving Furnas, {g AgraG021196 MVvMM lfc} on arriving). Every Furnas-soil library is above every Macela-soil library.{sep AgraG021196 up}{smallest_p}
caveat: The enzyme needs oxygen and can respond to hypoxia in other animals, but we find no general hypoxia signature ([[no_hypoxia]]).
figure: analysis/functional/plots_and_tables/Figure_4.png

=== rh | Strong
claim: A gene of the Rh ammonium-channel family (AgraG013891) rises {g AgraG013891 DvD fold}-fold at Furnas, whatever the worm's origin.
evidence: Log2 fold change {g AgraG013891 DvD lfc}, adjusted p {g AgraG013891 DvD padj}; {g AgraG013891 VMvVV lfc} on leaving Furnas and {g AgraG013891 MVvMM lfc} on arriving, both significant. Origin has no significant effect on this gene (adjusted p {g AgraG013891 OvO padj}).
caveat: Rh proteins carry ammonia and, in some animals, CO₂. Which of these this channel carries is not known.
figure: analysis/functional/plots_and_tables/Supplementary_Rh_genes.png

=== transport | Strong
claim: Two aquaporins, a sodium/potassium pump subunit and inositol-3-phosphate synthase also rise at Furnas.
evidence: Aquaporin AgraG006364 {g AgraG006364 DvD lfc} (adjusted p {g AgraG006364 DvD padj}); aquaporin AgraG008889 {g AgraG008889 DvD lfc} ({g AgraG008889 DvD padj}); ATP1A1-like AgraG012329 {g AgraG012329 DvD lfc} ({g AgraG012329 DvD padj}); ISYNA1-like AgraG012575 {g AgraG012575 DvD lfc} ({g AgraG012575 DvD padj}). Each is also significant in both single transplants.{sig2 AgraG006364}{sig2 AgraG008889}{sig2 AgraG012329}{sig2 AgraG012575}
caveat: These genes were picked by hand for their link to water, ion and solute balance. No set-level test supports the group as a whole.
figure: analysis/functional/plots_and_tables/Supplementary_body_surface_genes.png

=== dot1l | Strong
claim: The histone methyltransferase gene DOT1L (AgraG025167) falls by more than half at Furnas.
evidence: Log2 fold change {g AgraG025167 DvD lfc}, adjusted p {g AgraG025167 DvD padj}; significant in both single transplants.{sig2 AgraG025167}
caveat: This is a change in RNA. Histone methylation was not measured.

=== metals | Moderate
claim: Genes for handling metals respond to Furnas soil in a mixed pattern, not as a uniform rise.
evidence: A metallothionein-like gene rises (AgraG005375, {g AgraG005375 DvD lfc}, adjusted p {g AgraG005375 DvD padj}). One ferritin rises (AgraG019712, {g AgraG019712 DvD lfc}, {g AgraG019712 DvD padj}) and another falls (AgraG024120, {g AgraG024120 DvD lfc}, {g AgraG024120 DvD padj}). Of {zip_n} ZIP-family zinc importers, {zip_down} fall and {zip_up} rise. Two highly expressed copper/zinc superoxide dismutases fall ({g AgraG026211 DvD lfc} and {g AgraG026210 DvD lfc}).
caveat: The groups were chosen by hand. The metallothionein was identified from its sequence, because the automatic annotation gave it no name.
figure: analysis/functional/plots_and_tables/Supplementary_body_surface_genes.png

=== globin | Moderate
claim: The {globins} most responsive globin genes, all highly expressed, fall by {glob_lo} to {glob_hi} at Furnas.
evidence: Adjusted p {glob_pmin} to {glob_pmax} for Destination.
caveat: Only one of the three is significant on leaving Furnas and none on arriving there.{globin_check}
figure: analysis/functional/plots_and_tables/Supplementary_body_surface_genes.png

=== polyamine | Weak
claim: Some genes of polyamine synthesis and the linked S-adenosylmethionine (SAM) cycle rise slightly at Furnas.
evidence: {poly_sig} of {poly_n} genes are significant, {poly_up} of them higher at Furnas. The largest significant change is {poly_max} log2 units. Tested together as one hand-assembled set, the genes shift upwards (CAMERA p {poly_set}, not adjusted).
caveat: The set was assembled after seeing the results. None of the five closest standard gene sets passes the primary test (smallest adjusted p {poly_cam}).
figure: analysis/functional/plots_and_tables/Supplementary_polyamine_SAM.png

### 2.2 Origin

=== origin | Moderate
claim: Origin affects the expression of {de_OvO} genes, {de_OvO_up} higher and {de_OvO_down} lower in worms from Furnas.
evidence: DESeq2, adjusted p < {alpha}. {ori_same} of them differ in the same direction in both soils, and {ori_only} of these have no significant response to destination.
caveat: Genes are selected on their average over the two soils, which favours agreement between them, so this is not independent confirmation. Some differences may reflect how reads are shared between near-identical gene copies, and not expression ([[rh_origin]]): one quick search, not yet repeated, found a near-identical protein elsewhere in the annotation for {dup_o} of {dup_on} Origin genes ({dup_op}), against {dup_r} of {dup_rn} random genes without an Origin effect ({dup_rp}).
figure: analysis/differentials/plots_and_tables/Figure_1d.png

=== origin_genes | Moderate
claim: Single genes that differ by origin include a carbonic anhydrase, higher in Furnas-origin worms, and a RIG-I-like immune receptor and a potassium channel, both lower.
evidence: Carbonic anhydrase AgraG009607 {g AgraG009607 OvO lfc} (adjusted p {g AgraG009607 OvO padj}); RIG-I-like AgraG030209 {g AgraG030209 OvO lfc} ({g AgraG030209 OvO padj}); potassium channel KCNMA1, AgraG020883 {g AgraG020883 OvO lfc} ({g AgraG020883 OvO padj}).
caveat: The RIG-I-like gene also responds to destination ({g AgraG030209 DvD lfc}, adjusted p {g AgraG030209 DvD padj}). Sequence differences between populations could affect read mapping.

=== rh_origin | Negative result
claim: We have no evidence that expression of Rh-family genes differs by origin, although three gene models are individually significant.
evidence: AgraG007575 has {rhc_a} times the counts in Furnas-origin worms; AgraG013604 and AgraG028749 have {rhc_b} and {rhc_c} times. The last two are partial models, {rhi_1} and {rhi_2} identical in protein sequence to parts of the first: they are one second copy of the gene, split into two models by gaps in the assembly. The summed counts of the three do not differ (ratio {rhc_ratio}, p {rhc_p}). The two copies are separate places in the genome and not one locus assembled twice: in DNA reads of the sequenced Furnas worm the first copy is at {rhd_a} of the depth of its flank and the second at {rhd_b}, {rhd_sum} together, where two versions of one locus would add up to a single flank's depth.
caveat: The reduced depth of the second copy in a Furnas worm, and its lower expression in Furnas-origin worms, suggest that the second copy is carried at lower copy number in the Furnas population. This is not shown: the depth comes from one worm at about {rhd_cov}-fold coverage, and no DNA of Macela worms is available. A difference in copy number would be a genetic difference between the populations, not a difference in regulation.
figure: analysis/functional/plots_and_tables/Supplementary_Rh_genes.png

=== origin_cluster | Weak
claim: Genes that differ by origin tend to lie near each other in the genome, as inherited differences between the populations would produce.
evidence: {near_obs} of them have another within {near} kb, against {near_exp} on average in {near_n} random gene sets (largest {near_max}).
caveat: Neighbouring genes can also share regulation or be fragments of one gene, so this does not show a genetic basis.

### 2.3 Transplant status

=== svc | Weak
claim: Only {de_SvC} genes differ between moved and unmoved worms.
evidence: A hemicentin-like gene (AgraG020178, {g AgraG020178 SvC lfc}, adjusted p {g AgraG020178 SvC padj}), a gene without annotation (AgraG017240, {g AgraG017240 SvC lfc}, {g AgraG017240 SvC padj}) and a secreted protein of the CAP family (AgraG000156, {g AgraG000156 SvC lfc}, {g AgraG000156 SvC padj}).
caveat: For the first two, one group has almost no reads. A sequence or copy-number difference that stops reads mapping could cause this and should be ruled out first.
extra: analysis/messages/plots_and_tables/interaction_and_origin_genes_by_library.tsv

### 2.4 The two single transplants

=== leave | Strong
claim: Moving worms from Furnas to Macela changes {de_VMvVV} genes, {de_VMvVV_up} up and {de_VMvVV_down} down.
evidence: VM against VV, {pergroup} libraries each, in a model of all {libs} libraries. Of the {only_vm} genes significant only in this transplant, {only_vm_opp} change in the soil-following direction in the other.
caveat: Being significant in only one transplant mostly reflects limited power. It should not be described as a response specific to one population ([[no_interaction]]).
figure: analysis/differentials/plots_and_tables/Figure_1d.png

=== arrive | Strong
claim: Moving worms from Macela to Furnas changes {de_MVvMM} genes, {de_MVvMM_up} up and {de_MVvMM_down} down.
evidence: MV against MM, tested as in [[leave]]. Of the {only_mv} genes significant only in this transplant, {only_mv_opp} change in the soil-following direction in the other.
caveat: As for [[leave]].
figure: analysis/differentials/plots_and_tables/Figure_1d.png

## 3. Functional themes

**Chaperones are the best-supported theme: they stand out as gene sets, gene by gene, and in worms of both origins.** The other themes depend on the assumption that genes within a set are only weakly correlated ([[camera]]).

=== chap | Strong
claim: Chaperone gene families of the heat-shock protein classes HSP70 and HSP90 are expressed more highly in Furnas soil, in worms of both origins.
evidence: HSP70 family: CAMERA adjusted p {s DvD HSP70 camera}, over-representation {s DvD HSP70 oraup}, {s DvD HSP70 nup} of {s DvD HSP70 size} genes significant and higher. HSP90 family: {s DvD HSP90 camera} and {s DvD HSP90 oraup}, {s DvD HSP90 nup} of {s DvD HSP90 size}. HSP70 is enriched in both single transplants (CAMERA {s VMvVV HSP70 camera} on leaving Furnas, {s MVvMM HSP70 camera} on arriving). The average HSP70 score of every Furnas-soil library is above that of every Macela-soil library.
caveat: In the strictest set-level check, HSP70 passes only on leaving Furnas ([[camera]]). We rate the claim strong because the response also holds gene by gene in both transplants ([[chapgenes]]). Chaperones respond to several kinds of stress, so this should not be called a heat response ([[no_heat]]).
figure: analysis/functional/plots_and_tables/Figure_4.png
extra: analysis/messages/outputs_raw/module_scores_by_library.tsv

=== chapgenes | Strong
claim: The chaperone response is visible in individual genes of several chaperone families.
evidence: Of {ch_n} chaperone genes tested, {ch_both} are significant in both single transplants, and {ch_up} of these are higher at Furnas. Examples, as log2 fold change for Destination: HSP70-family AgraG018919 {g AgraG018919 DvD lfc} (adjusted p {g AgraG018919 DvD padj}) and AgraG002338 {g AgraG002338 DvD lfc} ({g AgraG002338 DvD padj}); HSP90 AgraG018933 {g AgraG018933 DvD lfc} ({g AgraG018933 DvD padj}); DNAJB1-like AgraG003279 {g AgraG003279 DvD lfc} ({g AgraG003279 DvD padj}); BAG3-like AgraG024944 {g AgraG024944 DvD lfc} ({g AgraG024944 DvD padj}); CHORDC1-like AgraG018299 {g AgraG018299 DvD lfc} ({g AgraG018299 DvD padj}). All six are significant in both single transplants.{sig2 AgraG018919}{sig2 AgraG002338}{sig2 AgraG018933}{sig2 AgraG003279}{sig2 AgraG024944}{sig2 AgraG018299}
caveat: One VV library (mesocosm 3F) has extreme values for the most inducible genes, so average fold changes for AgraG002338 and AgraG024944 are inflated. The direction does not depend on it.
figure: analysis/functional/plots_and_tables/Figure_4.png

=== folding | Moderate
claim: The wider set of protein-folding genes is also higher in Furnas soil.
evidence: {s DvD GO:0006457 nup} of {s DvD GO:0006457 size} genes are significant and higher, {s DvD GO:0006457 ndown} lower. CAMERA adjusted p {s DvD GO:0006457 camera}, over-representation {s DvD GO:0006457 oraup}. The narrower set "protein refolding" agrees ({s DvD GO:0042026 camera} and {s DvD GO:0042026 oraup}).
caveat: The wider set does not pass when gene correlation is estimated from the data; protein refolding passes the more lenient version of that check ([[camera]]).

=== egr | Moderate
claim: Transcription factors of the EGR family, which respond early to many stimuli, are higher in Furnas soil.
evidence: {s DvD DUF3446 nup} of {s DvD DUF3446 size} genes are significant and higher. CAMERA adjusted p {s DvD DUF3446 camera}, over-representation {s DvD DUF3446 oraup}. The set is also enriched on arriving at Furnas ({s MVvMM DUF3446 camera}) and falls on leaving ({s VMvVV DUF3446 camera}).
caveat: The genes are strongly correlated with each other, so the primary test overstates the evidence. These genes can also respond to handling.
figure: analysis/functional/plots_and_tables/Figure_4.png

=== ribosome | Moderate
claim: Ribosomal protein genes rise in Macela worms moved to Furnas.
evidence: Cytosolic ribosome, arriving at Furnas: CAMERA adjusted p {s MVvMM GO:0022626 camera}, over-representation {s MVvMM GO:0022626 oraup}, {s MVvMM GO:0022626 nup} of {s MVvMM GO:0022626 size} genes significant and higher.
caveat: The changes are small, and the set is not enriched for Destination overall by the primary test (adjusted p {s DvD GO:0022626 camera}).
figure: analysis/functional/plots_and_tables/Figure_4.png

=== glutathione | Moderate
claim: Genes of glutathione metabolism, which includes detoxification enzymes, are lower in Furnas soil.
evidence: {s DvD GO:0006749 ndown} of {s DvD GO:0006749 size} genes are significant and lower, {s DvD GO:0006749 nup} higher. CAMERA adjusted p {s DvD GO:0006749 camera}, over-representation {s DvD GO:0006749 oradown}. The set rises on leaving Furnas ({s VMvVV GO:0006749 camera}). Two glutathione transferases lead: AgraG012756 ({g AgraG012756 DvD lfc}) and AgraG024433 ({g AgraG024433 DvD lfc}).
caveat: The set is not significant on arriving at Furnas (adjusted p {s MVvMM GO:0006749 camera}).
figure: analysis/functional/plots_and_tables/Figure_4.png

=== sox | Moderate
claim: SOX-type and related HMG-box genes, which regulate development, are lower in Furnas soil.
evidence: {s DvD HMG_box_2 ndown} of {s DvD HMG_box_2 size} genes are significant and lower. CAMERA adjusted p {s DvD HMG_box_2 camera}, over-representation {s DvD HMG_box_2 oradown}. Both single transplants agree (CAMERA {s VMvVV HMG_box_2 camera} on leaving Furnas, {s MVvMM HMG_box_2 camera} on arriving). The clearest gene is SOX2-like AgraG005388 ({g AgraG005388 DvD lfc}, adjusted p {g AgraG005388 DvD padj}).
caveat: The set is small and does not pass when gene correlation is estimated from the data.
figure: analysis/functional/plots_and_tables/Figure_4.png

=== immune | Weak
claim: Some innate-immune genes are lower in Furnas soil.
evidence: RIG-I-like receptor pathway: CAMERA adjusted p {s DvD map04622 camera}, over-representation {s DvD map04622 oradown}. Toll-like receptor pathway: over-representation {s DvD map04620 oradown}. A highly expressed C-type lectin falls (AgraG023131, {g AgraG023131 DvD lfc}, adjusted p {g AgraG023131 DvD padj}).
caveat: The Toll-like pathway does not pass the primary test (adjusted p {s DvD map04620 camera}), and the RIG-I-like pathway passes narrowly.

=== collagen | Weak
claim: Several collagen genes are lower in Furnas soil.
evidence: {s DvD Collagen ndown} of {s DvD Collagen size} genes are significant and lower, {s DvD Collagen nup} higher; over-representation adjusted p {s DvD Collagen oradown}. The strongest named gene is COL4A2-like AgraG013108 ({g AgraG013108 DvD lfc}).
caveat: The set does not pass the primary test (adjusted p {s DvD Collagen camera}) or a comparison of library averages (p {lib_coll}). This is not enough to claim a change in the body wall or cuticle.

=== p450 | Moderate
claim: Cytochrome P450 genes are expressed less in Furnas-origin worms.
evidence: {s OvO p450 ndown} of {s OvO p450 size} genes are significant for Origin, all lower. CAMERA adjusted p {s OvO p450 camera}, over-representation {s OvO p450 oradown}, comparison of library averages p {lib_p450}.
caveat: The average is lowest in VV worms, so this may be a feature of that group and not of origin. Enriched "steroid hormone" sets reflect these same genes ({ster_p450} of {ster_sig}) and should not be reported as hormone results. None of the {ster_p450} P450 genes has a near-identical copy of the kind described in [[origin]].
extra: analysis/messages/outputs_raw/module_scores_by_library.tsv; analysis/functional/plots_and_tables/OPEN_LEADS.md
figure: analysis/functional/plots_and_tables/Figure_4.png

=== camera | Descriptive
claim: Almost none of the gene-set results survive when the correlation between genes is estimated from our own data.
evidence: CAMERA with the fixed correlation of {cor} gives {cam_all} significant sets over five contrasts. With the correlation estimated per set, {cam_est} remains (HSP70, on leaving Furnas). A more lenient version, added after the results were seen, keeps {cam_g2}; chaperone sets are the most consistent among them.
caveat: The estimates are themselves noisy with {libs} libraries. Treat all themes except chaperones as provisional, and do not use the number of enriched sets as a measure of importance.
extra: analysis/messages/plots_and_tables/sets_passing_estimated_correlation_G2.tsv

## 4. MicroRNAs

**miRNAs respond to destination more than to origin, as genes do.** What the responding miRNAs regulate is not known ([[no_net]]).

=== mi_main | Strong
claim: Destination changes the abundance of {mi_DvD} miRNAs, {mi_DvD_up} higher and {mi_DvD_down} lower at Furnas.
evidence: DESeq2, {milibs} libraries, {mi_tested} sequences tested (mature and star strands), adjusted p < {alpha}; {mi_DvD_fold} change at least 2-fold. On leaving Furnas {mi_VMvVV} change and on arriving {mi_MVvMM}. The {mi_both} significant in both change in opposite directions, so they follow the soil.
figure: analysis/differentials/plots_and_tables/Supplementary_Figure_S3.png

=== mi_families | Moderate
claim: At Furnas, Mir-184 and several members of the Mir-10, Bantam and Let-7 families rise, while Mir-22 and part of the Mir-1997 family fall.
evidence: Significant mature miRNAs over those tested: Mir-184 {fam_Mir-184_up} of {fam_Mir-184} ({m184_lo} to {m184_hi}), Mir-10 {fam_Mir-10_up} of {fam_Mir-10}, Bantam {fam_Bantam_up} of {fam_Bantam}, Let-7 {fam_Let-7_up} of {fam_Let-7}, Mir-1997 {fam_Mir-1997_down} of {fam_Mir-1997} (lower). Mir-22-P3-3p: {m Agra-Mir-22-P3-3p DvD lfc}, adjusted p {m Agra-Mir-22-P3-3p DvD padj}, significant in both single transplants.{msig2 Agra-Mir-22-P3-3p}
caveat: Members of a family have similar sequences and are not independent of each other.
figure: analysis/mirna_network/plots_and_tables/supp_destination_mirna_targets.png

=== mi_strands | Weak
claim: Conserved mature miRNAs that respond to destination mostly rise at Furnas, whereas star strands mostly fall.
evidence: Conserved mature: {mi_cons_up} higher, {mi_cons_down} lower. Novel mature: {mi_nov_up} and {mi_nov_down}. Star strands: {mi_st_up} and {mi_st_down}. Fisher's exact test of strand type against direction, p {mi_fisher}.
caveat: The test treats miRNAs as independent and was made after seeing the data. The pattern could come from faster turnover, or from the relative nature of the counts, and should not be interpreted yet.
extra: analysis/messages/plots_and_tables/mirna_counts_by_class.tsv

=== mi_origin | Moderate
claim: Origin changes the abundance of {mi_OvO} miRNAs, {mi_OvO_up} higher and {mi_OvO_down} lower in Furnas-origin worms.
evidence: Adjusted p < {alpha}. Of the mature Mir-10 members, {m10_ovo_down} are lower ({m10_lo} to {m10_hi}). Mir-133-P1-5p ({m Agra-Mir-133-P1-5p OvO lfc}) and two Mir-317 members ({m Agra-Mir-317-P3-3p OvO lfc} and {m Agra-Mir-317-P6-3p OvO lfc}) are higher.
caveat: One abundant Mir-10 member moves the other way ({m Agra-Mir-10-P2-5p OvO lfc}), so the family should not be described as lower overall.
figure: analysis/mirna_network/plots_and_tables/supp_origin_mirna_targets.png

## 5. The predicted miRNA–target network

**The predicted network holds slightly more connections than chance, but nothing in our expression data shows that it is active.** The test of the network is [[no_net]].

A connection (edge) joins a miRNA to a gene whose 3′UTR has at least one perfect 8-nucleotide seed site, the strongest class of predicted site. Each comparison is with {ncontrol} control networks, in which every miRNA's seed is shuffled but keeps its base composition.

=== net | Moderate
claim: The predicted network has {edges} edges between {mi_mature} mature miRNAs and {net_genes} genes, {edges_ratio} times as many as expected from seed composition.
evidence: Control networks have {edges_ctl} edges on average, and none has more than {edges_hi} (range {edges_lo} to {edges_hi}).
caveat: A ratio this close to one means that most individual edges are expected by chance. {utr3_inferred} of the scanned 3′UTRs are inferred windows of up to {window} nucleotides, not observed ones.
figure: analysis/mirna_network/plots_and_tables/supp_target_network.png

=== net_typical | Descriptive
claim: The typical miRNA has almost no more predicted targets than its shuffled controls.
evidence: The median ratio of real to control targets is {net_med}. {net_p05} of {mi_mature} miRNAs exceed their controls at p < {alpha} without adjustment, where about {net_exp} are expected by chance.
figure: analysis/mirna_network/plots_and_tables/supp_target_network.png

=== net_arm | Descriptive
claim: The excess of predicted targets is larger for mature miRNAs than for star strands.
evidence: Ratio of real to control edges {cls_mat} for mature miRNAs (range over controls {cls_mat_lo} to {cls_mat_hi}) and {cls_star} for star strands ({cls_star_lo} to {cls_star_hi}).
caveat: The ranges reflect the control networks only, not variation between miRNAs.
figure: analysis/mirna_network/plots_and_tables/supp_target_network.png

=== net_degree | Descriptive
claim: How many miRNAs are predicted to target a gene depends mainly on the length of its 3′UTR.
evidence: Spearman correlation between 3′UTR length and edges per gene is {utr_rho} in the predicted network and {utr_rho_ctl} in the controls. The median gene has {deg_gene} edges (controls {deg_gene_ctl}) and the median miRNA {deg_mirna} (controls {deg_mirna_ctl}).
caveat: Highly connected genes should not be presented as regulatory hubs.
figure: analysis/mirna_network/plots_and_tables/fig3c_network_degree.png

## 6. Isoform usage

**Destination changes which isoforms some genes use, and splicing genes are over-represented among them.**

Isoform usage is the share of a gene's expression carried by each of its transcripts. We tested {dtu_genes_t} genes with {dtu_tx_t} transcripts.

=== dtu | Moderate
claim: Isoform usage differs between destinations in {dtu_DvD} genes.
evidence: satuRn, adjusted p < {alpha} at gene level. In {dtu_big} of them an isoform's share changes by at least {delta}. With treatment labels shuffled {mock_n} times, at most {mock_max} gene is called (empirical p {mock_p}). A second method, DEXSeq, finds all {dtu_DvD} among its {dtu_dex}.
caveat: The list depends on the choice of null distribution. The test specified in advance gives {dtu_DvD} genes; satuRn's alternative, estimated from the data, leaves {dtu_emp}. DEXSeq's longer list is not usable alone, because it calls a median of {dex_mock} genes with shuffled labels.
figure: analysis/isoforms/plots_and_tables/Supplementary_isoform_usage.png

=== dtu_de | Descriptive
claim: {dtu_notde} of the {dtu_DvD} genes change isoform usage without a detected change in overall expression.
evidence: The other {dtu_de} are also differentially expressed, against {dtu_de_exp} expected by chance (Fisher's exact test, p {dtu_de_p}).
figure: analysis/isoforms/plots_and_tables/Supplementary_isoform_usage.png

=== dtu_big | Moderate
claim: In some genes the main isoform switches between soils, including the splicing factor TRA2B.
evidence: Change in the share of expression carried by one of the two isoforms: TRA2B (AgraG013594) {use_TRA2B}, MTA1-like (AgraG016374) {use_MTA1}, NNT-like (AgraG013360) {use_NNT}, PPIB-like (AgraG022559) {use_PPIB}. In each, a different isoform is dominant at Furnas and at Macela.{switch}
caveat: Taken from the list in [[dtu]], with the same dependence on the null. The effect of these isoforms on the proteins has not been examined.
extra: 13_isoform_usage/results/dtu_transcripts.tsv.gz
figure: analysis/isoforms/plots_and_tables/Supplementary_isoform_usage.png

=== splicing | Weak
claim: Genes whose isoform usage changes with destination are enriched for splicing and mRNA-processing genes.
evidence: The one functional hypothesis set in advance: {sp_in} of {sp_list} annotated genes, against {sp_exp} expected from {sp_set} of {sp_bg}; odds ratio {sp_or}, adjusted p {sp_holm}. The result holds after allowing for isoform number, expression and transcript length (odds ratio {sp_adj}, p {sp_adjp}). A rank test that needs no gene list agrees (p {sp_rank}).
caveat: It rests on {sp_in} genes (HNRNPAB, TRA2B, RBM5, LUC7L, HNRNPA1 and the unnamed AgraG014519), drawn from a list that depends on the choice of null.
figure: analysis/isoforms/plots_and_tables/Supplementary_isoform_usage.png

=== dtu_single | Weak
claim: The single transplants show few isoform changes, {dtu_MVvMM} genes on arriving at Furnas and {dtu_VMvVV} on leaving, and neither list is established.
evidence: Same test. Only {mock_n9} shuffles of the labels are possible, so the empirical p cannot fall below {fdr_sites}.
caveat: These contrasts have less power, so few calls do not mean few effects.
figure: analysis/isoforms/plots_and_tables/Supplementary_isoform_usage.png

## 7. The methylome

**About half of the genes carry methylation along the gene body, and these genes are expressed at higher and steadier levels.** The pattern is nearly identical in all four libraries, so these claims describe the species and not the treatments.

Methylation level below means the log2 ratio of MeDIP to Input signal. CpG depletion means fewer CG dinucleotides than base composition predicts. It builds up over generations where DNA is methylated in the germline, so it is an independent sign of methylation, read from the genome sequence alone.

=== mosaic | Descriptive
claim: Genes fall into two classes of gene-body methylation, and {mt_frac} are classed as methylated.
evidence: {mt_genes} genes; the methylation level has two clear modes, and the threshold ({mt_thr}) was calibrated against CpG depletion. The 95% bootstrap interval for the share is {mt_lo} to {mt_hi}, and it ranges from {mt_vlo} to {mt_vhi} over alternative choices. MeDIP signal alone gives {mt_alone}.
caveat: The share depends on where the threshold is set. MeDIP measures enrichment over a region, not the methylation of single cytosines.
figure: analysis/methylome/plots_and_tables/figS14_methylation_threshold.png

=== cpg | Descriptive
claim: Methylated genes are depleted of CpG, as expected from long-term methylation in the germline.
evidence: Classes based on MeDIP and on intronic CpG content agree for {mt_agree} of {mt_cpg_genes} genes (Cohen's kappa {mt_kappa}; area under the ROC curve {mt_auc}).
caveat: The MeDIP threshold was chosen to match the CpG classes, which raises the agreement. The area under the curve does not depend on the threshold.
figure: analysis/methylome/plots_and_tables/figS14_methylation_threshold.png

=== profile | Descriptive
claim: Methylation is concentrated within genes: it is lowest in the promoter and 5′UTR and highest in the second and third coding exons.
evidence: Mean methylation level: promoter ({promoterbp} kb upstream) {prof_promoter}, 5′UTR {prof_utr5}, first to third coding segments {prof_cds1}, {prof_cds2} and {prof_cds3}, first and second introns {prof_intron1} and {prof_intron2}. The correlation between any two libraries' profiles is at least {prof_r}.
figure: analysis/methylome/plots_and_tables/fig2_depth_over_input.png

=== decile | Descriptive
claim: Methylation rises with expression level and then dips in the most highly expressed genes.
evidence: The share of methylated genes is {dec1} in the lowest tenth of expression, {dec8} in the eighth and ninth tenths and {dec10} in the highest. In the third coding segment the level goes from {dp_cds3_1} (lowest tenth) to {dp_cds3_8} (eighth) and {dp_cds3_10} (highest). In promoters it falls, from {dp_promoter_1} to {dp_promoter_10}.
caveat: This is a pattern between genes. It does not show that methylation raises expression.
figure: analysis/methylome/plots_and_tables/fig3a_expression_deciles.png

=== intron | Descriptive
claim: MeDIP signal rises towards the 3′ end of introns, more than the Input does.
evidence: Over the last {tail} bases of the first two introns the read rate rises {i3_lo}- to {i3_hi}-fold in the four MeDIP libraries and {i3_in}-fold in the Input.
caveat: Reads were extended to {tail} bases, so signal near the junction includes fragments centred in the next exon.
figure: analysis/methylome/plots_and_tables/figS10_intron_3prime_occurrence.png

=== depth | Descriptive
claim: How many genes show any MeDIP signal depends on sequencing depth, and depth accounts for nearly all of the difference between the groups.
evidence: Randomly thinning the deepest library (MM) to the depth of the shallowest (VV) would leave {oc_promoter_thin} of promoters with a read; {oc_promoter_vv} is observed in VV and {oc_promoter_mm} in unthinned MM. For gene bodies the values are {oc_genebody_thin}, {oc_genebody_vv} and {oc_genebody_mm}. After adjustment to a common depth, the mean gap between the highest and lowest library falls from {gap_obs} to {gap_adj}.
caveat: Do not present the raw curves, or odds ratios made from them, as treatment effects. Gene bodies are close to saturation, so occurrence says little about them.
figure: analysis/methylome/plots_and_tables/figS12_depth_effect.png

=== flux | Moderate
claim: Genes with higher gene-body methylation have less variable expression.
evidence: Partial Spearman correlation {lv_rho} (95% interval {lv_lo} to {lv_hi}) over {lv_n} genes, allowing for expression level, gene length, Input density and base composition; adjusted p {lv_holm}. It holds in every fifth of expression level ({lv_qlo} to {lv_qhi}). After adjustment, expression variance is {lv_fold} times lower in the most methylated fifth than in the least. CpG content, read from the sequence alone, agrees ({lv_cpg}, so CpG-depleted genes vary less).
caveat: This is an association between genes, not evidence that methylation stabilises expression; gene age, function or tissue specificity could explain it. One control was not null: Input density in place of methylation gives {lv_input}. Simulated expression gives {lv_sim}, as it should.
figure: analysis/medip_vs_rna/plots_and_tables/medip_vs_rna_level_flux.png

=== flux_general | Moderate
claim: The link with methylation mostly concerns the general stability of a gene's expression, not its response to the transplant.
evidence: The correlation is {lv_within} for variation within groups. For variation between groups, once variation within groups is allowed for, it is {lv_between}.
figure: analysis/medip_vs_rna/plots_and_tables/medip_vs_rna_level_flux.png

=== flux_where | Moderate
claim: The link is present for methylation of exons and introns but almost absent for promoters.
evidence: Partial correlations {lv_exon} (exons), {lv_intron} (introns) and {lv_prom} (promoters, {lv_prom_n} genes).
caveat: Far fewer promoters had enough reads to test.
figure: analysis/medip_vs_rna/plots_and_tables/medip_vs_rna_level_flux.png

## 8. What the data do not support

**We find no general response to being moved, no detectable effect of the predicted miRNA targets, and no detectable treatment difference in methylation.** These limits should be stated in the paper wherever the topic comes up.

=== no_move | Negative result
claim: We detect no general response to being transplanted.
evidence: Change vs Static gives {de_SvC} genes ([[svc]]), no miRNAs and no genes with changed isoform usage. No gene responds in the same direction in both transplants ([[tracks]]). CAMERA calls {svc_sets} gene sets, but none contains a significant gene.
caveat: Say "not detected". All worms were handled and kept in mesocosms, so effects of handling common to all groups cannot be seen.
figure: analysis/differentials/plots_and_tables/Figure_1d.png
extra: 11_contrasts/results/mirna_SvC.tsv {no_mirna}; 13_isoform_usage/results/summary.tsv {no_dtu}

=== no_interaction | Negative result
claim: We find almost no evidence that the two populations respond differently to soil.
evidence: In this design Change vs Static is also the test of whether the response to soil differs with origin, and it finds {de_SvC} genes.
caveat: This kind of test has low power with {pergroup} libraries per group.

=== no_hypoxia | Negative result
claim: We find no general hypoxia signature in worms at Furnas.
evidence: None of {hif} HIF1A-like genes, the VHL gene or {ldh} lactate dehydrogenase genes responds to destination (smallest adjusted p {hyp_pmin}). The mature strand of Mir-210, a hypoxia-responsive miRNA in other animals, does not change ({m Agra-Mir-210-P1-3p DvD lfc}, adjusted p {m Agra-Mir-210-P1-3p DvD padj}).
caveat: Two related signals do change. The HIF prolyl hydroxylase gene EGLN1 (AgraG009611), itself a target of HIF in other animals, rises slightly ({g AgraG009611 DvD lfc}, adjusted p {g AgraG009611 DvD padj}), and the scarce star strand of Mir-210 falls ({m Agra-Mir-210-P1-5p DvD lfc}). HIF is controlled mainly at the protein level, which we did not measure.

=== no_heat | Negative result
claim: The chaperone response cannot be attributed to heat.
evidence: The broad set "response to heat" is not enriched for Destination (CAMERA adjusted p {s DvD GO:0009408 camera}, over-representation {s DvD GO:0009408 oraup}).
caveat: The set is over-represented among genes that fall on leaving Furnas (adjusted p {s VMvVV GO:0009408 oradown}), and the narrower set "regulation of cellular response to heat", which is largely chaperones and their regulators, is enriched for Destination ({s DvD GO:1900034 camera}). Heat remains one of several possible causes.

=== no_broad | Negative result
claim: Circulatory system development, blood circulation, blood vessel development and ion transport are not enriched in any contrast.
evidence: Smallest adjusted p over the four sets and five contrasts: CAMERA {broad_cam}, over-representation {broad_ora}.
caveat: Broader sets of more than {maxset} genes, such as epithelium or neuron development, were too large to be tested. GSEA, a second set test used only for comparison, does call ion transport for Origin (adjusted p {s OvO GO:0006811 gsea}). Single transport genes do respond ([[transport]]).

=== no_origin_theme | Negative result
claim: Apart from cytochrome P450 genes, no functional theme is established for origin.
evidence: CAMERA calls {ovo_sets} sets, more than any other contrast, but {ovo_empty} contain no significant gene in the direction called, and over-representation confirms only {ovo_ora}.
caveat: Many of these sets rise together in a few libraries (see Open leads).

=== no_net | Negative result
claim: The predicted miRNA–target network carries no detectable expression signal.
evidence: Test specified in advance: do predicted targets of rising miRNAs fall, more than targets of shuffled seeds do? Spearman correlation between miRNA change and target expression, with the control mean and p in brackets: Change vs Static {nt_SvC} ({nt_SvC_ctl}; {nt_SvC_p}), Origin {nt_OvO} ({nt_OvO_ctl}; {nt_OvO_p}), Destination {nt_DvD} ({nt_DvD_ctl}; {nt_DvD_p}), leaving Furnas {nt_VMvVV} ({nt_VMvVV_ctl}; {nt_VMvVV_p}), arriving {nt_MVvMM} ({nt_MVvMM_ctl}; {nt_MVvMM_p}). {nt_genes} genes, {nt_mirnas} miRNAs; smallest adjusted p {nt_holm}.
caveat: No statement about what these miRNAs regulate should be made from the predictions. The test sees only effects on RNA level, not on translation.
figure: analysis/mirna_network/plots_and_tables/supp_network_signal.png

=== no_mi | Negative result
claim: No single responding miRNA has more oppositely changing targets than expected by chance.
evidence: Unadjusted p < {alpha} for {mo_OvO_p05} of {mo_OvO} mature miRNAs for Origin and {mo_DvD_p05} of {mo_DvD} for Destination. None remains after adjustment (smallest {mo_OvO_bh} and {mo_DvD_bh}).
figure: analysis/mirna_network/plots_and_tables/supp_destination_mirna_targets.png

=== no_coenr | Negative result
claim: Responding genes and predicted targets of responding miRNAs do not share more enriched functions than chance predicts.
evidence: GO sets enriched on both sides, with the control mean in brackets: Origin {co_OvO} ({co_OvO_ctl}), Destination {co_DvD} ({co_DvD_ctl}), leaving Furnas {co_VMvVV} ({co_VMvVV_ctl}), arriving {co_MVvMM} ({co_MVvMM_ctl}). All adjusted p values are {co_p}.
figure: analysis/mirna_network/plots_and_tables/supp_coenrichment.png

=== no_meth | Negative result
claim: We find no consistent treatment difference in MeDIP signal.
evidence: Each contrast compares two independent pairs of libraries. Of {me_tested} gene bodies, the number changing at least 2-fold in the same direction in both pairs, with the number changing in opposite directions in brackets, is {me_SvC} ({me_SvC_opp}) for Change vs Static, {me_OvO} ({me_OvO_opp}) for Origin and {me_DvD} ({me_DvD_opp}) for Destination. The two pairs are uncorrelated in every gene region tested (largest absolute correlation {me_rho}). No gene set is enriched (smallest adjusted p {me_ora}).
caveat: With one library per group no p value can be given for a gene, and only large, consistent changes could have been seen. This is not evidence that methylation is unaffected by treatment.
figure: analysis/differentials/plots_and_tables/Supplementary_Figure_S4.png

=== occ | Descriptive
claim: A small difference between moved and unmoved groups in how many genes show MeDIP signal remains after depth adjustment, and it cannot be interpreted.
evidence: Mean odds ratio for Change vs Static {or_SvC_common_depth} after adjustment ({or_SvC_unadjusted} before); for the origin-by-destination interaction, which carries the same information, {or_interaction_common_depth} ({or_interaction_unadjusted} before). Origin and Destination are both {or_OvO_common_depth}.{same_or} At equal depth, {oc_VM} of promoters have a read in VM and {oc_MV} in MV, against {oc_promoter_vv} in VV and {oc_promoter_thin} in MM.
caveat: With one library per group, a treatment effect cannot be separated from differences between libraries in enrichment or duplication.
figure: analysis/methylome/plots_and_tables/figS12_depth_effect.png

=== no_covar | Weak
claim: Differences in methylation between libraries are at most faintly related to differences in expression.
evidence: The variances correlate at {vv_rho} over {vv_n} genes. In the four matched library pairs, deviations in MeDIP and in expression correlate at {sg_r} (p {sg_p}, the smallest that {sg_of} re-pairings allow).
caveat: The second correlation is as large in unmethylated genes ({sg_unmeth}) as in methylated ones ({sg_meth}), so it may reflect DNA copy number and not methylation. An uncorrected comparison of variability gives {vv_raw}, but simulated noise gives {vv_noise}; it must not be quoted as biology.
figure: analysis/medip_vs_rna/plots_and_tables/medip_vs_rna_variance_signed.png

=== no_dtu | Negative result
claim: We detect no change in isoform usage with origin or with being moved.
evidence: Of {dtu_genes_t} genes tested, {dtu_OvO} is significant for Origin and {dtu_SvC} for Change vs Static (adjusted p < {alpha}).
caveat: The test is slightly conservative.
figure: analysis/isoforms/plots_and_tables/Supplementary_isoform_usage.png

## 9. Open leads

These are observations to follow up, not claims. They should not appear as findings.

=== lead_repro | Lead
claim: Gene sets for cilia, meiosis and the proteasome rise together in a few libraries, possibly because those samples held more reproductive tissue.
evidence: They are highest in VV mesocosms 6F and 3F and VM mesocosm 12F, and their average scores correlate at {lead_r} or more over the {libs} libraries. CAMERA calls them for Origin (axoneme assembly {s OvO GO:0035082 camera}, intraciliary transport {s OvO GO:0042073 camera}, meiosis I {s OvO GO:0007127 camera}, proteasome {s OvO map03050 camera}), but they contain almost no significant genes ({s OvO GO:0035082 nup}, {s OvO GO:0042073 nup}, {s OvO GO:0007127 nup} and {s OvO map03050 nup} higher). A comparison of library averages gives p {lead_plo} to {lead_phi}.
caveat: The tissue explanation is unverified. Records of size, maturity or tissue sampled for these mesocosms could test it.
figure: analysis/messages/plots_and_tables/exploratory_module_scores.png

=== lead_opp | Lead
claim: For Destination, more GO sets than expected combine genes changing in one direction with predicted targets of miRNAs changing in the other.
evidence: {co_opp_DvD} sets against {co_opp_DvD_ctl} in control networks (maximum {co_opp_DvD_max}, unadjusted p {co_opp_DvD_p}). Leaving Furnas gives {co_opp_VMvVV} against {co_opp_VMvVV_ctl} (p {co_opp_VMvVV_p}). Matching directions show no excess for Destination ({co_sam_DvD} against {co_sam_DvD_ctl}, p {co_sam_DvD_p}).
caveat: This was one of several exploratory looks, and the main test of the same question is negative ([[no_coenr]]). {co_opp_half} of the {co_opp_DvD} sets also appear in at least half of the control networks, and KEGG pathways show no excess ({co_opp_kegg} against {co_opp_kegg_ctl}).
figure: analysis/mirna_network/plots_and_tables/supp_coenrichment.png
