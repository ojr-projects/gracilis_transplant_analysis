# Open leads

Two observations that the present data cannot settle. Neither is used as a finding in the figures.

## 1. Cilium, meiosis and proteasome genes rise together in a few libraries

**What was seen.** Three unrelated kinds of gene set have nearly the same profile over the 12 RNA libraries (correlations of the scores 0.86 to 0.93). They are high in VV_6F and VM_12F, moderately high in VV_3F for two of the three, and low in VV_1F, which is from the same treatment as VV_6F.

| Set (genes scored) | VV_1F | VV_3F | VV_6F | VM_8F | VM_10F | VM_12F | Range of the six Macela-origin libraries |
|---|---|---|---|---|---|---|---|
| Axoneme assembly, GO:0035082 (138) | −0.48 | 0.43 | 1.08 | −0.06 | −0.08 | 0.76 | −0.95 to −0.01 |
| Meiosis I, GO:0007127 (154) | −0.52 | 0.34 | 1.12 | −0.06 | −0.19 | 0.54 | −0.41 to −0.06 |
| Proteasome, map03050 (61) | −0.83 | −0.02 | 1.23 | −0.05 | 0.39 | 0.78 | −0.40 to −0.05 |

(Mean z score of the genes of the set; construction in the README.)

Because all the high libraries are of Furnas origin, the primary set test reports these sets as higher in Furnas-origin worms (CAMERA adjusted p 2 × 10⁻⁸, 2 × 10⁻⁴ and 2 × 10⁻⁵). Almost no single gene supports this: 4 of the 142 tested axoneme genes, 2 of 159 meiosis genes and none of 62 proteasome genes are significant for Origin. None of the sets is over-represented among significant genes, and none passes when the inter-gene correlation is estimated from the data (adjusted p 0.73 to 0.78). Between 68% and 75% of the variance of the scores is between libraries of the same treatment.

**Possible explanation, not verified.** The libraries are whole worms. Sperm-producing tissue is rich in meiotic, flagellar and proteasome transcripts, so differing amounts of reproductive tissue would give this pattern.

**Where to look.** `outputs_raw/set_scores_by_library.tsv`, `lead_score_correlations.tsv`, `lead_origin_tests.tsv` (this topic); `analysis/messages/plots_and_tables/module_tests_germline_adjusted.tsv`.

**What would test it.**
- Records of body size, sexual maturity (clitellum), and which part and how many worms went into each library, above all VV_1F, VV_3F, VV_6F and VM_12F.
- Expression of testis- and ovary-specific marker genes, if known for an earthworm: they should follow the same profile.
- Repeating the Origin contrast with the meiosis score as a covariate, to see which of the 342 genes depend on it. With 12 libraries this can only be indicative.

## 2. Some Origin differences may come from near-identical gene copies

**What was seen.** AgraG007575 (Rh family, scaffold JBTVQG010000245.1) is twofold higher in Furnas-origin worms. AgraG013604 and AgraG028749 (scaffold JBTVQG010000752.1) are three- to fourfold lower. The last two are partial models, 99.4% and 96.6% identical in protein sequence to complementary parts of the first, and the scaffolds align over 12.6 kb at 92% DNA identity. Added together, the three do not differ between origins (0.93-fold).

**Checked for the Rh locus (2026-12-23).** DNA reads of the worm the genome was assembled from (a Furnas isolate; SRR36865213, about 3.4-fold coverage) were mapped to the whole genome. The copy on scaffold …0245.1 is at 0.99 of its flank depth and the copy on …0752.1 at 0.63, together 1.6. Two haplotypes of one locus would add up to 1, so this is a duplication: two places in the genome. Only about 17 kb at the ends of the two scaffolds align. The second copy is real but badly assembled: AgraG013604 and AgraG028749 are one gene copy split by gaps. Its reduced depth in a Furnas worm, with its lower expression in Furnas-origin worms, suggests it is carried at lower copy number in the Furnas population. That is not verified: one worm, modest depth, and no DNA of Macela worms. The MeDIP input (all four groups mixed) is too uneven to add to this. Tables: `outputs_raw/rh_depth_summary.tsv`, `rh_depth_windows.tsv`; scripts `analysis_scripts/05_rh_depth_map.sh`, `05_rh_depth.py`.

**For the other Origin genes this is still open.** Where populations differ in which copy, or how many copies, they carry, reads are divided differently between near-identical copies, and each copy appears to differ by origin without any difference in regulation.

**How general it may be.** A single quick search, not part of the scripts here (blastp, at least 95% identity over at least half of the shorter protein), found a near-identical protein elsewhere in the annotation for 30 of the 342 Origin genes (8.8%), against 28 of 700 randomly drawn genes without an Origin effect (4.0%) and 36 of 700 with a Destination effect only (5.1%). Of the 27 pairs with both members tested, 16 have opposite signs for Origin. None of the 14 significant cytochrome P450 genes is among the 30.

**Where to look.** `outputs_raw/rh_near_identical_origin.tsv`, `rh_protein_alignment.tsv`, `rh_scaffold_alignment.tsv`; `Supplementary_Rh_genes`, panels c and d.

**What would test it.** For the Rh locus, DNA from Macela worms (depth of the second copy). For the others, the same depth check with the genome-sequencing reads (four public runs under BioSample SAMN54623215, about 190-fold in total); allele frequencies at the sites that distinguish the copies; recounting Origin genes with near-identical copies merged.
