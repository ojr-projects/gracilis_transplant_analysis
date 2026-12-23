# Work plan: *Amynthas gracilis* transplant re-analysis from raw reads

Written 2026-12-21. This is the governing plan for the repo. Stage READMEs record what was actually run.

## 1. Goal and end point

Re-run the Azores transplant analysis from raw reads on the GenBank genome, replacing the 2018 work and its errors.

**End point for this phase:**

1. Methylome models rebuilt (stage 09).
2. DESeq2 contrasts for RNA-seq and miRNA-seq (5 contrasts each), and fold-change-only MeDIP for the 3 principal contrasts (stage 11).
3. miRNA–gene regulatory network (stage 06).

Functional enrichment, including propagation of miRNA differentials over the network against a proper null, is stage 12 and is discussed before it is built.

## 2. Ground rules

- **Never commit anything in `source_data/`.** It is gitignored. Keys, hostnames and AWS identifiers are never committed either.
- **Commit and push everything else regularly**, at least at the end of every stage.
- **Speed first.** Choose the faster route wherever effective accuracy is unchanged. Do not chase byte-level determinism of external tools. Fix seeds in our own code and record tool versions.
- **Parallel by default.** The lead session directs; Opus agents build and run stages. Independent tracks run at the same time (section 6).
- **Bulk outputs stay on the box.** Only scripts, environment specs, small result tables (counts, DE tables, network edges, profile matrices), logs and figures are committed.
- **Contrast orientation is Table 1 everywhere:** log2FC = group A over group B.

## 3. Data

| Item | Detail |
|---|---|
| Genome | GCA_056882515.1 (AgraXX_Gv1_190317), 589 Mb, 4,846 scaffolds, scaffold N50 426 kb, GC 40%. No annotation at NCBI. |
| Reads | SRA PRJNA513445, 29 runs, 39 GB as fastq.gz from ENA. |
| RNA-seq | 12 libraries, 2×~99 bp, 10–20 M pairs each, poly-A, **unstranded**. |
| miRNA-seq | 12 libraries, deposited as 2×50 bp; read 1 is used. 7.5–14 M spots each. |
| MeDIP-seq | 4 pooled IP libraries (one per group, no replicates) plus 1 gDNA input, **single-end ~49 bp**, 9–15 M reads each. |

The sample sheet is [00_setup/sample_sheet.tsv](../00_setup/sample_sheet.tsv). It is the only place library labels are defined; every stage reads labels from it.

**Design.** V = Furnas (degassing), M = Macela (reference). Groups are origin→destination: VV, VM, MV, MM, three mesocosm-level libraries each. Original file stems give the mesocosm and origin: 1F/3F/6F = VV, 8F/10F/12F = VM, 1M/3M/6M = MV, 8M/10M/12M = MM.

**Differences between the records and the manuscript** (the records are what we have, so the pipeline follows them):

- The manuscript says MeDIP was 100 bp paired-end; SRA has single-end ~49 bp.
- The manuscript says miRNA was 50 bp single-end on HiSeq; SRA has 2×50 bp on NextSeq 500.
- RNA-seq spot counts in SRA equal the thesis *trimmed* read counts (halved), so the deposited RNA reads are already trimmed.
- The two pre-exposure RNA libraries (NF, NM) are not in SRA. Expression ranks for the methylome model use the 12 available libraries, not 14.
- miRNA run SRR8449994 is linked to the wrong BioSample (VV_2). Its library name and file name (10F) say VM_2; the sample sheet uses VM_2.

### MeDIP library labels (closed 2026-12-21: NCBI labels are used)

**Decision (Oliver, 2026-12-21):** the NCBI labels are correct and are the only labels used. The genotype check below settled it; the figure is `08_MeDIP_mapping/results/genotype_check_library_match.png`. The thesis statistics table has its VM and MV rows exchanged. The rest of this section is kept as the record of the question.

NCBI and the thesis statistics table disagree on which library is VM and which is MV.

| Run | File | Reads | NCBI label | Thesis table label for that read count |
|---|---|---|---|---|
| SRR8450112 | 6F | 9,150,071 | VV | V→V |
| SRR8450110 | 6M | 12,703,975 | MV | V→M |
| SRR8450113 | 10F | 14,175,950 | VM | M→V |
| SRR8450111 | 10M | 15,477,553 | MM | M→M |

- NCBI labels agree with the file names under the naming scheme used for RNA and miRNA (6M = Macela origin at Furnas = MV).
- The earlier repair inferred its column order from the thesis table, so it inherits the thesis labelling.
- **Consequence of the swap:** Origin and Destination exchange with each other. For Change vs Static the pooled ratio (VM+MV over VV+MM) is unaffected, but its two matched pairs are not: they are VM/VV and MV/MM under the NCBI labels and MV/VV and VM/MM under the thesis labels, so the consistent fold change and the listed genes differ. All three MeDIP contrasts are therefore reported under both labellings. The methylome models per library are unaffected apart from their labels.
- **How the pipeline handles it:** every stage uses the NCBI label (`group` column). The `medip_group_per_thesis` column stays in the sample sheet as a record only; the thesis-labelled MeDIP outputs written before the decision are being removed from stages 09 to 11.
- **In-silico check (stage 08), run 2026-12-21:** allele frequencies at 439,979 exonic SNPs called from the RNA-seq were compared with the reads of each MeDIP library (`08_MeDIP_mapping/results/genotype_check*`). Each MeDIP library matches exactly one RNA library, by a wide margin, and it is the one with the same file stem: 6F with RNA_VV_6F, 10F with RNA_VM_10F, 6M with RNA_MV_6M, 10M with RNA_MM_10M. So the NCBI labels are supported and the thesis table has the VM and MV rows exchanged. It also shows each MeDIP library comes from the individuals of a single mesocosm (6 or 10), not from three mesocosms, and that the input is a mixture of all four. Both labellings are still written until Oliver confirms the item closed.

## 4. What went wrong before (and what each stage must not repeat)

| Area | Error | Handled in |
|---|---|---|
| RNA DE | Input was scaled coverage, not counts; origin labels mistyped for 5 libraries; two contrasts sign-reversed | 04, 11 |
| miRNA DE | Origin and Destination result files swapped | 11 |
| miRNA set | "2,000 miRNAs" were top-abundance hits, mostly cross-species miRBase names; tested set and network set differed | 05, 07 |
| Targets | Aligned to whole transcripts, both strands, no seed rule; method undocumented | 06 |
| MeDIP DE | Six simulated libraries added; column order assumed wrongly; p-values invalid | 10, 11 |
| Promoters | Windows sat at the 3′ end of plus-strand genes | 09, 10 |
| RENOO | Flank regions only saw reads overlapping the gene body; no 3′ flank for minus-strand genes; minus-strand introns included 2 exonic bases; CIGAR, MAPQ, duplicates ignored; CpG "coupling" never implemented | 09 |
| Gene models | MAKER models on a different assembly build; dominant isoform is not the MAKER model in 13,199 of 20,990 expressed genes | 02 |
| Enrichment | Background from a different proteome; miRNA target lists tested without a miRNA-level null | 12 |

Not an error: the Fig 3a script sums per-sample profile files by row position (each file sorted by that sample's own rank). This was intentional and the rebuild keeps it.

## 5. Stages

Directory names are the stage names. Each stage directory holds its scripts, a README with commands and versions, and small committed results.

### 00_setup
- Box bootstrap: micromamba environments (one per tool family, exported specs committed), Docker for BRAKER3.
- Download: genome from NCBI FTP; reads as fastq.gz from ENA over HTTPS, 16 in parallel, md5-checked.
- QC and trimming with fastp: light for RNA (already trimmed); adapter detection for miRNA and MeDIP. Confirm the small-RNA 3′ adapter empirically on read 1 before trimming.
- Soft-masking with `red` (minutes). RepeatModeler2 is not run: it takes many hours and gene calling cannot wait for it.

### 01_RNAseq_mapping
- STAR two-pass, pooled junctions, unstranded, `--genomeSAindexNbases 13`. The December trial scripts are the template.
- Output: 12 sorted BAMs, one merged BAM for gene calling.

### 02_gene_calling
Two annotations are produced, in the same file layout, so downstream stages do not care which one they are given.

- **Provisional (about 45 minutes):** StringTie per library, merged, with TransDecoder coding regions. Transcript-supported genes only. Every downstream stage is built, run and debugged against it while BRAKER3 runs. It is never the reported annotation, because it misses genes not expressed in these libraries, which are the lowest expression decile of the methylome model.
- **Final coding models:** BRAKER3 in its container, 48 threads, with the RNA-seq BAMs and a protein set (OrthoDB Metazoa plus the Ensembl *Lumbricus rubellus* and *L. terrestris* proteomes). Estimated 3–5 hours; this is the slowest step in the plan. When it lands, stages 04, 06, 09, 10 and 11 are re-run against it (1–2 hours). **Done 2026-12-21:** BRAKER3 3.0.8 ran 09:29–19:01 UTC; the final annotation has 27,176 genes and 48,258 transcripts; stages 04, 06, 09, 10 and 11 were re-run on it with `run_downstream.sh`. On 2026-12-22 3,253 provisional genes were added (next item) and stages 03, 04 (counts and salmon), 06, 09, 10 and 11 were re-run again.
- **Rescued provisional genes (2026-12-22):** provisional genes that BRAKER3 missed are added to the final annotation: a provisional gene is rescued if its span overlaps no BRAKER-based gene span on the same strand and none of its exons overlaps a BRAKER-based exon on the opposite strand (unstranded reads). 3,501 provisional genes had no same-strand BRAKER-based gene (2,889 expressed, 9.1% of assigned reads); 248 of them were excluded for antisense exon overlap and 3,253 rescued, with all their transcripts, as `AgraG027177`–`AgraG030429`, after the unchanged BRAKER-based ids (`02_gene_calling/rescue_provisional.py`, `results/rescued_genes.tsv`). The final annotation now has 30,429 genes and 52,883 transcripts; stages 03, 04, 06, 09, 10 and 11 were re-run on it.
- **UTRs and isoforms:** BRAKER3 gives no UTRs. They come from the StringTie transcripts already built for the provisional set. UTRs are attached to each BRAKER gene from StringTie transcripts that share its coding intron chain; strand comes from the CDS, because the libraries are unstranded.
- **Genes with no transcript-supported 3′UTR:** given a fixed downstream window (default 500 bp, clipped at the next gene) and flagged `utr3_source=inferred`. Stage 06 can include or exclude them.
- **Outputs:** `genes.gff3`/`genes.gtf` with stable IDs (`AgraG000001`), one representative transcript per gene, protein and transcript FASTA, 3′UTR FASTA, feature BEDs (promoter, exon, intron, UTRs).
- **Checks:** BUSCO metazoa on proteins; gene count against the old 26,951; fraction of old MAKER mRNAs overlapping a new gene.
- **Final results (`02_gene_calling/results/`):** BRAKER-only set (2026-12-21): BUSCO metazoa_odb12 C:79.3%, the same as the provisional set; 82.0% of the 26,430 genes in the old MAKER GTF overlap a new gene. With the rescued genes (2026-12-22): BUSCO C:81.0%; 88.0% of old MAKER genes overlap a new gene. Caveat: genes with a 3′UTR from StringTie evidence fell from 95.8% (provisional) to 68.2% (BRAKER-only) and 70.2% (with the rescue); 28.7% carry the inferred window.

### 03_functional_annotation
- eggNOG-mapper run locally on the box (changed 2026-12-21 from a manual web-server submission): `setup.sh` installs the env (Python 3.10) and the reference data, `run.sh` annotates the final `proteins.faa` (one protein per gene) with the eggNOG-mapper command-line defaults (DIAMOND, auto taxonomic scope, all orthologs, non-electronic GO as on the web form; e-value 0.001 only, without the web form's bit-score, identity and coverage cut-offs, kept by decision 2026-12-22). Output: `results/AgraG.emapper.annotations.gz`, keyed by `gene_id`. Run 2026-12-21 with eggNOG-mapper 2.1.15 and eggNOG 5.0.2 (22,106 of 27,176 genes annotated); re-run 2026-12-22 on the final annotation with the rescued genes: 24,523 of 30,429 genes annotated, 17,418 with GO terms, 16,984 with a KEGG orthologue. The unpinned bioconda package (3.0 beta) was tried first and not used (see the stage README).
- Nothing before stage 12 depends on it.

### 04_RNAseq_counts_isoforms
- Per-gene counts: featureCounts on the stage 01 BAMs against the new GTF (unstranded, fragments, primary alignments). No remapping is needed because the annotation, not the alignment, changed.
- Isoforms: salmon against the new transcriptome with a genome decoy; `tx2gene`; isoform table per gene (count, dominant isoform, isoform fractions per library). The calibrated differential-isoform framework from `isoform_REPORT.md` is re-run here only if wanted for this phase.

### 05_miRNA_prediction
- miRDeep2 on collapsed read 1 from all 12 libraries pooled, against the genome.
- Reference miRNAs: MirGeneDB annelids (*Eisenia fetida*, *Capitella teleta*, and others) plus miRBase metazoan matures as the related-species set.
- **Curated set:** miRDeep2 score threshold (default ≥ 4, with the tool's reported true-positive estimate recorded), plus any locus with a conserved seed family at a lower score. Each mature miRNA gets an ID, sequence, seed, genomic locus, and its nearest known family.
- This replaces the old top-2,000 list. Expect hundreds, not thousands.

### 06_miRNA_targets_network
- **Target region:** 3′UTRs of the stage 02 genes, sense strand only.
- **Edge rule:** canonical seed sites (8mer, 7mer-m8, 7mer-A1) found by exact scan give the full edge table. **The primary network keeps pairs with at least one 8mer site** (decided 2026-12-21): against the shuffled-seed null it has the best real-to-null edge ratio (1.08, against 1.04 for all canonical sites; earlier null, provisional annotation, not re-derived on final) with a fifth of the edges. On the final annotation against the composition-matched null the ratios are 1.14 and 1.06. No rule is far above the null, so any use of the network must carry a null.
- **Supporting evidence:** miRanda score and duplex energy for each site; site count per miRNA–gene pair.
- **Network:** edge table `miRNA, gene, n_sites, site_types, best_score, best_energy, utr3_source`. Degree distributions compared with the old network (15,381 edges, 1,553 miRNAs, 9,362 genes).
- **Null for later:** site and target counts for control seeds, and (since 2026-12-22) the 100 control networks of the working network written as one long edge table (`results/control_networks.tsv.gz`), so stage 12 uses them as given and rebuilds nothing. Since 2026-12-21 the controls are composition-matched: permutations of each real seed (nt 2–8), CpG count kept where enough permutations exist. The earlier whole-sequence dinucleotide shuffle is still available (`NULL_METHOD=dinuc`).
- 5′UTR and CDS sites are written to a separate table, not the network.

### 07_miRNA_counts
- Quantify the curated set per library with the miRDeep2 quantifier (read 1, collapsed reads), giving a miRNA × 12 integer matrix.
- Also record the share of reads assigned to the curated set per library.

### 08_MeDIP_mapping
- bowtie2 end-to-end, single-end; keep MAPQ ≥ 10; mark duplicates.
- Fragment length estimated by strand cross-correlation; reads extended to it for coverage.
- Input library mapped the same way, used for QC and as a coverage covariate.
- Optional origin-genotype check for the label question (section 3).

### 09_methylome_models (RENOO rebuild)
One Python script, `renoo2.py`, driven by the stage 02 feature BEDs.

- **Template:** 9 features × 20 proportional bins = 180 positions, per gene, read 5′→3′: promoter, 5′UTR, CDS 1–3, introns 1–2, 3′UTR, 3′ flank (300 bp).
- **Promoter:** 1 kb upstream of the TSS as the main definition; the legacy 34 bp window is also written for comparison with the paper.
- **Signal:** CPM-normalised extended-read coverage from a per-sample coverage track; reads counted wherever they fall, whether or not they touch the gene body.
- **Two layers per sample:** mean coverage per bin, and occurrence (bin has any signal).
- **Models:**
  - Occurrence profile per treatment (Fig 3b).
  - Depth profile by expression decile, using the rank-aligned summation of the original (Fig 3a), with deciles from mean normalised expression over the 12 libraries.
  - Per-bin odds ratios for Origin, Destination, Change vs Static and the interaction, 0.5 continuity correction (Supp S12).
  - Intron 3′-terminal 200 bp per-base occurrence (Supp S10).
- **CpG covariate:** CpG observed/expected per bin is written alongside. The "coupling vector" has no existing implementation, so it is not applied unless we define one.
- Old `Meth_profile` outputs are a shape check for exon and intron profiles only.

### 10_MeDIP_counts
- featureCounts with a SAF of `gene|element` features: promoter (1 kb upstream, strand-correct), exon union, intron (gene span minus exons), plus whole gene body.
- Output: integer count tables, genes × 4 IP libraries (+ input), one per element type.

### 11_contrasts

| # | Name | Group A | Group B | RNA / miRNA | MeDIP |
|---|---|---|---|---|---|
| 1 | SvC (Change vs Static) | VM, MV | VV, MM | DESeq2 | fold change |
| 2 | OvO (Origin) | VV, VM | MV, MM | DESeq2 | fold change |
| 3 | DvD (Destination) | VV, MV | VM, MM | DESeq2 | fold change |
| 4 | VMvVV | VM | VV | DESeq2 | – |
| 5 | MVvMM | MV | MM | DESeq2 | – |

- **RNA and miRNA:** DESeq2 on integer counts. Contrasts 1–3 from `~ origin + destination + change` on all 12 libraries. Contrasts 4–5 from one `~ group` fit on all 12 libraries (shared dispersion); the 6-library subset fit used previously is also written for comparison. Wald test, BH, padj < 0.05; shrunken LFC for display.
- **MeDIP:** no p-values. Median-of-ratios size factors on the count tables; per gene and element type, the two matched 1-vs-1 log2 ratios and a consistent fold change (same sign in both pairs, smaller magnitude reported). Matched-pair correlation is reported as the honesty check: the earlier audit found it near zero.
- **Comparison baselines:** corrected tables in `R3_revision/deseq_v3/` and the December STAR-based run. The 2018 `deseqOut/` files are not baselines.

### 12_functional_enrichment (design agreed 2026-12-22)
- Matched backgrounds per data type; eggNOG annotation from stage 03.
- miRNA differentials propagated over the stage 06 network, tested against a miRNA-resampling null and the shuffled-seed null.
- **Core test (decided 2026-12-21): do the network edges carry expression signal?** For each contrast, take the miRNAs that change (stage 11) and ask whether their predicted targets shift in the opposite direction in the RNA-seq (stage 11 log2FC) more than the targets of the same miRNAs' composition-matched control seeds do. This is the direct test of whether the stage 06 edges are usable, and it sets how the propagation is built. Background: per edge the 8mer network is close to chance (real/null 1.14 pooled against composition-matched control seeds; 7.8% of miRNAs beat their own controls at p < 0.05; final annotation with the rescued genes, 2026-12-22), so nothing is read from single edges and every network statistic is tested against the control-seed networks, read from the stage 06 table `06_miRNA_targets_network/results/control_networks.tsv.gz` (not rebuilt in stage 12).
- The working network for this stage is the stage 06 **mature-arm working network** (all mature arms, decided 2026-12-21), not the full 8mer network. Against the composition-matched null the target excess follows the arm, not expression: mature arms are at 1.14–1.29 at every expression level, star arms are at about 1.0, except low-expression novel star arms (1.12, cause not established; repeat-derived hairpins are one possible confound). The working set (591 miRNAs, 343,667 edges, 63% of the 8mer network) is at 1.18; star arms together are at 1.07. An expression cut-off (mean CPM ≥ 10: 250 miRNAs, 1.20) adds almost nothing and is not used. (Final annotation with the rescued genes, 2026-12-22; on the BRAKER-only final annotation the working set had 319,044 edges at 1.18, on the provisional annotation 330,631 edges at 1.19.)
- **Supplementary figure (noted 2026-12-21):** the stage 06 plot of real/null target excess by arm and expression class (`06_miRNA_targets_network/results/network_enrichment_by_class.{png,pdf}`) is a candidate panel for the miRNA network supplementary figure.

#### Pre-registered design (2026-12-22, written before any stage 12 result was computed)

Stage 12 (numbered, audited, final once ALL CLEAR) stops where the enrichments are arrived at. Everything downstream of that (co-enrichment, methylation against expression, MeDIP coverage of enriched groups, plots and manuscript tables) lives under `analysis/` and is not audited. Stage 12 runs on the local machine (env `analysis`), from the same files as the transfer archive.

**A. Network signal test (the gate).**
- Genes: those tested in the RNA-seq contrast whose 3′UTR was scanned. miRNAs: those in the working network that were tested in the miRNA contrast.
- Primary statistic, per contrast: each gene's miRNA pressure = sum over its network edges of the miRNA's DESeq2 Wald statistic (genes without an edge score 0); the statistic is the Spearman correlation between pressure and the gene's RNA Wald statistic. The expected direction is negative.
- Null: the same statistic in each of the 100 control networks. One-sided empirical p = (1 + number of control networks with a statistic ≤ the real one) / 101; a z-score against the control distribution is reported beside it.
- Gate: a contrast passes if its Holm-adjusted p over the five contrasts is < 0.05. For a contrast that does not pass, miRNA-target enrichment and co-enrichment are reported as negative results and are not interpreted.
- Secondary (reported, not part of the gate): targets of significantly up and of significantly down miRNAs (padj < 0.05), mean RNA Wald statistic of targets minus non-targets, against the control networks.

**B. Enrichment per data type.**
- Gene sets from the stage 03 eggNOG table: GO (propagated up the ontology from a pinned `go-basic.obo`), KEGG pathways, COG categories, Pfam. Size bounds after restriction to the background: 10–2,000 genes (Pfam 5–2,000).
- Background per test: the genes tested in that contrast that carry at least one annotation from that source.
- RNA-seq, all five contrasts:
  - **Primary: the correlation-corrected rank-based test** (CAMERA, pre-ranked form on the DESeq2 Wald statistic, inter-gene correlation 0.01), two-sided with direction reported.
  - Also run and compared with the primary: standard pre-ranked GSEA (gene permutation), expected to be anti-conservative here; and over-representation (hypergeometric) on the padj < 0.05 lists, up, down and both.
  - Sensitivity: CAMERA with the inter-gene correlation estimated per set.
- miRNA targets: for each contrast, the targets of up and of down miRNAs; over-representation per gene set, calibrated against the control networks (z-score of the real overlap against the 100 control overlaps, normal-approximation p), never against a plain hypergeometric background. With 100 control networks a per-set empirical p cannot fall below 1/101, so a global statistic is also reported (number of sets beyond a fixed z in the real network against the control networks).
- MeDIP-seq: one exploratory run on the stage 11 consistent-fold-change lists, labelled exploratory, not interpreted and not carried into co-enrichment (the two matched pairs do not agree: pair correlation about zero).
- Multiple testing: Benjamini–Hochberg within contrast × data type × annotation source × direction. All five contrasts are run; the write-up focuses on the three factorial contrasts.
- Every random step is seeded.

**Run note (2026-12-22, added after the run; the design above is unchanged).** Parts A and B were run locally on the final annotation. The network signal test fails the gate in all five contrasts (smallest Holm p 0.495, OvO), so miRNA-target enrichment and co-enrichment are negative results and are not interpreted. RNA enrichment by the primary test gives significant sets in every contrast, but nearly all of them are lost when the inter-gene correlation is estimated per set. Numbers, the choices made where the text left one open, and deviations (none): `12_functional_enrichment/README.md`. Audit: ALL CLEAR (round 1, 2026-12-22); the fixes changed no statistic.

### 13_isoform_usage (design agreed 2026-12-23)

#### Pre-registered design (2026-12-23, written before any stage 13 result was computed)

Question: does the share of a gene's expression carried by each of its isoforms (differential transcript usage, DTU) differ between treatment groups, and are the genes concerned splicing genes? Stage 13 is numbered and audited, runs locally, and stops at the DTU tables and their enrichment; figures and gene stories go under `analysis/`.

**What was known when this was written.** The December trial (`isoform_trial/REPORT.md`) analysed the same reads on the old MAKER/StringTie models. It reported DTU by destination, none for Change vs Static, and splicing regulators among the DTU genes. It planned satuRn as its test, found that satuRn's empirical null removed nearly all calls, and changed its primary test to DEXSeq after seeing that. Its label shuffles gave 3.1–4.0% of raw satuRn p-values below 0.05 (DvD), and a median of about 30 (range of medians 26–65) DEXSeq genes per contrast from shuffled labels. The present design uses that calibration evidence to choose the test. The reads are the same, so stage 13 is a re-test on a new annotation, not an independent replication. No DTU statistic had been computed on the present annotation when this was written; only file layouts, transcript counts and gene-set names and sizes had been looked at.

**A. Differential transcript usage.**
- **Input:** the 12 salmon quantifications of stage 04 (all transcripts of the final annotation that salmon quantified; exact-duplicate sequences are collapsed by salmon). Every transcript counts, whatever its coding status, and rescued genes are included. Labels from the sample sheet.
- **Count scale:** tximport `dtuScaledTPM` (TPM scaled by the median transcript length of the gene, then to library size). Within a gene and library the shares are then exactly the TPM shares, so a change in usage between isoforms of different length does not masquerade as a change in counts.
- **Filter** (blind to the labels, applied once on all 12 libraries, the same for every contrast): transcript kept with ≥ 10 counts in ≥ 3 libraries and ≥ 10% of its gene's counts in ≥ 3 libraries; gene kept with ≥ 10 counts in all 12 libraries and ≥ 2 kept transcripts. 3 is the group size.
- **Primary test: satuRn** 1.14.0 (quasi-binomial GLM of the transcript's share of its gene's kept counts, empirical-Bayes variance). One fit on all 12 libraries, `~ 0 + group` (VV, VM, MV, MM). This is the same model as `~ origin + destination + change` (four parameters for four cells), so all five contrasts come from it, on the log-odds scale: SvC = ((VM + MV) − (VV + MM))/2, OvO = ((VV + VM) − (MV + MM))/2, DvD = ((VV + MV) − (VM + MM))/2, VMvVV = VM − VV, MVvMM = MV − MM. Positive = the transcript has a larger share in A.
- **Which p-value:** the two-sided p of satuRn's moderated t-test (theoretical null), not its empirical-null p. The empirical null is estimated from the middle of the test statistics and assumes most of them are null; a broad moderate effect widens it and is removed. Whether the theoretical null is honest here is checked with mock labels (C).
- **Why not DEXSeq or DRIMSeq as primary:** with 3 libraries per group both are known to exceed the nominal FDR, and DEXSeq called tens of genes on shuffled labels in the trial. DEXSeq 1.52.0 is run as a comparison on the same counts, filter and contrasts (likelihood-ratio test, `perGeneQValue`). DRIMSeq is not run.
- **Multiple testing: two stages, per contrast (stageR 1.28.0).** Gene level: Simes combination of the gene's transcript p-values, Benjamini–Hochberg over genes. Transcript level: stageR's `dtu` adjustment within the genes that pass. **A DTU gene has gene-level adjusted p < 0.05; a DTU transcript has stageR-adjusted p < 0.05.** No effect-size cut-off in the definition; the number of DTU genes that also have a transcript with |ΔIF| ≥ 0.1 is reported beside it.
- **Effect size:** ΔIF = mean share in A minus mean share in B (share among the gene's kept transcripts). Its sign must agree with the model's log-odds difference or the run stops.
- **Sensitivity:** the same two-stage procedure on satuRn's empirical-null p-values; DEXSeq gene q < 0.05.

**B. Functional tests.**
- **The one pre-registered hypothesis: DTU genes are enriched for splicing and mRNA-processing genes.** The set is the union of four stage 12 sets (`12_functional_enrichment/results/gene_sets.tsv.gz`, read as they are): `GO:0008380` RNA splicing, `GO:0006397` mRNA processing, `GO:0005681` spliceosomal complex, KEGG `map03040` Spliceosome.
- **Test:** one-sided hypergeometric over-representation of the DTU genes (primary test, both directions together). **Background: the genes tested for DTU, that is multi-isoform genes passing the filter, that carry at least one GO or KEGG annotation.** Any wider background would test whether multi-isoform, well-expressed genes are splicing genes. Holm over the five contrasts; the hypothesis holds in a contrast if Holm p < 0.05. A contrast without DTU genes has p = 1 and stays in the family.
- **Reported beside it, not part of the decision:** each of the four sets alone; the background without the annotation requirement; the empirical-null and DEXSeq gene lists; a logistic regression of DTU on set membership adjusted for log2 number of tested transcripts, log2 mean gene count and log2 median transcript length (genes with more isoforms or more reads are easier to call); a one-sided rank-sum test of the genes' Simes p-values, set against the rest of the background, which needs no DTU cut-off. If the main test passes and the adjusted regression does not (one-sided p < 0.05), the result is described as not robust to gene structure and expression.
- **Secondary, exploratory:** over-representation of the DTU genes in all stage 12 sets (GO, KEGG, COG, Pfam), background = tested genes with at least one annotation from that source, size bounds as in stage 12 (10–2,000; Pfam 5–2,000), Benjamini–Hochberg within contrast × source.
- **Overlap with differential expression:** DTU genes against stage 11 genes (padj < 0.05) among genes tested in both, Fisher's exact test, per contrast.

**C. Calibration.**
- Histograms of the raw p-values per contrast.
- **Mock labels**, with the filter unchanged. Within a block of two groups, 3 of the 6 libraries are relabelled so that each mock group mixes the two true groups (9 distinct ways per block, never the true split). SvC and DvD: destination relabelled within both origins; OvO: origin relabelled within both destinations; 50 mocks each, drawn without replacement from the 162 distinct ones (seed 20261223). VMvVV and MVvMM: the block concerned relabelled, the other two groups left true, all 9 mocks. Each mock goes through the full primary procedure. DEXSeq goes through the first 8 mocks of each scheme.
- Mock groups still share one or two of three libraries with the truth, and with a real destination effect the SvC mocks pick up part of it, so mock counts tend to overstate false positives.
- **Reading rule:** the theoretical null counts as calibrated for a contrast if the median mock fraction of raw p < 0.05 is ≤ 0.05. A contrast's DTU list is called supported if its number of DTU genes exceeds the mocks: empirical p = (1 + mocks with at least as many) / (1 + mocks), ≤ 0.05 with 50 mocks, and with 9 mocks the smallest possible value, 0.1. The median mock count over the real count is given as a rough false-call share. Lists that are not supported are reported as such and not interpreted.
- Random steps are seeded.

**Run note (2026-12-23, added after the run; the design above is unchanged).** Run locally on the final annotation: 7,964 genes with 20,275 transcripts tested. DTU genes: DvD 51, MVvMM 3, VMvVV 1, SvC and OvO none. The mock labels give 0 or 1 gene in every contrast and about 3% of raw p-values below 0.05, so the theoretical null is calibrated and slightly conservative; the DvD list is supported, MVvMM only at the smallest p that 9 mocks allow, VMvVV not. The splicing hypothesis holds in DvD (6 of 38 annotated DTU genes, 1.7 expected, odds ratio 4.0, p = 0.0072, Holm p = 0.036, robust to the adjustment for isoform number, expression and length) and in no other contrast. It rests on six genes, and satuRn's empirical null would leave one DvD gene.

Deviations: none. Choices made where the design left one open: (1) in 47 genes the kept transcripts have no count in some library, so that library is left out of its group's mean share (found when the first run stopped at the orientation check, before any DTU count had been seen); (2) a gene's top transcript is the one with the smallest p, ties broken by the larger usage difference, then by the first transcript id; (3) mock labellings that differ only by exchanging the names in both blocks count as one; (4) the logistic regression is not computed with fewer than 10 DTU genes, or with none or all of the set's genes among them; (5) DEXSeq dispersions are estimated once per labelling; (6) the overlap with differential expression is also given for the DEXSeq list. Numbers: `13_isoform_usage/README.md`. Audit: ALL CLEAR (round 1, 2026-12-23), `13_isoform_usage/CODE_AUDIT.md`; the fixes changed no call or statistic.

## 6. Execution: tracks and order

```
00 setup + download ──┬─ A: 01 RNA map ─ 02 gene calling ─┬─ 04 counts/isoforms ─┐
                      │                                    ├─ 03 eggNOG (local)   │
                      ├─ B: 05 miRNA prediction ───────────┼─ 06 targets/network  ├─ 11 contrasts
                      │        └─ 07 miRNA counts ─────────┘                      │
                      └─ C: 08 MeDIP map ──────────────────── 09 models, 10 counts┘
```

- Tracks A, B and C start together as soon as the download finishes. Stages 05, 07 and 08 need only the genome.
- `renoo2.py`, the target scanner and the contrast scripts are written and tested on old annotation (`isoform_trial/instance_results/ref/maker.gtf`) while gene calling runs, so they are ready the moment stage 02 lands.
- Stage 02 is the critical path. The provisional annotation unblocks every downstream stage within about an hour of mapping; the final BRAKER3 annotation is swapped in when it lands. It landed on 2026-12-21 and the downstream stages were re-run on it the same day.

**Rough wall-clock on the recommended box (estimates, not measured):** setup and download ~1 h; mapping ~1 h; first full results on the provisional annotation at ~3 h; BRAKER3 done at ~5–6 h; final results at ~6–7 h. Measured: BRAKER3 alone took about 9.5 h (09:29–19:01 UTC).

## 7. Compute

| Item | Recommendation |
|---|---|
| Instance | **c7a.24xlarge** (96 vCPU, 192 GiB), eu-west-2. Fallback: c7a.16xlarge (64 vCPU, 128 GiB). |
| Disk | **500 GiB gp3**, throughput raised to 600 MB/s and 6,000 IOPS. |
| OS | Ubuntu 24.04 LTS, x86_64. |
| Purchase | On-demand. The gene-calling run is long and a spot interruption would cost more than it saves. |
| Access | `ubuntu@<host>` with `~/.ssh/motif-claude.pem`; SSH open from the workstation IP. Host passed as `$AWS_BOX_HOST`, never committed. |

- Why 96 cores: BRAKER3 uses up to 48 effectively, which leaves the other half for the miRNA and MeDIP tracks and the script testing running beside it.
- Disk budget: reads 40 GB, trimmed 30 GB, RNA BAMs 60 GB, gene calling 40 GB, MeDIP and miRNA 20 GB, environments and databases 40 GB. About 230 GB used, the rest is headroom.
- Long jobs run in `tmux` on the box. The box is stopped only on Oliver's say-so.

## 8. Decisions taken here (change any of them by saying so)

1. Final gene caller is BRAKER3 with StringTie-derived UTRs, not a MAKER re-run or a lift-over. A StringTie + TransDecoder provisional annotation runs first so nothing waits on BRAKER3.
2. Genes lacking an evidence-based 3′UTR get a flagged 500 bp inferred window.
3. miRNA set is a curated miRDeep2 set, not a top-N abundance list.
4. Network edges are canonical seed sites on the sense strand of 3′UTRs; miRanda scores support, they do not define.
5. Promoter is 1 kb upstream for counts and models; the 34 bp window is kept only for comparison.
6. Methylome depth is mean CPM coverage, replacing the original breadth × depth score.
7. MeDIP uses the NCBI labels (label question closed 2026-12-21 on the genotype check, section 3).
8. miRNA network: primary edge rule is at least one 8mer site (2026-12-21).
9. miRNA prediction: the unsplit miRDeep2 run is the final one (2026-12-21). The split-by-scaffold run is a fast provisional route only: a read is counted at a paralogous precursor when its better-matching precursor sits in another chunk, which over-supports paralogues (31% more read-to-precursor alignments; scores higher at 233 of 1,054 matched loci, lower at 23).
10. Contrasts 4–5 come from a joint 12-library fit, with the subset fit alongside.
11. miRNA curation: randfold is required only for conserved-rescue loci, not for loci at miRDeep2 score ≥ 4 (2026-12-21). The score already includes randfold, and the extra filter removed 61 loci, most of them conserved. The set is 970 miRNAs.

## 9. Sources for this plan

- `source_data/` (manuscript, supplementary methods, thesis statistics, isoform report).
- Prior work under `C:\Users\gAmEr\Documents\Spyder\gracilis` (WSL: `/mnt/c/Users/gAmEr/Documents/Spyder/gracilis`): `gracilis_analysis_archive/1_original_2018/ERRORS_SUMMARY.md`, `R3_revision/audit_18.12.2026/`, `isoform_trial/` (scripts in `ec2/`), `Renoo-master/`, `Meth_profile/`.
- NCBI Datasets and ENA records for GCA_056882515.1 and PRJNA513445, retrieved 2026-12-21.
