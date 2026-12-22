# Methods

These methods describe how every file in this archive was produced, from the deposited reads to the count tables, isoform tables, methylome models and miRNA–target network. Differential testing and functional enrichment are not covered.

## Experimental design and samples

*Amynthas gracilis* from two sites in the Azores were used in a reciprocal transplant: Furnas (V), a degassing site, and Macela (M), the reference site. Groups are named origin→destination; VV and MM are static, VM and MV transplanted. Each group comprised three mesocosms, identified by the original file stems below. Library labels were taken only from `sample_sheet.tsv`, which also gives each library's SRA run, BioSample and checksums.

| Group | Origin | Destination | Mesocosm stems | RNA-seq | miRNA-seq | MeDIP-seq IP |
|---|---|---|---|---|---|---|
| VV | Furnas | Furnas | 1F, 3F, 6F | 3 | 3 | 1 (6F) |
| VM | Furnas | Macela | 8F, 10F, 12F | 3 | 3 | 1 (10F) |
| MV | Macela | Furnas | 1M, 3M, 6M | 3 | 3 | 1 (6M) |
| MM | Macela | Macela | 8M, 10M, 12M | 3 | 3 | 1 (10M) |
| Input | | | | | | 1 (gDNA) |

## Sequencing data

Reads were obtained from the Sequence Read Archive (SRA), BioProject PRJNA513445 (29 runs), as FASTQ files from the European Nucleotide Archive, and checked against their MD5 digests. RNA-seq: 12 poly(A) libraries, unstranded, paired-end 2 × ~99 bp (NextSeq 500), 10–20 million pairs each, deposited already trimmed. miRNA-seq: 12 libraries deposited as 2 × 50 bp (NextSeq 500), of which read 1 was used. MeDIP-seq: four pooled immunoprecipitation (IP) libraries, one per group without replication, and one genomic DNA (gDNA) Input library, single-end ~49 bp (HiSeq 2500), 9–15 million reads each. miRNA run SRR8449994 is linked in SRA to the BioSample of VV replicate 2; its library name and file stem (10F) identify it as VM replicate 2, the label used here.

## Read pre-processing

RNA-seq reads were processed with fastp 1.4.0 (`--detect_adapter_for_pe`, minimum length 30 nt) and MeDIP-seq reads with fastp in single-end mode (default adapter detection, minimum length 25 nt); other settings were defaults. For miRNA-seq, the 3′ adapter TGGAATTCTCGGGTGCCAAGG was confirmed on the first 200,000 reads of each library, and read 1 was trimmed with cutadapt 5.2 (`--nextseq-trim 20 --trim-n -m 18 -M 30`), keeping reads of 18–30 nt.

## Reference genome

The GenBank assembly GCA_056882515.1 (AgraXX_Gv1_190317; 589 Mb, 4,846 scaffolds) was used, with scaffold names cut to the accession. It is distributed soft-masked and was used with that masking. For miRDeep2, IUPAC ambiguity codes were replaced with N.

## RNA-seq alignment

Reads were aligned with STAR 2.7.11b in pooled two-pass mode against an index built without annotation (`--genomeSAindexNbases 13`). Junctions from the first pass with a canonical motif and ≥ 3 uniquely mapped reads in ≥ 2 libraries were pooled and inserted for the second pass (`--sjdbFileChrStartEnd`, `--sjdbOverhang 100`, `--outSAMstrandField intronMotif`, `--outFilterIntronMotifs RemoveNoncanonicalUnannotated`); other parameters were defaults. The 12 alignments were merged with samtools 1.24 for gene prediction.

## Gene annotation

**Provisional models.** Transcripts were assembled per library with StringTie 3.0.3 (`-m 200 -f 0.05`) and merged (`--merge -m 200 -c 2 -f 0.05`). Open reading frames (ORFs) were predicted on the merged transcripts with TransDecoder 7.0.0 (minimum 100 amino acids, `--no_refine_starts`, single best ORF, no homology search), on the splice-site strand for spliced transcripts and on both strands for single-exon transcripts. ORFs were projected onto the genome and transcripts grouped into genes by CDS overlap (24,817 genes).

**BRAKER3 models.** Protein-coding genes were predicted with BRAKER3 3.0.8 (container `teambraker/braker3`, digest `sha256:eb35ff7563f01f6b18f327253c7aa3c03f00ed16b6948e74f464d5e60a104cbb`) on the soft-masked genome (`--softmasking`) with the merged RNA-seq alignments and protein evidence from the OrthoDB v12 Metazoa partition and the Ensembl Rapid Release proteomes of *Lumbricus rubellus* (GCA_945859605.1, 2023_03) and *Lumbricus terrestris* (GCA_949752735.1, 2023_11).

**UTRs and isoforms.** BRAKER3 gives no untranslated regions (UTRs), so UTRs and isoforms were taken from the merged StringTie transcripts, with strand always taken from the coding sequence (CDS) because the libraries are unstranded. A StringTie transcript donated UTRs to a BRAKER3 transcript if it contained the full CDS exon chain with identical internal splice sites (single-CDS-exon genes: also touching no other CDS and from a single StringTie locus). Donors were clipped before any base in another gene's CDS, each UTR was capped at 5 kb of exon, and donors touching no other CDS, then the longest, were preferred. Other compatible StringTie transcripts overlapping the CDS of exactly one gene were added as isoforms: coding if a BRAKER3 CDS fitted them or could be projected from the BRAKER3 start and stop with intact frame and no internal stop, otherwise noncoding if spliced, and discarded if single-exon.

**Rescued provisional genes.** Provisional genes were added where BRAKER3 had no gene, because BRAKER3 missed a number of expressed, transcript-supported loci. A provisional gene was added if its span overlapped no BRAKER3-based gene on the same strand and none of its exons overlapped a BRAKER3-based exon on the opposite strand (reads there would be ambiguous in unstranded data), keeping all its transcripts and UTRs, including partial ORFs. The final annotation has 30,429 genes and 52,883 transcripts: 27,176 BRAKER3-based genes (`AgraG000001`–`AgraG027176`) followed by 3,253 rescued genes (`AgraG027177`–`AgraG030429`, GTF source `StringTie_TransDecoder_rescue`), each block numbered in genome order. `genome/rescued_genes.tsv` maps rescued genes to their provisional identifiers.

**Representative transcripts and features.** The representative transcript of each gene (`<gene>.t1`) has the longest CDS, then the longest length; it supplies the protein, CDS and 3′UTR sequences and all features. Where it had no 3′UTR from transcript evidence, a 500 bp window downstream of the CDS was used, clipped at the next exon of any gene and at the scaffold end, and flagged `utr3_source = inferred` (otherwise `evidence`); these windows are not added to the transcript models and do not affect read counting. Features (clipped to scaffolds) were: promoter, 1 kb immediately upstream of the transcription start site (TSS), with a 34 bp variant; 5′UTR; the first three CDS pieces and first two introns in transcription order; 3′UTR; and a 300 bp 3′ flank downstream of the 3′UTR (or transcript end). For MeDIP counting, four elements were defined per gene: promoter (1 kb upstream of the representative TSS), exon (union of all transcripts' exons), intron (gene span minus that union) and gene body (gene span). Proteome completeness was assessed with BUSCO 6.1.0 in protein mode (`metazoa_odb12`).

## Functional annotation

The 30,429 representative proteins were annotated with eggNOG-mapper 2.1.15 against eggNOG 5.0.2, using DIAMOND 2.0.15 (`--sensitive --iterate --top 3`), automatic taxonomic scope, transfer from all orthologues and non-electronic GO terms only (`-m diamond --tax_scope auto --target_orthologs all --go_evidence non-electronic`). Search thresholds were the command-line defaults (e-value 0.001; no bit-score, identity or coverage cut-off), because *A. gracilis* has few close relatives in eggNOG and orthologous-group assignment already guards against chance hits. Database files were checked against MD5 digests before the run.

## RNA-seq gene counts

Fragments per gene were counted with featureCounts (Subread 2.1.1) on the second-pass alignments against `genes.gtf` (`-p --countReadPairs -s 0 -C --primary -t exon -g gene_id`): unstranded, chimeric pairs excluded, multi-mapping reads not counted, pairs with one mapped mate counted. The result is an integer matrix of 30,429 genes by 12 libraries (`rnaseq/`).

## Isoform quantification

Transcripts were quantified with salmon 2.14.0 against an index of all 52,883 transcripts with the genome as decoy (k = 31), with `-l A --validateMappings --gcBias`. The isoform fraction of a transcript is its transcripts per million (TPM) divided by its gene's summed TPM in the same library. A transcript was called expressed at mean TPM ≥ 1 and mean fraction ≥ 0.1 over the 12 libraries. For genes with mean TPM ≥ 1, the dominant transcript is the one with the highest mean fraction overall and, per group, the highest summed TPM over the group's three libraries (`isoforms/`).

## miRNA prediction

Trimmed reads of all 12 miRNA-seq libraries were pooled and collapsed; sequences seen once in the pool were removed for prediction only. Reads were aligned to the genome with bowtie 1.3.1 using the miRDeep2 mapper parameters (`-f -n 0 -e 80 -l 18 -a -m 5 --best --strata`). miRDeep2 2.0.1.3 (ViennaRNA 2.8.0, randfold 2.0.1) was run genome-wide as a single job (`-P -d -g 50000`) with no species reference and, as related-species matures, all MirGeneDB matures plus miRBase metazoan matures, downloaded in December 2026 (sources and MD5 digests in `mirna/run_details/references_manifest.tsv`). Annelid references were the MirGeneDB sets of *Eisenia fetida*, *Capitella teleta*, *Owenia fusiformis*, *Platynereis dumerilii*, *Sipunculus nudus* and *Dimorphilus gyrociliatus*.

## miRNA curation and naming

Precursor, mature, star and loop (> 15 nt) sequences were aligned with bowtie (`-v 1 -a --best --strata --norc`) to the Rfam rRNA and tRNA sequences distributed with miRDeep2; loci whose precursor, mature or star matched rRNA, tRNA, snRNA or snoRNA were removed. Loci with miRDeep2 score ≥ 4 were kept, as were loci with score ≥ 1 whose mature sequence matched a conserved family (identical seed, nt 2–8, and ≥ 0.75 identity over the 5′-anchored overlap; references searched in the order MirGeneDB annelids, all MirGeneDB, miRBase metazoa) and whose randfold result was not non-significant. A significant randfold result was required only for these conserved-rescue loci, because the miRDeep2 score already includes randfold. Loci with identical mature sequences were merged. Star arms were reported when their reads summed over loci reached 5 and they were ≥ 18 nt. Precursors were extended by 10 nt of genomic flank on each side for quantification. The curated set has 970 miRNAs (591 mature arms, 379 star arms).

Identifiers begin with `Agra-`. Conserved miRNAs take their MirGeneDB family and arm (for example `Agra-Mir-10-5p`), with `-P1`, `-P2` for distinct sequences of one family in order of read count; novel miRNAs are `Agra-miR-N<k>-<arm>`, k ordered by score then reads. Further distinct star sequences of a group carry `.2`, `.3`; duplicate names are kept as aliases in `mirna_info.tsv`.

## miRNA quantification

Reads were assigned to miRNAs by sequence lookup with the tolerances of the miRDeep2 quantifier. For each arm on each precursor locus, the keys were all precursor substrings of ≥ 18 nt with 5′ end within ±2 nt and 3′ end within ±5 nt of the arm ends, plus their one-mismatch variants. All trimmed read-1 reads of each library were looked up; exact matches took precedence over one-mismatch matches, and sequences matching more than one miRNA at the best level were not counted. The result is an integer matrix of 970 miRNAs by 12 libraries (`mirna/`).

## miRNA target sites and network

Target sites were sought on the sense strand of the representative 3′UTR of each gene (30,082 3′UTRs, evidence or inferred). Canonical seed sites were found by exact matching: 8mer (match to nt 2–8 plus an A opposite nt 1), 7mer-m8 (match to nt 2–8) and 7mer-A1 (match to nt 2–7 plus the A), each occurrence counted once as its best type. miRanda 3.3a (`-sc 140 -en -15`, otherwise default) was run on the same 3′UTRs as supporting evidence; a hit supported a site only if it covered miRNA nt 2–8 and paired nt 2 within 1 nt of the site's nt 2 position. An edge is a miRNA–gene pair with at least one canonical 3′UTR site, with per-type site counts, best miRanda score and energy, and 3′UTR source and length. CDS sites were recorded separately and are not in the network.

The network in `network/edges.tsv.gz` keeps edges with at least one 8mer site, because of the edge rules compared this one gave the highest ratio of real to control-seed edges. It includes only the 591 mature arms, because the excess of targets over control seeds was carried by mature arms and not star arms. `network/nodes_mirna.tsv` gives each miRNA's arm, conservation class and mean counts per million (CPM) over the 12 libraries, each library scaled by its total assigned miRNA reads.

## Control-seed networks

Target number depends strongly on seed base composition, so controls were composition-matched. For each miRNA, up to 100 control seeds were drawn as distinct permutations of nt 2–8, keeping the number of CpG dinucleotides where at least 100 such permutations existed and otherwise filling with the permutations closest in CpG count. No control equalled the seed of any curated miRNA; seeds with fewer usable permutations received all of them. A control is the real mature sequence with nt 2–8 replaced, scanned with the same rules. The random number generator was seeded per miRNA from a fixed base seed (20261221), the method and the miRNA identifier. Controls are listed in `network/run_details/control_seeds.tsv.gz`.

One hundred control networks were built. Control network k contains, for every one of the 591 network miRNAs, the 8mer-rule edges of its control ((k − 1) mod n) + 1, where n is that miRNA's number of controls, so that every network contains every miRNA. The table has the columns of the real edge table without the miRanda columns (miRanda was not run on controls); `mirna` names the real miRNA the control stands in for, `network` gives k and `control` the control number; it is sorted by network (`network/control_networks.tsv.gz`).

## MeDIP-seq alignment and coverage

Reads were aligned with bowtie2 2.5.5 (`--end-to-end`, default sensitivity). Unmapped, secondary, supplementary and MAPQ < 10 alignments were removed (`samtools view -q 10 -F 0x904`) and duplicates were marked with `samtools markdup`. Fragment length was estimated by strand cross-correlation up to 1,500 bp, accepting only a clear local maximum at 80–600 bp with normalised strand coefficient ≥ 1.02; no library met these criteria, so all libraries were extended to the fallback length of 200 bp. Coverage was computed with deepTools 4.0.0 `bamCoverage` (`--binSize 1 --extendReads 200 --minMappingQuality 10 --samFlagExclude 1024 --normalizeUsing CPM`). Duplicates are excluded from all MeDIP files at the top level of `medip/` and `methylome/`; versions with duplicates kept are in `run_details/`.

## MeDIP library labels

Labels were checked by genotype. Single-nucleotide polymorphisms were called on the 12 RNA-seq alignments with bcftools 1.25 (`mpileup -B -q 20 -Q 20 --skip-indels`, `call -mv`), keeping biallelic sites with QUAL ≥ 30, depth ≥ 8 in every library, pooled allele frequency 0.05–0.95 and a library allele-frequency range ≥ 0.25. Allele depths of each MeDIP library at these sites (`mpileup -q 10 -Q 20`, duplicates excluded) were scored by binomial log-likelihood against each RNA-seq library and each group and origin pool, with depth capped at 30 reads per site by seeded subsampling and a 1,000-replicate scaffold block bootstrap. The NCBI labels, which this check supported, were used throughout.

## Methylome models

Models were computed from the CPM coverage over a template of nine features read 5′ to 3′ (promoter, 5′UTR, CDS 1, intron 1, CDS 2, intron 2, CDS 3, 3′UTR, 3′ flank), each in 20 proportional bins (180 per gene; minus-strand genes reversed). Multi-piece UTRs were concatenated in transcription order; bin edges within a base took a fractional share; features shorter than 20 bp or absent were set to missing. Per library and gene, depth is the mean CPM in a bin and occurrence is 1 if any base in the bin has signal. Signal is genome-wide coverage, so reads in promoters and flanks count whether or not they reach the gene body. The 1 kb promoter was used; models with the 34 bp promoter are in `methylome/run_details/`.

Per library and per group, the occurrence profile (fraction of represented genes with signal in each bin) and mean depth profile were computed. Per bin, pooled odds of a non-zero bin per group, (non-zero + 0.5)/(zero + 0.5), gave log2 odds ratios for the three factorial contrasts in Table 1 orientation (group A over group B) and the interaction log2[(VV/VM)/(MV/MM)]. Per-base occurrence over the 3′-terminal 200 bp of introns 1 and 2 longer than 200 bp was tabulated. For the expression-decile model, expression was the mean median-of-ratios-normalised RNA-seq count over 12 libraries; each MeDIP library's per-gene table was rescaled by maximum library total over its own total, sorted by its own gene mean depth and summed across libraries by row position, expression was attached through the gene order of the first library (`MeDIP_MV_6M`), and rows sorted by expression were split into deciles of ⌊n/10⌋; a per-gene summation is given alongside. CpG observed/expected per bin was pooled over genes as a ratio of sums. IP-over-Input profiles were computed after aggregation as log2[(IP + f·IP_global)/(Input + f·Input_global)], with X_global the track's mean depth over all bins and f = 0.05; cells with fewer than 25 gene-bins with Input coverage are flagged.

## MeDIP-seq counts

Reads of the four IP libraries and the Input were counted per gene and element with featureCounts (Subread 2.1.1) on meta-features `gene_id|element` (`-F SAF -s 0 -O -Q 10 --primary --ignoreDup --readExtension3 151`), extending 49 nt reads to the 200 bp fragment length. Without fractional counting, a read overlapping several meta-features counts in each, so element tables overlap. A gene appears in an element table only if it has that element (`medip/`). Regions with copy-number or mappability artefacts were flagged from Input reads counted in 10 kb bins (5′ position, MAPQ ≥ 10, duplicates excluded): bins were flagged low at ≤ 0.1 of the expected count or high above max(2, median + 5 scaled median absolute deviations) of the count/expected ratio, each also requiring Poisson P < 10⁻⁶, and an element was flagged when at least half its length lay in flagged bins (`medip/run_details/input_regions/`). The Input was not used to normalise counts.

## Software

| Tool | Version |
|---|---|
| fastp | 1.4.0 |
| cutadapt | 5.2 |
| STAR | 2.7.11b |
| samtools | 1.24 |
| StringTie | 3.0.3 |
| gffread | 0.12.9 |
| TransDecoder | 7.0.0 |
| BRAKER3 | 3.0.8 |
| BUSCO | 6.1.0 (metazoa_odb12) |
| eggNOG-mapper | 2.1.15 (eggNOG 5.0.2) |
| DIAMOND | 2.0.15 |
| Subread (featureCounts) | 2.1.1 |
| salmon | 2.14.0 |
| bowtie | 1.3.1 |
| miRDeep2 | 2.0.1.3 |
| ViennaRNA | 2.8.0 |
| randfold | 2.0.1 |
| miRanda | 3.3a |
| bowtie2 | 2.5.5 |
| deepTools | 4.0.0 |
| bcftools | 1.25 |
| Python | 3.12.16, 3.13.18 |
| numpy, pandas, pyBigWig, pysam | 2.5.5, 3.1.2, 0.3.30, 0.24.1 |

Tools were installed with micromamba from conda-forge and bioconda; BRAKER3 ran in its Docker container.

## Data and code availability

Raw reads are in the SRA under BioProject PRJNA513445, with run accessions per library in `sample_sheet.tsv`. The genome is GenBank GCA_056882515.1. Protein evidence was OrthoDB v12 Metazoa and the Ensembl Rapid Release proteomes of GCA_945859605.1 and GCA_949752735.1. Analysis code, environment specifications and run records are held in the project repository.
