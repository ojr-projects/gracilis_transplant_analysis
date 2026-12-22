# 02_gene_calling

Two annotations in one file layout ([docs/INTERFACES.md](../docs/INTERFACES.md), "Annotation directory layout"):

- **provisional** (`AgraP…`): StringTie + TransDecoder from the RNA-seq alone. It is ready within an hour of mapping, so every downstream stage can be built and run against it.
- **final** (`AgraG…`): BRAKER3 coding models (RNA-seq + OrthoDB Metazoa + *Lumbricus* proteomes) with UTRs and isoforms taken from the same StringTie transcripts, plus the provisional genes BRAKER3 missed (rescued, numbered after the BRAKER3-based genes; rule below). The BRAKER3-only set is kept on the box as `annotation/final_braker_only`.

`$GRAC_WORK/02/annotation/current` points at whichever is newest. `provisional.sh` never moves it off `final`.

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). **Status: both annotations built on the real data. The final annotation (BRAKER3 + StringTie UTRs, 27,176 genes, plus 3,253 rescued provisional genes since 2026-12-22: 30,429 genes) is current; see Run record.** Audit status is in `CODE_AUDIT.md`.

## How to run (on the box, after stage 01)

```bash
cd ~/gracilis_transplant_analysis
# start the 12 GB protein download as early as you like (only needs network):
tmux new -d -s prot  'bash 02_gene_calling/braker3.sh fetch 2>&1 | tee -a ~/work/logs/02_proteins.log'
# when 01 is done, both of these run in parallel (≈48 + ≈48 cores):
tmux new -d -s prov  'bash 02_gene_calling/provisional.sh 2>&1 | tee -a ~/work/logs/02_provisional.log'
tmux new -d -s braker 'bash 02_gene_calling/braker3.sh 2>&1 | tee -a ~/work/logs/02_braker3.log'
# when BRAKER3 has finished (needs provisional.sh's stringtie/merged.gtf too):
bash 02_gene_calling/finalize_braker.sh /path/to/old/maker.gtf   # old GTF optional
```

Set `THREADS=48` for `provisional.sh` while BRAKER3 is running. Every script skips steps whose output already exists, so a crashed run can be launched again with the same command. BRAKER3 itself cannot resume, so a relaunch after a crash moves the old working dir to `braker.failed.<time>` and starts BRAKER3 again (the protein file is kept).

## Scripts

| Script | What it does |
|---|---|
| `provisional.sh` | StringTie per library (12 in parallel, `-m 200 -f 0.05`), `stringtie --merge -m 200 -c 2 -f 0.05`, gffread, TransDecoder LongOrfs/Predict (`--single_best_only --no_refine_starts`, no homology search; with TransDecoder ≥ 6, which has no `TransDecoder.LongOrfs`, the single `TransDecoder` wrapper with `--no_refine_starts`, single best ORF being its default). Spliced transcripts are run with `-S`, because their splice sites give the strand. Single-exon `.` transcripts are searched on both strands. Then `transdecoder_to_gtf.py` and `finalize_annotation.py --prefix AgraP`, then BUSCO. |
| `braker3.sh` | `fetch` builds the protein evidence: OrthoDB v12 Metazoa from `https://bioinf.uni-greifswald.de/bioinf/partitioned_odb12/Metazoa.fa.gz`, checked 2026-12-21, 12.3 GB gz, gzip-tested. It adds the Ensembl rapid-release peptides of *L. rubellus* GCA_945859605.1 (2023_03) and *L. terrestris* GCA_949752735.1 (2023_11), md5-checked against Ensembl's `md5sum.txt` (`braker3.sh verify` re-checks the downloaded files without changing anything). The default mode then runs `teambraker/braker3:latest` on `genome.sm.fa` (`--softmasking`), `01/merged.bam` and the proteins, with 48 threads (`BRAKER_THREADS`). |
| `finalize_braker.sh` | `attach_utrs.py` → `finalize_annotation.py --prefix AgraG` → `annotation/final_braker_only`; `rescue_provisional.py select` → `finalize_annotation.py --source2 StringTie_TransDecoder_rescue` → `annotation/final` (current → final) → `rescue_provisional.py verify`; then BUSCO on both, the optional comparison with old models, and `results/annotation_summary.tsv`. `RESCUE=0` builds the BRAKER-only set as `final` instead. |
| `rescue_provisional.py` | `select`: appends the provisional genes the BRAKER-based models miss (rule below). `verify`: dies unless every BRAKER-based gene keeps its id, model, protein and CDS; writes `results/rescued_genes.tsv`. |
| `attach_utrs.py` | Adds StringTie UTRs and isoforms to the BRAKER CDS models (rules below). |
| `transdecoder_to_gtf.py` | Maps TransDecoder ORFs (cDNA coordinates) to the genome and groups transcripts into genes by CDS overlap. |
| `finalize_annotation.py` | Writes the annotation directory: stable IDs, representative transcript, GTF/GFF3, FASTAs, feature BEDs, SAF, `stats.tsv`. Genes tagged `id_block "2"` are numbered in a second block after all others and get source `--source2`. |
| `compare_models.py` | Compares the new annotation with old models: same-strand exonic overlap, 1:1, split and merged genes. |
| `busco_proteins.sh` | BUSCO protein mode with `metazoa_odb12` (BUSCO ≥ 6) or `metazoa_odb10` (BUSCO 5). A finished run is reused only if its `input.stamp` (md5 of proteins.faa + lineage) matches. |
| `annotlib.py` | Shared GTF, interval, genome and translation helpers. Standard library only. |
| `tests/test_stage02.py` | Synthetic tests: `python3 02_gene_calling/tests/test_stage02.py -v` |

## Rules worth knowing downstream

- **Strand** always comes from the CDS, because the libraries are unstranded. A StringTie transcript is compatible with a gene if its strand matches the gene's or is `.`.
- **UTR donor** (`attach_utrs.py`): a StringTie transcript that contains the BRAKER CDS chain exactly. The CDS must sit in consecutive exons with identical internal splice sites. For single-CDS-exon genes the donor must also touch no other gene's CDS and come from a single StringTie locus. The donor is clipped, on each side, before the first base beyond the CDS that lies in any other gene's CDS (either strand, including a neighbour that already overlaps the CDS end; CDS bases, not gene spans, so a gene nested in a host intron stops at the host's exons and the host is not clipped by it), and each UTR is capped at 5 kb of exon (`utr3_capped=1`, `utr5_capped=1`). If several donors qualify, ones touching no other CDS win, then the longest.
- **Isoforms:** any other compatible StringTie transcript that overlaps the CDS of exactly this gene is added as a transcript. It is coding if a BRAKER CDS fits it (`cds_source=braker_fit`). Otherwise the CDS is projected from the BRAKER start and stop when the frame is intact, there is no internal stop and the start codon is intact (ATG, when the BRAKER CDS has one) (`projected`). Failing both, a spliced transcript is a `noncoding_isoform`; single-exon fragments are not kept.
- **Rescued provisional genes** (`rescue_provisional.py`): a provisional gene is added to the final annotation if (a) its gene span overlaps no BRAKER-based gene span on the same strand and (b) none of its exons overlaps an exon of a BRAKER-based gene on the opposite strand (the RNA-seq is unstranded, so those reads would be ambiguous). A gene of unknown strand would be tested on both strands; there are none. It keeps all its provisional transcripts (coding and noncoding) and evidence UTRs, as TransDecoder called them (so partial ORFs stay partial). Rescued genes are numbered after the last BRAKER-based gene (`AgraG027177` on), in genome order, appear after the BRAKER-based genes in every file, have GTF/GFF3 source `StringTie_TransDecoder_rescue` (BRAKER-based genes: `BRAKER3_StringTie`), `orig_gene_id` = the provisional `AgraP` id on the gene line, and `rescued_from` on each transcript line. `results/rescued_genes.tsv` maps each one to its `AgraP` id.
- **Representative transcript:** longest CDS, then longest transcript. It is always `<gene>.t1`.
- **Inferred 3′UTR:** if the representative has no exonic 3′UTR, a 500 bp window downstream of the CDS end is used. The window stops before the first downstream base inside an exon of any other gene (either strand; a neighbour already overlapping the TES leaves nothing, and a gene nested in a host intron stops at the host's next exon) and at the scaffold end, and is flagged `utr3_source=inferred`. It appears in `utr3.fa`, `features/utr3.bed` and `gene_info.tsv`, but is **not** added to the transcript models: the exons in `genes.gtf` are evidence only, so stage 04 counts are unaffected.
- **Features** (representative transcript, BED 0-based half-open, clipped to the scaffold):
  - `promoter1k` and `promoter34`: N bp immediately upstream of the TSS.
  - `cds1`–`cds3` and `intron1`–`intron2`: the 1st–3rd CDS piece and the 1st–2nd intron of the transcript, counted in transcription order. On minus-strand genes, `cds1` is the highest-coordinate piece.
  - `flank3`: 300 bp immediately downstream of the 3′ end of `utr3` (evidence or inferred), or of the TES when there is no 3′UTR.
- **elements.saf** (gene level, 1-based):
  - `promoter`: 1 kb upstream of the representative TSS.
  - `exon`: union of the exons of all transcripts.
  - `intron`: gene span minus the exon union.
  - `genebody`: gene span.
- **Stop codons:** in `genes.gtf` the CDS excludes the stop codon (GTF2.2), and `start_codon`/`stop_codon` are separate features. In `genes.gff3` and `cds.fa` the CDS includes it. Input CDS with or without the stop are both handled: if the next codon is a stop, it is added to the CDS.
- `gene_info.tsv` columns `utr5_source` and `utr3_source` take `evidence`, `inferred` (3′ only) or `none`.

## Outputs

- Bulk outputs, kept on the box under `$GRAC_WORK/02/`:
  - `stringtie/{lib/*.gtf,merged.gtf}`
  - `transdecoder/`
  - `provisional_models.gtf`
  - `proteins/proteins.fa`
  - `braker/`
  - `final_models.gtf`, `final_models_rescued.gtf`
  - `annotation/{provisional,final_braker_only,final,current}`
  - `busco/`
- Committed to `results/`:
  - `{provisional,final_braker_only,final}_stats.tsv`
  - `rescue_stats.tsv`, `rescued_genes.tsv`
  - `attach_utrs_stats.tsv`
  - `busco_*.tsv` and `busco_*_short_summary.txt`
  - `compare_old_models.tsv`
  - `annotation_summary.tsv`
  - `braker_version.txt`

## Tests

`python3 02_gene_calling/tests/test_stage02.py -v` runs 42 tests on a random genome with ORFs planted on both strands. They check:

- Exact BED coordinates of every feature on plus and minus genes.
- Clipping of the inferred 3′UTR between convergent neighbours.
- Clipping at scaffold ends.
- GTF stop and start codons and CDS phases on the minus strand.
- Protein sequences.
- The SAF.
- UTR donor selection, capping, run-on clipping, ambiguous single-exon genes, and projected and noncoding isoforms.
- TransDecoder coordinate mapping on `+`, `-` and `.` transcripts.
- The rescue rule: same-strand span overlap and a same-strand gene nested in an intron excluded, antisense exon overlap excluded, antisense genes in or across a host intron rescued, unknown strand tested on both strands; rescued genes numbered after the BRAKER-based ones; `verify` failing on a changed coordinate.

The scripts were also run end to end with stub tools on the 26,430 MAKER models and a random genome of the same scaffold sizes:

- `finalize_annotation.py` took 8 s and 230 MB.
- `attach_utrs.py` took 3 s.
- Round trips through `transdecoder_to_gtf.py` and `compare_models.py` recovered 100 % of the models.

## Run record

### Provisional annotation (2026-12-21)

- `provisional.sh`, with StringTie 3.0.3, gffread 0.12.9 and TransDecoder 7.0.0 (`results/provisional_versions.txt`).
- 24,817 genes, 40,508 transcripts (`results/provisional_stats.tsv`).
- BUSCO 6.1.0, metazoa_odb12: C:79.3% [S:73.8%, D:5.5%], F:5.4%, M:15.3%, n:672 (`results/busco_provisional.tsv`).
- Every downstream stage was first built and run on it. It is no longer current.

### Final annotation (2026-12-21)

- BRAKER3 3.0.8 (`teambraker/braker3:latest`, digest in `results/braker_version.txt`) ran from 09:29 to 19:01 UTC on the 96 vCPU box.
- Then `bash 02_gene_calling/finalize_braker.sh <old MAKER gtf>`: `attach_utrs.py` (`--max-utr3 5000 --max-utr5 5000`), `finalize_annotation.py --prefix AgraG`, BUSCO and the comparison with the old MAKER models. `current` now points at `final`.
- Stages 04, 06, 09, 10 and 11 were then re-run on it with `run_downstream.sh` (2026-12-21). This BRAKER-only set is now `annotation/final_braker_only` on the box.

### Rescue of provisional genes (2026-12-22)

The BRAKER-only set had no gene at 3,501 loci where the provisional annotation had one (provisional gene span overlapping no final gene span on the same strand); 2,889 of them were expressed (mean ≥ 10 reads per library) and they took 9.1% of the assigned RNA-seq reads. Oliver decided to add them back.

- `THREADS=64 bash 02_gene_calling/finalize_braker.sh ~/work/02/in/old_maker.gtf` (default `RESCUE=1`). `final_models.gtf` was not rebuilt; the BRAKER-only `annotation/final` was moved to `annotation/final_braker_only`, then the rescue, `finalize_annotation.py`, the id-stability check, BUSCO on both sets and the comparison with the MAKER models ran.
- Rescue counts (`results/rescue_stats.tsv`): 24,817 provisional genes; 21,316 excluded by (a), same-strand span overlap; 3,501 pass (a); 248 of those excluded by (b), antisense exon overlap; **3,253 rescued**, with 4,625 transcripts (112 noncoding). None had an unknown strand. Rescued genes: median 1 transcript, median representative CDS 933 bp (`results/rescued_genes.tsv`).
- Id-stability check passed: all 27,176 BRAKER-based genes (`AgraG000001`–`AgraG027176`) and 48,258 transcripts kept their ids, with identical `genes.gtf` lines (994,975 compared), `gene_info.tsv` columns, `tx2gene.tsv` rows, proteins, CDS and transcript sequences. Rescued genes are `AgraG027177`–`AgraG030429`. The only change to BRAKER-based genes: 26 inferred 3′UTR windows are now shorter, clipped at a rescued gene's exon (none changed `utr3_source`).
- Stages 04, 06, 09, 10, 11 (`run_downstream.sh`) and 03 were re-run on the rescued set on 2026-12-22.

Provisional, BRAKER-only and final (rescued) sets (`results/annotation_summary.tsv`):

| Metric | Provisional | Final, BRAKER-only | Final |
|---|---|---|---|
| Genes | 24,817 | 27,176 | 30,429 |
| of which rescued from provisional | – | – | 3,253 |
| Transcripts | 40,508 | 48,258 | 52,883 |
| Coding transcripts | 39,801 | 40,058 | 44,571 |
| Noncoding isoforms | 707 | 8,200 | 8,312 |
| Genes with more than one transcript | 8,159 | 11,454 | 12,172 |
| Mean representative CDS length (bp) | 1,633 | 1,578 | 1,564 |
| Genes with evidence 3′UTR | 95.8% | 68.2% | 70.2% |
| Genes with inferred 3′UTR window | 4.0% | 30.6% | 28.7% |
| Genes with no 3′UTR | 0.2% | 1.2% | 1.1% |
| Genes with evidence 5′UTR | 91.7% | 68.5% | 69.8% |
| Representative proteins with an internal stop | 0 | 0 | 0 |
| Representative CDS without a stop codon | 3,165 | 79 | 1,478 |
| BUSCO (metazoa_odb12, n = 672) | C:79.3% [S:73.8%, D:5.5%], F:5.4%, M:15.3% | C:79.3% [S:73.4%, D:6.0%], F:3.6%, M:17.1% | C:81.0% [S:75.0%, D:6.0%], F:4.9%, M:14.1% |

UTR attachment (`results/attach_utrs_stats.tsv`): 23,142 BRAKER transcripts found a StringTie UTR donor and 11,002 did not. Isoforms added: 4,677 `braker_fit`, 1,237 `projected`, 8,200 `noncoding_isoform`; 100 single-exon noncoding fragments and 31 duplicates were dropped. 576 3′UTRs and 36 5′UTRs were capped at 5 kb. Counts in `results/final_braker_only_stats.tsv`: 18,544 genes with an evidence 3′UTR, 8,303 inferred, 329 none; 117 representative CDS without ATG and 64 whose length is not a multiple of 3. In the rescued set (`results/final_stats.tsv`): 21,347 evidence, 8,735 inferred, 347 none; 1,853 representative CDS without ATG and 64 not a multiple of 3. The rise in CDS without a start or stop codon comes from the rescued TransDecoder models, which include 5′- and 3′-partial ORFs.

Against the old MAKER models (`results/compare_old_models.tsv`; 26,430 old genes on the same GenBank genome):

- BRAKER-only set (2026-12-21): 82.0% of old genes overlap a new gene on the same strand; 77.0% of new genes overlap an old gene; 17,784 old genes map one to one, 884 are split into several new genes, 1,517 new genes merge several old ones; 198 old genes lie on scaffolds with no new gene.
- Rescued set (2026-12-22, the committed table): 88.0% of old genes overlap a new gene on the same strand; 74.7% of new genes overlap an old gene; 18,720 old genes map one to one, 1,252 are split into several new genes, 1,665 new genes merge several old ones; 61 old genes lie on scaffolds with no new gene.

**Two caveats, both visible in the tables above:**

1. **Fewer evidence 3′UTRs.** The share of genes with a 3′UTR from StringTie evidence fell from 95.8% (provisional) to 68.2% (BRAKER-only final; 70.2% after the rescue). 30.6% of BRAKER-only final genes carry the inferred 500 bp window instead. A likely reason: the provisional genes were built from the StringTie transcripts themselves, while a BRAKER gene gets a UTR only from a StringTie transcript that contains its exact CDS chain (UTR donor rule above). 11,002 BRAKER transcripts found no donor. This is not yet investigated further. Stage 06 carries `utr3_source`, so inferred windows can be dropped.
2. **BUSCO.** Completeness was 79.3% on both the provisional and the BRAKER-only set (BRAKER-only: fewer fragmented, 3.6% against 5.4%, and more missing, 17.1% against 15.3%). With the rescued genes it is 81.0% (F:4.9%, M:14.1%).
