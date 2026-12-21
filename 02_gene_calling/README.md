# 02_gene_calling

Two annotations in one file layout ([docs/INTERFACES.md](../docs/INTERFACES.md), "Annotation directory layout"):

- **provisional** (`AgraP…`): StringTie + TransDecoder from the RNA-seq alone. It is ready within an hour of mapping, so every downstream stage can be built and run against it.
- **final** (`AgraG…`): BRAKER3 coding models (RNA-seq + OrthoDB Metazoa + *Lumbricus* proteomes) with UTRs and isoforms taken from the same StringTie transcripts.

`$GRAC_WORK/02/annotation/current` points at whichever is newest. `provisional.sh` never moves it off `final`.

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). **Status: scripts written and unit-tested, not yet run on real data.**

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
| `finalize_braker.sh` | `attach_utrs.py` → `finalize_annotation.py --prefix AgraG` (current → final), then BUSCO, the optional comparison with old models, and `results/annotation_summary.tsv`. |
| `attach_utrs.py` | Adds StringTie UTRs and isoforms to the BRAKER CDS models (rules below). |
| `transdecoder_to_gtf.py` | Maps TransDecoder ORFs (cDNA coordinates) to the genome and groups transcripts into genes by CDS overlap. |
| `finalize_annotation.py` | Writes the annotation directory: stable IDs, representative transcript, GTF/GFF3, FASTAs, feature BEDs, SAF, `stats.tsv`. |
| `compare_models.py` | Compares the new annotation with old models: same-strand exonic overlap, 1:1, split and merged genes. |
| `busco_proteins.sh` | BUSCO protein mode with `metazoa_odb12` (BUSCO ≥ 6) or `metazoa_odb10` (BUSCO 5). A finished run is reused only if its `input.stamp` (md5 of proteins.faa + lineage) matches. |
| `annotlib.py` | Shared GTF, interval, genome and translation helpers. Standard library only. |
| `tests/test_stage02.py` | Synthetic tests: `python3 02_gene_calling/tests/test_stage02.py -v` |

## Rules worth knowing downstream

- **Strand** always comes from the CDS, because the libraries are unstranded. A StringTie transcript is compatible with a gene if its strand matches the gene's or is `.`.
- **UTR donor** (`attach_utrs.py`): a StringTie transcript that contains the BRAKER CDS chain exactly. The CDS must sit in consecutive exons with identical internal splice sites. For single-CDS-exon genes the donor must also touch no other gene's CDS and come from a single StringTie locus. The donor is clipped, on each side, before the first base beyond the CDS that lies in any other gene's CDS (either strand, including a neighbour that already overlaps the CDS end; CDS bases, not gene spans, so a gene nested in a host intron stops at the host's exons and the host is not clipped by it), and each UTR is capped at 5 kb of exon (`utr3_capped=1`, `utr5_capped=1`). If several donors qualify, ones touching no other CDS win, then the longest.
- **Isoforms:** any other compatible StringTie transcript that overlaps the CDS of exactly this gene is added as a transcript. It is coding if a BRAKER CDS fits it (`cds_source=braker_fit`). Otherwise the CDS is projected from the BRAKER start and stop when the frame is intact, there is no internal stop and the start codon is intact (ATG, when the BRAKER CDS has one) (`projected`). Failing both, a spliced transcript is a `noncoding_isoform`; single-exon fragments are not kept.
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
  - `final_models.gtf`
  - `annotation/{provisional,final,current}`
  - `busco/`
- Committed to `results/`:
  - `{provisional,final}_stats.tsv`
  - `attach_utrs_stats.tsv`
  - `busco_*.tsv` and `busco_*_short_summary.txt`
  - `compare_old_models.tsv`
  - `annotation_summary.tsv`
  - `braker_version.txt`

## Tests

`python3 02_gene_calling/tests/test_stage02.py -v` runs 21 tests on a random genome with ORFs planted on both strands. They check:

- Exact BED coordinates of every feature on plus and minus genes.
- Clipping of the inferred 3′UTR between convergent neighbours.
- Clipping at scaffold ends.
- GTF stop and start codons and CDS phases on the minus strand.
- Protein sequences.
- The SAF.
- UTR donor selection, capping, run-on clipping, ambiguous single-exon genes, and projected and noncoding isoforms.
- TransDecoder coordinate mapping on `+`, `-` and `.` transcripts.

The scripts were also run end to end with stub tools on the 26,430 MAKER models and a random genome of the same scaffold sizes:

- `finalize_annotation.py` took 8 s and 230 MB.
- `attach_utrs.py` took 3 s.
- Round trips through `transdecoder_to_gtf.py` and `compare_models.py` recovered 100 % of the models.

## Run record

Not run yet. Fill in the tool versions (logged at the top of each run), the wall-clock times and the BUSCO scores when it is.
