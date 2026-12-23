# 05_miRNA_prediction

miRDeep2 prediction and curation of the miRNA set. Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md).

**Status: run on the real data (2026-12-21, unsplit run curated); outputs are in `results/`. Audit status is in `CODE_AUDIT.md`.**

## Run

```bash
THREADS=32 bash 05_miRNA_prediction/run.sh     # = the three steps below
bash get_references.sh                         # ~1 min
bash run_mirdeep2.sh                           # ~3-7 h, dominated by miRDeep2.pl (single-threaded)
python3 curate.py --result-csv $GRAC_WORK/05/mirdeep2/result.csv --refs-dir $GRAC_WORK/05/refs \
    --genome $GRAC_DATA/genome/genome.fa --outdir results
```
Env `mirna` (miRDeep2, bowtie 1, ViennaRNA, randfold). The Python is standard library only.

## Steps

1. **References** (`get_references.sh`, URLs checked 2026-12-21). MirGeneDB matures and precursors for the annelids *Eisenia fetida* (efe), *Capitella teleta* (cte), *Owenia fusiformis* (ofu), *Platynereis dumerilii* (pdu), *Sipunculus nudus* (snu) and *Dimorphilus gyrociliatus* (dgr), from `https://mirgenedb.org/fasta/<code>?mat=1` / `?pre=1`. Also MirGeneDB all-species matures, and miRBase `mature.fa`/`hairpin.fa` cut to metazoan prefixes. The prefixes come from the Metazoa branch of the miRBase browse page, because `organisms.txt` is no longer served. Everything is converted U→T, upper case, and headers are cut to one clean word. miRDeep2's related-species set is `related_mature.fa` (MirGeneDB all + miRBase metazoa, about 80k sequences).
   *Note:* in MirGeneDB, `Agr` means the chiton *Acanthopleura granulata*. Our own IDs also start `Agra-`, but MirGeneDB names never enter our IDs, so the two cannot collide.
2. **Collapse** (`collapse_reads.py`). The 12 trimmed read-1 libraries are pooled, with per-library tags `s01`…`s12` in sample-sheet order (map in `results/collapse_tags.tsv`). Headers are `>s01_1_x500`, the same as mapper.pl with a config file. Sequences seen only once across all pooled data are dropped (`MIN_POOLED_COUNT=2`). This is a speed-up only: stage 07 counts from the raw trimmed reads.
3. **Map.** bowtie 1 is run with mapper.pl's own parameters (`-f -n 0 -e 80 -l 18 -a -m 5 --best --strata`), then `convert_bowtie_output.pl` makes the ARF. The genome copy has its IUPAC codes changed to N, because miRDeep2's sanity check rejects them. bowtie-build runs while the reads are being collapsed.
4. **miRDeep2.pl** is run as `reads.fa genome.fa reads.arf none related_mature.fa none -P -d -g 50000`. `-d` skips the PDFs, which saves a lot of time. randfold stays on because curation uses it. Splitting the run is not supported, so it runs as one job.
5. **Curation** (`curate.py`). The steps run in this order, and the count after each one goes into `curation_summary.tsv`:
   - drop loci with miRDeep2's own rfam alert (in practice never set: make_html.pl alerts only when ≥ 2 of mature/loop/star hit rRNA/tRNA, see `rfam_check.py`);
   - with `--rfam-hits` (from `rfam_check.py`): drop loci whose precursor, mature or star matches rRNA/tRNA/snRNA/snoRNA in Rfam (bowtie, ≤ 1 mismatch, sense strand); loop-only hits are flagged in the `rfam_check` column; hits to Rfam miRNA families never drop (`--rfam-policy flag` only annotates). Every hit and the action taken go to `rfam_hits.tsv`;
   - keep loci with score ≥ 4 (`--min-score`), whatever randfold reports (changed 2026-12-21, see below);
   - also keep loci with score ≥ 1 (`--rescue-min-score`) when the mature has a conserved family match and randfold is not reported `no` (`--randfold-scope rescue`, the default; `all` applies randfold to every locus, `none` to no locus). A match needs an identical seed (nt 2-8) and ≥ 0.75 identity over the 5′-anchored overlap with a reference. Reference tiers are tried in order: MirGeneDB annelid, then MirGeneDB all, then miRBase metazoa.

   Loci with an identical mature sequence collapse into one miRNA, and all their loci are listed.
   `--genome` is required (`--no-genome` only for test runs): it verifies miRDeep2's coordinate base (abort if undecidable) and adds `--flank` (10) genomic nt to each end of every precursor (clipped at scaffold ends, reverse-complemented on the minus strand; the interior is checked against miRDeep2's consensus precursor). Without the flanks, stage 07's isomiR window (5′ ±2, 3′ ±5) could not reach past the consensus ends, where 992 of 993 arms sit. miRDeep2's estimated true-positive rate and signal-to-noise at the chosen cutoff are copied from its score table.

## Naming

IDs always start with `Agra-` (INTERFACES).

- **Conserved:** `Agra-<MirGeneDB family>-<arm>`, for example `Agra-Mir-10-5p`, `Agra-Let-7-5p` or `Agra-Bantam-3p`. When one family has several distinct mature sequences, they get `-P1`, `-P2`… in order of pooled reads, for example `Agra-Mir-2-P1-3p`. Families found only in miRBase are converted to the same style (`miR-2a` becomes `Mir-2`).
- **Novel:** `Agra-miR-N<k>-<arm>`, with k ordered by score and then reads.
- **Arms:** the mature arm is always emitted. Star arms are taken over all loci of the group: each distinct consensus star sequence is emitted when its star reads summed over the loci carrying it reach 5 (`--min-star-reads`) and it is ≥ 18 nt. The representative locus's star keeps the plain name (`Agra-Mir-2-P1-5p`); further distinct star sequences from other loci get `.2`, `.3`… (`Agra-Mir-2-P1-5p.2`). Whether an arm is 5p or 3p comes from its position in the precursor. `n_loci` and `loci` list exactly the loci carrying the sequence.
- **Duplicates:** each sequence is emitted once, and matures take precedence over stars. A duplicate name is kept in the `aliases` column, and its loci, miRDeep2 ids and reads are added to the emitted record.
- MirGeneDB species-specific `Novel-k` families keep the species code (`Agra-Efe-Novel-1-P1-5p`).

## Outputs (`results/`)

| File | Content |
|---|---|
| `mirnas.fa` | curated mature miRNAs (DNA alphabet) |
| `mirna_info.tsv` | id, sequence, seed (nt 2–8), locus (representative, 1-based), strand, score, family, arm, arm_type, precursor_group, n_loci, loci, read_count, selection, family_ref (+identity, source), nearest_ref, mirdeep2_ids, mirdeep2_prob, randfold, aliases, family_ref_from (this_arm / other_arm: mature named via its star), rfam_check |
| `precursors.fa` | every locus of every curated miRNA, `<group>.L<k>`, with genomic flanks; header has the flanked coordinates, `flank5=`, `flank3=` and `core=` (consensus precursor inside) |
| `precursors_core.fa` | the same loci as miRDeep2's consensus precursors, no flanks |
| `mature_precursor_map.tsv` | mirna, precursor_id, start, end (1-based in the flanked precursor; stage 07 counts from these), core_start, core_end (in `precursors_core.fa`), flank5, flank3 |
| `rfam_hits.tsv` | with `--rfam-hits`: mirdeep2_id, score, component, rfam_class, n_hits, example_ref, action (dropped / flagged / kept_mirna_family) |
| `curation_summary.tsv`, `score_table.tsv` | counts at each filter; miRDeep2 score-cutoff table, including the estimated TP at the chosen score |
| `mirdeep2_result.csv.gz`, `references_manifest.tsv`, `collapse_tags.tsv`, `run_mirdeep2.log` | provenance |

Bulk output goes to `$GRAC_WORK/05/` (refs, bowtie index, collapsed reads, ARF, miRDeep2 dirs).

## Split run (fast, provisional)

**Not the final route.** `run.sh` curates the unsplit run (`SOURCE=unsplit`, the default). The split run over-supports paralogous precursors: a read whose best-matching precursor is in another chunk is also counted at a worse-matching precursor in its own chunk (31% more read-to-precursor alignments; 876 curated miRNAs from the unsplit run against 885 from the split run). The comparison is in `results/split_vs_unsplit.tsv` and the audit log entry of 2026-12-21.

miRDeep2's core is single-threaded. `run_mirdeep2_split.sh` re-runs it split by scaffold, with the chunks running in parallel, and leaves the unsplit run in `$GRAC_WORK/05/mirdeep2` as the reference.

```bash
CHUNKS=40 bash 05_miRNA_prediction/run_mirdeep2_split.sh   # in tmux, next to the unsplit run
```

- **Inputs.** It reuses steps 1–4 of `run_mirdeep2.sh` (genome, collapsed reads, ARF, related matures) and waits for the ARF to appear.
- **Partitioning.** `split_partition.py` packs scaffolds that have mappings into N chunks, balancing ARF lines greedily. It writes `chunk_XX/{genome.fa,reads_vs_genome.arf}`. It also drops reads with more than 5 mappings across the whole ARF. This reproduces `parse_mappings.pl -i 5`, which would otherwise count mappings separately in each chunk.
- **Reads.** Every chunk gets the full reads FASTA, because `prepare_signature.pl` re-aligns all reads to the precursors.
- **Excision cutoff.** The read-stack cutoff is pinned. The unsplit run picks the lowest stack height that gives fewer than 50 000 precursors across the whole genome, and writes it to `tmp/precursors.fa_stack`. The split run reads that value (or `STACK_MIN`) and passes it as `miRDeep2.pl -a`, so per-chunk runs do not each choose a lower cutoff.
- **Chunk runs.** Each chunk runs `miRDeep2.pl … none related_mature.fa none -P -d -a $STACK_MIN` in its own directory. Chunks are listed from `partition_stats.tsv` (a new partition first deletes old `chunk_*` dirs). Chunks are resumable: a finished chunk is marked `DONE` (or `EMPTY` if it has no precursors), and a failed one is marked `FAILED`. The merge is refused unless every listed chunk is DONE or EMPTY (a chunk killed without a marker counts as unfinished), unless `ALLOW_PARTIAL=1`.
- **Survey.** `survey.pl` is re-run once on the concatenated `output.mrd` and `output_permuted.mrd`, so permutation k is pooled across chunks. It is run with `-b /dev/null -c /dev/null` (empty this-species reference): survey.pl prints the novel reported / estimated false-positive / estimated true-positive columns only with `-b`/`-c`, and miRDeep2.pl passes them only when a this-species mature reference is given, which we do not have (`none`). With the empty reference every hairpin is novel; the `known miRNAs ...` columns are meaningless. A re-run of `run_mirdeep2_split.sh` with all chunks DONE redoes only the survey, merge and comparison (cutoff from `split/stack_min.txt`). `split_merge.py` then merges the chunk `result_*.csv` files into `split/result.csv`. Sections are concatenated and sorted by score, provisional IDs are checked for uniqueness, and the survey and probability column come from the merged survey. Stats are in `merge_stats.tsv`.
- **Comparison.** `compare_split_vs_unsplit.py --a split/result.csv --b mirdeep2/result.csv` matches precursors by locus (reciprocal overlap of at least 0.5), because IDs use a genome-wide counter and differ between runs. It reports overlap, Jaccard index and score agreement at several score cutoffs.

## Rfam screen

```bash
micromamba run -n mirna python3 rfam_check.py --result-csv $GRAC_WORK/05/split/result.csv \
    --index $MAMBA_ROOT_PREFIX/envs/mirna/bin/indexes/Rfam_index --workdir $GRAC_WORK/05/rfam \
    --out $GRAC_WORK/05/rfam/rfam_hits.candidates.tsv
```
maps precursor, mature, star and loop (> 15 nt) of every candidate with make_html.pl's bowtie options and classes each hit (rRNA, tRNA, snRNA, snoRNA, miRNA, other) from the Rfam family name; pass the output to `curate.py --rfam-hits`. `Rfam_for_miRDeep.fa` holds only rRNA and tRNA entries.

## Reads that stay unassigned

About 47% of small-RNA reads are not assigned to a curated miRNA (stage 07). The top 100 unassigned sequences were checked on 2026-12-21 (genome, Rfam, miRDeep2 candidates, MirGeneDB/miRBase). They are rRNA and tRNA fragments, 26–30 nt single-locus sequences with no hairpin candidate, and 24 sequences (2.41 M reads) that are not in the genome assembly at ≤ 1 mismatch. The last group includes the most abundant unassigned sequence (`GTGAGCAAACTCTGAGGTGAGT`, Mir-87-like) and Bantam-like and Mir-190-like sequences. They are present at similar levels in all 12 libraries but have no locus, so they cannot be called or counted here. Their origin is not established.

The same check showed that requiring a significant randfold result removed 61 loci at score ≥ 4, most of them conserved. That requirement now applies only to conserved-rescue loci (`CODE_AUDIT.md`, 2026-12-21).

## Tests

`cd 05_miRNA_prediction && python3 -m unittest discover -s tests -v` builds a synthetic genome and miRDeep2 `result.csv`. It checks the filters and their counts, naming, P-numbering, star emission, deduplication with aliases, conserved rescue, and the TP parse. It also checks that genomic loci reproduce each sequence on both strands with 0- and 1-based coordinates, and that the precursor map is right.
