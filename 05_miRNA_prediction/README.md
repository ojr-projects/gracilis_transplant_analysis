# 05_miRNA_prediction

miRDeep2 prediction and curation of the miRNA set. Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md).

**Status: scripts written and unit-tested on synthetic data, not yet run.**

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
   *Note:* in MirGeneDB, `Agr` means the chiton *Acanthopleura granulata*. Our own IDs also start `Agr-`, but MirGeneDB names never enter our IDs, so the two cannot collide.
2. **Collapse** (`collapse_reads.py`). The 12 trimmed read-1 libraries are pooled, with per-library tags `s01`…`s12` in sample-sheet order (map in `results/collapse_tags.tsv`). Headers are `>s01_1_x500`, the same as mapper.pl with a config file. Sequences seen only once across all pooled data are dropped (`MIN_POOLED_COUNT=2`). This is a speed-up only: stage 07 counts from the raw trimmed reads.
3. **Map.** bowtie 1 is run with mapper.pl's own parameters (`-f -n 0 -e 80 -l 18 -a -m 5 --best --strata`), then `convert_bowtie_output.pl` makes the ARF. The genome copy has its IUPAC codes changed to N, because miRDeep2's sanity check rejects them. bowtie-build runs while the reads are being collapsed.
4. **miRDeep2.pl** is run as `reads.fa genome.fa reads.arf none related_mature.fa none -P -d -g 50000`. `-d` skips the PDFs, which saves a lot of time. randfold stays on because curation uses it. Splitting the run is not supported, so it runs as one job.
5. **Curation** (`curate.py`). The steps run in this order, and the count after each one goes into `curation_summary.tsv`:
   - drop loci with an rfam alert;
   - drop loci where randfold is reported `no`;
   - keep loci with score ≥ 4 (`--min-score`);
   - also keep loci with score ≥ 1 (`--rescue-min-score`) when the mature has a conserved family match. A match needs an identical seed (nt 2-8) and ≥ 0.75 identity over the 5′-anchored overlap with a reference. Reference tiers are tried in order: MirGeneDB annelid, then MirGeneDB all, then miRBase metazoa.

   Loci with an identical mature sequence collapse into one miRNA, and all their loci are listed. miRDeep2's estimated true-positive rate and signal-to-noise at the chosen cutoff are copied from its score table.

## Naming

IDs always start with `Agr-` (INTERFACES).

- **Conserved:** `Agr-<MirGeneDB family>-<arm>`, for example `Agr-Mir-10-5p`, `Agr-Let-7-5p` or `Agr-Bantam-3p`. When one family has several distinct mature sequences, they get `-P1`, `-P2`… in order of pooled reads, for example `Agr-Mir-2-P1-3p`. Families found only in miRBase are converted to the same style (`miR-2a` becomes `Mir-2`).
- **Novel:** `Agr-miR-N<k>-<arm>`, with k ordered by score and then reads.
- **Arms:** the mature arm is always emitted. The star arm is emitted when the representative locus has ≥ 5 star reads (`--min-star-reads`). Whether an arm is 5p or 3p comes from its position in the precursor.
- **Duplicates:** each sequence is emitted once, and matures take precedence over stars. A duplicate name is kept in the `aliases` column.

## Outputs (`results/`)

| File | Content |
|---|---|
| `mirnas.fa` | curated mature miRNAs (DNA alphabet) |
| `mirna_info.tsv` | id, sequence, seed (nt 2–8), locus (representative, 1-based), strand, score, family, arm, arm_type, precursor_group, n_loci, loci, read_count, selection, family_ref (+identity, source), nearest_ref, mirdeep2_ids, mirdeep2_prob, randfold, aliases |
| `precursors.fa` | every locus of every curated miRNA, `<group>.L<k>` |
| `mature_precursor_map.tsv` | mirna, precursor_id, start, end (1-based in the precursor). Stage 07 counts from this file |
| `curation_summary.tsv`, `score_table.tsv` | counts at each filter; miRDeep2 score-cutoff table, including the estimated TP at the chosen score |
| `mirdeep2_result.csv.gz`, `references_manifest.tsv`, `collapse_tags.tsv`, `run_mirdeep2.log` | provenance |

Bulk output goes to `$GRAC_WORK/05/` (refs, bowtie index, collapsed reads, ARF, miRDeep2 dirs).

## Tests

`cd 05_miRNA_prediction && python3 -m unittest discover -s tests -v` builds a synthetic genome and miRDeep2 `result.csv`. It checks the filters and their counts, naming, P-numbering, star emission, deduplication with aliases, conserved rescue, and the TP parse. It also checks that genomic loci reproduce each sequence on both strands with 0- and 1-based coordinates, and that the precursor map is right.
