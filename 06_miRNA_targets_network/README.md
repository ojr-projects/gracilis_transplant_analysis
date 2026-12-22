# 06_miRNA_targets_network

Canonical seed sites of the curated miRNAs on the sense strand of 3′UTRs, with miRanda as supporting evidence, and the miRNA–gene network. Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md).

**Status: run on the final annotation (2026-12-21; re-run 2026-12-22 on the final annotation with the rescued provisional genes; see Run record). Audit status is in `CODE_AUDIT.md`.**

## Run

```bash
THREADS=48 bash 06_miRNA_targets_network/run.sh
```
Inputs are `05_miRNA_prediction/results/mirnas.fa`, `05_miRNA_prediction/results/mirna_info.tsv` (arm and family), `07_miRNA_counts/results/mirna_counts.tsv` (expression, for the working network) and `$ANNOT/utr3.fa`. The run stops with a clear message if the stage 07 counts are missing or do not cover exactly the miRNAs of `mirnas.fa` (re-run 07 after any change to the miRNA set). `$ANNOT/utr5.fa` and `$ANNOT/cds.fa` are optional and are scanned when present; they can be overridden with `UTR5_FA` and `CDS_FA`. The Python is standard library only.

Expected runtime: the scan and network each take about a minute; the null about 7 min on the final annotation (970 miRNAs × 100 controls, single core, ~5 GB, most of it writing the control networks; before they were written it took 1–2 min, ~0.3 GB); network ~1.3 GB. miRanda takes roughly 10–30 min on 48 cores.

**Stale-input protection.** Bulk intermediates go to `$GRAC_WORK/06/<KEY>/`, where `KEY` = annotation tag (basename of `readlink -f $ANNOT`, e.g. `provisional_…` / `final_…`) + md5 prefixes of `mirnas.fa`, `utr3.fa` and, if scanned, `utr5.fa`/`cds.fa`. All skip guards (scan, null, miRanda) are inside that dir, and the miRanda hits file name carries its parameters, so nothing is reused across a different annotation or miRNA set. `results/` is cleared of earlier outputs at the start of every run, and `results/inputs.tsv` records the annotation path and tag, full md5s, work dir and parameters.

| Env var | Default | Meaning |
|---|---|---|
| `MIRANDA_SC`, `MIRANDA_EN` | 140, −15 | miRanda score and energy thresholds; `-strict` off; other miRanda defaults kept |
| `NULL_N` | 100 | control seeds per miRNA (at most; low-complexity seeds have fewer, see Null) |
| `NULL_METHOD` | `seedperm` | `seedperm`: composition-matched control seeds (primary since 2026-12-21). `dinuc`: dinucleotide shuffle of the whole mature (the earlier method) |
| `PRIMARY_RULE` | `8mer` | edge rule of the primary network |
| `MIN_CPM` | 0 | working network: mature arms with mean CPM ≥ `MIN_CPM`; 0 = all mature arms |
| `CLASS_CPM` | 10 | expression split of the class table and figure only |
| `INCLUDE_6MER` | 0 | 1 = also record 6mer sites (never edges) |
| `SKIP_MIRANDA` | 0 | 1 = build the network without miRanda support (the `miranda_supported` rule is then empty) |
| `REGISTER_TOL` | 1 | nt slack allowed between a miRanda hit's miRNA-nt-2 position and the site's (see below) |

## Method

- **Sites** (`seedlib.py`, `scan_seed_sites.py`). `core` is revcomp(miRNA nt 2–7). `m8` is the complement of nt 8, sitting 5′ of the core. `A1` is an A 3′ of the core. Site types:
  - 8mer = m8+core+A
  - 7mer-m8 = m8+core
  - 7mer-A1 = core+A
  - 6mer = core only

  Each core occurrence gives exactly one site, of the best type. Only the given strand is scanned. For example, let-7 gives `CTACCTCA` and miR-1 gives `ACATTCCA`; both are unit-tested. All UTRs are joined with `N` separators, so each distinct seed takes one `str.find` pass.
- **miRanda** (`run_miranda.sh`, `parse_miranda.py`). The miRNA FASTA is split round-robin into `$THREADS` chunks, which run in parallel against all 3′UTRs. Only per-hit lines are kept; target ids are normalised exactly as in the scanner. A hit **supports** a canonical site only if its alignment pairs the miRNA seed with that site: it covers miRNA nt 2–8 (`mir_start ≤ 2`, `mir_end ≥ 8`), and the UTR position it pairs with miRNA nt 2 (`utr_end − (2 − mir_start)`, antiparallel) is within `REGISTER_TOL` (1) nt of the site's nt-2 position (`utr_end − 1` for 8mer/7mer-A1, `utr_end` for 7mer-m8). Hits pairing only the miRNA 3′ half or out of register never count. A site takes its single best supporting hit (max score, then min energy); an edge takes the best over its sites, so `best_miranda_score` and `best_energy` come from the same alignment.
- **Network** (`build_network.py`). There is one edge per miRNA–gene pair with ≥ 1 canonical 3′UTR site. miRanda supports an edge but does not define it. The edge table carries per-type site counts, miRanda support, UTR source and length, so stricter rules can be applied later without re-running; `network_summary_by_rule.tsv` compares several rules with the null.
- **Null** (`null_shuffled_seeds.py`, `--null-method`). Target number is dominated by seed base composition (a seed with one G/C has about eight times as many 8mer targets as one with five), so the controls must keep it.
  - `seedperm` (default, primary since 2026-12-21): each control seed is a distinct permutation of the real seed (nt 2–8), so it has exactly the real seed's base composition. It also keeps the real seed's number of CpG dinucleotides (CpG is depleted in UTRs) whenever at least `NULL_N` such permutations exist; otherwise all CpG-matched permutations are used and the rest are filled with the permutations closest in CpG count (`cpg_relaxed` = 1; those controls have `method = seedperm_cpg_relaxed`). A permutation equal to the seed of any real curated miRNA, the miRNA's own included, is never used. Low-complexity seeds have few distinct permutations: all usable ones are taken, up to `NULL_N`, never duplicated (`null_n`, `null_n_possible`). Only nt 2–8 change: a site's type depends on nt 2–8 and on the target base opposite nt 1 (A1), so the control is the real mature with nt 2–8 replaced and counting is the real scan's. On both the provisional and the final run, 106 of 970 miRNAs have fewer than 100 controls (min 6, 44 below 50) and 189 are CpG-relaxed (the controls depend only on the seeds).
  - `dinuc` (the earlier method): 100 dinucleotide-preserving shuffles of the full mature (Altschul–Erickson), seed resampled until it differs from every real seed, mononucleotide fallback. Control seeds then differ in composition from the real seed and the control target counts are very spread out.

  The RNG is seeded per miRNA and method. Every output carries a `null_method` column (and `inputs.tsv` a `null_method` line). Site and target counts come from one positional 8-mer window index (window → gene indices) built once; it gives exactly the scanner's counts (tested), per site type and per edge rule. Null network *k* = control *k* of every miRNA; a miRNA with *n* < `NULL_N` controls takes control ((*k*−1) mod *n*)+1, so every null network holds every miRNA. Edges, miRNAs and genes (union) per rule are averaged over *k*. Per miRNA there are empirical one-sided p-values for all canonical targets (`p_targets`) and for 8mer targets (`p_targets_8mer`, the primary rule): (1 + #controls ≥ real) / (1 + n). Non-ACGT UTR bases (IUPAC codes) are turned into `N` in both the scanner and the null; a miRNA seed with a non-ACGT base is an error. Every control is saved (miRNA, control number, control sequence and seed).
- **Control networks** (`null_shuffled_seeds.py --out-control-networks`, added 2026-12-22). The null networks of the working set under the 8mer rule are written as one long edge table, `results/control_networks.tsv.gz` (one file, so it has one checksum), with the edge counts in `results/control_network_edge_counts.tsv`. Network *k* holds, for every working miRNA with *n* ≥ 1 controls, the 8mer-rule edges of its control ((*k*−1) mod *n*)+1, the same control the network-level null uses, so this table holds exactly the null networks behind `null_shuffled_seed_by_rule_working.tsv` (`8mer` row) and the `null` section of `network_summary_working.tsv`. Edges come from the same window index as the null counts (`UTRIndex.edges_8mer`). Columns: `network` (*k*), `mirna` (the real miRNA the control stands in for), `gene_id, n_sites, site_types, utr3_source, n_8mer, n_7mer_m8, n_7mer_A1, utr3_length` (as in the working edge table; miRanda is not run on controls, so its columns are absent), `control` (control number in `null_shuffled_seed_controls.tsv.gz`); rows sorted by `network`, then `mirna, gene_id`, so a reader can stream one network at a time; gzip with a zero timestamp, so a re-run gives identical bytes. `control_network_edge_counts.tsv` gives per network `edges, mirnas, genes, null_edges, null_method`. The script fails, writing neither file, unless every network's edge count equals the null's count for *k*; `run.sh` checks again from the files (row order; rows per network = edge-count table = null count; every network holds exactly the working miRNAs; mean over networks = `null_edges_mean` of `network_summary_working.tsv`). Stage 12 and the transfer archive use this table as given; nothing downstream rebuilds control networks. About 180 MB, so the table is gitignored and stays on the box; the edge-count table is committed.
- **Classes and working network** (`mirna_classes.py`, `build_network.py --working-mirnas`). Each miRNA gets its arm (`arm_type` from stage 05), conservation (`conserved` if stage 05 found a seed-identical reference family, `family_source` not NA; else `novel`) and mean CPM over the 12 libraries (each library scaled by its total assigned miRNA reads, the column sum of the stage 07 matrix). The **working network** is the primary network restricted to mature arms with mean CPM ≥ `MIN_CPM` (0, so all mature arms; decided 2026-12-21 because the excess over the null follows the arm, not expression): a strict row subset of `network_edges_primary.tsv.gz`, with its own summary and real/null row (the null networks restricted to the same miRNAs).
- **Excess by class** (`enrichment_by_class.py`). Per class (arm × conservation × CPM ≥ / < `CLASS_CPM`) and for the working set, the rest and all miRNAs: pooled real/null 8mer targets, with the 2.5–97.5 % range of real/null*k* over the 100 null networks (null sampling only, not miRNA-to-miRNA variation), miRNAs, edges and share of primary-network edges, and the share of miRNAs at `p_targets_8mer` < 0.05. Drawn as `network_enrichment_by_class.{png,pdf}` (matplotlib, `annot` env). **This figure is a candidate panel for the miRNA network supplementary figure.**
- **Edges per miRNA against the null (exploratory, run by hand; not part of `run.sh`, not audited).** `plot_degree_distribution.py`: histogram of 8mer target genes per miRNA (primary-network degree, log-spaced bins, 10 per decade) for all miRNAs, mature arms (working network) and star arms, with the composition-matched null as a step line (every control weighted 1 / its miRNA's number of controls, so the null sums to the number of miRNAs), log y, medians marked. Command, in the `annot` env from the repo root: `python3 06_miRNA_targets_network/plot_degree_distribution.py --counts 06_miRNA_targets_network/results/null_shuffled_seed_counts.tsv --controls 06_miRNA_targets_network/results/null_shuffled_seed_controls.tsv.gz --classes 06_miRNA_targets_network/results/mirna_classes.tsv --out 06_miRNA_targets_network/results/network_degree_distribution` → `results/network_degree_distribution.{tsv,png,pdf}` (`--no-plot` for the table only). Run on 2026-12-21 **on the provisional annotation** (files dated 15:22 UTC, commit 102f001, before BRAKER3 finished). It was not regenerated on the final annotation, so these numbers are provisional: median degree real 442 vs null 369 (mature 461 vs 382; star 385 vs 352); ≥ 1,585 target genes, mature arms 24 miRNAs vs 9.4 expected, star arms 11 vs 10.8 (provisional annotation; not re-derived on final). For comparison, the final primary network's median miRNA degree is 422 (`network_summary_primary.tsv`).

## Outputs (`results/`)

| File | Content |
|---|---|
| `network_edges.tsv.gz` | **gzipped** (was `network_edges.tsv`; tens of MB). `mirna, gene_id, n_sites, site_types, best_miranda_score, best_energy, utr3_source`, + `n_8mer, n_7mer_m8, n_7mer_A1, n_sites_miranda, miranda_supported` (0/1), `utr3_length` |
| `sites.tsv.gz` | every 3′UTR site: `mirna, gene_id, region, utr_pos, utr_end` (1-based), `site_type, utr3_source, miranda_score, miranda_energy` |
| `network_summary.tsv` | edges, miRNAs and genes with a link (all, and evidence-UTR only), site counts, degree statistics and histograms, and the old network (15,381 / 1,553 / 9,362) for reference |
| `network_edges_primary.tsv.gz`, `network_summary_primary.tsv` | **The primary network**: the rows of `network_edges.tsv.gz` that pass `PRIMARY_RULE` (default `8mer`: at least one 8mer site), same columns and order, and its summary. Chosen by Oliver on 2026-12-21: the 8mer rule has the best real-to-null edge ratio (1.08 against 1.04 for all canonical sites) with a fifth of the edges (ratios under the earlier whole-sequence shuffle null on the provisional annotation; not re-derived on final). Under the composition-matched null on the final annotation they are 1.14 and 1.06, same order. Every rule is still only modestly above the null, so downstream use needs a null. |
| `network_summary_by_rule.tsv` | per edge rule (`all_canonical` = default, `8mer`, `ge2_sites`, `miranda_supported`, `evidence_utr`): edges, miRNAs, genes; the null's mean edges (± sd), miRNAs and genes; real/null ratios for edges and genes. Pick a stricter rule from these ratios. No null for `miranda_supported` (miRanda is not run on controls) |
| `null_shuffled_seed_counts.tsv` | per miRNA: real 8mer/7mer-m8/7mer-A1/sites/targets, null mean and sd, ratios, empirical p for targets, null mean per site type, real vs null targets per rule, and (appended) `null_sd_targets_8mer, p_targets_8mer, null_method, seed_cpg, null_n_possible, null_n_cpg_possible, cpg_relaxed`. The final `ALL` row (summed over miRNAs with controls) holds the overall signal-to-background; its `cpg_relaxed` is the number of CpG-relaxed miRNAs |
| `null_shuffled_seed_by_rule.tsv` | network-level null per rule (input of the by-rule summary) |
| `inputs.tsv` | annotation path and tag, md5 of `mirnas.fa` / `utr3.fa` / other regions / `mirna_info.tsv` / `mirna_counts.tsv`, work dir, miRanda version and parameters, `NULL_N`, `NULL_METHOD`, `MIN_CPM`, `CLASS_CPM`, working-set size and md5 |
| `network_edges_working.tsv.gz`, `network_summary_working.tsv` | **Working network** (for stage 12): rows of the primary network whose miRNA is a mature arm with mean CPM ≥ `MIN_CPM`; same columns and order. The summary adds a `null` section (null method, mean ± sd edges, mean genes, real/null ratios) and the working-set parameters |
| `null_shuffled_seed_by_rule_working.tsv` | network-level null per rule for the working miRNAs only |
| `mirna_classes.tsv` | per miRNA: `arm_type, conservation, family, mean_cpm, expressed` (0/1), `working` (0/1) |
| `network_enrichment_by_class.tsv`, `.png`, `.pdf` | real/null 8mer-target excess by class (see Method); supplementary-figure candidate |
| `null_shuffled_seed_controls.tsv.gz` | every control: `method` (`seedperm`, `seedperm_cpg_relaxed`, or `dinuc`/`mono`), sequence, seed, sites, targets, sites per type, targets per rule |
| `sites_other_regions.tsv.gz`, `network_edges_other_regions.tsv` | 5′UTR/CDS sites and pairs. These are not part of the network |
| `control_networks.tsv.gz`, `control_network_edge_counts.tsv` | **Control networks** of the working network (for stage 12), all 100 in one long edge table sorted by `network`, and their edge counts (see Method). The table is gitignored (~180 MB) and kept on the box |

`utr3_source` (`evidence` or `inferred`) is carried through so that later stages can drop inferred 500 bp windows.

**Size warning:** canonical 7mer sites are common, roughly one per 1–2 kb per miRNA. Expect on the order of 10³ targets per miRNA, so several hundred thousand edges. That is much denser than the old 15k-edge network, and the null table is there to calibrate it.

## Run record

- 2026-12-21: first run on the provisional annotation (24,817 genes), then repeated as the stage was revised (composition-matched null, working network). Those numbers are superseded.
- 2026-12-21: re-run on the final annotation (`final`, 27,176 genes) with `run_downstream.sh` from the repo root (`THREADS=20`). Defaults throughout: `NULL_METHOD=seedperm`, `NULL_N=100`, `PRIMARY_RULE=8mer`, `MIN_CPM=0`, `CLASS_CPM=10`, miRanda v3.3a `sc=140 en=-15`, `REGISTER_TOL=1`; 5′UTR not scanned (no `utr5.fa`), CDS scanned. Inputs and md5s in `results/inputs.tsv`.
- 2026-12-22: re-run on the final annotation with the 3,253 rescued provisional genes (30,429 genes; stage 02 README) with `run_downstream.sh` (`T06=32`), same defaults. The work directory is keyed by the `utr3.fa` md5, which changed, so nothing was reused. The numbers below are from this run.
- 2026-12-22: re-run on the same inputs after adding the control networks (`THREADS=48 bash 06_miRNA_targets_network/run.sh`; scan and miRanda reused from the keyed work dir, null recomputed). Every earlier output has the same content as before (md5 of decompressed content; see `CODE_AUDIT.md`). Control networks: 100 networks in one table, edges per network 278,494–305,190, mean 290,457.66 = `null_edges_mean`. Re-run again the same day when the 100 per-network files were replaced by the single table: same edges, other outputs unchanged.
- Not regenerated on the final annotation: `network_degree_distribution.{tsv,png,pdf}` (exploratory, by hand; see Method).

## Results (final annotation, 970 miRNAs, composition-matched null)

Input: 30,082 3′UTRs (21,347 from transcript evidence, 8,735 inferred 500 bp windows). On the BRAKER-only final annotation: 26,847 (18,544 and 8,303).

| | edges | genes | real / null (95 % range over null networks) | earlier null |
|---|---|---|---|---|
| all canonical | 2,862,043 | 28,910 | 1.061 | not computed on final |
| 8mer (primary) | 546,187 | 28,199 | 1.140 (1.103–1.171) | not computed on final |
| ≥ 2 sites | 488,684 | 24,638 | 1.138 | not computed on final |
| working (8mer; all 591 mature arms) | 343,667 | 27,264 | 1.183 (1.146–1.232) | not computed |

On the BRAKER-only final annotation (2026-12-21) the same rows were 2,656,712 edges (1.061), 506,665 (1.140), 451,869 (1.139) and 319,044 (1.184).

Sources: `network_summary_by_rule.tsv`, `null_shuffled_seed_by_rule.tsv`, `network_summary_working.tsv`, `network_enrichment_by_class.tsv`. On the provisional annotation the earlier (dinucleotide-shuffle) null gave 1.035, 1.077 and 1.060 for the first three rows (provisional annotation; not re-derived on final).

Per miRNA, 76 of 970 (7.8 %) beat their own controls at p < 0.05 on 8mer targets (`null_shuffled_seed_counts.tsv`). The median control CV of 8mer target counts is 0.43; under the earlier null it was 0.65 (provisional annotation; not re-derived on final). By class (`network_enrichment_by_class.png`): mature arms carry the excess at every expression level (1.14–1.29), conserved and expressed star arms are at the null (0.99–1.04), but low-expression novel star arms (236 miRNAs, 23 % of edges) are at 1.12. The working network is all mature arms (1.18; star arms together 1.07). Restricting it further to mean CPM ≥ 10 (250 miRNAs, 144,204 edges) gives 1.20 (BRAKER-only final annotation: 133,799 edges, 1.21), so an expression cut-off adds almost nothing and was dropped. The working network reaches slightly fewer genes than its null networks (27,264 against 27,844).

The pattern is the same as on the provisional annotation (8mer 1.144, working network 330,631 edges at 1.187, 8.2 % of miRNAs at p < 0.05).

## Tests

`cd 06_miRNA_targets_network && python3 -m unittest discover -s tests -v`
