# 06_miRNA_targets_network

Canonical seed sites of the curated miRNAs on the sense strand of 3′UTRs, with miRanda as supporting evidence, and the miRNA–gene network. Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md).

**Status: scripts written and unit-tested on synthetic data, not yet run.**

## Run

```bash
THREADS=48 bash 06_miRNA_targets_network/run.sh
```
Inputs are `05_miRNA_prediction/results/mirnas.fa` and `$ANNOT/utr3.fa`. `$ANNOT/utr5.fa` and `$ANNOT/cds.fa` are optional and are scanned when present; they can be overridden with `UTR5_FA` and `CDS_FA`. The Python is standard library only.

Expected runtime: the scan, network and null each take about a minute (null: 830 miRNAs × 100 controls on ~20 Mb of UTR, ~1–2 min, ~0.3 GB; network ~1.3 GB). miRanda takes roughly 10–30 min on 48 cores.

**Stale-input protection.** Bulk intermediates go to `$GRAC_WORK/06/<KEY>/`, where `KEY` = annotation tag (basename of `readlink -f $ANNOT`, e.g. `provisional_…` / `final_…`) + md5 prefixes of `mirnas.fa`, `utr3.fa` and, if scanned, `utr5.fa`/`cds.fa`. All skip guards (scan, null, miRanda) are inside that dir, and the miRanda hits file name carries its parameters, so nothing is reused across a different annotation or miRNA set. `results/` is cleared of earlier outputs at the start of every run, and `results/inputs.tsv` records the annotation path and tag, full md5s, work dir and parameters.

| Env var | Default | Meaning |
|---|---|---|
| `MIRANDA_SC`, `MIRANDA_EN` | 140, −15 | miRanda score and energy thresholds; `-strict` off; other miRanda defaults kept |
| `NULL_N` | 100 | shuffled controls per miRNA |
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
- **Null** (`null_shuffled_seeds.py`). For each miRNA, 100 dinucleotide-preserving shuffles of the full mature sequence are made (Altschul–Erickson). The seed is resampled until it differs from every real curated seed; the fallback is a mononucleotide shuffle. The RNG is seeded per miRNA. Site and target counts come from one positional 8-mer window index (window → gene indices) built once; it gives exactly the scanner's counts (tested), per site type and per edge rule. Null network *k* = control *k* of every miRNA; its edges, miRNAs and genes (union) per rule are averaged over *k*. Non-ACGT UTR bases (IUPAC codes) are turned into `N` in both the scanner and the null; a miRNA seed with a non-ACGT base is an error. Every control is saved so that stage 12 can rebuild control target sets.

## Outputs (`results/`)

| File | Content |
|---|---|
| `network_edges.tsv.gz` | **gzipped** (was `network_edges.tsv`; tens of MB). `mirna, gene_id, n_sites, site_types, best_miranda_score, best_energy, utr3_source`, + `n_8mer, n_7mer_m8, n_7mer_A1, n_sites_miranda, miranda_supported` (0/1), `utr3_length` |
| `sites.tsv.gz` | every 3′UTR site: `mirna, gene_id, region, utr_pos, utr_end` (1-based), `site_type, utr3_source, miranda_score, miranda_energy` |
| `network_summary.tsv` | edges, miRNAs and genes with a link (all, and evidence-UTR only), site counts, degree statistics and histograms, and the old network (15,381 / 1,553 / 9,362) for reference |
| `network_edges_primary.tsv.gz`, `network_summary_primary.tsv` | **The primary network**: the rows of `network_edges.tsv.gz` that pass `PRIMARY_RULE` (default `8mer`: at least one 8mer site), same columns and order, and its summary. Chosen by Oliver on 2026-12-21: the 8mer rule has the best real-to-null edge ratio (1.08 against 1.04 for all canonical sites) with a fifth of the edges. Every rule is still only a few percent above the shuffled-seed null, so downstream use needs a null. |
| `network_summary_by_rule.tsv` | per edge rule (`all_canonical` = default, `8mer`, `ge2_sites`, `miranda_supported`, `evidence_utr`): edges, miRNAs, genes; the null's mean edges (± sd), miRNAs and genes; real/null ratios for edges and genes. Pick a stricter rule from these ratios. No null for `miranda_supported` (miRanda is not run on controls) |
| `null_shuffled_seed_counts.tsv` | per miRNA: real 8mer/7mer-m8/7mer-A1/sites/targets, null mean and sd, ratios, empirical p for targets, null mean per site type, and real vs null targets per rule. The final `ALL` row (summed over miRNAs with controls) holds the overall signal-to-background |
| `null_shuffled_seed_by_rule.tsv` | network-level null per rule (input of the by-rule summary) |
| `inputs.tsv` | annotation path and tag, md5 of `mirnas.fa` / `utr3.fa` / other regions, work dir, miRanda version and parameters, `NULL_N` |
| `null_shuffled_seed_controls.tsv.gz` | every control: sequence, seed, sites, targets, sites per type, targets per rule |
| `sites_other_regions.tsv.gz`, `network_edges_other_regions.tsv` | 5′UTR/CDS sites and pairs. These are not part of the network |

`utr3_source` (`evidence` or `inferred`) is carried through so that later stages can drop inferred 500 bp windows.

**Size warning:** canonical 7mer sites are common, roughly one per 1–2 kb per miRNA. Expect on the order of 10³ targets per miRNA, so several hundred thousand edges. That is much denser than the old 15k-edge network, and the null table is there to calibrate it.

## Tests

`cd 06_miRNA_targets_network && python3 -m unittest discover -s tests -v`
