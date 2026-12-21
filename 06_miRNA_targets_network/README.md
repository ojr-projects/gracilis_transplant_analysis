# 06_miRNA_targets_network

Canonical seed sites of the curated miRNAs on the sense strand of 3′UTRs, with miRanda as supporting evidence, and the miRNA–gene network. Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md).

**Status: scripts written and unit-tested on synthetic data, not yet run.**

## Run

```bash
THREADS=48 bash 06_miRNA_targets_network/run.sh
```
Inputs are `05_miRNA_prediction/results/mirnas.fa` and `$ANNOT/utr3.fa`. `$ANNOT/utr5.fa` and `$ANNOT/cds.fa` are optional and are scanned when present; they can be overridden with `UTR5_FA` and `CDS_FA`. The Python is standard library only.

Expected runtime: the scan, network and null each take under a minute. miRanda takes roughly 10–30 min on 48 cores.

| Env var | Default | Meaning |
|---|---|---|
| `MIRANDA_SC`, `MIRANDA_EN` | 140, −15 | miRanda score and energy thresholds; `-strict` off; other miRanda defaults kept |
| `NULL_N` | 100 | shuffled controls per miRNA |
| `INCLUDE_6MER` | 0 | 1 = also record 6mer sites (never edges) |
| `SKIP_MIRANDA` | 0 | 1 = build the network without miRanda support |

## Method

- **Sites** (`seedlib.py`, `scan_seed_sites.py`). `core` is revcomp(miRNA nt 2–7). `m8` is the complement of nt 8, sitting 5′ of the core. `A1` is an A 3′ of the core. Site types:
  - 8mer = m8+core+A
  - 7mer-m8 = m8+core
  - 7mer-A1 = core+A
  - 6mer = core only

  Each core occurrence gives exactly one site, of the best type. Only the given strand is scanned. For example, let-7 gives `CTACCTCA` and miR-1 gives `ACATTCCA`; both are unit-tested. All UTRs are joined with `N` separators, so each distinct seed takes one `str.find` pass.
- **miRanda** (`run_miranda.sh`, `parse_miranda.py`). The miRNA FASTA is split round-robin into `$THREADS` chunks, which run in parallel against all 3′UTRs. Only per-hit lines are kept. A site takes the best score and the lowest energy from hits for the same pair that overlap it by ≥ 6 nt.
- **Network** (`build_network.py`). There is one edge per miRNA–gene pair with ≥ 1 canonical 3′UTR site. miRanda supports an edge but does not define it.
- **Null** (`null_shuffled_seeds.py`). For each miRNA, 100 dinucleotide-preserving shuffles of the full mature sequence are made (Altschul–Erickson). The seed is resampled until it differs from every real curated seed; the fallback is a mononucleotide shuffle. The RNG is seeded per miRNA. Site and target counts come from an 8-mer window table and per-7-mer gene bitsets, both built once, and they give exactly the scanner's counts (tested). Every control is saved so that stage 12 can rebuild control target sets.

## Outputs (`results/`)

| File | Content |
|---|---|
| `network_edges.tsv` | `mirna, gene_id, n_sites, site_types, best_miranda_score, best_energy, utr3_source`, + `n_8mer, n_7mer_m8, n_7mer_A1, n_sites_miranda` |
| `sites.tsv.gz` | every 3′UTR site: `mirna, gene_id, region, utr_pos, utr_end` (1-based), `site_type, utr3_source, miranda_score, miranda_energy` |
| `network_summary.tsv` | edges, miRNAs and genes with a link (all, and evidence-UTR only), site counts, degree statistics and histograms, and the old network (15,381 / 1,553 / 9,362) for reference |
| `null_shuffled_seed_counts.tsv` | per miRNA: real 8mer/7mer-m8/7mer-A1/sites/targets, null mean and sd, ratios, and empirical p for targets. The final `ALL` row holds the overall signal-to-background |
| `null_shuffled_seed_controls.tsv.gz` | every control: sequence, seed, sites, targets |
| `sites_other_regions.tsv.gz`, `network_edges_other_regions.tsv` | 5′UTR/CDS sites and pairs. These are not part of the network |

`utr3_source` (`evidence` or `inferred`) is carried through so that later stages can drop inferred 500 bp windows.

**Size warning:** canonical 7mer sites are common, roughly one per 1–2 kb per miRNA. Expect on the order of 10³ targets per miRNA, so several hundred thousand edges. That is much denser than the old 15k-edge network, and the null table is there to calibrate it.

## Tests

`cd 06_miRNA_targets_network && python3 -m unittest discover -s tests -v`
