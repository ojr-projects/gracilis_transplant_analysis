# 13_isoform_usage

Differential transcript usage (DTU) between treatment groups from the RNA-seq, and one pre-registered hypothesis: that the genes concerned are splicing genes.

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md), stage 13, "Pre-registered design (2026-12-23)", written before any result was computed; it is the specification. **Status: run on the final annotation (2026-12-23). Audit status is in `CODE_AUDIT.md`.** Figures and gene stories go under `analysis/`.

**Result in one line:** isoform usage differs by destination (DvD, 51 genes), not by origin and not for Change vs Static, and the DvD genes are enriched for splicing genes (6 of 38 annotated, 1.7 expected, Holm p = 0.036).

## Run

```bash
export MAMBA_ROOT_PREFIX=~/mamba
~/bin/micromamba create -y -n dtu_r -f 13_isoform_usage/env_dtu_r.yml && touch ~/mamba/envs/dtu_r/.ready   # once
bash 13_isoform_usage/run.sh                                                                              # 14-17 minutes, 6 workers
~/bin/micromamba run -n analysis python3 -m unittest discover -s 13_isoform_usage/tests -v
```

Runs locally (Python env `analysis`: see the stage 12 README). Everything is built in `results.tmp.<pid>` and renamed to `results/` only when every step has succeeded; a failure or interruption, also during the swap, leaves the existing `results/` as it was. Optional variables: `HANDOFF` (default `handoff/`), `THREADS` (6; a DEXSeq worker can take 1.3 GB), `SEED` (20261223, draws the mock labels), `MOCKS` (50), `DEX_MOCKS` (8).

| Script | What it does |
|---|---|
| `check_inputs.py` | Refuses inconsistent inputs, writes `inputs.tsv`. Stages 03, 04, 11 and 12 must carry the annotation tag `final`; every `quant.sf` and `tx2gene.tsv` must have the sha256 in the archive's `MANIFEST.tsv`, and the quantifications must have exactly the transcripts and the TPM of stage 04's `isoform_fractions.tsv`; the sample sheet, eggNOG and stage 11 tables must be the files stage 12 used |
| `dtu.R`, `lib13.R` | Filter, satuRn and stageR (primary), DEXSeq (comparison), mock-label calibration |
| `enrich.py` | The splicing hypothesis, the exploratory scan, overlap with differential expression, summary. Uses stage 12's `ora`, `bh`, `holm` and `GeneSets` (imported from `lib12.py`) |

Versions: R 4.4.3, satuRn 1.14.0, stageR 1.28.0, DEXSeq 1.52.0, tximport 1.34.0; Python 3.12.16, scipy 1.18.1, statsmodels 0.15.0 (all in `inputs.tsv`).

## Method

- **Counts:** salmon quantifications of stage 04, tximport `dtuScaledTPM`. Library labels from the sample sheet.
- **Filter:** transcript ≥ 10 counts in ≥ 3 libraries and ≥ 10% of the gene in ≥ 3 libraries; gene ≥ 10 counts in all 12; ≥ 2 kept transcripts. Coding status is not used; rescued genes are included.
- **Test:** satuRn, one fit `~ 0 + group` on all 12 libraries. The five contrasts are combinations of the four group terms and equal the stage 11 coefficients. p = satuRn's moderated t-test (theoretical null).
- **FDR:** gene level Simes + BH; transcript level stageR `dtu`. DTU gene: `padj` < 0.05; DTU transcript: `padj_transcript` < 0.05. Both are strict, also inside stageR, whose own screen is ≤.
- **Direction:** `delta_usage` = mean share in A minus mean share in B, among the kept transcripts of the gene. The run stops if its sign disagrees with the model.
- **Splicing hypothesis:** union of `GO:0008380`, `GO:0006397`, `GO:0005681` and `map03040`; one-sided hypergeometric against the genes tested for DTU that carry a GO or KEGG annotation; Holm over the five contrasts.
- **Calibration:** mock labels, 3 + 3 within blocks, never the true split.

## Outputs (`results/`)

| File | Content |
|---|---|
| `summary.tsv` | Genes and transcripts tested, DTU genes and transcripts, comparison tests, `supported`, per contrast |
| `dtu_genes.tsv.gz` | Every tested gene × contrast: `pvalue` (Simes), `padj`, `dtu`, `n_dtu_transcripts`, `top_transcript` (smallest p; ties: choice 2 below) with its usage difference, `max_abs_delta_usage`, empirical-null and DEXSeq results, stage 11 log2FC and padj, `splicing_set`, eggNOG name and description |
| `dtu_transcripts.tsv.gz` | Every tested transcript × contrast: `usage_A`, `usage_B`, `delta_usage`, `log_odds_diff`, `se`, `df`, `statistic`, `pvalue`, `padj_transcript` (stageR; NA if the gene does not pass), empirical-null and DEXSeq p |
| `splicing_hypothesis.tsv` | First five rows (`role` = `pre-registered`) are the test; the rest is reported beside it (single sets, other background, other gene lists, adjusted regression, rank-sum) |
| `enrichment_scan_exploratory.tsv.gz` | All stage 12 sets, exploratory; `genes` = the DTU genes in the set |
| `overlap_with_expression.tsv` | DTU against stage 11 differential expression, Fisher's exact test |
| `calibration_summary.tsv`, `calibration_runs.tsv`, `mock_labels.tsv` | Real against mock labels: summary per contrast; every run (`mock` 0 = true labels); the labellings |
| `pvalue_histograms.{tsv,png}` | Raw p-values, true labels (bars) and mean of the mocks (line) |
| `filter_summary.tsv`, `gene_covariates.tsv`, `orientation_check.tsv`, `inputs.tsv` | Filter counts; regression covariates; sign agreement; input checksums, versions, seed |

## Results

7,964 genes with 20,275 transcripts tested, of 30,412 genes with 51,257 transcripts quantified by salmon (11,274 genes have ≥ 2). 551 rescued genes are among those tested.

| | SvC | OvO | DvD | VMvVV | MVvMM |
|---|---|---|---|---|---|
| **DTU genes (primary)** | 0 | 0 | **51** | 1 | 3 |
| of these with a transcript at \|Δ usage\| ≥ 0.1 | 0 | 0 | 45 | 1 | 2 |
| DTU transcripts | 0 | 0 | 94 | 2 | 5 |
| Mock labellings (DEXSeq) | 50 (8) | 50 (8) | 50 (8) | 9 (8) | 9 (8) |
| Mock labels, DTU genes: median (max) | 0 (1) | 0 (1) | 0 (1) | 0 (1) | 0 (0) |
| Empirical p against the mocks | 1 | 1 | 0.020 | 0.2 | 0.1 (smallest possible) |
| Supported | no | no | yes | no | yes, by the weakest margin |
| Raw p < 0.05: true labels / mock median | 3.5% / 3.2% | 6.5% / 3.4% | 10.1% / 3.2% | 6.5% / 3.2% | 6.4% / 3.1% |
| Sensitivity: satuRn empirical null, genes | 0 | 0 | 1 | 0 | 1 |
| Comparison: DEXSeq, genes (mock median) | 72 (46.5) | 147 (48) | 384 (57.5) | 253 (66.5) | 170 (47.5) |

- **Calibration.** The primary test is slightly conservative: about 3% of raw p-values are below 0.05 under mock labels in every contrast.
- **Limits of the calibration.** Each mock group mixes the two true groups 2 : 1, so it still shares one or two of its three libraries with the truth. In 26 of the 50 DvD mocks and 24 of the 50 SvC mocks the two sides still differ in true destination, by a third of the libraries; there the median share of raw p < 0.05 is about 3.5%, against 3.1% in the balanced ones. In VMvVV and MVvMM this holds for every mock. Mock counts therefore tend to overstate false calls. VMvVV and MVvMM have only 9 possible mocks, so their empirical p cannot fall below 0.1: "supported" there is weaker evidence than with 50.
- **The primary list depends on the choice of null.** satuRn's own recommendation, the empirical null, leaves 1 of the 51 DvD genes. The choice of the theoretical null was registered beforehand and the mock labels support it.
- **DEXSeq finds more, with more false calls.** All 51 DvD genes are among its 384, but it calls 33–88 genes under mock labels in every contrast. Its SvC count (72) is little above its mocks (up to 62).
- The two within-origin contrasts use 3 against 3 libraries and have less power; few calls there does not mean no effect.

### Splicing hypothesis

| Contrast | Splicing genes among DTU genes | Expected | Odds ratio | p | Holm p | Holds | Adjusted regression, odds ratio (p) |
|---|---|---|---|---|---|---|---|
| SvC | 0 of 0 | – | – | 1 | 1 | no | – |
| OvO | 0 of 0 | – | – | 1 | 1 | no | – |
| **DvD** | **6 of 38** | 1.7 | 4.0 | 0.0072 | **0.036** | **yes** | 4.2 (0.0009) |
| VMvVV | 0 of 0 | – | – | 1 | 1 | no | – |
| MVvMM | 1 of 2 | 0.1 | 20.8 | 0.090 | 0.36 | no | not estimable |

Background 5,559 genes, 256 of them splicing genes. The counts are of annotated genes: 13 of the 51 DvD genes, and the VMvVV gene, have no GO or KEGG annotation.

- The six genes: `AgraG001349` (HNRNPAB), `AgraG013594` (TRA2B), `AgraG014519` (no name, zinc knuckle), `AgraG022730` (RBM5), `AgraG023518` (LUC7L), `AgraG025076` (HNRNPA1). **The result rests on these six**, so its size is uncertain.
- Beside the main test, DvD: each of the four sets alone has p < 0.025; the rank-sum test, which needs no DTU cut-off, gives p = 2 × 10⁻⁶; the DEXSeq list has 30 splicing genes of 287 annotated (13.2 expected, p = 2 × 10⁻⁵).
- The rank-sum test is also low in VMvVV (p = 2 × 10⁻⁴), and the DEXSeq lists of VMvVV and MVvMM are enriched (24 of 190 and 13 of 118). These were not the registered decision and those contrasts did not pass it.
- **Exploratory scan:** one set at BH < 0.05, COG `A` (RNA processing and modification) in DvD: 8 genes, 1.8 expected, adjusted p 0.0098. No GO, KEGG or Pfam set in any contrast.

### Overlap with differential expression (stage 11)

DvD: 21 of the 51 DTU genes are also differentially expressed (7.3 expected, odds ratio 4.2, p = 3 × 10⁻⁶); 30 change isoform usage without a detected change in expression.

### Some large effects in DvD

The difference is that of the `top_transcript`, named by its suffix; positive = it has a larger share at Furnas. In a two-isoform gene the other isoform changes by the same amount the other way. `AgraG013594` TRA2B .t1 −0.52; `AgraG002388` (spectrin binding) .t1 −0.56; `AgraG024647` (unannotated, three isoforms) .t3 −0.49; `AgraG023811` (epimerase family) .t1 +0.48; `AgraG016374` MTA1 .t1 −0.47; `AgraG013360` NNT .t1 +0.42; `AgraG022559` PPIB .t1 +0.38. The smallest p-value is `AgraG002949` (unannotated, .t1 −0.18), the only gene called in DvD, VMvVV and MVvMM.

### Against the December trial (old annotation, same reads)

| Trial finding | Here |
|---|---|
| Usage differs by destination | Yes, in fewer genes with the stricter test (51; trial 266 with DEXSeq, here 384 with DEXSeq) |
| Change vs Static is null | Yes: 0 genes |
| Splicing genes are over-represented in DvD | Yes, as the registered test |
| Same in VMvVV | Not by the registered test (1 DTU gene); the DEXSeq list and rank-sum test point the same way |

The reads are the same, so this is a re-test on better gene models, not an independent replication. The nonsense-mediated-decay reading of the trial was not tested here.

## Deviations and choices

No deviation from the pre-registered design. Where it left a choice:

1. In 47 genes the kept transcripts have no count in at least one library, although the gene passes the filter (its reads are on dropped transcripts). The share is undefined there; such a library is left out of its group's mean. Found when the first run stopped at the orientation check, before any DTU count had been seen. None of the filter thresholds was changed.
2. The gene's `top_transcript` is the one with the smallest p; ties go to the larger absolute usage difference, then to the first `transcript_id`. The two transcripts of a two-isoform gene always tie on both (same p, usage differences ±d), so for them it is the first id and the sign of `top_delta_usage` refers to that transcript. Values that differ only by rounding error (relative 10⁻⁹) count as tied.
3. Mock labellings that differ only by exchanging the names of both blocks are one labelling (the contrasts only change sign), which gives the 162 of the design.
4. The logistic regression is not computed with fewer than 10 DTU genes, or if none or all of the set's genes are DTU genes.
5. DEXSeq dispersions are estimated once per labelling and shared by the contrasts.
6. Overlap with differential expression is computed for the DEXSeq list too.

Salmon collapses transcripts with identical sequence, so 1,626 of the 52,883 annotated transcripts have no quantification. Uncertainty of the quantification itself (bootstrap replicates) is not available from stage 04 and is not modelled.

## Run record

- 2026-12-23: `bash 13_isoform_usage/run.sh`. A first attempt stopped at the orientation check (choice 1). The second completed in 764 s. A re-run with 10 workers ran out of memory (15 GB machine); it stopped with an error and left the results untouched. The default is now 6 workers, and the published results are from that run (855 s): every file is byte-identical to the 764 s run; `gene_covariates.tsv` is new (the first runs did not keep it).
- The usage differences (from stage 04's TPM table), the gene-level adjusted p-values and the DvD hypothesis test were recomputed separately with pandas and scipy and agree.
- 2026-12-23, after the first audit: re-run in 1,010 s with the audit fixes. Every results file is byte-identical except `dtu_genes.tsv.gz`, where `top_transcript` and the sign of `top_delta_usage` now follow the fixed tie rule (choice 2) in 12,522 of the 25,975 rows of two-isoform genes; no other column and no gene with three or more isoforms changed.
