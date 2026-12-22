# 12_functional_enrichment

Part A: do the miRNA network edges carry expression signal (the gate). Part B: enrichment per data type (RNA-seq, miRNA targets, MeDIP-seq exploratory).

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md), "Pre-registered design (2026-12-22)", which was committed before any result existed and is the specification. **Status: run on the final annotation (2026-12-22). Audit status is in `CODE_AUDIT.md`.** Co-enrichment, methylation against expression, plots and manuscript tables are not here; they go under `analysis/`.

**The gate failed for all five contrasts. The miRNA-target tables are negative results and are not to be interpreted, whatever their adjusted p-values say.**

## Run

```bash
bash 12_functional_enrichment/run.sh                                          # about 4 minutes, 8 cores
export MAMBA_ROOT_PREFIX=~/mamba                                              # run.sh sets this itself; micromamba's own default is elsewhere
~/bin/micromamba run -n analysis python3 -m unittest discover -s 12_functional_enrichment/tests -v
```

Runs locally. Everything is built in `results.tmp.<pid>` and renamed to `results/` only when every step has succeeded. The environments, the inputs and the gene sets (with the pinned GO file) come first: if one of these fails, for example through a mistyped path, the existing `results/` is left as it was. Once they are in order the existing `results/` is deleted, so a run that fails in the analysis leaves no results. Optional variables: `GENOME_DIR` (default `handoff/genome`), `SEED` (20261222, used only by GSEA), `THREADS` (8), `CONTROL_SHA256`.

| Script | What it does |
|---|---|
| `check_inputs.py` | Refuses inconsistent inputs, writes `inputs.tsv`. Stages 03, 04, 06 and 11 must all carry the annotation tag `final`; `proteins.faa` and `utr3.fa` must be the files stages 03 and 06 ran on (md5); the control-network table must match stage 06's md5 and the pinned sha256; every gene id must belong to the annotation; the RNA count table must have the sample sheet's RNA libraries |
| `build_gene_sets.py` | Gene sets from the eggNOG table; downloads `go-basic.obo` once and checks its sha256 on every run |
| `network_analysis.py` | Part A, and the miRNA-target enrichment of part B (one pass over the control table, one network at a time) |
| `rna_enrichment.py`, `enrich_rna.R` | CAMERA, over-representation and the comparison (Python); GSEA and inter-gene correlations (R) |
| `medip_ora.py` | Exploratory MeDIP over-representation |
| `summarise.py` | `enrichment_summary.tsv` |
| `lib12.py` | Shared statistics, gene-set handling and the pre-registered constants |

## Inputs

- Stage 11 `rna_*`, `mirna_*` (12-library fits; `subset_fit/` not used) and `medip_fc_*_ncbi.tsv` (primary variant).
- Stage 06 `network_edges_working.tsv.gz`, `mirna_classes.tsv`, `control_network_edge_counts.tsv` and `control_networks.tsv.gz` (gitignored; sha256 `99adfd9a1c90ac90c652e89dc37d75a33b6158d78c746b84f58e72b0b7c29feb`, verified).
- Stage 03 eggNOG table. Stage 04 `rna_counts.tsv`, only for the variance-stabilised counts of the CAMERA sensitivity.
- `gene_info.tsv`, `proteins.faa` and `utr3.fa` from `handoff/genome/` (the transfer archive's copy of the box annotation). Scanned genes are the 30,082 ids of `utr3.fa`.
- GO: `go-basic.obo`, archive release 2026-08-05 (its `data-version` line says 2026-07-26), <https://release.geneontology.org/2026-08-05/ontology/go-basic.obo>, sha256 `b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc`. 32 MB, gitignored.
- KEGG pathway names: `ref/kegg_pathway_names.tsv`, from <https://rest.kegg.jp/list/pathway> on 2026-12-22. Names only; membership comes from eggNOG.
- Retired KEGG maps: `ref/kegg_pathway_names_retired.tsv`. The eggNOG table still uses five maps that KEGG has since deleted, so they are not in the current list. Their last names, deletion dates and the maps they were merged into are from KEGG's update history, <https://www.genome.jp/kegg/docs/upd_map.html>, read on 2026-12-22. In the results their names end in "(retired KEGG map)". Two are large enough to be tested: `map00072` (ketone bodies, 36 genes, now part of `map00650`) and `map01130` (biosynthesis of antibiotics, 308 genes, now part of `map01110`). The gene sets are the eggNOG ones, unchanged.

## Method

- **Genes and miRNAs.** "Tested" means the p-value is not NA (stage 11's definition). A gene or miRNA whose adjusted p-value was removed by independent filtering is tested and not significant.
- **Network test.** As pre-registered. z uses the control sd (n − 1). Secondary test: one-sided empirical p in the expected direction (targets of up miRNAs lower, targets of down miRNAs higher).
- **Gene sets.** GO terms are propagated by `is_a` and `part_of`. Alternative ids are mapped to the primary id (446 terms); obsolete terms (2,225 ids, 19 of them alternative ids of an obsolete term) are dropped; no id is unknown to the pinned ontology. KEGG `ko` and `map` entries are the same pathway and are counted once. A multi-letter COG entry counts for each letter. Size bounds apply after restriction to the background.
- **CAMERA** (`camera_pr` in `lib12.py`): the formula of `limma::cameraPR(use.ranks = FALSE, inter.gene.cor = 0.01)`, tested against limma.
- **CAMERA with estimated correlation:** `limma::interGeneCorrelation` per set on DESeq2 variance-stabilised counts (`blind = FALSE`) with the contrast's stage 11 design, applied to the same Wald statistics. As in `limma::camera`, negative correlations count as 0 and the t distribution has the residual degrees of freedom of the design (12 − 4 = 8), which `enrich_rna.R` computes and `inputs.tsv` records.
- **GSEA:** `fgsea::fgseaMultilevel`, gene permutation, weight 1, 10,000 simple permutations then multilevel splitting, one fixed seed per contrast and source.
- **Over-representation:** hypergeometric upper tail on the padj < 0.05 lists (up, down, both).
- **miRNA targets:** z of the real overlap against the 100 control overlaps, one-sided upper normal p. Global statistic: number of sets with z ≥ 2, against the same count in each control network (each control's z computed against the other 99).
- **MeDIP:** over-representation on the `listed` genes per contrast and element.
- **Benjamini–Hochberg** within contrast × data type × source × tested direction. Two-sided tests (CAMERA, GSEA) are one family per contrast and source; each MeDIP element is its own data type.

## Outputs (`results/`)

| File | Content |
|---|---|
| `network_test.tsv`, `network_test_controls.tsv` | The gate, one row per contrast; the 100 control values per contrast |
| `network_test_thresholded.tsv`, `network_test_thresholded_controls.tsv` | Secondary test, per contrast and miRNA direction; its control values |
| `rna_camera.tsv.gz` | **Primary RNA enrichment.** `statistic` = CAMERA t, `direction` = its sign |
| `rna_camera_estimated_cor.tsv.gz` | Sensitivity; `inter_gene_cor` is the estimate before negatives are set to 0 |
| `rna_gsea.tsv.gz`, `rna_ora.tsv.gz` | Comparison methods. `statistic` = NES; fold enrichment |
| `rna_method_comparison.tsv` | Per contrast, source and pair of methods: significant in each and in both, Jaccard, Spearman of the statistics (over-representation signed by the smaller of its up and down p, see below) |
| `mirna_target_enrichment.tsv.gz` | Per set: overlap, control mean and sd, z (`statistic`), p, padj, `gate_passed` (0 everywhere) |
| `mirna_target_global.tsv`, `mirna_target_global_controls.tsv.gz` | Global statistic, real and per control network |
| `medip_ora_exploratory.tsv.gz` | `status` = `exploratory`; not interpreted |
| `enrichment_summary.tsv` | Sets tested and at BH < 0.05 per contrast × data type × source × method × direction. `status`: `primary` (CAMERA), `sensitivity` (estimated correlation), `comparison` (GSEA, over-representation), `gate_failed` (miRNA targets where the network test failed, here all of them; `confirmatory` where it passes), `exploratory` (MeDIP) |
| `gene_sets.tsv.gz`, `gene_set_sources.tsv` | Every set with its member genes, before background restriction and size bounds; totals per source |
| `inputs.tsv` | Annotation tag, input paths with md5 and sha256, GO release, versions, seed, residual degrees of freedom |

Column names: `tested_direction` is the test that was made, `direction` the sign of the result (NA if the statistic is 0 or missing; does not occur).

Over-representation in `rna_method_comparison.tsv` (`ora_up_or_down`): a set counts as significant if its up or its down test is, and the smaller of the two raw p-values gives its sign (up on a tie). A set can be enriched in both lists, and the comparison then shows only one of the two directions. At adjusted p < 0.05 there are three such sets: `GO:0016491` and `GO:0043436` in DvD, and COG `A` in MVvMM. `GO:0016491` is the only set in the whole table whose sign disagrees between two methods that both call it (DvD, GO, GSEA against over-representation: 142 sets significant in both, 141 in the same direction).

## Run record

- 2026-12-22: `bash 12_functional_enrichment/run.sh`, run twice (226 s and 223 s). The second run followed a change to how z is printed in three small tables; every other file, GSEA included, was byte-identical.
- 2026-12-22, after the first audit: run again with the audit fixes (220 s). Every statistic, p-value, set and count of significant sets is unchanged. What changed: `status` labels in `enrichment_summary.tsv`, names of the retired KEGG maps, the split of dropped GO ids into obsolete and unknown, and two new rows in `inputs.tsv`.
- Part A was also recomputed separately with plain pandas and scipy for the real network and control network 7: same values in all five contrasts.

## Results

### Network signal test

28,958 genes (26,114 with an edge), 573 miRNAs. Expected sign: negative.

| Contrast | Spearman | control mean (sd) | z | empirical p | Holm p | gate |
|---|---|---|---|---|---|---|
| SvC | 0.0063 | 0.0096 (0.0070) | −0.47 | 0.317 | 1 | fail |
| OvO | −0.0201 | −0.0112 (0.0069) | −1.29 | 0.099 | 0.495 | fail |
| DvD | −0.0092 | −0.0144 (0.0058) | 0.90 | 0.832 | 1 | fail |
| VMvVV | 0.0053 | −0.0014 (0.0056) | 1.18 | 0.871 | 1 | fail |
| MVvMM | −0.0187 | −0.0205 (0.0064) | 0.29 | 0.634 | 1 | fail |

Secondary test: no direction in any contrast reaches p < 0.05 (smallest 0.119, OvO down). SvC has no significant miRNA, so it has no secondary test and no miRNA-target tables.

### RNA-seq, sets at BH < 0.05

Sets tested per contrast: GO 10,376, KEGG 346, COG 21, Pfam 1,521. CAMERA is the primary test; the last column is up / down / both.

| Contrast | Source | CAMERA | GSEA | CAMERA and GSEA | estimated correlation | over-representation |
|---|---|---|---|---|---|---|
| SvC | GO | 36 (32 up, 4 down) | 383 | 33 | 0 | 0 / 0 / 0 |
| SvC | KEGG | 12 (11 up, 1 down) | 37 | 12 | 0 | 0 / 0 / 0 |
| SvC | COG | 1 (1 up, 0 down) | 7 | 1 | 0 | 0 / 0 / 0 |
| SvC | Pfam | 7 (6 up, 1 down) | 6 | 2 | 0 | 0 / 0 / 0 |
| OvO | GO | 478 (332 up, 146 down) | 2040 | 471 | 0 | 0 / 10 / 7 |
| OvO | KEGG | 36 (15 up, 21 down) | 82 | 35 | 0 | 0 / 13 / 14 |
| OvO | COG | 4 (2 up, 2 down) | 11 | 4 | 0 | 0 / 1 / 1 |
| OvO | Pfam | 32 (20 up, 12 down) | 79 | 22 | 0 | 0 / 1 / 2 |
| DvD | GO | 48 (40 up, 8 down) | 403 | 41 | 0 | 148 / 57 / 78 |
| DvD | KEGG | 5 (2 up, 3 down) | 52 | 5 | 0 | 7 / 29 / 12 |
| DvD | COG | 0 (0 up, 0 down) | 4 | 0 | 0 | 3 / 1 / 4 |
| DvD | Pfam | 32 (22 up, 10 down) | 42 | 19 | 0 | 13 / 9 / 8 |
| VMvVV | GO | 41 (17 up, 24 down) | 360 | 38 | 0 | 33 / 30 / 42 |
| VMvVV | KEGG | 13 (11 up, 2 down) | 36 | 12 | 0 | 5 / 4 / 1 |
| VMvVV | COG | 1 (1 up, 0 down) | 5 | 1 | 0 | 1 / 1 / 4 |
| VMvVV | Pfam | 36 (13 up, 23 down) | 31 | 21 | 1 | 2 / 7 / 4 |
| MVvMM | GO | 84 (78 up, 6 down) | 429 | 75 | 0 | 142 / 7 / 118 |
| MVvMM | KEGG | 9 (4 up, 5 down) | 63 | 9 | 0 | 4 / 6 / 6 |
| MVvMM | COG | 1 (1 up, 0 down) | 2 | 1 | 0 | 2 / 1 / 1 |
| MVvMM | Pfam | 23 (14 up, 9 down) | 32 | 11 | 0 | 3 / 0 / 6 |

- CAMERA and GSEA rank the sets alike (Spearman 0.85–0.99), but GSEA calls 4,104 sets against 899 (most of the difference is in GO), as expected of a test that ignores inter-gene correlation. Every set significant in both has the same direction in both.
- **The primary result depends on the fixed correlation of 0.01.** The estimated correlation is above 0.01 for 73% of set tests (median: GO 0.026, KEGG 0.025, Pfam 0.053), and with it one of the 899 primary calls remains (one Pfam family, VMvVV). Much of that loss is the 8 residual degrees of freedom, with which thousands of tests can hardly be passed. A check made after seeing this, not pre-registered: reading the same t statistics against G − 2 degrees of freedom, as `cameraPR` does, leaves 46 sets, 45 of them primary calls. The estimates themselves are noisy with 8 degrees of freedom.

### miRNA targets (gate failed, not interpreted)

Some tables have many sets at BH < 0.05: MVvMM, targets of down miRNAs, 2,984 GO sets; VMvVV, targets of up miRNAs, 130. These are not findings. Those miRNAs have more targets overall than their controls (MVvMM down: 4,816 against 3,286 in the COG background), which raises the overlap with nearly every set, and the control networks are over-dispersed: a single control network has up to 3,471 GO sets beyond z = 2 in that MVvMM down block, and up to 4,060 over all blocks (MVvMM, targets of up miRNAs).

### MeDIP (exploratory, not interpreted)

No set at BH < 0.05 in any contrast, element, source or direction (smallest adjusted p 0.20).

## Deviations from the pre-registered design

None in the statistic, gate, null, size bounds or multiple-testing scheme. Where the text left a choice, it was made before any result was computed:

1. Two-sided tests form one BH family per contrast and source; the observed sign does not split them.
2. "Tested" = p-value not NA. MeDIP has no p-values; there a gene is tested for an element if the stage 11 table has a `baseMean` for it, that is, if its mean normalised count passed stage 11's threshold of 10.
3. The miRNA-target background also requires a scanned 3′UTR, as in part A. This changes set sizes, not overlaps.
4. The fixed z of the global statistic is 2.
5. The estimated-correlation sensitivity follows `limma::camera` (8 degrees of freedom), not `cameraPR` (G − 2).
6. The GO ontology is propagated by `is_a` and `part_of`; GO is one source, not three.
7. MeDIP is run per element, each its own BH family.
8. A miRNA-target set whose 100 control overlaps are all equal (sd 0) has no z: its z, p and adjusted p are NA and it is not counted in the BH family (one set: Pfam `GUCT`, OvO, targets of down miRNAs).

The overlap z is used as pre-registered. It does not correct for the total number of targets (see above).

## Local environments (2026-12-22)

Stages 11 and 12 run on the local machine; the EC2 box is no longer needed for them. With micromamba 2.10.0 at `~/bin/micromamba` and `MAMBA_ROOT_PREFIX=~/mamba` (the defaults of `00_setup/lib.sh`):

```bash
micromamba create -y -n r -f 00_setup/envs/lock/r.lock.yml                  # R 4.4, DESeq2 1.46.0: the box's exact stage 11 environment
micromamba create -y -n enrich_r -f 12_functional_enrichment/env_enrich_r.yml   # R 4.4.3, DESeq2 1.46.0, limma 3.62.1, fgsea 1.32.2 (stage 12 only)
micromamba create -y -n analysis -f 12_functional_enrichment/env_analysis.yml   # Python 3.12.16, numpy 2.5.5, pandas 3.1.2, scipy 1.18.1, matplotlib 3.11.2, statsmodels 0.15.0
touch ~/mamba/envs/{r,analysis,enrich_r}/.ready
```

Check run on 2026-12-22: `ENV_PY=analysis bash 11_contrasts/run.sh` on the local machine reproduced the committed stage 11 results. The miRNA and MeDIP tables and every summary table were byte-identical. The RNA tables had the same hits in every contrast and differed only in floating-point noise (largest relative difference 2 × 10⁻⁵ in a p-value, below 10⁻⁶ in log2 fold change). The committed tables remain the ones produced on the box.
