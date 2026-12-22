# 09_methylome_models

RENOO rebuild (`renoo2.py`): spatial methylome models over gene models.

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). **Status: run on the final annotation (2026-12-21; re-run 2026-12-22 on the final annotation with the rescued provisional genes; see Run record). Audit status is in `CODE_AUDIT.md`.**

## How to run

```bash
THREADS=48 bash 09_methylome_models/run.sh          # env: annot (python, numpy, pandas, matplotlib, pybigwig, pysam)
python 09_methylome_models/tests/test_renoo2.py /tmp/renoo2_test   # synthetic tests (~10 s)
```

Inputs: `$GRAC_WORK/08/bw/{library}.cpm.bw` (primary, duplicates excluded) and `$GRAC_WORK/08/bw_dupkept/{library}.cpm.bw` (sensitivity variant, duplicates kept) for every MeDIP library in the sample sheet (4 IP + input), each with its `.ext` sidecar; `$ANNOT/features/*.bed`, `$GRAC_DATA/genome/genome.fa`, `04_RNAseq_counts_isoforms/results/rna_counts.tsv` (expression deciles are skipped if it is missing; the run stops if stage 04's `annotation_tag.txt` is not the current annotation tag, `NO_DECILES=1` runs without the decile model). Extra model options go through `RENOO_ARGS`.

**Variants** (`VARIANTS`, default `primary dupkept`): `primary` writes to `results/`, `dupkept` (from `bw_dupkept`, requested because 63-71% of IP reads are flagged duplicates) writes the same profiles, models and figures with identical file names under `results/dupkept/`. CpG is genome-only and is computed once in `results/`.

**Stale-output guards**: profiles are recomputed when `profile_inputs.txt` (variant, annotation tag, md5 of the feature BEDs, and each bigWig's `.ext` content, size and mtime) differs from the current inputs, when any profile file is missing, or with `FORCE=1`; CpG likewise with `cpg_inputs.txt` (tag, feature md5, genome size/mtime). Model and figure directories are written to `.tmp` and swapped in, so no output of an earlier run survives. `models` stops if libraries' profile tables cover different gene sets, if `rna_counts.tsv` lacks any RNA library of the sheet, or if fewer than 90% of genes have an expression value (counts from another annotation).

## What it does

**`profile`** — per library and gene: 9 template features (promoter, 5'UTR, CDS 1, intron 1, CDS 2, intron 2, CDS 3, 3'UTR, 3' flank) × 20 proportional bins, read 5'→3' (minus-strand genes reversed). Signal is the CPM bigWig of fragment-extended reads at base resolution, so a read counts wherever it falls, including promoters and flanks that no read on the gene body reaches. Multi-piece UTRs are concatenated in transcription order before binning. Bin edges are `np.linspace(0, L, 21)`. A bin that cuts through a base takes the fractional share of it, which handles the 1.7 bp bins of the legacy 34 bp promoter exactly. Features shorter than 20 bp are NaN (34 bp promoter: under 1 bp). Missing features are NaN, and the gene is kept.
- `profile_{lib}.depth.tsv.gz`: mean CPM in the bin. `profile_{lib}.occurrence.tsv.gz`: 1 if any base in the bin has signal. Both are gene × 180 with the 1 kb promoter.
- `profile_{lib}.promoter34.{depth,occurrence}.tsv.gz`: the same 20 promoter columns for the 34 bp legacy window.
- `profile_{lib}.feature_stats.tsv.gz`: whole-feature mean depth and breadth, used for ranking.
- `profile_{lib}.intron3p.tsv`: per-base occurrence counts over the 3'-terminal 200 bp of introns longer than 200 bp. Only intron 1 and intron 2 are used, because the feature BEDs carry only those.

**`cpg`** — CpG observed/expected per gene × bin from the genome, on the same binning (`cpg_oe.tsv.gz`). It is a covariate only; no coupling vector is applied.

**`models`** (`results/models/`; `results/models_promoter34/` with the legacy promoter)
- `occurrence_profile_*`, `mean_depth_profile_*` (Fig 3b): the fraction of represented genes with signal per bin, and the mean depth per bin. Written per library and per group (`_ncbi`: groups from the sheet's `group` column, the NCBI labels).
- `odds_ratios_ncbi.tsv` (Supp S12): pooled odds of a non-zero bin per group, `(nz+0.5)/(z+0.5)`, as in `R3_revision/occurrence_sensitivity.py`. Contrasts in Table 1 orientation (A over B): SvC (VM,MV / VV,MM), OvO (VV,VM / MV,MM), DvD (VV,MV / VM,MM). The interaction is log2[(VV/VM)/(MV/MM)]. Bins with no signal in any library are NA.
- `intron3p_occurrence_ncbi.tsv` (Supp S10).
- **Labels (2026-12-21).** The VM/MV label item is closed by the PI: the genotype check (`08_MeDIP_mapping/results/genotype_check_library_match.png`) matched each MeDIP library to the RNA-seq library of the same file stem, so the NCBI labels are correct and are the only ones used. The second labelling run until then (`_thesis`, sheet column `medip_group_per_thesis`, VM and MV swapped) was removed: the column is no longer read, and `run.sh` deletes any `*_thesis*` table or figure left in `results/` or `results/dupkept/` (whatever `VARIANTS` is). The `_ncbi` suffix is kept so the surviving files keep their names and bytes.
- `expr_decile_{depth,prob,n,meanexpr}_{rankaligned,bygene}.tsv` (Fig 3a): `rankaligned` reproduces `Meth_profile/meth_exp_profile.R` step by step (see the comments in `decile_model`). Each library's per-feature table is sorted by that library's own whole-feature rank and summed across libraries by row position, which is intentional. Expression is then attached through the first library's gene IDs, the rows are sorted by expression, and floor(n/10) rows go into each decile. `bygene` is the plain per-gene sum, kept for comparison. The settings used are in `expr_decile_settings.txt`.
- `cpg_oe_profile.tsv`: CpG o/e per bin pooled over genes as a ratio of sums, `sum(N_CpG) × sum(bin length) / (sum(N_C) × sum(N_G))` (from `cpg_bin_sums.tsv`, written by `cpg`), plus the per-gene median and the sums. A mean of per-gene ratios is not used: on short bins (1.7 bp promoter34 bins, short UTRs) most CpG-free bins have N_C × N_G = 0, are undefined and drop out, which inflated the mean (1.6 instead of 1.0 on random sequence in the tests).
- `library_depth_summary.tsv` (per library; low-depth QC): fraction of genes with any signal in the gene-body features (5'UTR to 3'UTR), mean number of non-zero gene-body bins per gene, mean non-zero bins of 180, overall occurrence rate. In `results/models/` it holds both variants.
- **IP over Input** (`*_over_input.tsv`; added 2026-12-21 at the PI's request, alongside the raw outputs, which are unchanged). Both variants (`results/`, `results/dupkept/`) and both promoter windows. Skipped with a log note if the sample sheet has no Input library.
  - Why aggregate only: the input has about 3.5 M usable reads (about 6 reads/kb), so a per-gene, per-bin ratio is mostly zeros and noise. The ratio is taken only after the same aggregation that the raw model uses: `log2((IP + f·IP_global) / (Input + f·Input_global))` on the CPM-depth tracks, where `X_global` is that track's mean depth over all genes × 180 bins and `f = 0.05` (`--input-pseudo-frac`). Giving each track a pseudocount that is the same fraction of its own global mean means IP = k × Input gives exactly log2 k in every cell. It also shrinks a cell with little signal towards the global IP/Input ratio, not towards 0.
  - `mean_depth_profile_by_library_over_input.tsv` (one column per IP library) and `mean_depth_profile_ncbi_over_input.tsv` (one column per group; the group signal is the mean of its libraries' mean depths, as in `mean_depth_profile_*`).
  - `expr_decile_over_input_{rankaligned,bygene}.tsv` (long format: decile × 180 bins). The IP signal is the mean of the 4 IP libraries' **unscaled** CPM depth, without the `max/total` rescaling of the raw decile model. The Input is aggregated over exactly the same decile rows: by gene in `bygene`, and in `rankaligned` it is ordered by its own whole-feature rank like any other library. Only `bygene` has a plain gene-level reading.
  - Every row reports its Input support: `input_mean_depth`, `input_nonzero_genebins` (number of gene × bin units in the cell with any Input coverage, a proxy for the number of independent Input fragments), `input_n_genes` or `n_genes`. `input_thin = 1` flags cells with fewer than 25 non-zero Input gene-bins (`--min-input-support`). Poisson relative SE ≈ 1/√25 = 20%, about ±0.3 log2. Thin cells are still reported, but flagged, and the figures mark them with `x`. `over_input_settings.txt` records `f`, the threshold and each track's global mean. On the final annotation (primary, 1 kb promoter, `results/models/`), no cell is thin: the minimum support is 11,487 gene-bins in the profiles and 942 in the decile cells (1,068 in `bygene`). On the provisional annotation it was 11,759 and 1,068.
  - **Caveat:** there is one Input library, shared by all four groups. In any between-group comparison it cancels exactly: log2(A/Input) − log2(B/Input) = log2(A/B), up to the pseudocount. This variant therefore corrects the **shape** of the model (copy number, mappability and fragmentation bias along the gene template, e.g. a raw dip that is only an Input dip). It adds nothing to group differences, which stay with the raw models and the odds ratios. Figures: `mean_depth_over_input_ncbi.pdf` (with the Input depth below) and `expr_deciles_{rankaligned,bygene}_over_input.pdf`.
- `variant_comparison.tsv` (`results/models/` only, from `renoo2.py compare`): per library and feature (and `all` = 180 bins), Pearson r between the primary and dupkept mean-depth profiles and between their occurrence profiles over the bins, and the occurrence rate in each.

Model options (defaults first):

| Option | Values | Notes |
|---|---|---|
| `--rank-metric` | `mean_depth`, `breadth_x_depth` | RENOO ranked by breadth × depth; plan decision 6 uses mean depth |
| `--anchor-order` | `6M,6F,10M,10F` | Original `samps` order, by file stem so it is unaffected by the VM/MV question. The first library supplies the gene IDs that expression attaches to. |
| `--prob-source` | `occurrence`, `depth_cap` | Lower Fig 3a panel: `pmin(sum,1)`. The original bins were in read units, so this was close to "any library has signal". On CPM depth the cap is meaningless, so the default uses summed occurrence. |
| `--no-rescale` | off | Off keeps the original per-sample `max(total)/total` rescaling. |
| `--expr-norm` | `mor`, `cpm` | Mean normalised expression over the 12 RNA libraries; the original used 14 |

**`plot`** writes PDFs for each model to `results/figures/` and `results/figures/promoter34/`.

## Tests

`tests/test_renoo2.py` checks the following on synthetic data:
- Exact bin placement for signal upstream of a plus-strand gene only, which lands in promoter bin 3.
- A minus-strand 3' flank (flank3 bin 20), a minus-strand intron 3' end (intron2 bin 20 and intron-tail positions 181–200), a spliced minus-strand 3'UTR and a minus-strand promoter.
- The fractional 34 bp promoter bins, NaN for short or missing features, and a scaffold absent from the bigWig.
- An end-to-end run on 400 random genes, with these invariants: rank-aligned equals by-gene when all libraries are identical; the odds ratios match a recomputation from the counts; and (until the thesis labelling was removed) under the VM/MV swap SvC was unchanged while OvO and DvD exchanged; now no `thesis` table or figure is written (9 figures per run).

- CpG o/e pooled as a ratio of sums stays at 1.0 on uniform random sequence in every bin set, including the 1.7 bp promoter34 bins (old per-gene mean: 1.6); bin lengths in `cpg_bin_sums.tsv` are exact.
- `models` refuses RNA counts whose gene IDs come from another annotation; `library_depth_summary.tsv` is written.
- IP over Input (part 4): with IP = k × Input everywhere (k = 2, 3, 4, 6 per group) and the Input depleted 10-fold over every intron 1, the raw profiles dip over intron 1, but every over-Input table is flat at log2 k: per library, per group (`ncbi`), and both decile modes at log2(mean k). The thin flag follows `--min-input-support`. A sheet without Input skips the variant with a note and still writes the raw outputs.
- Existing outputs unchanged: the pre-change `renoo2.py` and the new one were run (`models` + `plot`, `SOURCE_DATE_EPOCH` fixed) on the part-2 fixtures (1 kb and 34 bp promoters), on the part-4 fixtures, and on the real primary profiles (both promoters). All 31 pre-existing files per run, TSVs and PDFs, are byte-identical (`cmp`). Only the 10 over-Input files are new.
- `run.sh` end to end (part 3): both variants with identical file names, `variant_comparison.tsv` and the two-variant depth summary; the dupkept models equal a direct run on the dupkept bigWigs; unchanged inputs reuse profiles, a bigWig remade with another extension (`.ext`) forces recomputation of that variant; RNA counts with another `annotation_tag.txt` stop the run.

- Thesis labelling removed (2026-12-21): part 3 plants stale `_thesis` tables and figures in both variants, re-runs `run.sh` with `VARIANTS=primary`, and checks all are deleted. The pre-change and new `renoo2.py` (`models` + `plot`, `SOURCE_DATE_EPOCH` fixed) give byte-identical outputs on the part-2 fixtures (both promoters, 32 files each), the part-4 fixtures (17) and the real primary profiles (both promoters, 32 each), once the old run's `_thesis` files are set aside. The new `models` TSVs on the real primary profiles (provisional annotation, as committed at the time) equal the committed `results/models{,_promoter34}/` byte for byte (`library_depth_summary.tsv`: its primary rows; the committed one also holds dupkept). Committed PDFs differ only because they were made on the box (another matplotlib). The dupkept profiles are not held locally.

Result: all pass (2026-12-21, after the audit fixes; again after the IP-over-Input addition, 20 s; again after the thesis labelling was removed, 21 s, pandas 3.1.2, matplotlib 3.11.2). 10k genes × 5 libraries take about 12 s on 4 cores, most of it writing tables.

## Run record

- 2026-12-21: run on the provisional annotation (24,817 genes), both variants.
- 2026-12-21: re-run on the final annotation (`final`, 27,176 genes) with `run_downstream.sh` from the repo root (`THREADS=16`, default `VARIANTS=primary dupkept`, default model options). Python 3.12.16, numpy 2.5.5, pandas 3.1.2, matplotlib 3.11.2, pyBigWig 0.3.30, pysam 0.24.1 (`results/versions.txt`). `results/annotation_tag.txt` = `final`.
- 2026-12-22: re-run on the final annotation with the 3,253 rescued provisional genes (30,429 genes; stage 02 README) with `run_downstream.sh` (`T09=32`), same variants and options; `results/annotation_tag.txt` = `final`. The profiles were recomputed (the input stamp holds the md5 of the feature BEDs, which changed).
