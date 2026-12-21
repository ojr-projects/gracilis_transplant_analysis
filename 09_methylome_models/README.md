# 09_methylome_models

RENOO rebuild (`renoo2.py`): spatial methylome models over gene models.

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). **Status: scripts written and tested on synthetic data, not yet run on real data.**

## How to run

```bash
THREADS=48 bash 09_methylome_models/run.sh          # env: annot (python, numpy, pandas, matplotlib, pybigwig, pysam)
python 09_methylome_models/tests/test_renoo2.py /tmp/renoo2_test   # synthetic tests (~10 s)
```

Inputs: `$GRAC_WORK/08/bw/{library}.cpm.bw` for every MeDIP library in the sample sheet (4 IP + input), `$ANNOT/features/*.bed`, `$GRAC_DATA/genome/genome.fa`, `04_RNAseq_counts_isoforms/results/rna_counts.tsv` (expression deciles are skipped if it is missing). Profiles are recomputed when the annotation tag (`$ANNOT` symlink target) changes or with `FORCE=1`. Extra model options go through `RENOO_ARGS`.

## What it does

**`profile`** — per library and gene: 9 template features (promoter, 5'UTR, CDS 1, intron 1, CDS 2, intron 2, CDS 3, 3'UTR, 3' flank) × 20 proportional bins, read 5'→3' (minus-strand genes reversed). Signal is the CPM bigWig of fragment-extended reads at base resolution, so a read counts wherever it falls, including promoters and flanks that no read on the gene body reaches. Multi-piece UTRs are concatenated in transcription order before binning. Bin edges are `np.linspace(0, L, 21)`. A bin that cuts through a base takes the fractional share of it, which handles the 1.7 bp bins of the legacy 34 bp promoter exactly. Features shorter than 20 bp are NaN (34 bp promoter: under 1 bp). Missing features are NaN, and the gene is kept.
- `profile_{lib}.depth.tsv.gz`: mean CPM in the bin. `profile_{lib}.occurrence.tsv.gz`: 1 if any base in the bin has signal. Both are gene × 180 with the 1 kb promoter.
- `profile_{lib}.promoter34.{depth,occurrence}.tsv.gz`: the same 20 promoter columns for the 34 bp legacy window.
- `profile_{lib}.feature_stats.tsv.gz`: whole-feature mean depth and breadth, used for ranking.
- `profile_{lib}.intron3p.tsv`: per-base occurrence counts over the 3'-terminal 200 bp of introns longer than 200 bp. Only intron 1 and intron 2 are used, because the feature BEDs carry only those.

**`cpg`** — CpG observed/expected per gene × bin from the genome, on the same binning (`cpg_oe.tsv.gz`). It is a covariate only; no coupling vector is applied.

**`models`** (`results/models/`; `results/models_promoter34/` with the legacy promoter)
- `occurrence_profile_*`, `mean_depth_profile_*` (Fig 3b): the fraction of represented genes with signal per bin, and the mean depth per bin. Written per library and per group under both labellings (`_ncbi`, `_thesis`).
- `odds_ratios_{ncbi,thesis}.tsv` (Supp S12): pooled odds of a non-zero bin per group, `(nz+0.5)/(z+0.5)`, as in `R3_revision/occurrence_sensitivity.py`. Contrasts in Table 1 orientation (A over B): SvC (VM,MV / VV,MM), OvO (VV,VM / MV,MM), DvD (VV,MV / VM,MM). The interaction is log2[(VV/VM)/(MV/MM)]. Bins with no signal in any library are NA.
- `intron3p_occurrence_{ncbi,thesis}.tsv` (Supp S10).
- `expr_decile_{depth,prob,n,meanexpr}_{rankaligned,bygene}.tsv` (Fig 3a): `rankaligned` reproduces `Meth_profile/meth_exp_profile.R` step by step (see the comments in `decile_model`). Each library's per-feature table is sorted by that library's own whole-feature rank and summed across libraries by row position, which is intentional. Expression is then attached through the first library's gene IDs, the rows are sorted by expression, and floor(n/10) rows go into each decile. `bygene` is the plain per-gene sum, kept for comparison. The settings used are in `expr_decile_settings.txt`.
- `cpg_oe_profile.tsv`.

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
- An end-to-end run on 400 random genes, with these invariants: rank-aligned equals by-gene when all libraries are identical; the odds ratios match a recomputation from the counts; and under the VM/MV swap SvC is unchanged while OvO and DvD exchange.

Result: all pass. 10k genes × 5 libraries take about 12 s on 4 cores, most of it writing tables.
