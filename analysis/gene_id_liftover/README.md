# analysis/gene_id_liftover

Lift-over of the old MAKER gene ids (`Gene_N`) to the final `AgraG` ids. Not an audited pipeline stage.

Both annotations are on the same GenBank assembly, so genes are matched by position: each MAKER gene gets the same-strand new gene that shares the most coding bases with it (ties: more shared exon bases, then the lower AgraG id), or `NA` if it shares none. Several MAKER genes can get the same AgraG id. The script prints the counts.

```bash
micromamba run -n analysis python analysis/gene_id_liftover/analysis_scripts/maker_to_agra.py [maker.gtf] [new genes.gtf]
```

- Reads the old MAKER GTF (in the prior-work directory, outside the repo) and `handoff/genome/genes.gtf`.
- Writes `outputs_raw/maker_to_AgraG.tsv` (`maker_gene_id`, `AgraG_gene_id`; one row per MAKER gene). It is kept untracked on purpose, see `.gitignore`.
- Draws nothing, so `plotting_scripts/` and `plots_and_tables/` are empty.
