# 03_functional_annotation

Functional annotation of the final proteome with a **local eggNOG-mapper run on the box**. Nothing before stage 12 depends on it.

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). **Status: run on the final annotation (2026-12-21); re-run 2026-12-22 on the final annotation with the rescued provisional genes.**

Until 2026-12-21 this stage was a manual submission to the eggNOG-mapper web server. It now runs on the box with the same settings, so it does not wait on anyone. The web-server instructions are kept at the end of this file for reference.

## How to run (on the box)

```bash
bash 03_functional_annotation/setup.sh      # once: env + reference databases (about 50 GB)
THREADS=32 bash 03_functional_annotation/run.sh
```

Both scripts source `00_setup/lib.sh` (`mrun`, `log`, `die`).

## Scripts

| Script | What it does |
|---|---|
| `setup.sh` | Creates the micromamba env `eggnog2` (`eggnog-mapper=2.1` from bioconda, `python=3.10`) and writes `env_eggnog.yml`. Downloads the eggNOG 5.0.2 reference data (`eggnog.db`, `eggnog_proteins.dmnd`, `eggnog.taxa.db`) with `wget` from `http://eggnog5.embl.de/download/emapperdb-5.0.2` into `$GRAC_WORK/03/eggnog5_data` and checks the three files exist before marking the download complete (`.download_ok`). The host written into the 2.1 `download_eggnog_data.py` (`eggnogdb.embl.de`) no longer answers, so the files are fetched directly. Prints `emapper.py --version`. |
| `run.sh` | Runs `emapper.py` on `$ANNOT/proteins.faa`, copies the gzipped outputs to `results/`, checks them and writes `results/run_metadata.tsv`. |

**Python is pinned to 3.10** because eggnog-mapper imports `distutils`, which newer Pythons lack.

## Input

`$ANNOT/proteins.faa`: one protein per gene (the representative transcript). The header's first word is the `gene_id`, so the output keys straight onto `gene_info.tsv` and the count tables.

`run.sh` stops unless `$ANNOT` resolves to `final` (`ALLOW_PROVISIONAL=1` overrides; the output prefix is then `AgraP`). It also stops if the database, the DIAMOND file, the `.download_ok` marker or the env is missing.

## Settings

The command is:

```bash
emapper.py -i $ANNOT/proteins.faa --itype proteins -m diamond --data_dir $GRAC_WORK/03/eggnog5_data \
  --cpu $THREADS -o AgraG --output_dir $GRAC_WORK/03/final --temp_dir $GRAC_WORK/03/final/tmp --override
```

Everything else is at the eggNOG-mapper defaults, which are the web-server defaults:

- Search: DIAMOND, default e-value, bit score, identity and coverage thresholds.
- Taxonomic scope: auto-adjusted per query.
- Orthology: annotation transferred from all orthologs.
- Gene Ontology: non-electronic terms only.

`THREADS` defaults to 32.

## Versions

- eggNOG-mapper 2.1.15 with the eggNOG 5.0.2 database (the web server's release line), DIAMOND 2.0.15.
- Python 3.10. The full env is exported to `env_eggnog.yml` by `setup.sh`.
- `run_metadata.tsv` records the `## emapper-…` header line and `emapper.py --version` output of the actual run.

## Checks in `run.sh`

- Every annotated `query` must be a `gene_id` in the submitted `proteins.faa`.
- No `gene_id` may have more than one annotation row.

## Outputs

Full output stays on the box in `$GRAC_WORK/03/<tag>/` (`emapper.log` there too). Committed to `results/`:

| File | Content |
|---|---|
| `results/AgraG.emapper.annotations.gz` | eggNOG-mapper annotation table, gzipped. The file stage 12 uses. |
| `results/AgraG.emapper.seed_orthologs.gz` | seed ortholog hits, gzipped |
| `results/run_metadata.tsv` | date (UTC), annotation tag, md5 of `proteins.faa`, emapper version line, `--version` output, command, genes submitted and annotated, genes with GO, KEGG KO, COG category, PFAM and a description |

Stage 12 reads `results/AgraG.emapper.annotations.gz` (now gzipped). It takes GO terms, KEGG and COG categories per `gene_id` from the `query` column. If stage 02 is re-run and the gene IDs change, re-run this stage; check `proteins_md5` in `run_metadata.tsv` against the current `proteins.faa`.

## Run record

- 2026-12-21: first attempt with the unpinned bioconda package, which is eggNOG-mapper 3.0.0-beta6 with its own 3.0 data release. Not used: its output has no `Description` column, puts COG ids in `COG_category` for 4,509 genes and `S` (function unknown) for 16,638 of 22,580 annotated genes, and marks GO terms low confidence for 16,725 of 17,678 genes. Its output is kept on the box in `$GRAC_WORK/03/final_emapper3beta/` and is not committed.
- 2026-12-21: `setup.sh` steps run on the box for eggNOG-mapper 2.1.15 and eggNOG 5.0.2 (Python 3.10), then `THREADS=80 bash 03_functional_annotation/run.sh` on the final annotation (27,176 proteins). The run took 4 minutes.
- 2026-12-22: `THREADS=40 bash 03_functional_annotation/run.sh` on the final annotation with the 3,253 rescued provisional genes (30,429 proteins; stage 02 README), whole proteome, run beside the downstream stages. The run took 8 minutes. The 2026-12-21 output directory was moved aside to `$GRAC_WORK/03/final_braker_only` on the box. The numbers below are from this run.

## Results (final annotation, `results/run_metadata.tsv`)

| Item | Genes |
|---|---|
| Submitted | 30,429 |
| Annotated (any eggNOG hit) | 24,523 (80.6%) |
| With a description | 23,610 |
| With a COG category | 23,610 (5,726 of them `S`, function unknown) |
| With GO terms | 17,418 (57.2%) |
| With a KEGG orthologue | 16,984 (55.8%) |
| With a Pfam domain | 23,196 |

Proteins md5 `ff712bc8035bea05458a6f5cfe5b4fe8`. On the BRAKER-only final annotation (2026-12-21, proteins md5 `de4dd0e62496275630861d113c882b78`): 27,176 submitted, 22,106 annotated, 15,683 with GO terms, 15,244 with a KEGG orthologue. If stage 02 is re-run and `proteins.faa` changes, re-run this stage.

## Earlier route: eggNOG-mapper web server (not used)

Kept for reference. These were the instructions for a manual submission before the local run replaced it.

1. Fetch `$ANNOT/proteins.faa` from the box (`work/02/annotation/final/proteins.faa`) and check its sequence count against the gene count in `02_gene_calling/results/annotation_summary.tsv`.
2. Open http://eggnog-mapper.embl.de and fill in the form:
   - **Data kind:** Proteins.
   - **Input file:** the proteome. If the server rejects the file size or sequence count, split it with `seqkit split2 -p 2` and submit each part as its own job.
   - **Email:** required. The job does not start until the confirmation link in the email is clicked.
   - **Annotation options:** taxonomic scope `Auto adjust per query` (default); transfer annotation from any ortholog (default); non-electronic GO terms only (default); PFAM refinement default.
   - **Search options:** DIAMOND (default); e-value, bit score, % identity, query and subject coverage at the defaults.
3. Download `out.emapper.annotations` (required) and `out.emapper.seed_orthologs` (optional). If the proteome was split, concatenate the parts and keep the `#` header lines of the first part only.
