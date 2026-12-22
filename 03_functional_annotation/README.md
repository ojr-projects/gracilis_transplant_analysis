# 03_functional_annotation

Functional annotation of the final proteome with a **local eggNOG-mapper run on the box**. Nothing before stage 12 depends on it.

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). **Status: run on the final annotation (2026-12-21); re-run 2026-12-22 on the final annotation with the rescued provisional genes; re-run again after the response to the first code audit (identical annotation). Code audit: response logged, awaiting confirmation.**

Until 2026-12-21 this stage was a manual submission to the eggNOG-mapper web server. It now runs on the box with the same database release and annotation settings, so it does not wait on anyone; the search thresholds are the command-line defaults, not the web form's (see Settings). The web-server instructions are kept at the end of this file for reference.

## How to run (on the box)

```bash
bash 03_functional_annotation/setup.sh      # once: env + reference databases (about 50 GB) + md5 check
THREADS=32 bash 03_functional_annotation/run.sh
bash 03_functional_annotation/tests/test_run.sh   # checks run.sh's validation and publishing (stub emapper, anywhere)
```

Both scripts source `00_setup/lib.sh` (`mrun`, `log`, `die`).

## Scripts

| Script | What it does |
|---|---|
| `setup.sh` | Creates the micromamba env `eggnog2` (`eggnog-mapper=2.1.15 diamond=2.0.15 python=3.10`, conda-forge + bioconda), marks it with `.ready` and writes `env_eggnog.yml` (temp file + rename). The env is built here, not by `00_setup/bootstrap.sh`, so its spec stays in this directory. Downloads the eggNOG 5.0.2 reference data (`eggnog.db.gz`, `eggnog_proteins.dmnd.gz`, `eggnog.taxa.tar.gz`) in parallel with `wget` from `https://eggnog5.embl.de/download/emapperdb-5.0.2` into `$GRAC_WORK/03/eggnog5_data`, each to an explicit `.part` name that is removed after unpacking; leftovers of a failed attempt are removed first, files already unpacked are not fetched again, all three downloads are waited for and every failure is reported. The host written into the 2.1 `download_eggnog_data.py` (`eggnogdb.embl.de`) no longer answers, so the files are fetched directly. On every run it then checks the four unpacked files (`eggnog.db`, `eggnog_proteins.dmnd`, `eggnog.taxa.db`, `eggnog.taxa.db.traverse.pkl`) against md5 digests pinned in the script, writes them to `results/eggnog_data_md5.txt` and only then sets `.download_ok`. eggNOG publishes no checksums; the pinned digests are of the files downloaded on 2026-12-21 and agree with the two digests the first external audit quoted (`eggnog.db`, `eggnog_proteins.dmnd`). Prints `emapper.py --version`. |
| `run.sh` | Runs `emapper.py` on `$ANNOT/proteins.faa`, checks the output in `$GRAC_WORK/03/<tag>/`, and only then writes the gzipped outputs and `results/run_metadata.tsv` (temp files, then rename). |
| `tests/test_run.sh` | Runs a copy of `run.sh` in a temp tree with a stub `emapper.py` and `micromamba`: a good run publishes; a duplicate query, a missing header column, 0 hits, or different query sets in the two outputs each fail with nothing left in `results/`; the threshold variables reach the command and the metadata; a provisional run refuses `AgraG` ids and refuses to mix with `AgraG` results. Needs only bash and coreutils. |

**Python is pinned to 3.10** because eggnog-mapper imports `distutils`, which newer Pythons lack.

## Input

`$ANNOT/proteins.faa`: one protein per gene (the representative transcript). The header's first word is the `gene_id`, so the output keys straight onto `gene_info.tsv` and the count tables.

`run.sh` stops unless `$ANNOT` resolves to `final` (`ALLOW_PROVISIONAL=1` overrides; the output prefix is then `AgraP`). It also stops, before running anything, if:

- any protein id does not start with the expected prefix (`AgraG` for final, `AgraP` for provisional);
- any of `eggnog.db`, `eggnog_proteins.dmnd`, `eggnog.taxa.db`, `eggnog.taxa.db.traverse.pkl` is missing or empty, or `.download_ok` (set by `setup.sh` after the md5 check) is missing;
- the env has no `.ready` marker, or `emapper.py --version` is not `emapper-2.1.*`;
- `results/` holds output of the other prefix (a provisional run never sits beside final results, since `run_metadata.tsv` is shared).

## Settings

The command is:

```bash
emapper.py -i $ANNOT/proteins.faa --itype proteins -m diamond \
  --tax_scope auto --target_orthologs all --go_evidence non-electronic \
  --data_dir $GRAC_WORK/03/eggnog5_data --cpu $THREADS \
  -o AgraG --output_dir $GRAC_WORK/03/final --temp_dir $GRAC_WORK/03/final/tmp --override
```

The run uses the **eggNOG-mapper 2.1.15 command-line defaults**. The three annotation settings are the defaults and are passed explicitly so a later version cannot change them silently.

Same as the web server form:

- Search tool: DIAMOND (`--sensitive --iterate --top 3`, as recorded in the `seed_orthologs` header).
- Taxonomic scope: auto-adjusted per query.
- Orthology: annotation transferred from all orthologs.
- Gene Ontology: non-electronic terms only.

**Not** the same as the web server form: the search thresholds. The CLI applies only e-value 0.001 and no bit-score, identity or coverage filter. The web form pre-fills e-value 0.001, bit score 60, identity 40%, query coverage 20% and subject coverage 20%.

**Decision (Oliver, 2026-12-22): keep the command-line defaults.** *A. gracilis* is an annelid with few close relatives in eggNOG, so a 40% identity floor would discard genuine distant orthologues, and eggNOG's orthology assignment (the seed hit must fall in an orthologous group, then annotation is transferred from its orthologs) already guards against chance hits.

What the web-form thresholds would have removed: of the 24,523 annotated genes in the current results (2026-12-22, 30,429 proteins), the number whose seed ortholog hit fails each threshold (from `results/AgraG.emapper.seed_orthologs.gz`, columns `bitscore`, `pident`, `qcov`, `scov`):

| Web-form threshold | Annotated genes whose seed hit fails it | of them with GO | of them with a KEGG KO |
|---|---|---|---|
| bit score ≥ 60 | 1,681 | 822 | 866 |
| identity ≥ 40% | 8,936 | 5,269 | 5,203 |
| query coverage ≥ 20% | 1,375 | 781 | 788 |
| subject coverage ≥ 20% | 2,969 | 1,749 | 1,825 |
| any of the four | 10,999 (44.9%) | 6,593 of 17,418 | 6,546 of 16,984 |

All seed hits already pass e-value 0.001; 13,524 annotated genes (55.1%) pass all four. This counts seed hits that fail; with the thresholds on, DIAMOND filters before the best hit is chosen, so some of these genes could still be annotated through another hit, and the true loss is at most these numbers.

To run with other thresholds, set any of `MIN_SCORE`, `MIN_PIDENT`, `MIN_QCOV`, `MIN_SCOV` (passed as `--score`, `--pident`, `--query_cover`, `--subject_cover`; unset = CLI default, no filter, which is the decided setting):

```bash
MIN_SCORE=60 MIN_PIDENT=40 MIN_QCOV=20 MIN_SCOV=20 THREADS=80 bash 03_functional_annotation/run.sh   # web-form thresholds, not used
```

The values used are recorded in `run_metadata.tsv` (`evalue`, `min_score`, `min_pident`, `min_qcov`, `min_scov`).

`THREADS` defaults to 32.

## Versions

- eggNOG-mapper 2.1.15 with the eggNOG 5.0.2 database (the web server's release line), DIAMOND 2.0.15, Python 3.10.14; pinned exactly in `setup.sh`. The full env is exported to `env_eggnog.yml` by `setup.sh`.
- Database md5s: `results/eggnog_data_md5.txt`.
- `run_metadata.tsv` records the `## emapper-…` header line and `emapper.py --version` output of the actual run.

## Checks in `run.sh`

All on the output in `$GRAC_WORK/03/<tag>/`, before anything in `results/` is written. At the start the previous `results/<PREFIX>.emapper.*.gz`, `results/run_metadata.tsv` and the previous `$GRAC_WORK/03/<tag>/<PREFIX>.emapper.*` are removed, so a failed run leaves no results that look current (the committed copies are still in git).

- Both the annotation and the `seed_orthologs` file exist and are non-empty.
- At least one protein is annotated.
- No `gene_id` has more than one annotation row.
- `seed_orthologs` has exactly the same query set as the annotation table.
- Every annotated `query` is a `gene_id` in the submitted `proteins.faa`.
- The columns counted for `run_metadata.tsv` (`GOs`, `KEGG_ko`, `COG_category`, `PFAMs`, `Description`) exist in the header; a missing one stops the run instead of counting 0.

The checked files are then gzipped to temp names in `results/` and renamed, metadata last.

## Outputs

Full output stays on the box in `$GRAC_WORK/03/<tag>/` (`emapper.log` there too). Committed to `results/`:

| File | Content |
|---|---|
| `results/AgraG.emapper.annotations.gz` | eggNOG-mapper annotation table, gzipped. The file stage 12 uses. |
| `results/AgraG.emapper.seed_orthologs.gz` | seed ortholog hits, gzipped |
| `results/run_metadata.tsv` | date (UTC), annotation tag, prefix, md5 of `proteins.faa`, emapper version line, `--version` output, command, search thresholds used, genes submitted and annotated, genes with GO, KEGG KO, COG category, PFAM and a description |
| `results/eggnog_data_md5.txt` | md5 of the four eggNOG 5.0.2 files, written by `setup.sh` after verification |

Stage 12 reads `results/AgraG.emapper.annotations.gz` (now gzipped). It takes GO terms, KEGG and COG categories per `gene_id` from the `query` column. If stage 02 is re-run and the gene IDs change, re-run this stage; check `proteins_md5` in `run_metadata.tsv` against the current `proteins.faa`.

## Run record

- 2026-12-21: first attempt with the unpinned bioconda package, which is eggNOG-mapper 3.0.0-beta6 with its own 3.0 data release. Not used: its output has no `Description` column, puts COG ids in `COG_category` for 4,509 genes and `S` (function unknown) for 16,638 of 22,580 annotated genes, and marks GO terms low confidence for 16,725 of 17,678 genes. Its output is kept on the box in `$GRAC_WORK/03/final_emapper3beta/` and is not committed.
- 2026-12-21: `setup.sh` steps run on the box for eggNOG-mapper 2.1.15 and eggNOG 5.0.2 (Python 3.10), then `THREADS=80 bash 03_functional_annotation/run.sh` on the final annotation (27,176 proteins). The run took 4 minutes.
- 2026-12-22: `THREADS=40 bash 03_functional_annotation/run.sh` on the final annotation with the 3,253 rescued provisional genes (30,429 proteins; stage 02 README), whole proteome, run beside the downstream stages. The run took 8 minutes. The 2026-12-21 output directory was moved aside to `$GRAC_WORK/03/final_braker_only` on the box.
- 2026-12-22, after the first external audit (`CODE_AUDIT.md`): the existing `eggnog2` env was checked (eggnog-mapper 2.1.15, DIAMOND 2.0.15, Python 3.10.14) and given its `.ready` marker by hand, since it predates the marker. Then `bash 03_functional_annotation/setup.sh` (env present and data already downloaded, so it exported `env_eggnog.yml` and verified the four md5s: all OK) and `THREADS=80 bash 03_functional_annotation/run.sh` with the fixed script, default thresholds. The run took 4 minutes. Annotation and seed-ortholog tables are identical in content to the previous run's (decompressed data rows have the same md5; only the `##` date, command and timing lines differ); all counts unchanged. The numbers below are from this run.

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
