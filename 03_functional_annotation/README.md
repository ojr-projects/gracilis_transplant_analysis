# 03_functional_annotation

Functional annotation of the new proteome with the eggNOG-mapper **web server**. This is a manual step for Oliver. Nothing before stage 12 depends on it.

Plan: [docs/WORK_PLAN.md](../docs/WORK_PLAN.md). Status: waiting for the final annotation from stage 02.

## Which proteins

Use the **final** annotation (`AgraG…` IDs), not the provisional one (`AgraP…`). The provisional IDs disappear when BRAKER3 lands, so an annotation of them would be wasted.

`$ANNOT/proteins.faa` holds one protein per gene: the representative transcript, with the stop codon removed. The header's first word is the `gene_id`, so the eggNOG output keys straight onto `gene_info.tsv` and the count tables. Fetch it from the box:

```bash
scp -i ~/.ssh/motif-claude.pem ubuntu@$AWS_BOX_HOST:work/02/annotation/final/proteins.faa ./AgraG_proteins.faa
grep -c '^>' AgraG_proteins.faa      # expect the gene count in 02_gene_calling/results/annotation_summary.tsv
```

## Submitting to the web server

1. Open http://eggnog-mapper.embl.de.
2. Fill in the form:
   - **Data kind:** Proteins.
   - **Input file:** upload `AgraG_proteins.faa`. If the server rejects the file size or sequence count, split it with `seqkit split2 -p 2 AgraG_proteins.faa` and submit each part as its own job.
   - **Email:** required. The job **does not start until you click the confirmation link** in the email the server sends.
   - **Annotation options:**
     - *Taxonomic scope:* `Auto adjust per query` (default). `Metazoa` is equally fine; record which you chose.
     - *Orthology restrictions:* transfer annotation from any ortholog (default).
     - *Gene Ontology evidence:* non-electronic terms only (default).
     - *PFAM refinement:* default.
   - **Search options:**
     - *Mapping mode:* DIAMOND (default).
     - *E-value, bit score, % identity, query and subject coverage:* leave at the defaults.
3. Submit, confirm from the email, and wait. Expect roughly 1–3 h for ~30,000 proteins, depending on the queue.

## Where the results go

Download from the results page:

- `out.emapper.annotations` (TSV). This is the one the pipeline uses.
- `out.emapper.hits` and `out.emapper.seed_orthologs`. Optional, but cheap to keep.
- The `.xlsx` is not needed.

Put them in this directory:

```
03_functional_annotation/results/AgraG.emapper.annotations      # required (gzip it if > 50 MB)
03_functional_annotation/results/AgraG.emapper.seed_orthologs   # optional
```

If the proteome was split, concatenate the parts. Keep the `#` header lines of the first part only.

Then fill in this table:

| Item | Value |
|---|---|
| Date submitted | |
| eggNOG-mapper version (`## emapper-…` header line) | |
| eggNOG DB version (header) | |
| Taxonomic scope used | |
| Annotation file md5 (`md5sum` of the proteins submitted) | |
| Genes annotated / genes submitted | |

Stage 12 reads `results/AgraG.emapper.annotations`. It takes GO terms, KEGG and COG categories per `gene_id` from the `query` column. If stage 02 is re-run and the gene IDs change, re-submit; check the md5 in the table against the current `proteins.faa`.
