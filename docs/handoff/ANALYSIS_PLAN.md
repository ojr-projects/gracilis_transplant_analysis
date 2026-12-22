# Analysis plan

Analyse the *Amynthas gracilis* reciprocal-transplant experiment (RNA-seq, miRNA-seq, MeDIP-seq) from the tables in this archive: contrasts, the miRNA network test, functional enrichment, co-enrichment and interpretation. Two analyses are run independently from these same files and then compared, to find errors and to see where methods differ and which is better.

`README.md` lists every file. `MANIFEST.tsv` gives a SHA-256 for each; check them before starting and quote the archive version in every report.

## Fixed for both analyses

- Start from the files at the top level of each directory. Do not rebuild anything upstream of them: gene models, counts, methylome models, the miRNA network or its control networks. Files in `run_details/` are background only and are not inputs.
- Take library labels (origin, destination, group, MeDIP pool) from `sample_sheet.tsv`. Groups are origin→destination: VV, VM, MV, MM (V = Furnas, M = Macela).
- Report every contrast in Table 1 orientation: log2 fold change = group A over group B.
- Define differential lists at BH-adjusted p < 0.05 for RNA-seq and miRNA-seq.
- MeDIP-seq has four pooled IP libraries and one Input, with no replication: treat it as an exploratory fold-change screen, with no p-values.
- The miRNA–target network is `network/edges.tsv.gz`. Its null is the set of control networks in `network/control_networks.tsv.gz`. Use both as given.
- Functional annotation is the eggNOG table in `genome/`.
- Fix a seed for every random step. Record software versions.

Everything else is open: models, filters, normalisation, test statistics, set-size bounds. Record each choice and the reason, so that differences between the two analyses can be traced to a choice.

## 1. Contrasts

| # | Name | Group A | Group B | RNA-seq, miRNA-seq | MeDIP-seq |
|---|---|---|---|---|---|
| 1 | Change vs Static (SvC) | VM, MV | VV, MM | yes | fold change |
| 2 | Origin (OvO) | VV, VM | MV, MM | yes | fold change |
| 3 | Destination (DvD) | VV, MV | VM, MM | yes | fold change |
| 4 | VMvVV | VM | VV | yes | – |
| 5 | MVvMM | MV | MM | yes | – |

- RNA-seq and miRNA-seq: run all five contrasts on the integer count tables in `rnaseq/` and `mirna/`. For the two within-origin contrasts, state whether they come from a joint 12-library fit or a 6-library subset fit.
- MeDIP-seq: run the three factorial contrasts on the count tables in `medip/`, per gene and per element type (gene body, exon, intron, promoter). Each factorial contrast is two matched 1-vs-1 library pairs; report how well the two pairs agree before reading anything from the fold changes. State how the Input library is used.
- Focus the downstream sections on the three factorial contrasts.

**Comparison 1:** features tested and significant per contrast, up and down; agreement between the two MeDIP pairs.

## 2. Does the miRNA network carry expression signal?

- For each contrast, take the miRNAs that change and test whether their predicted targets shift in the opposite direction in the RNA-seq more than the targets of the same miRNAs in the control networks do.
- Per edge the network is close to chance, so read nothing from single edges. Test every network statistic against the control networks.

**Comparison 2:** target shift per contrast, real network against the control networks.

## 3. Functional enrichment

- Annotate genes from the eggNOG table: GO, KEGG orthologues and pathways, COG categories, Pfam.
- For each list, use as background only the features that could have entered it:
  - RNA-seq: the genes tested in that contrast;
  - MeDIP-seq: the genes that pass the coverage filter;
  - miRNA targets: calibrate against the control networks and against random miRNA sets drawn from the tested miRNAs.
- Use over-representation tests against these backgrounds and rank-based tests on the full ranked lists. Test up and down separately as well as together.
- Keep set-size bounds wide enough that broad themes stay testable (for example 10–2,000 background genes for GO and KEGG, 5–2,000 for Pfam).

**Comparison 3:** enriched sets per contrast, data type, direction and annotation source.

## 4. Co-enrichment and methylation against expression

- Test whether the same functions are enriched across data types more often than expected by chance, with a null that keeps the structure of the gene sets. Report the replicated RNA-seq and miRNA-target overlap separately from the exploratory MeDIP-seq.
- Test whether MeDIP-seq fold change relates to RNA-seq fold change across genes in the same contrast, with a permutation null. Filter genes by coverage or expression, not by whether an adjusted p-value exists.
- The methylome models in `methylome/` and the isoform tables in `isoforms/` are given as built. Use them for context. No differential isoform-usage test is planned.

**Comparison 4:** co-enriched sets against the null; the methylation–expression relationship per contrast.

## 5. Biological interpretation

- Inspect the enriched sets for biologically interpretable patterns, and name the supporting genes.

**Comparison 5:** interpretation and supporting genes.
