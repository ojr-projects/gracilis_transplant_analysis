# Figure legends

Treatments are written origin→destination, V = Furnas (degassing) and M = Macela (reference). In every contrast the log₂ fold change is group A over group B, so "up" means higher in group A:

| Contrast | Group A | Group B |
|---|---|---|
| 1 Change vs Static | V→M, M→V | V→V, M→M |
| 2 Origin | V→V, V→M | M→V, M→M |
| 3 Destination | V→V, M→V | V→M, M→M |
| 4 V→M vs V→V | V→M | V→V |
| 5 M→V vs M→M | M→V | M→M |

## Figure 1d (`Figure_1d`)

Number of differential features in each contrast. Left, RNA-seq genes; middle, miRNAs: features with Benjamini–Hochberg adjusted p < 0.05 (DESeq2 Wald test; three libraries per treatment, all 12 libraries in each model), higher (teal, above the axis) or lower (ochre, below the axis) in group A. Dark shading, estimated change of at least 2-fold; light shading, less than 2-fold; numbers are totals. Of 29,263 genes and 904 miRNAs with at least 10 counts in total, 29,244 and 904 received a p-value. Right, gene-body MeDIP-seq, exploratory: genes changing at least 2-fold in both matched library pairs, in the same direction (hatched) or in opposite directions (grey), among 18,304 genes with a mean normalised count of at least 10. There is one pooled MeDIP library per treatment, so no p-values can be given. Changes in the same direction are about as frequent as changes in opposite directions, which is what unrelated pairs would give. Contrasts 1 and 3 use the same two library pairs with one ratio inverted, so their hatched and grey sets are exchanged.

## Supplementary Figure S2 (`Supplementary_Figure_S2`)

RNA-seq differential expression in the five contrasts. Shrunken log₂ fold change (DESeq2 `lfcShrink`, normal prior) against mean normalised count for 29,263 genes. Teal and ochre, genes higher and lower in group A at Benjamini–Hochberg adjusted p < 0.05 (Wald test on the unshrunken estimates); numbers are their counts; grey, all other genes. n = 3 libraries per treatment, all 12 libraries in each model. Contrasts 1–3 come from one additive model (origin, destination and change), contrasts 4 and 5 from a model of the four treatments. All panels share the same axes.

## Supplementary Figure S3 (`Supplementary_Figure_S3`)

Differential abundance of miRNAs in the five contrasts, shown as in Supplementary Figure S2 for 904 miRNAs. No miRNA reaches adjusted p < 0.05 for Change vs Static. n = 3 libraries per treatment. All panels share the same axes, which differ from those of Supplementary Figure S2.

## Supplementary Figure S4 (`Supplementary_Figure_S4`)

Exploratory MeDIP-seq fold changes from four pooled, unreplicated libraries, one per treatment. No significance is attached to any gene. **(a)** Pooled log₂ fold change (group A over group B) against mean normalised count for gene bodies, exons, introns and promoters (rows) in contrasts 1–3 (columns). Genes with a mean normalised count of at least 10 are shown (n at left). Teal and ochre, listed genes: at least 2-fold higher or lower in group A in both matched library pairs. The numbers compare listed genes (same direction) with genes that change at least 2-fold in both pairs but in opposite directions. **(b)** Agreement of the two matched pairs for gene bodies: log₂ fold change in pair 1 against pair 2, with Spearman's ρ. Grey, density of genes (logarithmic scale); teal and ochre, listed genes; open circles, genes at least 2-fold changed in both pairs in opposite directions; dotted lines, 2-fold change. The pairs do not agree (ρ between −0.02 and 0.02), so the listed genes are not evidence of differential methylation. Contrasts 1 and 3 use the same two library pairs with one ratio inverted: the listed genes of one are the opposite-direction genes of the other, and their ρ values differ only in sign.
