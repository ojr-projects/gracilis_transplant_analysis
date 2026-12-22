# Registered design: MeDIP against RNA-seq

Written 2026-12-22 12:46:50 GMT, after MeDIP-only (medip_noise.py, medip_split_gene.py), RNA-only (rna_flux.R) and simulation
(power_sim.py) work. At this time no statistic joining real MeDIP to real expression has been computed in this directory.
Already known from earlier stages, so not blind to: stage 09 expression-decile profiles (level v MEAN expression) and the stage 11
MeDIP fold changes. Neither uses expression variability.

## Facts that shaped it
- Each MeDIP library is one mesocosm's pool of three worms and matches ONE RNA library, itself a pool of three worms (6F, 10F, 6M, 10M; stage 08
  genotype check). It is not a pool over the three RNA libraries of the group. The other eight RNA libraries are other mesocosms.
- Excess between-library MeDIP variance exists but is small: gene-body CV about 7-12% beyond counting noise at totals >= 80 reads, against
  counting CV 8-19%. Read-split reliability of the per-gene variance is about 0.1-0.2; of the signed deviations 0.3-0.4.
- Duplicates-kept counts carry a large PCR-clump variance and are not used for variance tests.
- IP over Input falls with CpG o/e: a mosaic methylome, so methylation LEVEL has a large real range between genes.

## Definitions
- Level: log2 IP (sum of four libraries) over Input, library-scaled. Genes with >= 10 Input reads, not Input-flagged.
- Flux: variance of VST expression over the 12 RNA libraries (flux_total); also between groups (flux_between), within groups (flux_within).
  Genes with mean normalised count >= 20.
- MeDIP excess variance: Pearson X2 (3 df) of the four counts around size factor plus efficiency trends; genes with >= 40 IP reads.
- Covariates C_full: splines of VST mean expression, element length, exon length, CDS length, Input density, CpG density, GC.
  C_base: the same without CpG density and GC. CpG depletion is partly a CONSEQUENCE of germline methylation, so C_full is conservative.

## Primary tests (gene body; Holm over the three)
P1 level v flux_total, partial Spearman, C_full. Expected sign from other invertebrates: negative.
P2 excess variance v flux_total, partial Spearman, C_full + log IP total + level. No expected sign.
P3 signed co-variation: pooled correlation of Pearson residuals with expression deviations of the four MATCHED RNA libraries
   (centred per gene, scaled by the gene's 12-library SD, per-library trends on expression, length, GC removed), IP >= 40.
Nulls: P1, P2 circular shift of the methylation residual along the genome (2,000 shifts). Protects against autocorrelation along the genome;
NOT against unmeasured gene properties (gene age, function, tissue specificity) or paralogy. P3 all 24 re-pairings, two-sided on |S|, minimum
p = 1/24. Preserves gene-gene correlation; assumes libraries exchangeable under the null; cannot separate methylation from copy number.

## Secondary (reported, BH within each block)
S1 P1 for exon, intron, promoter, and for flux_between, flux_within, and flux_between given flux_within ("response beyond noise").
S2 P1 with C_base; within each expression quintile; and by permutation within strata (expression x length x Input x CpG).
S3 P2 for exon, intron.
S4 P3 with group means instead of matched libraries; P3 for exon, intron; and the 81 within-group re-pairings (mesocosm-specific deviation).
S5 Extremes: 10 x 10 grid of level and flux deciles after adjustment, and of excess variance and flux; four corners, same null, max over corners.
S6 CpG o/e in place of MeDIP level (sequence only), C_base.

## Negative controls (should be near zero)
N1 Input density in place of the IP level (other covariates kept). N2 expression simulated with dispersion exactly on the mean trend, real level.
N3 MeDIP counts simulated with no excess variance, real flux; run both adjusted (P2) and naively (raw CV of methylation v raw CV of expression,
   no covariates), to show what the unadjusted variance-v-variance comparison gives with no methylation biology in it.

## Reading rule fixed now
P1 is claimed only if Holm p < 0.05, |rho| exceeds twice that of N1 and N2, and the sign holds in all five expression quintiles.
P2 and P3 only if Holm p < 0.05 and N3 (for P2) is null. A null P2 is read with the power table (latent r of about 0.1 is detectable).
Anything run after this note's tests is labelled exploratory.
