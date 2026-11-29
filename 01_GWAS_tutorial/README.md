# GWAS tutorial: quality control, population stratification and association testing

A complete genome-wide association workflow run on HapMap phase 3 data, following Marees et al. (2018), *A tutorial on conducting genome-wide association studies: Quality control and statistical analysis*, Int J Methods Psychiatr Res 27(2):e1608, with the accompanying scripts from [MareesAT/GWA_tutorial](https://github.com/MareesAT/GWA_tutorial).

Run on 29 November 2026 on a MacBook Pro (Apple M1, 8 GB RAM) with PLINK 1.9.1, PLINK 2.0 and R 4.5.

**Note:** the case/control phenotype in this dataset is simulated, so the association results are for practice only and carry no biological meaning.

## Data

- **Study sample:** HapMap 3 (CEU, Utah residents with Northern and Western European ancestry): 165 people, 1,457,897 SNPs, 112 with a case/control label.
- **Reference panel:** 1000 Genomes Phase 3 (GRCh37, 2,504 people, no singletons), downloaded in PLINK 2 format from the [PLINK 2 resources page](https://www.cog-genomics.org/plink/2.0/resources).

## 1. Quality control

| Step | Command | Removed | Remaining |
|---|---|---|---|
| Start | | | 165 people, 1,457,897 SNPs |
| SNP missingness (20%, then 2%) | `--geno` | 27,454 SNPs | 1,430,443 SNPs |
| Individual missingness (20%, then 2%) | `--mind` | 0 people | 165 people |
| Sex check | `--check-sex`, `--remove` | 1 person (recorded female, F = 0.99) | 164 people |
| Autosomes only | `--extract` | 31,899 SNPs | 1,398,544 SNPs |
| Minor allele frequency < 5% | `--maf 0.05` | 325,318 SNPs | 1,073,226 SNPs |
| Hardy–Weinberg (controls p < 1e-6; all p < 1e-10) | `--hwe` | 0 SNPs | 1,073,226 SNPs |
| Heterozygosity (± 3 SD, on 104,144 pruned SNPs) | `--het` | 2 people (−3.7 and −5.1 SD) | 162 people |
| Relatedness: founders only | `--filter-founders` | 52 trio children | 110 people |
| Relatedness: cryptic pair (PI_HAT = 0.49, full siblings) | `--genome`, `--remove` | 1 person (higher missingness) | **109 people** |

**Clean dataset:** 109 unrelated people (54 cases, 55 controls), 1,073,226 SNPs.

## 2. Population stratification

1. Converted 1000 Genomes to PLINK 1 format with PLINK 2, keeping autosomal biallelic SNPs present in HapMap and removing 14 related people: 2,490 people.
2. Applied the same QC (no missing genotypes; 27,598 SNPs removed by MAF): 1,032,874 SNPs.
3. Matched the two datasets: updated positions to HapMap, set the reference allele, flipped 876 strand-swapped SNPs, and removed 16 SNPs that still did not match, then 2 SNPs mapped to different chromosomes.
4. Merged: 2,599 people, 1,032,858 SNPs.
5. Ran MDS on 96,305 independent SNPs.

**Result:** all 109 HapMap people clustered with the European 1000 Genomes samples, so no ancestry outliers were removed. Ten MDS components were saved as covariates.

The tutorial's plotting script expects the older four-group labels (EUR, ASN, AMR, AFR), so I wrote `MDS_5pop.R` to plot the five current super-populations (AFR 652, AMR 347, EAS 504, EUR 503, SAS 484).

## 3. Association testing

| Test | Best SNP | p-value | Genome-wide significant? |
|---|---|---|---|
| Allelic chi-square (`--assoc`) | rs1097157 (chr 3), OR 3.95 | 1.66 × 10⁻⁶ | No |
| Logistic regression with 10 MDS covariates (`--logistic`) | rs17688919 (chr 16), OR 0.16 | 2.78 × 10⁻⁵ | No |

- The strongest suggestive signal was a block of SNPs in LD on chromosome 3 (around 82.7–82.8 Mb), present in both tests.
- The QQ plot for the allelic test followed the expected line closely, showing no genomic inflation.
- Adding 10 covariates to 109 people reduced power: p-values weakened, the logistic QQ plot fell below the line, and 13 SNPs could not be estimated.

## Figures

- `MDS_5pop.pdf`: ancestry map of HapMap samples against five 1000 Genomes super-populations
- `assoc_manhattan.jpeg`, `Logistic_manhattan.jpeg`: Manhattan plots
- `QQ-Plot_assoc.jpeg`, `QQ-Plot_logistic.jpeg`: QQ plots

## Changes from the original tutorial

- Used PLINK 1.9 and PLINK 2.0 binaries downloaded into the working folder (`./plink`, `./plink2`).
- Replaced the 60 GB 1000 Genomes VCF with the compressed PLINK 2 release (about 2.5 GB download).
- Added `stringsAsFactors=TRUE` to `Relatedness.R` for R 4.x.
- Wrote `MDS_5pop.R` for the five current super-populations.
- Installed qqman once from CRAN and removed the per-script installation lines.

## Skills practised

Command-line work in Terminal (bash, awk, sed, grep), PLINK QC and association testing, handling genome build, strand and allele mismatches when merging datasets, MDS for ancestry, and R plotting (base graphics, qqman).
