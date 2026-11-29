# MC4R obesity variants across world populations

Allele frequencies and linkage disequilibrium (LD) of four *MC4R* variants in the five 1000 Genomes super-populations, run on 29 November 2026 with PLINK 2.0.

This project supports my MSc thesis on *MC4R* variants and obesity in Malaysian Chinese and Indian adults, by showing how these variants differ between East and South Asian ancestry.

## Variants

| SNP | Location | Effect allele | Known effect |
|---|---|---|---|
| rs17782313 | Intergenic, ~188 kb downstream of *MC4R* | C | Higher BMI and obesity risk (Loos et al. 2008) |
| rs12970134 | Intergenic, ~154 kb downstream | A | Larger waist, insulin resistance (Chambers et al. 2008) |
| rs571312 | Intron of a lncRNA, ~199 kb downstream | A | Higher BMI (Speliotes et al. 2010) |
| rs2229616 | Missense, p.Val103Ile | T | Protective against obesity (Geller et al. 2004) |

## Data

1000 Genomes Phase 3 (GRCh37), 2,504 people in PLINK 2 format from the [PLINK 2 resources page](https://www.cog-genomics.org/plink/2.0/resources). After removing 14 related people: AFR 652, AMR 347, EAS 504, EUR 503, SAS 484.

## Results

### Allele frequencies

| SNP (effect allele) | AFR | AMR | EAS | EUR | SAS |
|---|---|---|---|---|---|
| rs17782313 (C) | 0.276 | 0.134 | 0.187 | 0.240 | 0.319 |
| rs12970134 (A) | 0.121 | 0.169 | 0.173 | 0.267 | 0.323 |
| rs571312 (A) | 0.366 | 0.128 | 0.182 | 0.240 | 0.317 |
| rs2229616 (T) | 0.019 | 0.009 | 0.018 | 0.007 | 0.024 |

![Allele frequency](figures/mc4r_allele_frequency.png)

### Linkage disequilibrium (r²)

| SNP pair | AFR | AMR | EAS | EUR | SAS |
|---|---|---|---|---|---|
| rs571312–rs17782313 | 0.22 | 0.86 | 0.97 | 1.00 | 0.98 |
| rs571312–rs12970134 | 0.15 | 0.46 | 0.71 | 0.74 | 0.90 |
| rs17782313–rs12970134 | 0.10 | 0.40 | 0.74 | 0.74 | 0.92 |

rs2229616 had r² ≤ 0.012 with every other SNP in every population.

![LD](figures/mc4r_ld_r2.png)

## Interpretation

1. **The three BMI-raising alleles are about twice as common in South Asians (~32%) as in East Asians (~18%).** In a Malaysian cohort of Chinese and Indian participants, ethnicity must therefore be adjusted for in association tests.
2. **In Europeans, East Asians and South Asians the three risk SNPs form one LD block**, with rs571312 and rs17782313 almost perfectly linked (r² 0.97–1.00). They largely tag a single signal, so testing them separately is close to repeating one test, and Bonferroni correction across them is conservative.
3. **LD is strongest in South Asians** (all pairs r² ≥ 0.90).
4. **In Africans, LD between these SNPs is weak** (r² 0.10–0.22), consistent with shorter LD blocks in African genomes. African samples could help fine-map which variant in this region is causal.
5. **The coding variant rs2229616 is rare (0.7–2.4%) and independent** of the non-coding risk block in every population. With about 70 samples, only one to three carriers would be expected, too few to test for association.

## How to reproduce

See [`commands.sh`](commands.sh). Requires PLINK 2.0 and the three 1000 Genomes files (`all_phase3.pgen`, `all_phase3.pvar.zst`, `all_phase3.psam`) plus `deg2_phase3.king.cutoff.out.id` from the PLINK 2 resources page.

## Limitations

- 1000 Genomes has no Malay samples, and its South Asian samples come from South Asia rather than Malaysia.
- LD was estimated from unphased genotypes.
- Each super-population pools several populations; frequencies can differ between, for example, northern and southern Chinese.
