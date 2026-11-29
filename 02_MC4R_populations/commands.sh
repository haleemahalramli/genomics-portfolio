#!/bin/bash
# MC4R variants across 1000 Genomes super-populations
# Run in the folder containing plink2 and the 1000 Genomes Phase 3 files:
#   all_phase3.pgen, all_phase3.pvar.zst, all_phase3.psam, deg2_phase3.king.cutoff.out.id

SNPS=rs17782313,rs12970134,rs571312,rs2229616

# 1. Allele frequencies in each super-population (SuperPop = column 5 of the .psam file)
./plink2 --pfile all_phase3 vzs --snps $SNPS \
  --remove deg2_phase3.king.cutoff.out.id \
  --freq --loop-cats SuperPop --out mc4r_freq

for p in AFR AMR EAS EUR SAS; do
  echo "== $p"; cut -f2-5 mc4r_freq.$p.afreq
done

# 2. One ID list per super-population
for p in AFR AMR EAS EUR SAS; do
  awk -v p=$p '$5==p {print $1}' all_phase3.psam > keep_$p.txt
done

# 3. Pairwise LD (r2) between the four SNPs in each super-population
for p in AFR AMR EAS EUR SAS; do
  ./plink2 --pfile all_phase3 vzs --snps $SNPS \
    --keep keep_$p.txt --remove deg2_phase3.king.cutoff.out.id \
    --r2-unphased square --out mc4r_ld_$p > /dev/null
done

for p in AFR AMR EAS EUR SAS; do
  echo "== $p"; paste mc4r_ld_$p.unphased.vcor2.vars mc4r_ld_$p.unphased.vcor2
done
