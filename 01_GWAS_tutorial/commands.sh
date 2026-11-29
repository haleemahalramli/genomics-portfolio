#!/bin/bash
# GWAS tutorial (Marees et al. 2018), as run on 29 Nov 2026 with PLINK 1.9 (./plink) and PLINK 2.0 (./plink2)
# Data: HapMap_3_r3_1 from https://github.com/MareesAT/GWA_tutorial (1_QC_GWAS.zip)

############################ 1. QUALITY CONTROL ############################

# Missingness
./plink --bfile HapMap_3_r3_1 --missing
Rscript --no-save hist_miss.R
./plink --bfile HapMap_3_r3_1 --geno 0.2  --make-bed --out HapMap_3_r3_2
./plink --bfile HapMap_3_r3_2 --mind 0.2  --make-bed --out HapMap_3_r3_3
./plink --bfile HapMap_3_r3_3 --geno 0.02 --make-bed --out HapMap_3_r3_4
./plink --bfile HapMap_3_r3_4 --mind 0.02 --make-bed --out HapMap_3_r3_5

# Sex check
./plink --bfile HapMap_3_r3_5 --check-sex
Rscript --no-save gender_check.R
grep "PROBLEM" plink.sexcheck | awk '{print $1,$2}' > sex_discrepancy.txt
./plink --bfile HapMap_3_r3_5 --remove sex_discrepancy.txt --make-bed --out HapMap_3_r3_6

# Autosomes only
awk '{ if ($1 >= 1 && $1 <= 22) print $2 }' HapMap_3_r3_6.bim > snp_1_22.txt
./plink --bfile HapMap_3_r3_6 --extract snp_1_22.txt --make-bed --out HapMap_3_r3_7

# Minor allele frequency
./plink --bfile HapMap_3_r3_7 --freq --out MAF_check
Rscript --no-save MAF_check.R
./plink --bfile HapMap_3_r3_7 --maf 0.05 --make-bed --out HapMap_3_r3_8

# Hardy-Weinberg equilibrium
./plink --bfile HapMap_3_r3_8 --hardy
awk '{ if ($9 <0.00001) print $0 }' plink.hwe > plinkzoomhwe.hwe
Rscript --no-save hwe.R
./plink --bfile HapMap_3_r3_8 --hwe 1e-6 --make-bed --out HapMap_hwe_filter_step1
./plink --bfile HapMap_hwe_filter_step1 --hwe 1e-10 --hwe-all --make-bed --out HapMap_3_r3_9

# Heterozygosity (on LD-pruned SNPs)
./plink --bfile HapMap_3_r3_9 --exclude inversion.txt --range --indep-pairwise 50 5 0.2 --out indepSNP
./plink --bfile HapMap_3_r3_9 --extract indepSNP.prune.in --het --out R_check
Rscript --no-save check_heterozygosity_rate.R
Rscript --no-save heterozygosity_outliers_list.R
sed 's/"// g' fail-het-qc.txt | awk '{print$1, $2}' > het_fail_ind.txt
./plink --bfile HapMap_3_r3_9 --remove het_fail_ind.txt --make-bed --out HapMap_3_r3_10

# Relatedness
./plink --bfile HapMap_3_r3_10 --extract indepSNP.prune.in --genome --min 0.2 --out pihat_min0.2
awk '{ if ($8 >0.9) print $0 }' pihat_min0.2.genome > zoom_pihat.genome
sed -i '' 's/header=T)/header=T, stringsAsFactors=TRUE)/g' Relatedness.R   # fix for R 4.x
Rscript --no-save Relatedness.R
./plink --bfile HapMap_3_r3_10 --filter-founders --make-bed --out HapMap_3_r3_11
./plink --bfile HapMap_3_r3_11 --extract indepSNP.prune.in --genome --min 0.2 --out pihat_min0.2_in_founders
./plink --bfile HapMap_3_r3_11 --missing
echo "13291 NA07045" > 0.2_low_call_rate_pihat.txt   # sibling with higher missingness
./plink --bfile HapMap_3_r3_11 --remove 0.2_low_call_rate_pihat.txt --make-bed --out HapMap_3_r3_12

##################### 2. POPULATION STRATIFICATION #####################
# 1000 Genomes Phase 3 (GRCh37, no singletons, no INFO) from https://www.cog-genomics.org/plink/2.0/resources

mv all_phase3_ns.pgen.zst all_phase3.pgen.zst
mv all_phase3_ns_noannot.pvar.zst all_phase3.pvar.zst
mv phase3_corrected.psam all_phase3.psam
./plink2 --zst-decompress all_phase3.pgen.zst all_phase3.pgen

awk '{print $2}' HapMap_3_r3_12.bim > HapMap_SNPs.txt
./plink2 --pfile all_phase3 vzs --chr 1-22 --snps-only --max-alleles 2 \
  --extract HapMap_SNPs.txt --remove deg2_phase3.king.cutoff.out.id --make-bed --out 1kG_phase3

# QC on 1000 Genomes
./plink --bfile 1kG_phase3 --geno 0.2  --allow-no-sex --make-bed --out 1kG_MDS
./plink --bfile 1kG_MDS    --mind 0.2  --allow-no-sex --make-bed --out 1kG_MDS2
./plink --bfile 1kG_MDS2   --geno 0.02 --allow-no-sex --make-bed --out 1kG_MDS3
./plink --bfile 1kG_MDS3   --mind 0.02 --allow-no-sex --make-bed --out 1kG_MDS4
./plink --bfile 1kG_MDS4   --maf 0.05  --allow-no-sex --make-bed --out 1kG_MDS5

# Match SNPs, positions, reference allele and strand
./plink --bfile 1kG_MDS5 --extract HapMap_SNPs.txt --make-bed --out 1kG_MDS6
awk '{print$2}' 1kG_MDS6.bim > 1kG_MDS6_SNPs.txt
./plink --bfile HapMap_3_r3_12 --extract 1kG_MDS6_SNPs.txt --recode --make-bed --out HapMap_MDS
awk '{print$2,$4}' HapMap_MDS.map > buildhapmap.txt
./plink --bfile 1kG_MDS6 --update-map buildhapmap.txt --make-bed --out 1kG_MDS7
awk '{print$2,$5}' 1kG_MDS7.bim > 1kg_ref-list.txt
./plink --bfile HapMap_MDS --reference-allele 1kg_ref-list.txt --make-bed --out HapMap-adj
awk '{print$2,$5,$6}' 1kG_MDS7.bim > 1kGMDS7_tmp
awk '{print$2,$5,$6}' HapMap-adj.bim > HapMap-adj_tmp
sort 1kGMDS7_tmp HapMap-adj_tmp | uniq -u > all_differences.txt
awk '{print$1}' all_differences.txt | sort -u > flip_list.txt
./plink --bfile HapMap-adj --flip flip_list.txt --reference-allele 1kg_ref-list.txt --make-bed --out corrected_hapmap
awk '{print$2,$5,$6}' corrected_hapmap.bim > corrected_hapmap_tmp
sort 1kGMDS7_tmp corrected_hapmap_tmp | uniq -u | awk '{print$1}' | sort -u > uncorresponding_SNPs.txt
./plink --bfile corrected_hapmap --exclude uncorresponding_SNPs.txt --make-bed --out HapMap_MDS2
./plink --bfile 1kG_MDS7 --exclude uncorresponding_SNPs.txt --make-bed --out 1kG_MDS8

# Merge and run MDS
./plink --bfile HapMap_MDS2 --bmerge 1kG_MDS8.bed 1kG_MDS8.bim 1kG_MDS8.fam --allow-no-sex --make-bed --out MDS_merge2
printf "rs3976557\nrs1640558\n" > chr_mismatch.txt   # SNPs mapped to different chromosomes
./plink --bfile MDS_merge2 --exclude chr_mismatch.txt --extract indepSNP.prune.in --genome --out MDS_merge2
./plink --bfile MDS_merge2 --read-genome MDS_merge2.genome --cluster --mds-plot 10 --out MDS_merge2

# Population labels and plot (MDS_5pop.R: five current super-populations)
awk 'NR>1 {print "0",$1,$5}' all_phase3.psam > racefile_1kG.txt
awk '{print $1,$2,"OWN"}' HapMap_MDS2.fam > racefile_own.txt
cat racefile_1kG.txt racefile_own.txt | sed '1i\
FID IID race
' > racefile.txt
Rscript --no-save MDS_5pop.R

# Keep European-ancestry samples and make covariates
awk 'NR>1 && $1!=0 && $4<-0.03 && $5<-0.06 {print $1,$2}' MDS_merge2.mds > EUR_MDS_merge2
./plink --bfile HapMap_3_r3_12 --keep EUR_MDS_merge2 --make-bed --out HapMap_3_r3_13
./plink --bfile HapMap_3_r3_13 --extract indepSNP.prune.in --genome --out HapMap_3_r3_13
./plink --bfile HapMap_3_r3_13 --read-genome HapMap_3_r3_13.genome --cluster --mds-plot 10 --out HapMap_3_r3_13_mds
awk '{print$1, $2, $4, $5, $6, $7, $8, $9, $10, $11, $12, $13}' HapMap_3_r3_13_mds.mds > covar_mds.txt

########################## 3. ASSOCIATION ##########################

./plink --bfile HapMap_3_r3_13 --assoc --out assoc_results
./plink --bfile HapMap_3_r3_13 --covar covar_mds.txt --logistic --hide-covar --out logistic_results
awk '$9!="NA"' logistic_results.assoc.logistic > logistic_results.assoc_2.logistic

Rscript -e 'install.packages("qqman", repos="https://cloud.r-project.org")'
sed -i '' -e '/install.packages/d' -e 's/,lib.loc="~"//' Manhattan_plot.R QQ_plot.R
Rscript --no-save Manhattan_plot.R
Rscript --no-save QQ_plot.R
