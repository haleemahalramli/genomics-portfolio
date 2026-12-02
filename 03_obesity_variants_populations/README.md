# Obesity variants across populations

Effect-allele frequencies of 10 established obesity variants across ancestry groups in gnomAD v4, with a focus on the Middle Eastern group as the closest available proxy for North African populations.

![Heatmap of effect-allele frequencies](obesity_heatmap.png)

## Why compare populations?

Most obesity variants were discovered in genome-wide association studies of people of European ancestry. Before these variants can be used to study obesity in other populations, it is useful to know how common their effect alleles are elsewhere. I compared 10 variants in MC4R, FTO, ADRB3, PCSK1, UCP1 and UCP3 across eight ancestry groups.

## Variants

| Gene | Variant | Effect allele | gnomAD variant (GRCh38) |
|---|---|---|---|
| MC4R | rs17782313 | C | 18-60183864-T-C |
| MC4R | rs12970134 | A | 18-60217517-G-A |
| MC4R | rs571312 | A | 18-60172536-C-A |
| MC4R | rs2229616 (V103I) | T (protective) | 18-60372043-C-T |
| FTO | rs9939609 | A | 16-53786615-T-A |
| ADRB3 | rs4994 | Arg64 | 8-37966280-A-G |
| PCSK1 | rs6232 | Asp221 | 5-96416081-T-C |
| PCSK1 | rs6235 | Thr690 | 5-96393194-C-G |
| UCP1 | rs1800592 | −3826G | 4-140572807-T-C |
| UCP3 | rs1800849 | −55T | 11-74009120-G-A |

ADRB3, PCSK1, UCP1 and UCP3 lie on the reverse strand, so their effect alleles appear as the complementary base in gnomAD's forward-strand coordinates.

## Methods

1. `obesity_gnomad.py` queries the public gnomAD GraphQL API (v4, genomes) for each rsID. Where an rsID has more than one alternative allele, it retrieves each single-nucleotide allele separately. It saves allele counts and frequencies per ancestry group to `gnomad_af.csv`.
2. `heatmap.R` selects the effect allele for each variant, builds `risk_allele_table.csv` and draws `obesity_heatmap.png` / `.pdf` (base R, no extra packages).

To reproduce:

```
python3 obesity_gnomad.py
Rscript heatmap.R
```

## Results

- **UCP1 −3826G (rs1800592)** varied most: 0.25 in non-Finnish Europeans and 0.28 in Middle Easterners, but 0.66 in Africans.
- **FTO rs9939609 A** was common in most groups (0.38 to 0.51) but rare in East Asians (0.15).
- **MC4R:** the three common risk alleles had similar frequencies within most groups, reflecting strong linkage disequilibrium (LD). In Africans, rs571312 (0.34) and rs12970134 (0.14) diverged, consistent with the weaker LD seen in 1000 Genomes African samples (r² 0.10 to 0.22; see `02_MC4R_populations`).
- Middle Eastern MC4R risk-allele frequencies (0.27 to 0.30) were slightly higher than European ones (0.23 to 0.26).
- **UCP3 −55T (rs1800849)** was least common in Middle Easterners (0.12) and most common in Finns (0.38).
- **PCSK1 rs6232** was rare in every group.

## Interpretation

These differences are likely to reflect population history. Genetic drift during the out-of-Africa migration explains why African samples differ most, both in allele frequencies and in LD structure. Natural selection on thermogenesis genes such as UCP1 has also been proposed, but this analysis cannot test it. Because LD differs between populations, a variant that tags a causal allele in Europeans may not tag it elsewhere, so associations found in European cohorts should not be assumed to transfer.

## Limitations

- The gnomAD Middle Eastern group includes only about 150 people and is not specifically North African.
- Allele frequency is not effect size.
- Most effect alleles were defined in European studies, and findings for UCP3 −55T are inconsistent across studies.

## Conclusion

Obesity-variant frequencies differ substantially across ancestries, and North African populations remain poorly represented in public data. Genotyping these variants directly in North African cohorts, alongside measured obesity traits, would show whether European-derived risk alleles carry the same weight there.

## Data source

Genome Aggregation Database (gnomAD) v4, genomes (dataset `gnomad_r4`), accessed December 2026: https://gnomad.broadinstitute.org. Cite gnomAD as recommended on its "Terms and data information" page.

## Files

| File | Contents |
|---|---|
| `obesity_gnomad.py` | Downloads allele frequencies from gnomAD |
| `heatmap.R` | Builds the table and heatmap |
| `gnomad_af.csv` | Raw gnomAD output |
| `risk_allele_table.csv` | Effect-allele frequency table |
| `obesity_heatmap.png` / `.pdf` | Figure |
