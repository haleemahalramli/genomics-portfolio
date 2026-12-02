# Project 2: risk-allele frequencies of 10 obesity variants across gnomAD ancestry groups
# Input: gnomad_af.csv (from obesity_gnomad.py). Output: risk_allele_table.csv, obesity_heatmap.pdf/png
d <- read.csv("gnomad_af.csv", stringsAsFactors = FALSE)

# Variant used for each rsID (GRCh38), its effect allele, and the label shown on the plot.
# At every site below, the gnomAD alternative allele IS the reported effect allele.
keep <- data.frame(
  variant = c("18-60183864-T-C", "18-60217517-G-A", "18-60172536-C-A", "18-60372043-C-T",
              "16-53786615-T-A", "8-37966280-A-G", "5-96416081-T-C", "5-96393194-C-G",
              "4-140572807-T-C", "11-74009120-G-A"),
  label = c("MC4R rs17782313 (C)", "MC4R rs12970134 (A)", "MC4R rs571312 (A)",
            "MC4R rs2229616 (T, V103I*)", "FTO rs9939609 (A)", "ADRB3 rs4994 (Arg64)",
            "PCSK1 rs6232 (N221D)", "PCSK1 rs6235 (S690T)", "UCP1 rs1800592 (-3826G)",
            "UCP3 rs1800849 (-55T)"),
  stringsAsFactors = FALSE)

pops  <- c("afr", "mid", "nfe", "fin", "asj", "amr", "sas", "eas")
pname <- c("African", "Middle Eastern", "European (non-Finnish)", "Finnish",
           "Ashkenazi Jewish", "Admixed American", "South Asian", "East Asian")

d <- d[d$variant_id_GRCh38 %in% keep$variant & d$pop %in% c("all", pops), ]
m <- matrix(NA, nrow(keep), length(pops) + 1,
            dimnames = list(keep$label, c("All", pname)))
n <- m
for (i in seq_len(nrow(keep))) for (j in c("all", pops)) {
  r <- d[d$variant_id_GRCh38 == keep$variant[i] & d$pop == j, ]
  col <- if (j == "all") "All" else pname[pops == j]
  if (nrow(r)) { m[i, col] <- r$alt_AF[1]; n[i, col] <- r$allele_number[1] }
}
if (any(is.na(m))) warning("Some cells are missing; check gnomad_af.csv")

write.csv(round(m, 3), "risk_allele_table.csv")
cat("Risk-allele frequencies (rows = variants, columns = ancestry groups):\n")
print(round(m, 2))
cat("\nMiddle Eastern sample size (alleles):", range(n[, "Middle Eastern"]), "\n")

draw <- function() {
  par(mar = c(10, 15, 3, 1))
  z <- t(m[nrow(m):1, ])
  pal <- colorRampPalette(c("#f7fbff", "#6baed6", "#08306b"))(100)
  image(1:nrow(z), 1:ncol(z), z, col = pal, zlim = c(0, 1), axes = FALSE, xlab = "", ylab = "",
        main = "Effect-allele frequency of obesity variants across ancestries (gnomAD v4 genomes)")
  axis(1, 1:nrow(z), rownames(z), las = 2, cex.axis = 0.8, tick = FALSE)
  axis(2, 1:ncol(z), colnames(z), las = 1, cex.axis = 0.75, tick = FALSE)
  for (x in 1:nrow(z)) for (y in 1:ncol(z)) if (!is.na(z[x, y]))
    text(x, y, sprintf("%.2f", z[x, y]), cex = 0.7, col = ifelse(z[x, y] > 0.5, "white", "black"))
  rect(which(rownames(z) == "Middle Eastern") - 0.5, 0.5,
       which(rownames(z) == "Middle Eastern") + 0.5, ncol(z) + 0.5, border = "red", lwd = 2)
  mtext("* rs2229616 T (Ile103) is protective; all other alleles shown are reported risk/effect alleles",
        side = 1, line = 8.5, cex = 0.7)
}
pdf("obesity_heatmap.pdf", width = 11, height = 7); draw(); dev.off()
png("obesity_heatmap.png", width = 1650, height = 1050, res = 150); draw(); dev.off()
cat("Saved obesity_heatmap.pdf, obesity_heatmap.png and risk_allele_table.csv\n")
