data <- read.table("MDS_merge2.mds", header=TRUE)
race <- read.table("racefile.txt", header=TRUE)
d <- merge(data, race, by=c("IID","FID"))
d <- d[order(d$race=="OWN"),]
cols <- c(EUR="green", EAS="red", SAS="orange", AMR="purple", AFR="blue", OWN="black")
pdf("MDS_5pop.pdf", width=7, height=7)
plot(d$C1, d$C2, col=cols[as.character(d$race)],
     pch=ifelse(d$race=="OWN",3,1), cex=ifelse(d$race=="OWN",0.7,0.5),
     xlab="MDS Component 1", ylab="MDS Component 2")
legend("topright", legend=names(cols), col=cols, pch=c(1,1,1,1,1,3), bty="o")
dev.off()
table(d$race)
