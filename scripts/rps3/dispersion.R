# Rscript dispersion.R /path/to/source_data
library(vegan)
set.seed(42)
a <- commandArgs(trailingOnly=TRUE); stopifnot(length(a)==1)
d <- read.delim(file.path(a[1], 'bray_curtis.tsv'),row.names=1,check.names=FALSE)
m <- read.delim(file.path(a[1], 'sample_metadata.tsv'),row.names=1)
for (groups in list(c('Carbonate','Plastic','Shark_egg','ARMS'),c('Carbonate','Plastic'))) {
  md <- m[m$Substrate %in% groups,,drop=FALSE]
  x <- as.dist(as.matrix(d)[rownames(md),rownames(md)])
  bd <- betadisper(x,factor(md$Substrate),type='median',bias.adjust=TRUE,sqrt.dist=TRUE)
  print(groups); print(permutest(bd,permutations=9999))
}
sessionInfo()
