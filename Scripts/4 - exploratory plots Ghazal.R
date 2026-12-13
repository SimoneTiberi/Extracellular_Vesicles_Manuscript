setwd("~/Desktop/Emato")
library(ggplot2)

rm(list =ls())
load("scripts/RData/data_Ghazal.RData")
Gene_counts = txi_gene$counts
colnames(Gene_counts) = samples

sort(round(colSums(Gene_counts)/10^6, 2))

cols = ifelse(group == "PV", "pink",
              ifelse(group == "ET", "darkgreen","blue"))

# 2D MDS plot based on Gene-level counts:
library(edgeR);
dd = DGEList(counts = Gene_counts, samples = samples)
dd = calcNormFactors(dd)
m3 = plotMDS(dd, labels = samples, col = cols, main = "MDS")

pdf("scripts/images/Ghazal/Exploratory/MDS.pdf",         # File name
    width = 8, height = 8)          # Paper size
plotMDS(dd, labels = group, col = cols, main = "MDS")
# Closing the graphical device
dev.off() 

logcounts = cpm(dd, log = TRUE)
colnames(logcounts) = samples

# PCA plot:
library(ggfortify)
pca = prcomp(t(logcounts))
rownames(pca$x) = group
pdf("scripts/images/Ghazal/Exploratory/PCA.pdf",         # File name
    width = 8, height = 8)          # Paper size
autoplot( pca, col = cols, 
          label = TRUE) + theme_bw()
dev.off() 

# k-means clustering:
km = kmeans(t(logcounts), 2, nstart = 100, iter.max = 1000)
table(km$cluster, group)
# mixed

km = kmeans(t(logcounts), 3, nstart = 100, iter.max = 1000)
table(km$cluster, group)
# mixed

# heatmap based on the most variable TRANSCRIPTS:
var_genes = apply(logcounts, 1, var)
# we select the 2*10^3 most variable log-cpm
select_var = names(sort(var_genes, decreasing=TRUE))[1:2000]
# Subset logcounts matrix (only keep the most variables log-cpm)
highly_variable_lcpm = logcounts[select_var,]
library(corrplot); library( gplots) 
# we apply a hierarchical clustering on the samples and on the rows.
colnames(highly_variable_lcpm) = group
pdf("scripts/images/Ghazal/Exploratory/heatmap.pdf",         # File name
    width = 8, height = 8)          # Paper size
heatmap.2(highly_variable_lcpm, trace="none", 
          main="Top 2000 variable Genes")
dev.off() 


# 20 and 100 never mix in the same branch (except for the 2 outliers)
# 20 vs. 100 K difference bigger than BO vs. HD

# Correlation plots between samples's expression patterns:
colnames( logcounts ) = group
logcounts = logcounts[,order(group)]
corrplot(cor(logcounts), method="color" )

pdf("scripts/images/Ghazal/Exploratory/Corrrelation.pdf",         # File name
    width = 8, height = 8)          # Paper size
corrplot( cor(logcounts), method="color" )
dev.off() 

# Small overall difference between the 3 cathegories

# AVERAGE logcounts ACROSS SAMPLESS
avg_logcounts = sapply( levels(group), function(gr){
  sel = group == gr
  rowMeans(logcounts[,sel])
})
colnames(avg_logcounts) = levels(group)
corrplot( cor(avg_logcounts),
          method = "pie")


pdf("scripts/images/Ghazal/Exploratory/Corrrelation_groups.pdf",         # File name
    width = 8, height = 8)          # Paper size
corrplot( cor(avg_logcounts),
          method = "pie")
dev.off() 
