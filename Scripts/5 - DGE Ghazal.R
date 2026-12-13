setwd("~/Desktop/Emato")
library(ggplot2)

########################################################################################
# HD vs. ET
########################################################################################
rm(list =ls())
load("scripts/RData/data_Ghazal.RData")
ls()

# select group to test:
group
sel = group %in% c("HD", "ET")
samples = samples[sel]; samples
group = factor(group[sel], levels = c("HD", "ET")); group
table(group)

cts     = txi_gene$counts[,sel]
normMat = txi_gene$length[,sel]
normMat = normMat/exp(rowMeans(log(normMat)))
normCts = cts/normMat
rm(txi_gene)
# We compute a normalization factor (to add as an offset in the NB) for the average transcript length.
# see: https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html
# Section: Use with downstream Bioconductor DGE packages

library(edgeR)
set.seed(169612)
eff.lib = calcNormFactors(normCts) * colSums(normCts)
normMat = sweep(normMat, 2, eff.lib, "*")
normMat = log(normMat)
y = DGEList(cts, group = group)
y = scaleOffset(y, normMat)

# filtering
design = model.matrix(~ group)
design # design matrix of our model, the only covariate is the group (A or B)
keep = filterByExpr(y, design)
mean(keep); sum(keep)
y = y[keep, ]
# norm.factors column - a gene and sample specific offset was created to account for the average transcript length.

y = estimateDisp(y, design)

# To perform likelihood ratio test, edgeR applies a glm model, keeping fixed the gene dispersions to the estimated values.
fit = glmFit(y, design)
design
lrt = glmLRT(fit, coef=2) # coef specifies the coefficient to test.
lrt

# check the counts for the top genes:
res = topTags(lrt, sort.by="PValue", n = Inf)

table(res$table$FDR < 0.01)
# ~ 13 significant genes
mean(res$table$FDR < 0.01) * 100
# 0.1% significant results.
hist(res$table$PValue)

plotBCV(y)
# plotSmear(y)

save(lrt, res, file = "scripts/RData/Ghazal_DGE_HD_vs_ET.RData")

# match gene name and description:
gene = rownames(res$table)
res$table$gene = gene
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol", "description"),
               values=gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name", "description")
dim(res$table); dim(G_list)
res$table = merge(res$table, G_list, by = "gene", all.x = TRUE)
dim(res$table)
res$table = res$table[order(res$table$PValue), ]

library(EnhancedVolcano)
EnhancedVolcano(res$table,
                lab = res$table$gene_name,
                x = 'logFC',
                y = 'PValue')
ggsave("scripts/Images/Ghazal/DGE/Volcano_HD_vs_ET.pdf",
       width = 8,
       height = 8)

# plot CPM:
CPM = cpm(y$counts, log = FALSE)
colSums(CPM)
par(mfrow = c(3,3))
ordering = order(group)
group[ordering]

for(i in 1:27){
  gene = res$table$gene[i]
  sel = which(rownames(CPM) == gene)
  y = CPM[sel, ordering ]
  plot(y = y,
       # x = group,
       x = factor(seq_along(samples)),
       ylab = "CPMs",
       xlab = "samples",
       ylim = c(0, max(y)),
       main = res$table$gene_name[i])
  abline(v = sum(group[ordering] == group[ordering][1]) + 0.5,
         col = "gray")
  abline(h = 0, col = "gray")
  # main represents the raking of the gene
}

pdf("scripts/images/Ghazal/DGE/boxplots_HD_vs_ET.pdf",         # File name
    width = 12, height = 12)          # Paper size
par(mfrow = c(5,5))
for(i in 1:25){
  gene = res$table$gene[i]
  sel = which(rownames(CPM) == gene)
  y = CPM[sel, ]
  plot(y = y,
       x = group,
       ylab = "CPMs",
       xlab = "groups",
       ylim = c(0, max(y)),
       main = res$table$gene_name[i],
       col  = c("darkgreen", "blue"))
  abline(h = 0, col = "gray")
  # main represents the raking of the gene
}
dev.off() 

### Save results:
DF = res$table
colnames(DF)[2] = "log2FC"

sel_A = group %in% levels(group)[1]
avg_cpm = data.frame( gene = rownames(CPM),
                      rowMeans(CPM[,sel_A]),
                      rowMeans(CPM[,!sel_A]),
                      CPM)
colnames(avg_cpm)[2:3] = paste0("Avg_CPM_", levels(group))
colnames(avg_cpm)[-c(1:3)] = paste0("CPM_", samples)
DF = merge(DF, avg_cpm, by = "gene")

DF = DF[order(DF$PValue), ]
head(DF)

DF = DF[, c(1, 7:8, 5:6,2,9:ncol(DF)) ]
head(DF)

openxlsx::write.xlsx(DF, file = "scripts/results/Ghazal/DGE_HD_vs_ET.xlsx")



########################################################################################
# HD vs. PV
########################################################################################
rm(list =ls())
load("scripts/RData/data_Ghazal.RData")
ls()

# select group to test:
group
sel = group %in% c("HD", "PV")
samples = samples[sel]; samples
group = factor(group[sel], levels = c("HD", "PV")); group
table(group)

cts     = txi_gene$counts[,sel]
normMat = txi_gene$length[,sel]
normMat = normMat/exp(rowMeans(log(normMat)))
normCts = cts/normMat
rm(txi_gene)
# We compute a normalization factor (to add as an offset in the NB) for the average transcript length.
# see: https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html
# Section: Use with downstream Bioconductor DGE packages

library(edgeR)
set.seed(169612)
eff.lib = calcNormFactors(normCts) * colSums(normCts)
normMat = sweep(normMat, 2, eff.lib, "*")
normMat = log(normMat)
y = DGEList(cts, group = group)
y = scaleOffset(y, normMat)

# filtering
design = model.matrix(~ group)
design # design matrix of our model, the only covariate is the group (A or B)
keep = filterByExpr(y, design)
mean(keep); sum(keep)
y = y[keep, ]
# norm.factors column - a gene and sample specific offset was created to account for the average transcript length.

y = estimateDisp(y, design)

# To perform likelihood ratio test, edgeR applies a glm model, keeping fixed the gene dispersions to the estimated values.
fit = glmFit(y, design)
design
lrt = glmLRT(fit, coef=2) # coef specifies the coefficient to test.
lrt

# check the counts for the top genes:
res = topTags(lrt, sort.by="PValue", n = Inf)

table(res$table$FDR < 0.01)
# ~ 44 significant genes
mean(res$table$FDR < 0.01) * 100
# 0.4% significant results.
hist(res$table$PValue)

plotBCV(y)
# plotSmear(y)

save(lrt, res, file = "scripts/RData/Ghazal_DGE_HD_vs_PV.RData")

# match gene name and description:
gene = rownames(res$table)
res$table$gene = gene
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol", "description"),
               values=gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name", "description")
dim(res$table); dim(G_list)
res$table = merge(res$table, G_list, by = "gene", all.x = TRUE)
dim(res$table)
res$table = res$table[order(res$table$PValue), ]

library(EnhancedVolcano)
EnhancedVolcano(res$table,
                lab = res$table$gene_name,
                x = 'logFC',
                y = 'PValue')
ggsave("scripts/Images/Ghazal/DGE/Volcano_HD_vs_PV.pdf",
       width = 8,
       height = 8)

# plot CPM:
CPM = cpm(y$counts, log = FALSE)
colSums(CPM)
par(mfrow = c(3,3))
ordering = order(group)
group[ordering]

for(i in 1:27){
  gene = res$table$gene[i]
  sel = which(rownames(CPM) == gene)
  y = CPM[sel, ordering ]
  plot(y = y,
       # x = group,
       x = factor(seq_along(samples)),
       ylab = "CPMs",
       xlab = "samples",
       ylim = c(0, max(y)),
       main = res$table$gene_name[i])
  abline(v = sum(group[ordering] == group[ordering][1]) + 0.5,
         col = "gray")
  abline(h = 0, col = "gray")
  # main represents the raking of the gene
}

pdf("scripts/images/Ghazal/DGE/boxplots_HD_vs_PV.pdf",         # File name
    width = 12, height = 12)          # Paper size
par(mfrow = c(5,5))
for(i in 1:25){
  gene = res$table$gene[i]
  sel = which(rownames(CPM) == gene)
  y = CPM[sel, ]
  plot(y = y,
       x = group,
       ylab = "CPMs",
       xlab = "groups",
       ylim = c(0, max(y)),
       main = res$table$gene_name[i],
       col  = c("blue", "pink"))
  abline(h = 0, col = "gray")
  # main represents the raking of the gene
}
dev.off() 

### Save results:
DF = res$table
colnames(DF)[2] = "log2FC"

sel_A = group %in% levels(group)[1]
avg_cpm = data.frame( gene = rownames(CPM),
                      rowMeans(CPM[,sel_A]),
                      rowMeans(CPM[,!sel_A]),
                      CPM)
colnames(avg_cpm)[2:3] = paste0("Avg_CPM_", levels(group))
colnames(avg_cpm)[-c(1:3)] = paste0("CPM_", samples)
DF = merge(DF, avg_cpm, by = "gene")

DF = DF[order(DF$PValue), ]
head(DF)

DF = DF[, c(1, 7:8, 5:6,2,9:ncol(DF)) ]
head(DF)

openxlsx::write.xlsx(DF, file = "scripts/results/Ghazal/DGE_HD_vs_PV.xlsx")


########################################################################################
# ET vs. PV
########################################################################################
rm(list =ls())
load("scripts/RData/data_Ghazal.RData")
ls()

# select group to test:
group
sel = group %in% c("ET", "PV")
samples = samples[sel]; samples
group = factor(group[sel]); group
table(group)

cts     = txi_gene$counts[,sel]
normMat = txi_gene$length[,sel]
normMat = normMat/exp(rowMeans(log(normMat)))
normCts = cts/normMat
rm(txi_gene)
# We compute a normalization factor (to add as an offset in the NB) for the average transcript length.
# see: https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html
# Section: Use with downstream Bioconductor DGE packages

library(edgeR)
set.seed(169612)
eff.lib = calcNormFactors(normCts) * colSums(normCts)
normMat = sweep(normMat, 2, eff.lib, "*")
normMat = log(normMat)
y = DGEList(cts, group = group)
y = scaleOffset(y, normMat)

# filtering
design = model.matrix(~ group)
design # design matrix of our model, the only covariate is the group (A or B)
keep = filterByExpr(y, design)
mean(keep); sum(keep)
y = y[keep, ]
# norm.factors column - a gene and sample specific offset was created to account for the average transcript length.

y = estimateDisp(y, design)

# To perform likelihood ratio test, edgeR applies a glm model, keeping fixed the gene dispersions to the estimated values.
fit = glmFit(y, design)
design
lrt = glmLRT(fit, coef=2) # coef specifies the coefficient to test.
lrt

# check the counts for the top genes:
res = topTags(lrt, sort.by="PValue", n = Inf)

table(res$table$FDR < 0.01)
# ~ 0 significant genes
mean(res$table$FDR < 0.01) * 100
# 0% significant results.
hist(res$table$PValue)

plotBCV(y)
# plotSmear(y)

save(lrt, res, file = "scripts/RData/Ghazal_DGE_ET_vs_PV.RData")

# match gene name and description:
gene = rownames(res$table)
res$table$gene = gene
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol", "description"),
               values=gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name", "description")
dim(res$table); dim(G_list)
res$table = merge(res$table, G_list, by = "gene", all.x = TRUE)
dim(res$table)
res$table = res$table[order(res$table$PValue), ]

library(EnhancedVolcano)
EnhancedVolcano(res$table,
                lab = res$table$gene_name,
                x = 'logFC',
                y = 'PValue')
ggsave("scripts/Images/Ghazal/DGE/Volcano_ET_vs_PV.pdf",
       width = 8,
       height = 8)

# plot CPM:
CPM = cpm(y$counts, log = FALSE)
colSums(CPM)
par(mfrow = c(3,3))
ordering = order(group)
group[ordering]
for(i in 1:27){
  gene = res$table$gene[i]
  sel = which(rownames(CPM) == gene)
  y = CPM[sel, ordering ]
  plot(y = y,
       # x = group,
       x = factor(seq_along(samples)),
       ylab = "CPMs",
       xlab = "samples",
       ylim = c(0, max(y)),
       main = res$table$gene_name[i])
  abline(v = sum(group[ordering] == group[ordering][1]) + 0.5,
         col = "gray")
  abline(h = 0, col = "gray")
  # main represents the raking of the gene
}

pdf("scripts/images/Ghazal/DGE/boxplots_ET_vs_PV.pdf",         # File name
    width = 12, height = 12)          # Paper size
par(mfrow = c(5,5))
for(i in 1:25){
  gene = res$table$gene[i]
  sel = which(rownames(CPM) == gene)
  y = CPM[sel, ]
  plot(y = y,
       x = group,
       ylab = "CPMs",
       xlab = "groups",
       ylim = c(0, max(y)),
       main = res$table$gene_name[i],
       col  = c("darkgreen", "pink"))
  abline(h = 0, col = "gray")
  # main represents the raking of the gene
}
dev.off() 

### Save results:
DF = res$table
colnames(DF)[2] = "log2FC"

sel_A = group %in% levels(group)[1]
avg_cpm = data.frame( gene = rownames(CPM),
                      rowMeans(CPM[,sel_A]),
                      rowMeans(CPM[,!sel_A]),
                      CPM)
colnames(avg_cpm)[2:3] = paste0("Avg_CPM_", levels(group))
colnames(avg_cpm)[-c(1:3)] = paste0("CPM_", samples)
DF = merge(DF, avg_cpm, by = "gene")

DF = DF[order(DF$PValue), ]
head(DF)

DF = DF[, c(1, 7:8, 5:6,2,9:ncol(DF)) ]
head(DF)

openxlsx::write.xlsx(DF, file = "scripts/results/Ghazal/DGE_ET_vs_PV.xlsx")



# Some conclusions:
# ET > HD
# PV > HD
# PV = ET

########################################################################################
# HD vs. disease
########################################################################################
rm(list =ls())
load("scripts/RData/data_Ghazal.RData")
ls()

# select group to test:
group
samples = samples; samples
group = ifelse(group == "HD", "HD", "diseased")
group = factor(group, levels = c("HD", "diseased")); group
table(group)

cts     = txi_gene$counts
normMat = txi_gene$length
normMat = normMat/exp(rowMeans(log(normMat)))
normCts = cts/normMat
rm(txi_gene)
# We compute a normalization factor (to add as an offset in the NB) for the average transcript length.
# see: https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html
# Section: Use with downstream Bioconductor DGE packages

library(edgeR)
set.seed(169612)
eff.lib = calcNormFactors(normCts) * colSums(normCts)
normMat = sweep(normMat, 2, eff.lib, "*")
normMat = log(normMat)
y = DGEList(cts, group = group)
y = scaleOffset(y, normMat)

# filtering
design = model.matrix(~ group)
design # design matrix of our model, the only covariate is the group (A or B)
keep = filterByExpr(y, design)
mean(keep); sum(keep)
y = y[keep, ]
# norm.factors column - a gene and sample specific offset was created to account for the average transcript length.

y = estimateDisp(y, design)

# To perform likelihood ratio test, edgeR applies a glm model, keeping fixed the gene dispersions to the estimated values.
fit = glmFit(y, design)
design
lrt = glmLRT(fit, coef=2) # coef specifies the coefficient to test.
lrt

# check the counts for the top genes:
res = topTags(lrt, sort.by="PValue", n = Inf)

table(res$table$FDR < 0.01)
# ~ 28 significant genes
mean(res$table$FDR < 0.01) * 100
# 0.1% significant results.
hist(res$table$PValue)

plotBCV(y)
# plotSmear(y)

save(lrt, res, file = "scripts/RData/Ghazal_DGE_HD_vs_diseased.RData")

# match gene name and description:
gene = rownames(res$table)
res$table$gene = gene
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol", "description"),
               values=gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name", "description")
dim(res$table); dim(G_list)
res$table = merge(res$table, G_list, by = "gene", all.x = TRUE)
dim(res$table)
res$table = res$table[order(res$table$PValue), ]

library(EnhancedVolcano)
EnhancedVolcano(res$table,
                lab = res$table$gene_name,
                x = 'logFC',
                y = 'PValue')
ggsave("scripts/Images/Ghazal/DGE/Volcano_HD_vs_diseased.pdf",
       width = 8,
       height = 8)

# plot CPM:
CPM = cpm(y$counts, log = FALSE)
colSums(CPM)
par(mfrow = c(3,3))
ordering = order(group)
group[ordering]

for(i in 1:27){
  gene = res$table$gene[i]
  sel = which(rownames(CPM) == gene)
  y = CPM[sel, ordering ]
  plot(y = y,
       # x = group,
       x = factor(seq_along(samples)),
       ylab = "CPMs",
       xlab = "samples",
       ylim = c(0, max(y)),
       main = res$table$gene_name[i])
  abline(v = sum(group[ordering] == group[ordering][1]) + 0.5,
         col = "gray")
  abline(h = 0, col = "gray")
  # main represents the raking of the gene
}

pdf("scripts/images/Ghazal/DGE/boxplots_HD_vs_diseased.pdf",         # File name
    width = 12, height = 12)          # Paper size
par(mfrow = c(5,5))
for(i in 1:25){
  gene = res$table$gene[i]
  sel = which(rownames(CPM) == gene)
  y = CPM[sel, ]
  plot(y = y,
       x = group,
       ylab = "CPMs",
       xlab = "groups",
       ylim = c(0, max(y)),
       main = res$table$gene_name[i],
       col  = c("brown", "blue"))
  abline(h = 0, col = "gray")
  # main represents the raking of the gene
}
dev.off() 

### Save results:
DF = res$table
colnames(DF)[2] = "log2FC"

sel_A = group %in% levels(group)[1]
avg_cpm = data.frame( gene = rownames(CPM),
                      rowMeans(CPM[,sel_A]),
                      rowMeans(CPM[,!sel_A]),
                      CPM)
colnames(avg_cpm)[2:3] = paste0("Avg_CPM_", levels(group))
colnames(avg_cpm)[-c(1:3)] = paste0("CPM_", samples)
DF = merge(DF, avg_cpm, by = "gene")

DF = DF[order(DF$PValue), ]
head(DF)

DF = DF[, c(1, 7:8, 5:6,2,9:ncol(DF)) ]
head(DF)

openxlsx::write.xlsx(DF, file = "scripts/results/Ghazal/DGE_HD_vs_diseased.xlsx")


