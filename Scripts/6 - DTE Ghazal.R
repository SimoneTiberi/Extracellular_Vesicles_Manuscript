setwd("~/Desktop/Emato")
library(ggplot2)
########################################################################################
# HD vs. ET
########################################################################################
rm(list =ls())
load("scripts/RData/data_transcript_Ghazal.RData")
ls()

# select group to test:
group
sel = group %in% c("HD", "ET")
samples = samples[sel]; samples
group = factor(group[sel]); group
table(group)

cts     = txi$counts[,sel]
normMat = txi$length[,sel]
normMat = normMat/exp(rowMeans(log(normMat)))
normCts = cts/normMat
rm(txi)
# We compute a normalization factor (to add as an offset in the NB) for the average transcript length.
# see: https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html
# Section: Use with downstream Bioconductor DGE packages

library(edgeR)
y = DGEList(cts, group = group)
design = model.matrix(~ group)
keep = filterByExpr(y, design)
mean(keep); sum(keep)
y = y[keep,,keep.lib.sizes=FALSE]
y = normLibSizes(y)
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
# ~ 6 transcripts
mean(res$table$FDR < 0.01) * 100
# 0.1% significant results.
hist(res$table$PValue)

plotBCV(y)
# plotSmear(y)

save(lrt, res, file = "scripts/RData/Ghazal_DTE_HD_vs_ET.RData")

########################################################################################
# HD vs. PV
########################################################################################
rm(list =ls())
load("scripts/RData/data_transcript_Ghazal.RData")
ls()

# select group to test:
group
sel = group %in% c("HD", "PV")
samples = samples[sel]; samples
group = factor(group[sel]); group
table(group)

cts     = txi$counts[,sel]
normMat = txi$length[,sel]
normMat = normMat/exp(rowMeans(log(normMat)))
normCts = cts/normMat
rm(txi)
# We compute a normalization factor (to add as an offset in the NB) for the average transcript length.
# see: https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html
# Section: Use with downstream Bioconductor DGE packages

library(edgeR)
y = DGEList(cts, group = group)
design = model.matrix(~ group)
keep = filterByExpr(y, design)
mean(keep); sum(keep)
y = y[keep,,keep.lib.sizes=FALSE]
y = normLibSizes(y)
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
# 13 transcripts
mean(res$table$FDR < 0.01) * 100
# 0.4% significant results.
hist(res$table$PValue)

plotBCV(y)
# plotSmear(y)

save(lrt, res, file = "scripts/RData/Ghazal_DTE_HD_vs_PV.RData")


########################################################################################
# ET vs. PV
########################################################################################
rm(list =ls())
load("scripts/RData/data_transcript_Ghazal.RData")
ls()

# select group to test:
group
sel = group %in% c("ET", "PV")
samples = samples[sel]; samples
group = factor(group[sel]); group
table(group)

cts     = txi$counts[,sel]
normMat = txi$length[,sel]
normMat = normMat/exp(rowMeans(log(normMat)))
normCts = cts/normMat
rm(txi)
# We compute a normalization factor (to add as an offset in the NB) for the average transcript length.
# see: https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html
# Section: Use with downstream Bioconductor DGE packages

library(edgeR)
y = DGEList(cts, group = group)
design = model.matrix(~ group)
keep = filterByExpr(y, design)
mean(keep); sum(keep)
y = y[keep,,keep.lib.sizes=FALSE]
y = normLibSizes(y)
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
# 1 transcript
mean(res$table$FDR < 0.01) * 100
# 0% significant results.
hist(res$table$PValue)

plotBCV(y)
# plotSmear(y)

save(lrt, res, file = "scripts/RData/Ghazal_DTE_ET_vs_PV.RData")
