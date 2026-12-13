setwd("~/Desktop/Emato")
########################################################################################
# Ghazal
########################################################################################
rm(list = ls())
load("scripts/RData/Ghazal_DGE_HD_vs_ET.RData")
res_1 = data.frame(gene = rownames(res$table), HD_vs_ET = res$table$FDR ); rm(res); rm(lrt)
load("scripts/RData/Ghazal_DGE_HD_vs_PV.RData")
res_2 = data.frame(gene = rownames(res$table), HD_vs_PV = res$table$FDR ); rm(res); rm(lrt)
load("scripts/RData/Ghazal_DGE_ET_vs_PV.RData")
res_3 = data.frame(gene = rownames(res$table), ET_vs_PV = res$table$FDR ); rm(res); rm(lrt)

RES = merge(res_1, res_2, by = "gene")
RES = merge(RES, res_3, by = "gene")

DF_upset = data.frame(HD_vs_ET = ifelse(RES$HD_vs_ET < 0.01, 1, 0),
                      HD_vs_PV = ifelse(RES$HD_vs_PV < 0.01, 1, 0),
                      ET_vs_PV = ifelse(RES$ET_vs_PV < 0.01, 1, 0) )


library(UpSetR)
a = upset(DF_upset)
pdf("scripts/Images/Ghazal/DGE/upsetR.pdf",
    width = 8,
    height = 8)
a
dev.off()


rm(list = ls())
load("scripts/RData/Ghazal_DGE_HD_vs_ET.RData")
res_1 = data.frame(gene = rownames(res$table), HD_vs_ET = res$table$FDR ); rm(res); rm(lrt)
load("scripts/RData/Ghazal_DGE_HD_vs_PV.RData")
res_2 = data.frame(gene = rownames(res$table), HD_vs_PV = res$table$FDR ); rm(res); rm(lrt)
load("scripts/RData/Ghazal_DGE_ET_vs_PV.RData")
res_3 = data.frame(gene = rownames(res$table), ET_vs_PV = res$table$FDR ); rm(res); rm(lrt)

RES = merge(res_1, res_2, by = "gene")
RES = merge(RES, res_3, by = "gene")

DF_upset = data.frame(HD_vs_ET = ifelse(RES$HD_vs_ET < 0.05, 1, 0),
                      HD_vs_PV = ifelse(RES$HD_vs_PV < 0.05, 1, 0),
                      ET_vs_PV = ifelse(RES$ET_vs_PV < 0.05, 1, 0) )


library(UpSetR)
a = upset(DF_upset)
pdf("scripts/Images/Ghazal/DGE/upsetR_005.pdf",
    width = 8,
    height = 8)
a
dev.off()
