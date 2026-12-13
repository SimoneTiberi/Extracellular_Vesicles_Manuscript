setwd("~/Desktop/Emato")
########################################################################################
# HD vs. ET
########################################################################################
rm(list = ls())
load("scripts/RData/Ghazal_DGE_HD_vs_ET.RData")
res_DGE = data.frame(gene = rownames(res$table), FDR_DGE = res$table$FDR ); rm(res); rm(lrt)
load("scripts/RData/Ghazal_DTU_HD_vs_ET.RData")
res_DTU = data.frame(gene = res_gene$gene, FDR_DTU = res_gene$qval ); rm(res); rm(res_gene)

RES = merge(res_DGE, res_DTU, by = "gene")

DF_upset = data.frame(DGE = ifelse(RES$FDR_DGE < 0.1, 1, 0),
                      DTU = ifelse(RES$FDR_DTU < 0.1, 1, 0) )

table(DF_upset)
# nothing in common (DTU - 0 results)

library(UpSetR)
upset(DF_upset)

########################################################################################
# HD vs. PV
########################################################################################
rm(list = ls())
load("scripts/RData/Ghazal_DGE_HD_vs_PV.RData")
res_DGE = data.frame(gene = rownames(res$table), FDR_DGE = res$table$FDR ); rm(res); rm(lrt)
load("scripts/RData/Ghazal_DTU_HD_vs_PV.RData")
res_DTU = data.frame(gene = res_gene$gene, FDR_DTU = res_gene$qval ); rm(res); rm(res_gene)

RES = merge(res_DGE, res_DTU, by = "gene")

DF_upset = data.frame(DGE = ifelse(RES$FDR_DGE < 0.1, 1, 0),
                      DTU = ifelse(RES$FDR_DTU < 0.1, 1, 0) )
table(DF_upset)
# nothing in common (DTU - 0 results)

library(UpSetR)
upset(DF_upset)

########################################################################################
# ET vs. PV
########################################################################################
rm(list = ls())
load("scripts/RData/Ghazal_DGE_ET_vs_PV.RData")
res_DGE = data.frame(gene = rownames(res$table), FDR_DGE = res$table$FDR ); rm(res); rm(lrt)
load("scripts/RData/Ghazal_DTU_ET_vs_PV.RData")
res_DTU = data.frame(gene = res_gene$gene, FDR_DTU = res_gene$qval ); rm(res); rm(res_gene)

RES = merge(res_DGE, res_DTU, by = "gene")

DF_upset = data.frame(DGE = ifelse(RES$FDR_DGE < 0.1, 1, 0),
                      DTU = ifelse(RES$FDR_DTU < 0.1, 1, 0) )
table(DF_upset)
# nothing in common (DTU and DGE have only 2 results)

library(UpSetR)
upset(DF_upset)

