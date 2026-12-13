setwd("~/Desktop/Emato")
library(ggplot2)

########################################################################################
# HD vs. ET
########################################################################################
rm(list = ls())
load("scripts/RData/Ghazal_DTU_HD_vs_ET.RData")

genes = res_gene$gene[res_gene$qval<0.01]
length(genes)
# 0

genes_05 = res_gene$gene[res_gene$qval<0.05]
length(genes_05)
# 0

########################################################################################
# HD vs. PV
########################################################################################
rm(list = ls())
load("scripts/RData/Ghazal_DTU_HD_vs_PV.RData")

genes = res_gene$gene[res_gene$qval<0.01]
length(genes)
# 0

genes_05 = res_gene$gene[res_gene$qval<0.05]
length(genes_05)
# 0

########################################################################################
# ET vs. PV
########################################################################################
rm(list = ls())
load("scripts/RData/Ghazal_DTU_ET_vs_PV.RData")

# increase threshold to 0.1 for Ghazal:
genes = res_gene$gene[res_gene$qval<0.01]
length(genes)
# 0

# no significant genes:
genes_05 = res_gene$gene[res_gene$qval<0.05]
length(genes_05)
# 0

########################################################################################
# HD vs. diseased?
########################################################################################
rm(list = ls())
load("scripts/RData/Ghazal_DTU_HD_vs_diseased.RData")

genes = res_gene$gene[res_gene$qval<0.01]
length(genes)
# 0

genes_05 = res_gene$gene[res_gene$qval<0.05]
length(genes_05)
# 0
