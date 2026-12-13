setwd("~/Desktop/Other projects/Emato")
library(ggplot2)

########################################################################################
# HD vs. ET
########################################################################################
rm(list = ls())
load("scripts/RData/Ghazal_DGE_HD_vs_ET.RData")

genes = rownames(res$table)[res$table$FDR<0.01]
length(genes)
# 13

genes_05 = rownames(res$table)[res$table$FDR<0.05]
length(genes_05)
# 21

# map Ensembl ids to Entrez ids
library(clusterProfiler)
set.seed(169612)
if(FALSE){
  GGO = groupGO(gene     = genes,
                OrgDb    = 'org.Hs.eg.db',
                keyType  = 'ENSEMBL',
                ont      = "CC",
                level    = 3,
                readable = TRUE)
  #head(GGO@result[,-5], 100)
}

EGO = enrichGO(gene         = genes,
               OrgDb        = 'org.Hs.eg.db',
               keyType      = 'ENSEMBL',
               ont          = "ALL",
               pvalueCutoff = 1)
head(EGO@result[,-which(colnames(EGO@result) == "geneID")])
sum(EGO@result$p.adjust < 0.01)
# 9

EGO@result = EGO@result[order(EGO@result$p.adjust), ]
DF = EGO@result[,-which(colnames(EGO@result) == "geneID")]
class(DF)
head(DF)

DF = data.frame(ONTOLOGY = DF$ONTOLOGY,
                ID = DF$ID,
                Description = DF$Description, 
                pvalue = DF$pvalue, 
                FDR = DF$p.adjust)
dim(DF)

# add gene ids for each othology
gene = sapply(EGO@result$geneID, strsplit, "/")

gene_unique = data.frame(gene = unique(unlist(gene)))

# save gene names for each onthology.
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol"),
               values=gene_unique$gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name")
dim(gene_unique); dim(G_list)
gene_unique = merge(gene_unique, G_list, by = "gene", all.x = TRUE)
dim(gene_unique)
head(gene_unique)

gene_name = sapply(gene, function(gg){
  gene_unique$gene_name[match(gg, gene_unique$gene)]
})

DF$gene = gene
DF$gene_name = gene_name

DF = DF[order(DF$pvalue),]
openxlsx::write.xlsx(DF, file = "scripts/results/Ghazal/GO_ORA_HD_vs_ET.xlsx")


EGO_05 = enrichGO(gene      = genes_05,
                  OrgDb        = 'org.Hs.eg.db',
                  keyType      = 'ENSEMBL',
                  ont          = "ALL",    
                  pvalueCutoff = 1)
head(EGO_05@result[,-which(colnames(EGO@result) == "geneID")])
sum(EGO_05@result$p.adjust < 0.01)
# 19

rm(DF)

EGO_05@result = EGO_05@result[order(EGO_05@result$p.adjust), ]
DF = EGO_05@result[,-which(colnames(EGO_05@result) == "geneID")]
class(DF)
head(DF)

DF = data.frame(ONTOLOGY = DF$ONTOLOGY,
                ID = DF$ID,
                Description = DF$Description, 
                pvalue = DF$pvalue, 
                FDR = DF$p.adjust)
dim(DF)

# add gene ids for each othology
gene = sapply(EGO_05@result$geneID, strsplit, "/")

gene_unique = data.frame(gene = unique(unlist(gene)))

# save gene names for each onthology.
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol"),
               values=gene_unique$gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name")
dim(gene_unique); dim(G_list)
gene_unique = merge(gene_unique, G_list, by = "gene", all.x = TRUE)
dim(gene_unique)
head(gene_unique)

gene_name = sapply(gene, function(gg){
  gene_unique$gene_name[match(gg, gene_unique$gene)]
})

DF$gene = gene
DF$gene_name = gene_name

DF = DF[order(DF$pvalue),]
openxlsx::write.xlsx(DF, file = "scripts/results/Ghazal/GO_ORA_HD_vs_ET_05.xlsx")

n_show = sum(EGO@result$p.adjust <= 0.05)
n_show = min(20, n_show)
library(DOSE)
dotplot(EGO, showCategory=n_show, x = "p.adjust")
ggsave("scripts/Images/Ghazal/ORA/ORA_HD_vs_ET.pdf",
       width = 8,
       height = 8)

n_show = sum(EGO_05@result$p.adjust <= 0.05)
n_show = min(20, n_show)
dotplot(EGO_05, showCategory=n_show, x = "p.adjust")
ggsave("scripts/Images/Ghazal/ORA/ORA_005_HD_vs_ET.pdf",
       width = 8,
       height = 8)

########################################################################################
# HD vs. PV
########################################################################################
rm(list = ls())
load("scripts/RData/Ghazal_DGE_HD_vs_PV.RData")

genes = rownames(res$table)[res$table$FDR<0.01]
length(genes)
# 44

genes_05 = rownames(res$table)[res$table$FDR<0.05]
length(genes_05)
# 76

# map Ensembl ids to Entrez ids
library(clusterProfiler)
set.seed(169612)
if(FALSE){
  GGO = groupGO(gene     = genes,
                OrgDb    = 'org.Hs.eg.db',
                keyType  = 'ENSEMBL',
                ont      = "CC",
                level    = 3,
                readable = TRUE)
  #head(GGO@result[,-5], 100)
}

EGO = enrichGO(gene         = genes,
               OrgDb        = 'org.Hs.eg.db',
               keyType      = 'ENSEMBL',
               ont          = "ALL",
               pvalueCutoff = 1)
head(EGO@result[,-which(colnames(EGO@result) == "geneID")])
sum(EGO@result$p.adjust < 0.01)
# 24

EGO@result = EGO@result[order(EGO@result$p.adjust), ]
DF = EGO@result[,-which(colnames(EGO@result) == "geneID")]
class(DF)
head(DF)

DF = data.frame(ONTOLOGY = DF$ONTOLOGY,
                ID = DF$ID,
                Description = DF$Description, 
                pvalue = DF$pvalue, 
                FDR = DF$p.adjust)
dim(DF)


# add gene ids for each othology
gene = sapply(EGO@result$geneID, strsplit, "/")

gene_unique = data.frame(gene = unique(unlist(gene)))

# save gene names for each onthology.
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol"),
               values=gene_unique$gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name")
dim(gene_unique); dim(G_list)
gene_unique = merge(gene_unique, G_list, by = "gene", all.x = TRUE)
dim(gene_unique)
head(gene_unique)

gene_name = sapply(gene, function(gg){
  gene_unique$gene_name[match(gg, gene_unique$gene)]
})

DF$gene = gene
DF$gene_name = gene_name

DF = DF[order(DF$pvalue),]
openxlsx::write.xlsx(DF, file = "scripts/results/Ghazal/GO_ORA_HD_vs_PV.xlsx")


EGO_05 = enrichGO(gene      = genes_05,
                  OrgDb        = 'org.Hs.eg.db',
                  keyType      = 'ENSEMBL',
                  ont          = "ALL",
                  pvalueCutoff = 1)
head(EGO_05@result[,-which(colnames(EGO@result) == "geneID")])
sum(EGO_05@result$p.adjust < 0.01)
# 20

EGO_05@result = EGO_05@result[order(EGO_05@result$p.adjust), ]
DF = EGO_05@result[,-which(colnames(EGO_05@result) == "geneID")]
class(DF)
head(DF)

DF = data.frame(ONTOLOGY = DF$ONTOLOGY,
                ID = DF$ID,
                Description = DF$Description, 
                pvalue = DF$pvalue, 
                FDR = DF$p.adjust)
dim(DF)


# add gene ids for each othology
gene = sapply(EGO_05@result$geneID, strsplit, "/")

gene_unique = data.frame(gene = unique(unlist(gene)))

# save gene names for each onthology.
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol"),
               values=gene_unique$gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name")
dim(gene_unique); dim(G_list)
gene_unique = merge(gene_unique, G_list, by = "gene", all.x = TRUE)
dim(gene_unique)
head(gene_unique)

gene_name = sapply(gene, function(gg){
  gene_unique$gene_name[match(gg, gene_unique$gene)]
})

DF$gene = gene
DF$gene_name = gene_name

DF = DF[order(DF$pvalue),]
openxlsx::write.xlsx(DF, file = "scripts/results/Ghazal/GO_ORA_HD_vs_PV_05.xlsx")

library(DOSE)
n_show = sum(EGO@result$p.adjust <= 0.05)
n_show = min(20, n_show)
dotplot(EGO, showCategory=n_show, x = "p.adjust")
ggsave("scripts/Images/Ghazal/ORA/ORA_HD_vs_PV.pdf",
       width = 8,
       height = 8)

n_show = sum(EGO_05@result$p.adjust <= 0.05)
n_show = min(20, n_show)
dotplot(EGO_05, showCategory=n_show, x = "p.adjust")
ggsave("scripts/Images/Ghazal/ORA/ORA_005_HD_vs_PV.pdf",
       width = 8,
       height = 8)

########################################################################################
# ET vs. PV
########################################################################################
rm(list = ls())
load("scripts/RData/Ghazal_DGE_ET_vs_PV.RData")

# increase threshold to 0.1 for Ghazal:
genes = rownames(res$table)[res$table$FDR<0.01]
length(genes)
# 0

# no significant genes:
genes_05 = rownames(res$table)[res$table$FDR<0.05]
length(genes_05)
# 0


########################################################################################
# HD vs. ET
########################################################################################
rm(list = ls())
load("scripts/RData/Ghazal_DGE_HD_vs_diseased.RData")

genes = rownames(res$table)[res$table$FDR<0.01]
length(genes)
# 28

genes_05 = rownames(res$table)[res$table$FDR<0.05]
length(genes_05)
# 50

# map Ensembl ids to Entrez ids
library(clusterProfiler)
set.seed(169612)

EGO = enrichGO(gene         = genes,
               OrgDb        = 'org.Hs.eg.db',
               keyType      = 'ENSEMBL',
               ont          = "ALL",
               pvalueCutoff = 1)
head(EGO@result[,-which(colnames(EGO@result) == "geneID")])
sum(EGO@result$p.adjust < 0.01)
# 9

EGO@result = EGO@result[order(EGO@result$p.adjust), ]
DF = EGO@result[,-which(colnames(EGO@result) == "geneID")]
class(DF)
head(DF)

DF = data.frame(ONTOLOGY = DF$ONTOLOGY,
                ID = DF$ID,
                Description = DF$Description, 
                pvalue = DF$pvalue, 
                FDR = DF$p.adjust)
dim(DF)


# add gene ids for each othology
gene = sapply(EGO@result$geneID, strsplit, "/")

gene_unique = data.frame(gene = unique(unlist(gene)))

# save gene names for each onthology.
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol"),
               values=gene_unique$gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name")
dim(gene_unique); dim(G_list)
gene_unique = merge(gene_unique, G_list, by = "gene", all.x = TRUE)
dim(gene_unique)
head(gene_unique)

gene_name = sapply(gene, function(gg){
  gene_unique$gene_name[match(gg, gene_unique$gene)]
})

DF$gene = gene
DF$gene_name = gene_name

DF = DF[order(DF$pvalue),]
openxlsx::write.xlsx(DF, file = "scripts/results/Ghazal/GO_ORA_HD_vs_diseased.xlsx")


EGO_05 = enrichGO(gene      = genes_05,
                  OrgDb        = 'org.Hs.eg.db',
                  keyType      = 'ENSEMBL',
                  ont          = "ALL",    
                  pvalueCutoff = 1)
head(EGO_05@result[,-which(colnames(EGO@result) == "geneID")])
sum(EGO_05@result$p.adjust < 0.01)
# 19

rm(DF)

EGO_05@result = EGO_05@result[order(EGO_05@result$p.adjust), ]
DF = EGO_05@result[,-which(colnames(EGO_05@result) == "geneID")]
class(DF)
head(DF)

DF = data.frame(ONTOLOGY = DF$ONTOLOGY,
                ID = DF$ID,
                Description = DF$Description, 
                pvalue = DF$pvalue, 
                FDR = DF$p.adjust)
dim(DF)


# add gene ids for each othology
gene = sapply(EGO_05@result$geneID, strsplit, "/")

gene_unique = data.frame(gene = unique(unlist(gene)))

# save gene names for each onthology.
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol"),
               values=gene_unique$gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name")
dim(gene_unique); dim(G_list)
gene_unique = merge(gene_unique, G_list, by = "gene", all.x = TRUE)
dim(gene_unique)
head(gene_unique)

gene_name = sapply(gene, function(gg){
  gene_unique$gene_name[match(gg, gene_unique$gene)]
})

DF$gene = gene
DF$gene_name = gene_name

DF = DF[order(DF$pvalue),]
openxlsx::write.xlsx(DF, file = "scripts/results/Ghazal/GO_ORA_HD_vs_diseased_05.xlsx")


library(DOSE)
n_show = sum(EGO@result$p.adjust <= 0.05)
n_show = min(20, n_show)
dotplot(EGO, showCategory=n_show, x = "p.adjust")
ggsave("scripts/Images/Ghazal/ORA/ORA_HD_vs_diseased.pdf",
       width = 8,
       height = 8)

n_show = sum(EGO_05@result$p.adjust <= 0.05)
n_show = min(20, n_show)
dotplot(EGO_05, showCategory=n_show, x = "p.adjust")
ggsave("scripts/Images/Ghazal/ORA/ORA_005_HD_vs_diseased.pdf",
       width = 8,
       height = 8)