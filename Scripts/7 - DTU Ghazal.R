setwd("~/Desktop/Emato")
load("scripts/RData/data_transcript_Ghazal.RData")

# % of protein_coding vs. non-protein_coding mRNA counts:
counts = txi$counts
counts_by_group = sapply(levels(group), function(gr){
  rowSums(counts[, group == gr])
})
counts_by_group = as.data.frame(counts_by_group)
counts_by_group$transcript = rownames(counts_by_group)

# match TRANSCRIPT name and description:
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters = "ensembl_transcript_id", 
               attributes = c("ensembl_transcript_id", "transcript_biotype"),
               values = counts_by_group$transcript,
               mart = mart)
colnames(G_list) = c("transcript", "transcript_biotype")
counts_by_group = merge(counts_by_group, G_list, by = "transcript")

protein_coding = list()
for(gr in levels(group)){
  counts_split = split(counts_by_group[,gr], counts_by_group$transcript_biotype)
  counts_split = sapply(counts_split, sum)
  protein_coding[[gr]] = counts_split / sum(counts_split)
}
protein_coding = do.call(cbind, protein_coding)
colSums(protein_coding)

protein_coding["protein_coding",]

DF = data.frame(protein_coding = protein_coding["protein_coding",], 
                group = colnames(protein_coding) )
library(ggplot2)
p = ggplot(data=DF, aes(x=group, y=protein_coding)) +
  geom_bar(stat="identity", fill="steelblue")+
  theme_minimal() + labs(y = "Percentage of protein coding transcripts")
p
ggsave("scripts/Images/Ghazal/DTU/Protein_coding_transcripts.pdf",
       width = 8,
       height = 8)


protein_coding = protein_coding[ order(rowSums(protein_coding), decreasing= TRUE), ]
DF = round(100 * protein_coding, 2)

openxlsx::write.xlsx(DF, file = "scripts/results/Ghazal/Transcript_type.xlsx")
rm(DF)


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

counts = txi$counts[,sel]
# remove 0 count transcripts:
dim(counts)
counts = counts[rowSums(counts) > 0, ]
dim(counts)
colnames(counts) = samples
rm(txi)

load("scripts/RData/tx2gene.RData")
matches = match( rownames(counts), tx2gene$transcript)
gene_id = as.character( tx2gene$gene[matches] )

# remove NAs in matches:
counts = counts[!is.na(matches),]
gene_id = gene_id[!is.na(matches)]

# keep transcripts with >= 10 counts per condition (across all samples):
counts_split = split(counts, gene_id)
sel = sapply(counts_split, function(x){
  # sel samples in group A:
  sel_a = group %in% levels(group)[1]
  (sum(x[sel_a]) >= 10) & (sum(x[-sel_a]) >= 10)
})
mean(sel)
genes_kept = unique(names(sel[sel]))
length(genes_kept)
# 23018
sel = gene_id %in% genes_kept
counts = counts[sel,]
gene_id = gene_id[sel]

dim(counts); length(gene_id)

# DEXSeq:
library(DEXSeq)
set.seed(169612)

# Load truth table:
design = data.frame( row.names = samples,
                     condition = group )

dxd = DEXSeqDataSet(countData = round( counts ),
                    sampleData = design,
                    design= ~ sample + exon + condition:exon,
                    featureID = rownames(counts),
                    groupID = gene_id, 
                    transcripts = rownames(counts))

library(BiocParallel)
BPPARAM = MulticoreParam(workers=8)

dxd = estimateSizeFactors(dxd)
dxd = estimateDispersions(dxd, BPPARAM = BPPARAM)
dxd = testForDEU(dxd, reducedModel = ~sample + exon, BPPARAM = BPPARAM)

res = DEXSeqResults(dxd, independentFiltering = FALSE)

qval = perGeneQValue(res)
res_gene = data.frame(gene = names(qval), qval)

sel_a = group %in% "HD"
transcripts = rownames(counts)
RES = lapply(res_gene$gene, function(gene){
  sel = which(gene_id  == gene)
  sums_A = rowSums(counts[sel, sel_a])
  sums_B = rowSums(counts[sel, !sel_a])
  
  data.frame(gene = gene, 
             transcript = transcripts[sel],
             HD = sums_A/sum(sums_A), 
             ET = sums_B/sum(sums_B))
})
RES = do.call(rbind, RES)

res_gene = merge(res_gene, RES, by = "gene")

hist(res_gene$qval)
sum(res_gene$qval < 0.01)
# 0

save(res, res_gene,
     file = "scripts/RData/Ghazal_DTU_HD_vs_ET.RData")

# match gene name and description:
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol", "description"),
               values=res_gene$gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name", "description")
dim(res_gene); dim(G_list)
res_gene = merge(res_gene, G_list, by = "gene", all.x = TRUE)
dim(res_gene)

### Save results:
colnames(res_gene)[2] = "FDR"

res_gene = res_gene[order(res_gene$FDR), ]
rownames(res_gene) = NULL
head(res_gene)

# ADD transcript FDR 
RES_trans = data.frame(transcript = res$featureID, FDR_transcript = res$padj)

res_gene = merge(res_gene, RES_trans, by = "transcript", all.x = TRUE)
res_gene = res_gene[,c(2,3,1,8,4:7)]

# match TRANSCRIPT name and description:
#library('biomaRt')
#mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters = "ensembl_transcript_id", 
               attributes = c("ensembl_transcript_id", "transcript_biotype"),
               values = res_gene$transcript,
               mart = mart)
colnames(G_list) = c("transcript", "transcript_biotype")
dim(res_gene); dim(G_list)
res_gene = merge(res_gene, G_list, by = "transcript", all.x = TRUE)
dim(res_gene)

res_gene = res_gene[,c(1:4, 9, 5:8)]

res_gene = res_gene[order(res_gene$FDR, res_gene$gene, res_gene$FDR_transcript), ]
openxlsx::write.xlsx(res_gene, file = "scripts/results/Ghazal/Diff_Splic_HD_vs_ET.xlsx")

# Volcano plot:
RES_trans = data.frame(transcript = res$featureID, PValue = res$pvalue)
res_gene = merge(res_gene, RES_trans, by = "transcript", all.x = TRUE)
res_gene$logFC = log2( (0.01+res_gene[,7])/(0.01+res_gene[,6]) )
res_gene$logFC

library(EnhancedVolcano)
EnhancedVolcano(res_gene,
                lab = res_gene$transcript,
                x = 'logFC',
                y = 'PValue')
ggsave("scripts/Images/Ghazal/DTU/Volcano_HD_vs_ET.pdf",
       width = 8,
       height = 8)

# % of times dominant transcript is protein_coding
res_gene$transcript_biotype[is.na(res_gene$transcript_biotype)] = "NA"
res_gene_split = split(res_gene[5:7], res_gene$gene)
res_gene_split_2 = t(sapply(res_gene_split, function(x){
  c(x[ which.max(x[,2]), 1], x[ which.max(x[,3]), 1])
}))
# res_gene_split_2 = do.call(rbind, res_gene_split_2)
colnames(res_gene_split_2) = colnames(res_gene)[6:7]
colMeans(res_gene_split_2 == "protein_coding")
round(100 *colMeans(res_gene_split_2 == "protein_coding"),1)
# HD        ET 
# 0.6896322 0.7128599 
# 69.0 71.3 


# % of times dominant transcript changes between conditions:
res_gene_split = split(res_gene[5:7], res_gene$gene)
res_gene_split_2 = unlist(sapply(res_gene_split, function(x){
  which.max(x[,2]) != which.max(x[,3])
}))
mean(res_gene_split_2)
# 0.2818171

res_gene = res_gene[order(res_gene$FDR, res_gene$gene, res_gene$FDR_transcript), ]
source("scripts/7 - DTU function plot.R")
ggp = PLOT_props(res_gene$gene[1], res_gene)
ggsave("scripts/Images/Ghazal/DTU/Proportions_HD_vs_ET.pdf",
       width = 8,
       height = 8)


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
 

counts = txi$counts[,sel]
# remove 0 count transcripts:
dim(counts)
counts = counts[rowSums(counts) > 0, ]
dim(counts)
colnames(counts) = samples
rm(txi)

load("scripts/RData/tx2gene.RData")
matches = match( rownames(counts), tx2gene$transcript)
gene_id = as.character( tx2gene$gene[matches] )

# remove NAs in matches:
counts = counts[!is.na(matches),]
gene_id = gene_id[!is.na(matches)]

# keep transcripts with >= 10 counts per condition (across all samples):
counts_split = split(counts, gene_id)
sel = sapply(counts_split, function(x){
  # sel samples in group A:
  sel_a = group %in% levels(group)[1]
  (sum(x[sel_a]) >= 10) & (sum(x[-sel_a]) >= 10)
})
mean(sel)
genes_kept = unique(names(sel[sel]))
length(genes_kept)
# 23018
sel = gene_id %in% genes_kept
counts = counts[sel,]
gene_id = gene_id[sel]

dim(counts); length(gene_id)

# DEXSeq:
library(DEXSeq)
set.seed(169612)

# Load truth table:
design = data.frame( row.names = samples,
                     condition = group )

dxd = DEXSeqDataSet(countData = round( counts ),
                    sampleData = design,
                    design= ~ sample + exon + condition:exon,
                    featureID = rownames(counts),
                    groupID = gene_id, 
                    transcripts = rownames(counts))

library(BiocParallel)
BPPARAM = MulticoreParam(workers=8)

dxd = estimateSizeFactors(dxd)
dxd = estimateDispersions(dxd, BPPARAM = BPPARAM)
dxd = testForDEU(dxd, reducedModel = ~sample + exon, BPPARAM = BPPARAM)

res = DEXSeqResults(dxd, independentFiltering = FALSE)

qval = perGeneQValue(res)
res_gene = data.frame(gene = names(qval), qval)

sel_a = group %in% "HD"
transcripts = rownames(counts)
RES = lapply(res_gene$gene, function(gene){
  sel = which(gene_id  == gene)
  sums_A = rowSums(counts[sel, sel_a])
  sums_B = rowSums(counts[sel, !sel_a])
  
  data.frame(gene = gene, 
             transcript = transcripts[sel],
             HD = sums_A/sum(sums_A), 
             PV = sums_B/sum(sums_B))
})
RES = do.call(rbind, RES)

res_gene = merge(res_gene, RES, by = "gene")


hist(res$pvalue)
hist(res_gene$qval)
sum(res_gene$qval < 0.01)
# 0

save(res, res_gene,
     file = "scripts/RData/Ghazal_DTU_HD_vs_PV.RData")

# match gene name and description:
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol", "description"),
               values=res_gene$gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name", "description")
dim(res_gene); dim(G_list)
res_gene = merge(res_gene, G_list, by = "gene", all.x = TRUE)
dim(res_gene)

### Save results:
colnames(res_gene)[2] = "FDR"

res_gene = res_gene[order(res_gene$FDR), ]
rownames(res_gene) = NULL
head(res_gene)

# ADD transcript FDR 
RES_trans = data.frame(transcript = res$featureID, FDR_transcript = res$padj)

res_gene = merge(res_gene, RES_trans, by = "transcript", all.x = TRUE)
res_gene = res_gene[,c(2,3,1,8,4:7)]

# match TRANSCRIPT name and description:
#library('biomaRt')
#mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters = "ensembl_transcript_id", 
               attributes = c("ensembl_transcript_id", "transcript_biotype"),
               values = res_gene$transcript,
               mart = mart)
colnames(G_list) = c("transcript", "transcript_biotype")
dim(res_gene); dim(G_list)
res_gene = merge(res_gene, G_list, by = "transcript", all.x = TRUE)
dim(res_gene)

res_gene = res_gene[,c(1:4, 9, 5:8)]

res_gene = res_gene[order(res_gene$FDR, res_gene$gene, res_gene$FDR_transcript), ]
openxlsx::write.xlsx(res_gene, file = "scripts/results/Ghazal/Diff_Splic_HD_vs_PV.xlsx")

# Volcano plot:
RES_trans = data.frame(transcript = res$featureID, PValue = res$pvalue)
res_gene = merge(res_gene, RES_trans, by = "transcript", all.x = TRUE)
res_gene$logFC = log2( (0.01+res_gene[,7])/(0.01+res_gene[,6]) )
res_gene$logFC

library(EnhancedVolcano)
EnhancedVolcano(res_gene,
                lab = res_gene$transcript,
                x = 'logFC',
                y = 'PValue')
ggsave("scripts/Images/Ghazal/DTU/Volcano_HD_vs_PV.pdf",
       width = 8,
       height = 8)

# % of times dominant transcript is protein_coding
res_gene$transcript_biotype[is.na(res_gene$transcript_biotype)] = "NA"
res_gene_split = split(res_gene[5:7], res_gene$gene)
res_gene_split_2 = t(sapply(res_gene_split, function(x){
  c(x[ which.max(x[,2]), 1], x[ which.max(x[,3]), 1])
}))
res_gene_split_2 = do.call(rbind, res_gene_split_2)
colnames(res_gene_split_2) = colnames(res_gene)[6:7]
colMeans(res_gene_split_2 == "protein_coding")
round(100 *colMeans(res_gene_split_2 == "protein_coding"),1)
# HD        PV 
# 0.6906691 0.7026103 
# 69.1 70.3 


# % of times dominant transcript changes between conditions:
res_gene_split = split(res_gene[5:7], res_gene$gene)
res_gene_split_2 = unlist(sapply(res_gene_split, function(x){
  which.max(x[,2]) != which.max(x[,3])
}))
mean(res_gene_split_2)
# 0.2708233

res_gene = res_gene[order(res_gene$FDR, res_gene$gene, res_gene$FDR_transcript), ]
source("scripts/7 - DTU function plot.R")
ggp = PLOT_props(res_gene$gene[1], res_gene)
ggsave("scripts/Images/Ghazal/DTU/Proportions_HD_vs_PV.pdf",
       width = 8,
       height = 8)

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
 

counts = txi$counts[,sel]
# remove 0 count transcripts:
dim(counts)
counts = counts[rowSums(counts) > 0, ]
dim(counts)
colnames(counts) = samples
rm(txi)

load("scripts/RData/tx2gene.RData")
matches = match( rownames(counts), tx2gene$transcript)
gene_id = as.character( tx2gene$gene[matches] )

# remove NAs in matches:
counts = counts[!is.na(matches),]
gene_id = gene_id[!is.na(matches)]

# keep transcripts with >= 10 counts per condition (across all samples):
counts_split = split(counts, gene_id)
sel = sapply(counts_split, function(x){
  # sel samples in group A:
  sel_a = group %in% levels(group)[1]
  (sum(x[sel_a]) >= 10) & (sum(x[-sel_a]) >= 10)
})
mean(sel)
genes_kept = unique(names(sel[sel]))
length(genes_kept)
# 23018
sel = gene_id %in% genes_kept
counts = counts[sel,]
gene_id = gene_id[sel]

dim(counts); length(gene_id)

# DEXSeq:
library(DEXSeq)
set.seed(169612)

# Load truth table:
design = data.frame( row.names = samples,
                     condition = group )

dxd = DEXSeqDataSet(countData = round( counts ),
                    sampleData = design,
                    design= ~ sample + exon + condition:exon,
                    featureID = rownames(counts),
                    groupID = gene_id, 
                    transcripts = rownames(counts))

library(BiocParallel)
BPPARAM = MulticoreParam(workers=8)

dxd = estimateSizeFactors(dxd)
dxd = estimateDispersions(dxd, BPPARAM = BPPARAM)
dxd = testForDEU(dxd, reducedModel = ~sample + exon, BPPARAM = BPPARAM)

res = DEXSeqResults(dxd, independentFiltering = FALSE)

qval = perGeneQValue(res)
res_gene = data.frame(gene = names(qval), qval)

sel_a = group %in% "ET"
transcripts = rownames(counts)
RES = lapply(res_gene$gene, function(gene){
  sel = which(gene_id  == gene)
  sums_A = rowSums(counts[sel, sel_a])
  sums_B = rowSums(counts[sel, !sel_a])
  
  data.frame(gene = gene, 
             transcript = transcripts[sel],
             ET = sums_A/sum(sums_A), 
             PV = sums_B/sum(sums_B))
})
RES = do.call(rbind, RES)

res_gene = merge(res_gene, RES, by = "gene")

hist(res$pvalue)
hist(res_gene$qval)
sum(res_gene$qval < 0.01)
# 0

save(res, res_gene,
     file = "scripts/RData/Ghazal_DTU_ET_vs_PV.RData")

# match gene name and description:
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol", "description"),
               values=res_gene$gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name", "description")
dim(res_gene); dim(G_list)
res_gene = merge(res_gene, G_list, by = "gene", all.x = TRUE)
dim(res_gene)

### Save results:
colnames(res_gene)[2] = "FDR"

res_gene = res_gene[order(res_gene$FDR), ]
rownames(res_gene) = NULL
head(res_gene)

# ADD transcript FDR 
RES_trans = data.frame(transcript = res$featureID, FDR_transcript = res$padj)

res_gene = merge(res_gene, RES_trans, by = "transcript", all.x = TRUE)
res_gene = res_gene[,c(2,3,1,8,4:7)]

# match TRANSCRIPT name and description:
#library('biomaRt')
#mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters = "ensembl_transcript_id", 
               attributes = c("ensembl_transcript_id", "transcript_biotype"),
               values = res_gene$transcript,
               mart = mart)
colnames(G_list) = c("transcript", "transcript_biotype")
dim(res_gene); dim(G_list)
res_gene = merge(res_gene, G_list, by = "transcript", all.x = TRUE)
dim(res_gene)

res_gene = res_gene[,c(1:4, 9, 5:8)]

res_gene = res_gene[order(res_gene$FDR, res_gene$gene, res_gene$FDR_transcript), ]
openxlsx::write.xlsx(res_gene, file = "scripts/results/Ghazal/Diff_Splic_ET_vs_PV.xlsx")

# Volcano plot:
RES_trans = data.frame(transcript = res$featureID, PValue = res$pvalue)
res_gene = merge(res_gene, RES_trans, by = "transcript", all.x = TRUE)
res_gene$logFC = log2( (0.01+res_gene[,7])/(0.01+res_gene[,6]) )
res_gene$logFC

library(EnhancedVolcano)
EnhancedVolcano(res_gene,
                lab = res_gene$transcript,
                x = 'logFC',
                y = 'PValue')
ggsave("scripts/Images/Ghazal/DTU/Volcano_ET_vs_PV.pdf",
       width = 8,
       height = 8)


# % of times dominant transcript is protein_coding
res_gene$transcript_biotype[is.na(res_gene$transcript_biotype)] = "NA"
res_gene_split = split(res_gene[5:7], res_gene$gene)
res_gene_split_2 = t(sapply(res_gene_split, function(x){
  c(x[ which.max(x[,2]), 1], x[ which.max(x[,3]), 1])
}))
res_gene_split_2 = do.call(rbind, res_gene_split_2)
colnames(res_gene_split_2) = colnames(res_gene)[6:7]
colMeans(res_gene_split_2 == "protein_coding")
round(100 *colMeans(res_gene_split_2 == "protein_coding"),1)
# ET        PV 
# 0.7124839 0.7011572 
# 71.2 70.1 


# % of times dominant transcript changes between conditions:
res_gene_split = split(res_gene[5:7], res_gene$gene)
res_gene_split_2 = unlist(sapply(res_gene_split, function(x){
  which.max(x[,2]) != which.max(x[,3])
}))
mean(res_gene_split_2)
# 0.288697

res_gene = res_gene[order(res_gene$FDR, res_gene$gene, res_gene$FDR_transcript), ]
source("scripts/7 - DTU function plot.R")
ggp = PLOT_props(res_gene$gene[1], res_gene)
ggsave("scripts/Images/Ghazal/DTU/Proportions_ET_vs_PV.pdf",
       width = 8,
       height = 8)




########################################################################################
# HD vs. diseases
########################################################################################
rm(list =ls())
load("scripts/RData/data_transcript_Ghazal.RData")
ls()

# select group to test:
group
samples = samples; samples
group = ifelse(group == "HD", "HD", "diseased")
group = factor(group, levels = c("HD", "diseased")); group
table(group)

counts = txi$counts
# remove 0 count transcripts:
dim(counts)
counts = counts[rowSums(counts) > 0, ]
dim(counts)
colnames(counts) = samples
rm(txi)

load("scripts/RData/tx2gene.RData")
matches = match( rownames(counts), tx2gene$transcript)
gene_id = as.character( tx2gene$gene[matches] )

# remove NAs in matches:
counts = counts[!is.na(matches),]
gene_id = gene_id[!is.na(matches)]

# keep transcripts with >= 10 counts per condition (across all samples):
counts_split = split(counts, gene_id)
sel = sapply(counts_split, function(x){
  # sel samples in group A:
  sel_a = group %in% levels(group)[1]
  (sum(x[sel_a]) >= 10) & (sum(x[-sel_a]) >= 10)
})
mean(sel)
genes_kept = unique(names(sel[sel]))
length(genes_kept)
# 23018
sel = gene_id %in% genes_kept
counts = counts[sel,]
gene_id = gene_id[sel]

dim(counts); length(gene_id)

# DEXSeq:
library(DEXSeq)
set.seed(169612)

# Load truth table:
design = data.frame( row.names = samples,
                     condition = group )

dxd = DEXSeqDataSet(countData = round( counts ),
                    sampleData = design,
                    design= ~ sample + exon + condition:exon,
                    featureID = rownames(counts),
                    groupID = gene_id, 
                    transcripts = rownames(counts))

library(BiocParallel)
BPPARAM = MulticoreParam(workers=8)

dxd = estimateSizeFactors(dxd)
dxd = estimateDispersions(dxd, BPPARAM = BPPARAM)
dxd = testForDEU(dxd, reducedModel = ~sample + exon, BPPARAM = BPPARAM)

res = DEXSeqResults(dxd, independentFiltering = FALSE)

qval = perGeneQValue(res)
res_gene = data.frame(gene = names(qval), qval)

sel_a = group %in% "HD"
transcripts = rownames(counts)
RES = lapply(res_gene$gene, function(gene){
  sel = which(gene_id  == gene)
  sums_A = rowSums(counts[sel, sel_a])
  sums_B = rowSums(counts[sel, !sel_a])
  
  data.frame(gene = gene, 
             transcript = transcripts[sel],
             HD = sums_A/sum(sums_A), 
             diseased = sums_B/sum(sums_B))
})
RES = do.call(rbind, RES)

res_gene = merge(res_gene, RES, by = "gene")

hist(res$pvalue)
hist(res_gene$qval)
sum(res_gene$qval < 0.01)
# 0

save(res, res_gene,
     file = "scripts/RData/Ghazal_DTU_HD_vs_diseased.RData")

# match gene name and description:
library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol", "description"),
               values=res_gene$gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name", "description")
dim(res_gene); dim(G_list)
res_gene = merge(res_gene, G_list, by = "gene", all.x = TRUE)
dim(res_gene)

### Save results:
colnames(res_gene)[2] = "FDR"

res_gene = res_gene[order(res_gene$FDR), ]
rownames(res_gene) = NULL
head(res_gene)

# ADD transcript FDR 
RES_trans = data.frame(transcript = res$featureID, FDR_transcript = res$padj)

res_gene = merge(res_gene, RES_trans, by = "transcript", all.x = TRUE)
res_gene = res_gene[,c(2,3,1,8,4:7)]

# match TRANSCRIPT name and description:
G_list = getBM(filters = "ensembl_transcript_id", 
               attributes = c("ensembl_transcript_id", "transcript_biotype"),
               values = res_gene$transcript,
               mart = mart)
colnames(G_list) = c("transcript", "transcript_biotype")
dim(res_gene); dim(G_list)
res_gene = merge(res_gene, G_list, by = "transcript", all.x = TRUE)
dim(res_gene)

res_gene = res_gene[,c(1:4, 9, 5:8)]

res_gene = res_gene[order(res_gene$FDR, res_gene$gene, res_gene$FDR_transcript), ]
openxlsx::write.xlsx(res_gene, file = "scripts/results/Ghazal/Diff_Splic_HD_vs_diseased.xlsx")

# Volcano plot:
RES_trans = data.frame(transcript = res$featureID, PValue = res$pvalue)
res_gene = merge(res_gene, RES_trans, by = "transcript", all.x = TRUE)
res_gene$logFC = log2( (0.01+res_gene[,7])/(0.01+res_gene[,6]) )
res_gene$logFC

library(EnhancedVolcano)
EnhancedVolcano(res_gene,
                lab = res_gene$transcript,
                x = 'logFC',
                y = 'PValue')
ggsave("scripts/Images/Ghazal/DTU/Volcano_HD_vs_diseased.pdf",
       width = 8,
       height = 8)


# % of times dominant transcript is protein_coding
res_gene$transcript_biotype[is.na(res_gene$transcript_biotype)] = "NA"
res_gene_split = split(res_gene[5:7], res_gene$gene)
res_gene_split_2 = t(sapply(res_gene_split, function(x){
  c(x[ which.max(x[,2]), 1], x[ which.max(x[,3]), 1])
}))
res_gene_split_2 = do.call(rbind, res_gene_split_2)
colnames(res_gene_split_2) = colnames(res_gene)[6:7]
colMeans(res_gene_split_2 == "protein_coding")
round(100 *colMeans(res_gene_split_2 == "protein_coding"),1)
# ET        PV 
# 0.7124839 0.7011572 
# 71.2 70.1 


# % of times dominant transcript changes between conditions:
res_gene_split = split(res_gene[5:7], res_gene$gene)
res_gene_split_2 = unlist(sapply(res_gene_split, function(x){
  which.max(x[,2]) != which.max(x[,3])
}))
mean(res_gene_split_2)
# 0.288697

res_gene = res_gene[order(res_gene$FDR, res_gene$gene, res_gene$FDR_transcript), ]
source("scripts/7 - DTU function plot.R")
ggp = PLOT_props(res_gene$gene[1], res_gene)
ggsave("scripts/Images/Ghazal/DTU/Proportions_HD_vs_diseased.pdf",
       width = 8,
       height = 8)
