setwd("~/Desktop/Emato")

rm(list = ls())
# Replace with the actual path to your GFF file.
gff <- rtracklayer::import(
  "Kallisto/Homo_sapiens.GRCh38.112.gff3.gz",
  format = "gff3",
  colnames = c("ID", "Name", "description")
)
# Keep gene records, including noncoding genes and pseudogenes.
g <- gff[grepl("^gene:", gff$ID)]
# annotation:
annotation <- unique(data.frame(
  ensembl_gene_id = sub("^gene:", "", as.character(g$ID)),
  gene_name = as.character(g$Name),
  description = as.character(g$description),
  stringsAsFactors = FALSE
))
save(annotation, file = "gene_annotation.RData")

########################################################################################
# Ghazal
########################################################################################
rm(list =ls())
load("scripts/RData/data_Ghazal.RData")
ls()

# remove transcripts which are ALWAYS zero:
sel = rowSums(txi_gene$abundance) > 0
txi_gene$length = txi_gene$length[sel,]
txi_gene$abundance = txi_gene$abundance[sel,]
txi_gene$counts = txi_gene$counts[sel,]

sapply( levels(group), function(gr){
  sel = group == gr
  mean(colSums(txi_gene$counts[,sel]))
})/10^6
# average million reads per sample in each group:
#    ET        HD        PV 
# 0.5024640 0.6408453 0.5759614 


# compute length:
len = rowMeans(txi_gene$length)
quant = quantile(len, c(1/4, 1/2, 3/4)); quant
len_groups = ifelse(len < quant[1],
                    1, ifelse(len < quant[2], 2,
                              ifelse(len < quant[3], 3, 4)))

TPM = txi_gene$abundance; colSums(TPM)

pdf("scripts/Images/Ghazal/Exploratory/gene_length.pdf",
    width = 8,
    height = 4)
par(mfrow = c(1,3))
name = "HD"
sel = group == name
boxplot( c(TPM[,sel]) ~ rep(len_groups, sum(sel)), outline = FALSE,
         xlab = "Gene length quartiles", ylab = "TPMs", main = name,
         col = "blue")
name = "ET"
sel = group == name
boxplot( c(TPM[,sel]) ~ rep(len_groups, sum(sel)), outline = FALSE,
         xlab = "Gene length quartiles", ylab = "TPMs", main = name,
         col = "darkgreen")
name = "PV"
sel = group == name
boxplot( c(TPM[,sel]) ~ rep(len_groups, sum(sel)), outline = FALSE,
         xlab = "Gene length quartiles", ylab = "TPMs", main = name,
         col = "pink")
dev.off()

# NON-zero transcripts:
X = sapply( levels(group), function(gr){
  sel = group == gr
  xx = c(TPM[,sel])
  sapply(1:4, function(len){
    mean(xx[ rep(len_groups, sum(sel)) == len] > 0)
  })
})
X = cbind(1:4, X)
colnames(X)[1] = "Length Quartile"
round(X, 2)
#     Length Quartile   ET   HD   PV
#[1,]               1 0.21 0.31 0.23
#[2,]               2 0.54 0.62 0.52
#[3,]               3 0.75 0.80 0.71
#[4,]               4 0.87 0.88 0.82

# 0.95 quantile:
X = sapply( levels(group), function(gr){
  sel = group == gr
  xx = c(TPM[,sel])
  sapply(1:4, function(len){
    quantile(xx[ rep(len_groups, sum(sel)) == len], 0.95)
  })
})
X = cbind(1:4, X)
colnames(X)[1] = "Length Quartile"
round(X, 2)
#   Length Quartile   ET   HD   PV
#95%               1 5.76 8.46 4.05
#95%               2 4.00 5.17 2.84
#95%               3 2.84 3.75 2.07
#95%               4 2.13 3.03 1.63



# Save gene names and lengths:
DF = data.frame(gene = names(len_groups),
                TPM = rowMeans(txi_gene$abundance),
                length = len,
                length_quartile = len_groups)

DF = DF[ order(DF$length),]

library('biomaRt')
mart = useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
G_list = getBM(filters= "ensembl_gene_id", 
               attributes= c("ensembl_gene_id", "hgnc_symbol", "description"),
               values=DF$gene,
               mart = mart)
colnames(G_list) = c("gene", "gene_name", "description")
dim(DF); dim(G_list)
DF = merge(DF, G_list, by = "gene", all.x = TRUE)
dim(DF)
DF = DF[ , c(1,5,2:4, 6)]

DF = DF[ order(DF$length),]
head(DF)
tail(DF)

openxlsx::write.xlsx(DF, file = "scripts/results/Ghazal/Gene_length.xlsx")
