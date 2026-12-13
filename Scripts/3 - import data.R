setwd("~/Desktop/Emato")

rm(list = ls())

# make gene-transript file:
library(txdbmaker)
gffFile = "Kallisto/Homo_sapiens.GRCh38.112.gff3.gz"
txdb = makeTxDbFromGFF(gffFile,
                        dataSource = "Ensembl",
                        organism="Homo sapiens")
txdb = as.list(txdb)
tx2gene = data.frame(transcript = txdb$transcripts$tx_name, gene = txdb$genes$gene_id)
save(tx2gene, file = "scripts/RData/tx2gene.RData")

########################################################################################
# Ghazal:
########################################################################################
setwd("~/Desktop/Emato")
rm(list =ls())
load("scripts/RData/tx2gene.RData")

samples = list.files("Kallisto/Ghazal/")
files = paste0("Kallisto/Ghazal/", samples, "/abundance.h5")
files[ ! file.exists(files) ]
length(samples)

# import quantification files with tximport:
library(tximport)
txi = tximport(files = files, txOut = TRUE, type = "kallisto")
str(txi)

# remove .1 at the end of transcript names:
tmp = strsplit(rownames(txi$counts), ".",  fixed = TRUE)
tmp = sapply(tmp, function(x){
  x[[1]]
})
rownames(txi$abundance) = tmp
rownames(txi$counts) = tmp
rownames(txi$length) = tmp

# summarize info at the Gene-level:
txi_gene = summarizeToGene(txi, tx2gene = tx2gene)
str(txi_gene)
Gene_counts = txi_gene$counts
head(Gene_counts, 20) # prints the first 20 rows of counts
# The length matrix contains the average transcript length for each gene which can be used as an offset for gene-level analysis.
# million counts per sample:
sort(round(colSums(Gene_counts)/10^6, 1))
# 0.1 0.1 0.1 0.1 0.2 0.2 0.2 0.3 0.3 0.3 0.4 0.4 0.5 0.6 0.6 
# 0.6 0.7 0.7 0.7 0.7 0.7 0.7 0.7 0.8 0.8 0.9 0.9 0.9 1.0 1.3

hist(colSums(Gene_counts)/10^6)

n_samples = length(samples); n_samples
group = rep("ET", n_samples)
group[grep("HD", samples)] = "HD"

# select the 10 PV samples
sel_PV = c("MPN_BO_02",
           "MPN_BO_21",
           "MPN_BO_22",
           "MPN_BO_43",
           "MPN_RE_02",
           "MPN_RE_04",
           "MPN_BO_10",
           "MPN_BO_20",
           "MPN_BO_23",
           "MPN_BO_36"); length(sel_PV)
group[samples %in% sel_PV] = "PV"

group = factor(group); table(group)

save(txi_gene, group, samples, file = "scripts/RData/data_Ghazal.RData")

save(txi, group, samples, file = "scripts/RData/data_transcript_Ghazal.RData")
