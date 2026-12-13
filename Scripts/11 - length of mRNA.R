setwd("~/Desktop/Emato")
########################################################################################
# Ghazal
########################################################################################
rm(list =ls())
load("scripts/RData/data_transcript_Ghazal.RData")
ls()

# remove transcripts which are ALWAYS zero:
sel = rowSums(txi$abundance) > 0
txi$length = txi$length[sel,]
txi$abundance = txi$abundance[sel,]
txi$counts = txi$counts[sel,]

sapply( levels(group), function(gr){
  sel = group == gr
  mean(colSums(txi$counts[,sel]))
})/10^6
# average million reads per sample in each group:
#    ET        HD        PV 
# 0.5024640 0.6408453 0.5759614 


# compute length:
len = rowMeans(txi$length)
quant = quantile(len, c(1/4, 1/2, 3/4)); quant
len_groups = ifelse(len < quant[1],
                    1, ifelse(len < quant[2], 2,
                              ifelse(len < quant[3], 3, 4)))

TPM = txi$abundance; colSums(TPM)

pdf("scripts/Images/Ghazal/Exploratory/tr_length.pdf",
    width = 8,
    height = 4)
par(mfrow = c(1,3))
name = "HD"
sel = group == name
boxplot( c(TPM[,sel]) ~ rep(len_groups, sum(sel)), outline = FALSE,
         xlab = "Transcript length quartiles", ylab = "TPMs", main = name,
         col = "blue")
name = "ET"
sel = group == name
boxplot( c(TPM[,sel]) ~ rep(len_groups, sum(sel)), outline = FALSE,
         xlab = "Transcript length quartiles", ylab = "TPMs", main = name,
         col = "darkgreen")
name = "PV"
sel = group == name
boxplot( c(TPM[,sel]) ~ rep(len_groups, sum(sel)), outline = FALSE,
         xlab = "Transcript length quartiles", ylab = "TPMs", main = name,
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
#Length Quartile   ET   HD   PV
#               1 0.22 0.28 0.22
#               2 0.26 0.32 0.25
#               3 0.31 0.36 0.29
#               4 0.40 0.44 0.38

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
