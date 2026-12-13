# install kallisto:
# conda install kallisto

# download cdna fasta file:
# https://www.ensembl.org/Homo_sapiens/Info/Index
# Homo_sapiens.GRCh38.cdna.all.fa.gz

cd ~/Desktop/Emato/

# the reference transcriptome
fasta="Kallisto/Homo_sapiens.GRCh38.cdna.all.fa.gz"

# input files
fastqDir_Ghazal="trim_Ghazal"

# output files
kallistoDir_Ghazal="Kallisto/Ghazal"

# index name
idx="Kallisto/Homo_sapiens.GRCh38.cdna.all.idx_kallisto"

# Build index
kallisto index -i $idx $fasta -t 8

# quant (to quantify transcript abundance)
# quantify trimmed reads:

# MPN_BO:
kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_02 --threads 8 \
$fastqDir_Ghazal/MPN_BO_02.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_02.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_03 --threads 8 \
$fastqDir_Ghazal/MPN_BO_03.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_03.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_06 --threads 8 \
$fastqDir_Ghazal/MPN_BO_06.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_06.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_10 --threads 8 \
$fastqDir_Ghazal/MPN_BO_10.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_10.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_17 --threads 8 \
$fastqDir_Ghazal/MPN_BO_17.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_17.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_19 --threads 8 \
$fastqDir_Ghazal/MPN_BO_19.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_19.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_20 --threads 8 \
$fastqDir_Ghazal/MPN_BO_20.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_20.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_21 --threads 8 \
$fastqDir_Ghazal/MPN_BO_21.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_21.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_22 --threads 8 \
$fastqDir_Ghazal/MPN_BO_22.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_22.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_23 --threads 8 \
$fastqDir_Ghazal/MPN_BO_23.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_23.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_27 --threads 8 \
$fastqDir_Ghazal/MPN_BO_27.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_27.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_28 --threads 8 \
$fastqDir_Ghazal/MPN_BO_28.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_28.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_29 --threads 8 \
$fastqDir_Ghazal/MPN_BO_29.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_29.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_34 --threads 8 \
$fastqDir_Ghazal/MPN_BO_34.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_34.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_36 --threads 8 \
$fastqDir_Ghazal/MPN_BO_36.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_36.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_38 --threads 8 \
$fastqDir_Ghazal/MPN_BO_38.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_38.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_41 --threads 8 \
$fastqDir_Ghazal/MPN_BO_41.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_41.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_BO_43 --threads 8 \
$fastqDir_Ghazal/MPN_BO_43.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_BO_43.R2_val_2.fq.gz



# MPN_HD:
kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_HD_04 --threads 8 \
$fastqDir_Ghazal/MPN_HD_04.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_HD_04.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_HD_05 --threads 8 \
$fastqDir_Ghazal/MPN_HD_05.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_HD_05.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_HD_07 --threads 8 \
$fastqDir_Ghazal/MPN_HD_07.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_HD_07.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_HD_09 --threads 8 \
$fastqDir_Ghazal/MPN_HD_09.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_HD_09.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_HD_11 --threads 8 \
$fastqDir_Ghazal/MPN_HD_11.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_HD_11.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_HD_17 --threads 8 \
$fastqDir_Ghazal/MPN_HD_17.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_HD_17.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_HD_21 --threads 8 \
$fastqDir_Ghazal/MPN_HD_21.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_HD_21.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_HD_23 --threads 8 \
$fastqDir_Ghazal/MPN_HD_23.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_HD_23.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_HD_24 --threads 8 \
$fastqDir_Ghazal/MPN_HD_24.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_HD_24.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_HD_25 --threads 8 \
$fastqDir_Ghazal/MPN_HD_25.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_HD_25.R2_val_2.fq.gz

# MPN_RE:
kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_RE_02 --threads 8 \
$fastqDir_Ghazal/MPN_RE_02.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_RE_02.R2_val_2.fq.gz

kallisto quant -i  $idx -o $kallistoDir_Ghazal/MPN_RE_04 --threads 8 \
$fastqDir_Ghazal/MPN_RE_04.R1_val_1.fq.gz $fastqDir_Ghazal/MPN_RE_04.R2_val_2.fq.gz
