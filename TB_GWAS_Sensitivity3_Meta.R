### METAL - Def 3

# Packages
library(tidyr)
library(dplyr)

## File prep
assoc = read.table("GENESIS_Brazil_def3_Final_summarystats_v3_filtered.txt",  header = T, sep = " ")
assoc$allele_dup = assoc$allele
head(assoc)
assoc <- separate(assoc, allele, into = c("ALLELE0", "ALLELE1"), sep = ",")
assoc <- mutate(assoc, ID = paste0("chr", chr, ":", pos, ":", ALLELE0, ":", ALLELE1))

GEN_BR = assoc

colnames(GEN_BR) = c("variant.id", "ALLELE0", "ALLELE1", "alt", "chromosome", "position",
                     "N", "FREQ", "MAC", "Score", "Score.SE", "Score.Stat",
                     "P", "BETA", "SE", "PVE", "allele_dup", "ID")
write.table(GEN_BR, "GENESIS_TB_Brazil_def3_Metal_Final_v3.txt", quote = F, sep = " ", row.names = F)

assoc = read.table("GENESIS_India_def3_Final_summarystats_v3_filtered.txt",  header = T, sep = " ")
assoc$allele_dup = assoc$allele
head(assoc)
assoc <- separate(assoc, allele, into = c("ALLELE0", "ALLELE1"), sep = ",")
assoc <- mutate(assoc, ID = paste0("chr", chr, ":", pos, ":", ALLELE0, ":", ALLELE1))

GEN_IN = assoc

colnames(GEN_IN) = c("variant.id", "ALLELE0", "ALLELE1", "alt", "chromosome", "position",
                     "N", "FREQ", "MAC", "Score", "Score.SE", "Score.Stat",
                     "P", "BETA", "SE", "PVE", "allele_dup", "ID")
write.table(GEN_IN, "GENESIS_TB_India_def3_Metal_Final_v3.txt", quote = F, sep = " ", row.names = F)

assoc = read.table("GENESIS_SA_def3_Final_summarystats_v3_filtered.txt",  header = T, sep = " ")
assoc$allele_dup = assoc$allele
head(assoc)
assoc <- separate(assoc, allele, into = c("ALLELE0", "ALLELE1"), sep = ",")
assoc <- mutate(assoc, ID = paste0("chr", chr, ":", pos, ":", ALLELE0, ":", ALLELE1))

GEN_SA = assoc

colnames(GEN_SA) = c("variant.id", "ALLELE0", "ALLELE1", "alt", "chromosome", "position",
                     "N", "FREQ", "MAC", "Score", "Score.SE", "Score.Stat",
                     "P", "BETA", "SE", "PVE", "allele_dup", "ID")
write.table(GEN_SA, "GENESIS_TB_SA_def3_Metal_Final_v3.txt", quote = F, sep = " ", row.names = F)

#run Metal:
/projects/sunlab/bin/metal/metal/metal  
GENOMICCONTROL ON
AVERAGEFREQ ON
SCHEME STDERR 
MARKER ID
WEIGHT N
ALLELE ALLELE0 ALLELE1
FREQ FREQ
EFFECT  BETA 
STDERR SE
PVAL P

PROCESS GENESIS_TB_Brazil_def3_Metal_Final_v3.txt
PROCESS GENESIS_TB_India_def3_Metal_Final_v3.txt
PROCESS GENESIS_TB_SA_def3_Metal_Final_v3.txt

OUTFILE META_GENESIS_TB_GWAS_def3_Final_v3_ .tbl
ANALYZE

QUIT

## Review

meta = read.table("META_GENESIS_TB_GWAS_def3_Final_v3_1.tbl", header = T)
head(meta)
split_values <- strsplit(meta$MarkerName, ":")
meta$CHROM <- sapply(split_values, "[[", 1)
meta$POS <- sapply(split_values, "[[", 2)
meta$CHROM_num <- gsub("chr", "", meta$CHROM)
keep.variables = c("MarkerName","Allele1","Allele2","Freq1","FreqSE","Effect","StdErr","P.value","Direction","POS","CHROM_num")
meta2 = meta[,keep.variables]
meta = meta2
meta$CHROM_num = as.numeric(meta$CHROM_num)
meta$POS = as.numeric(meta$POS)
pvals = meta[order(meta$P.value),]
top_p = pvals[1:20,]
top_p
write.csv(top_p, "TB_GWAS_GENESIS_Meta_def3_Top_P_Final.txt", quote = F, row.names = F)

#QQ and Manhattan Plots
library(qqman,lib.loc = "/projects/sunlab/R.lib")

png('QQ_GENESIS_Meta_def3_Final_v3.png')
qq(meta$P.value)
dev.off()

N=length(meta$P.value)
lambda=dchisq(qchisq(median(sort(na.omit(as.numeric(as.character(meta$P.value))))),df=1),df=1)/dchisq(qchisq(median(c(1:N)/(N+1)),df=1),df=1)
lambda
[1] 0.9996607

png(filename = 'Mann_GENESIS_Meta_def3_Final_v3.png', width = 2500, height = 1000,bg = "white")
manhattan(meta, chr = "CHROM_num", bp="POS", snp="MarkerName", p="P.value", col= c("gray0","gray51"), suggestiveline = F)
dev.off()
