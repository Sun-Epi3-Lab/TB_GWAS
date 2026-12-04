## HLA association testing
##
## Tests the imputed HLA markers (classical alleles, amino acid residues and
## SNPs produced by SNP2HLA) against Mtb infection, using the same GLMM
## approach as the genome-wide analyses.
##
## The genetic relatedness matrix is built from the genome-wide pruned
## genotypes, not from the MHC region alone.

library(gdsfmt)
library(SNPRelate)
library(SeqArray)
library(SeqVarTools)
library(GENESIS)
library(GWASTools)
library(tidyr)
library(dplyr)


## ---- Brazil ----

pheno = read.csv("dbGaP_Brazil_Infection_Pheno.csv", header = TRUE)

pheno$sex = ifelse(pheno$sex == 1, "M",
            ifelse(pheno$sex == 2, "F", NA))

mydat = data.frame(
  scanID = pheno$IID,
  pc1 = pheno$PC1, pc2 = pheno$PC2, pc3 = pheno$PC3, pc4 = pheno$PC4,
  pc5 = pheno$PC5, pc6 = pheno$PC6, pc7 = pheno$PC7, pc8 = pheno$PC8,
  pc9 = pheno$PC9, pc10 = pheno$PC10,
  age = pheno$age, sex = pheno$sex,
  pheno = pheno$TB_Infection
)

allgeno = snpgdsOpen("Brazil_genotype_pruned.gds", allow.duplicate = TRUE)
variant.ids = read.gdsn(index.gdsn(allgeno, "snp.id"))

king = snpgdsIBDKING(allgeno, sample.id = mydat$scanID, snp.id = variant.ids,
                     autosome.only = TRUE, remove.monosnp = TRUE,
                     maf = NaN, missing.rate = NaN,
                     type = "KING-robust", family.id = NULL,
                     num.thread = 1, verbose = TRUE)

kinship = king$kinship
rownames(kinship) = king$sample.id
colnames(kinship) = king$sample.id

mypcair = pcair(allgeno, kinobj = kinship, divobj = kinship,
                sample.include = mydat$scanID)

genoload = GdsGenotypeReader("Brazil_genotype_pruned.gds")
genoIterator = GenotypeBlockIterator(GenotypeData(genoload), snpBlock = 50000)

mypcrelate = pcrelate(genoIterator,
                      pcs = mypcair$vectors[, 1:10],
                      training.set = mypcair$unrels,
                      sample.include = mydat$scanID,
                      ibd.probs = FALSE)

myGRM = pcrelateToMatrix(mypcrelate)

## Imputed HLA markers
seqVCF2GDS("Brazil_HLA_Imputed.bgl.phased.vcf.gz", "Brazil_HLA_Imputed.gds")
hla = seqOpen("Brazil_HLA_Imputed.gds")

mydat_hla = mydat[match(seqGetData(hla, "sample.id"), mydat$scanID), ]
rownames(mydat_hla) = mydat_hla$scanID
seqData = SeqVarData(hla, sampleData = AnnotatedDataFrame(mydat_hla))

nullmod = fitNullModel(seqData, outcome = "pheno",
                       covars = c(paste0("pc", 1:10), "sex", "age"),
                       cov.mat = myGRM,
                       family = "binomial")

iterator = SeqVarBlockIterator(seqData, variantBlock = 10000)
assoc = assocTestSingle(iterator, null.model = nullmod)

## Marker names (classical alleles, amino acid residues, SNPs)
markers = data.frame(
  variant.id = seqGetData(hla, "variant.id"),
  MarkerName = seqGetData(hla, "annotation/id"),
  stringsAsFactors = FALSE
)

assoc = merge(markers, assoc, by = "variant.id")

## QC: MAF >= 5% and imputation quality R2 > 0.3
dr2 = data.frame(
  variant.id = seqGetData(hla, "variant.id"),
  DR2 = seqGetData(hla, "annotation/info/DR2"),
  stringsAsFactors = FALSE
)

assoc = merge(dr2, assoc, by = "variant.id")
assoc = assoc[assoc$freq >= 0.05 & assoc$freq <= 0.95 & assoc$DR2 > 0.3, ]

dim(assoc)

write.table(assoc, "GENESIS_Brazil_HLA_filtered_summarystats.txt",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = " ")

metal = assoc
metal = separate(metal, allele, into = c("ALLELE0", "ALLELE1"), sep = ",")
metal = metal[, c("MarkerName", "ALLELE0", "ALLELE1", "n.obs", "freq",
                  "Est", "Est.SE", "Score.pval")]
colnames(metal) = c("ID", "ALLELE0", "ALLELE1", "N", "FREQ", "BETA", "SE", "P")

write.table(metal, "GENESIS_TB_Brazil_HLA_Metal_input.txt",
            quote = FALSE, sep = " ", row.names = FALSE)

seqClose(hla)
snpgdsClose(allgeno)
close(genoload)


## ---- India ----

pheno = read.csv("dbGaP_India_Infection_Pheno.csv", header = TRUE)

pheno$sex = ifelse(pheno$sex == 1, "M",
            ifelse(pheno$sex == 2, "F", NA))

mydat = data.frame(
  scanID = pheno$IID,
  pc1 = pheno$PC1, pc2 = pheno$PC2, pc3 = pheno$PC3, pc4 = pheno$PC4,
  pc5 = pheno$PC5, pc6 = pheno$PC6, pc7 = pheno$PC7, pc8 = pheno$PC8,
  pc9 = pheno$PC9, pc10 = pheno$PC10,
  age = pheno$age, sex = pheno$sex,
  pheno = pheno$TB_Infection
)

allgeno = snpgdsOpen("India_genotype_pruned.gds", allow.duplicate = TRUE)
variant.ids = read.gdsn(index.gdsn(allgeno, "snp.id"))

king = snpgdsIBDKING(allgeno, sample.id = mydat$scanID, snp.id = variant.ids,
                     autosome.only = TRUE, remove.monosnp = TRUE,
                     maf = NaN, missing.rate = NaN,
                     type = "KING-robust", family.id = NULL,
                     num.thread = 1, verbose = TRUE)

kinship = king$kinship
rownames(kinship) = king$sample.id
colnames(kinship) = king$sample.id

mypcair = pcair(allgeno, kinobj = kinship, divobj = kinship,
                sample.include = mydat$scanID)

genoload = GdsGenotypeReader("India_genotype_pruned.gds")
genoIterator = GenotypeBlockIterator(GenotypeData(genoload), snpBlock = 50000)

mypcrelate = pcrelate(genoIterator,
                      pcs = mypcair$vectors[, 1:10],
                      training.set = mypcair$unrels,
                      sample.include = mydat$scanID,
                      ibd.probs = FALSE)

myGRM = pcrelateToMatrix(mypcrelate)

seqVCF2GDS("India_HLA_Imputed.bgl.phased.vcf.gz", "India_HLA_Imputed.gds")
hla = seqOpen("India_HLA_Imputed.gds")

mydat_hla = mydat[match(seqGetData(hla, "sample.id"), mydat$scanID), ]
rownames(mydat_hla) = mydat_hla$scanID
seqData = SeqVarData(hla, sampleData = AnnotatedDataFrame(mydat_hla))

nullmod = fitNullModel(seqData, outcome = "pheno",
                       covars = c(paste0("pc", 1:10), "sex", "age"),
                       cov.mat = myGRM,
                       family = "binomial")

iterator = SeqVarBlockIterator(seqData, variantBlock = 10000)
assoc = assocTestSingle(iterator, null.model = nullmod)

markers = data.frame(
  variant.id = seqGetData(hla, "variant.id"),
  MarkerName = seqGetData(hla, "annotation/id"),
  stringsAsFactors = FALSE
)

assoc = merge(markers, assoc, by = "variant.id")

dr2 = data.frame(
  variant.id = seqGetData(hla, "variant.id"),
  DR2 = seqGetData(hla, "annotation/info/DR2"),
  stringsAsFactors = FALSE
)

assoc = merge(dr2, assoc, by = "variant.id")
assoc = assoc[assoc$freq >= 0.05 & assoc$freq <= 0.95 & assoc$DR2 > 0.3, ]

dim(assoc)

write.table(assoc, "GENESIS_India_HLA_filtered_summarystats.txt",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = " ")

metal = assoc
metal = separate(metal, allele, into = c("ALLELE0", "ALLELE1"), sep = ",")
metal = metal[, c("MarkerName", "ALLELE0", "ALLELE1", "n.obs", "freq",
                  "Est", "Est.SE", "Score.pval")]
colnames(metal) = c("ID", "ALLELE0", "ALLELE1", "N", "FREQ", "BETA", "SE", "P")

write.table(metal, "GENESIS_TB_India_HLA_Metal_input.txt",
            quote = FALSE, sep = " ", row.names = FALSE)

seqClose(hla)
snpgdsClose(allgeno)
close(genoload)


## ---- South Africa ----

pheno = read.csv("dbGaP_SouthAfrica_Infection_Pheno.csv", header = TRUE)

pheno$sex = ifelse(pheno$sex == 1, "M",
            ifelse(pheno$sex == 2, "F", NA))

mydat = data.frame(
  scanID = pheno$IID,
  pc1 = pheno$PC1, pc2 = pheno$PC2, pc3 = pheno$PC3, pc4 = pheno$PC4,
  pc5 = pheno$PC5, pc6 = pheno$PC6, pc7 = pheno$PC7, pc8 = pheno$PC8,
  pc9 = pheno$PC9, pc10 = pheno$PC10,
  age = pheno$age, sex = pheno$sex,
  pheno = pheno$TB_Infection
)

allgeno = snpgdsOpen("SouthAfrica_genotype_pruned.gds", allow.duplicate = TRUE)
variant.ids = read.gdsn(index.gdsn(allgeno, "snp.id"))

king = snpgdsIBDKING(allgeno, sample.id = mydat$scanID, snp.id = variant.ids,
                     autosome.only = TRUE, remove.monosnp = TRUE,
                     maf = NaN, missing.rate = NaN,
                     type = "KING-robust", family.id = NULL,
                     num.thread = 1, verbose = TRUE)

kinship = king$kinship
rownames(kinship) = king$sample.id
colnames(kinship) = king$sample.id

mypcair = pcair(allgeno, kinobj = kinship, divobj = kinship,
                sample.include = mydat$scanID)

genoload = GdsGenotypeReader("SouthAfrica_genotype_pruned.gds")
genoIterator = GenotypeBlockIterator(GenotypeData(genoload), snpBlock = 50000)

mypcrelate = pcrelate(genoIterator,
                      pcs = mypcair$vectors[, 1:10],
                      training.set = mypcair$unrels,
                      sample.include = mydat$scanID,
                      ibd.probs = FALSE)

myGRM = pcrelateToMatrix(mypcrelate)

seqVCF2GDS("SouthAfrica_HLA_Imputed.bgl.phased.vcf.gz", "SouthAfrica_HLA_Imputed.gds")
hla = seqOpen("SouthAfrica_HLA_Imputed.gds")

mydat_hla = mydat[match(seqGetData(hla, "sample.id"), mydat$scanID), ]
rownames(mydat_hla) = mydat_hla$scanID
seqData = SeqVarData(hla, sampleData = AnnotatedDataFrame(mydat_hla))

nullmod = fitNullModel(seqData, outcome = "pheno",
                       covars = c(paste0("pc", 1:10), "sex", "age"),
                       cov.mat = myGRM,
                       family = "binomial")

iterator = SeqVarBlockIterator(seqData, variantBlock = 10000)
assoc = assocTestSingle(iterator, null.model = nullmod)

markers = data.frame(
  variant.id = seqGetData(hla, "variant.id"),
  MarkerName = seqGetData(hla, "annotation/id"),
  stringsAsFactors = FALSE
)

assoc = merge(markers, assoc, by = "variant.id")

dr2 = data.frame(
  variant.id = seqGetData(hla, "variant.id"),
  DR2 = seqGetData(hla, "annotation/info/DR2"),
  stringsAsFactors = FALSE
)

assoc = merge(dr2, assoc, by = "variant.id")
assoc = assoc[assoc$freq >= 0.05 & assoc$freq <= 0.95 & assoc$DR2 > 0.3, ]

dim(assoc)

write.table(assoc, "GENESIS_SouthAfrica_HLA_filtered_summarystats.txt",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = " ")

metal = assoc
metal = separate(metal, allele, into = c("ALLELE0", "ALLELE1"), sep = ",")
metal = metal[, c("MarkerName", "ALLELE0", "ALLELE1", "n.obs", "freq",
                  "Est", "Est.SE", "Score.pval")]
colnames(metal) = c("ID", "ALLELE0", "ALLELE1", "N", "FREQ", "BETA", "SE", "P")

write.table(metal, "GENESIS_TB_SouthAfrica_HLA_Metal_input.txt",
            quote = FALSE, sep = " ", row.names = FALSE)

seqClose(hla)
snpgdsClose(allgeno)
close(genoload)
