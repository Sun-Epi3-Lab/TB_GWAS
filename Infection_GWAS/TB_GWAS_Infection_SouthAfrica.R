## TB GWAS - Mtb Infection - South Africa cohort
## GENESIS association testing, post-GWAS filtering, QC plots, METAL input prep

library(gdsfmt)
library(SNPRelate)
library(SeqArray)
library(GENESIS)
library(GWASTools)
library(tidyr)
library(dplyr)
library(qqman)


## ---- Phenotype ----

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

scanAnnot = ScanAnnotationDataFrame(mydat)


## ---- Kinship (KING-robust) ----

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


## ---- PC-AiR and PC-Relate ----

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


## ---- Association testing (GLMM) ----

nullmod = fitNullModel(scanAnnot, outcome = "pheno",
                       covars = c(paste0("pc", 1:10), "sex", "age"),
                       cov.mat = myGRM,
                       family = "binomial")

genoload_2 = GdsGenotypeReader("SouthAfrica_genotype.gds")
genoIterator_2 = GenotypeBlockIterator(GenotypeData(genoload_2), snpBlock = 50000)

assoc = assocTestSingle(genoIterator_2, null.model = nullmod)

write.table(assoc, "GENESIS_SouthAfrica_Infection_Raw_summarystats.txt",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = " ")


## ---- Filtering ----
## Restrict to the QC-passing annotated variant set (MAF >= 5%, imputation
## R2 > 0.3, HWE p >= 1e-4)

annot_include = read.table("TB_GWAS_SouthAfrica_includedSNPs_annotated.txt",
                           header = TRUE, sep = " ")
annot_merge = annot_include[, c("variant.id", "allele", "alt")]

GEN5pct = merge(annot_merge, assoc, by = "variant.id")

dim(assoc)
dim(GEN5pct)
colSums(is.na(GEN5pct))

write.table(GEN5pct, "GENESIS_SouthAfrica_Infection_filtered_summarystats.txt",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = " ")


## ---- QC plots ----

png("Mann_GENESIS_SouthAfrica_Infection.png", width = 2500, height = 1000, bg = "white")
manhattan(GEN5pct, chr = "chr", bp = "pos", snp = "variant.id", p = "Score.pval",
          col = c("gray0", "gray51"))
dev.off()

png("QQ_GENESIS_SouthAfrica_Infection.png")
qq(GEN5pct$Score.pval)
dev.off()

N = length(GEN5pct$Score.pval)
lambda = dchisq(qchisq(median(na.omit(GEN5pct$Score.pval)), df = 1), df = 1) /
         dchisq(qchisq(median((1:N) / (N + 1)), df = 1), df = 1)
lambda


## ---- METAL input ----

metal = GEN5pct
metal$allele_dup = metal$allele
metal = separate(metal, allele, into = c("ALLELE0", "ALLELE1"), sep = ",")
metal = mutate(metal, ID = paste0("chr", chr, ":", pos, ":", ALLELE0, ":", ALLELE1))

colnames(metal) = c("variant.id", "ALLELE0", "ALLELE1", "alt",
                    "chromosome", "position", "N", "FREQ", "MAC",
                    "Score", "Score.SE", "Score.Stat", "P", "BETA", "SE",
                    "PVE", "allele_dup", "ID")

write.table(metal, "GENESIS_TB_SouthAfrica_Infection_Metal_input.txt",
            quote = FALSE, sep = " ", row.names = FALSE)
