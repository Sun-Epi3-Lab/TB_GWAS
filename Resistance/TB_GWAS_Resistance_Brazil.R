## Batch submission on HPC

# Libraries to load
library("gdsfmt",lib.loc="/projects/sunlab/R.lib")
library("SNPRelate",lib.loc="/projects/sunlab/R.lib")
library(SeqArray)
library(GENESIS)
library(GWASTools)

# Pheno
pheno_file = read.csv("TB_GWAS_PCAiR_Brazil_def1_Pheno_Final_v2.csv", header = T)
is.data.frame(pheno_file)

pheno_file$sex <- ifelse(pheno_file$sex == 1, "M", 
                         ifelse(pheno_file$sex == 2, "F", 
                                ifelse(pheno_file$sex == 999, NA, NA)))

# make a data.frame
mydat <- data.frame(scanID = pheno_file$IID, 
                    pc1 = pheno_file$PC1, pc2 = pheno_file$PC2, pc3 = pheno_file$PC3, pc4 = pheno_file$PC4,
                    pc5 = pheno_file$PC5, pc6 = pheno_file$PC6, pc7 = pheno_file$PC7, pc8 = pheno_file$PC8,
                    pc9 = pheno_file$PC9, pc10 = pheno_file$PC10,
                    age = pheno_file$age, sex = pheno_file$sex,
                    pheno = pheno_file$TB_Resistance)
head(mydat)

scanAnnot <- ScanAnnotationDataFrame(mydat)
scanAnnot

# Read in GDS file
allgeno <- snpgdsOpen("TB_GWAS_Brazil_Pruned_all_merged.gds")
sample.ids <- read.gdsn(index.gdsn(allgeno, "sample.id"))
head(sample.ids)
length(sample.ids)
variant.ids <- read.gdsn(index.gdsn(allgeno, "snp.id"))
head(variant.ids)

matrix <- snpgdsIBDKING(allgeno, sample.id=mydat$scanID, snp.id=variant.ids, autosome.only=TRUE, 
                        remove.monosnp=TRUE, maf=NaN, missing.rate=NaN, 
                        type="KING-robust", family.id=NULL, num.thread=1, verbose=TRUE)

kinship <- matrix$kinship
sampids <- matrix$sample.id

if (all(names(kinship) == 1:ncol(kinship))) {
  # Set row and column names
  rownames(kinship) <- sampids
  colnames(kinship) <- sampids
}

kinship[1:5,1:5]

# Run PC-AiR
mypcair <- pcair(allgeno, kinobj = kinship, divobj = kinship, sample.include = mydat$scanID)

# Extract principal components (eigenvectors)
pcs <- mypcair$vectors

### PC-Relate
genoload <- GdsGenotypeReader(filename = "TB_GWAS_Brazil_Pruned_all_merged_pcrelate.gds")
fullgeno <- GenotypeData(genoload)

genoIterator <- GenotypeBlockIterator(fullgeno, snpBlock=50000)

mypcrelate <- pcrelate(genoIterator, pcs = mypcair$vectors[,1:10], 
                       training.set = mypcair$unrels,
                       sample.include = mydat$scanID,
                       ibd.probs = FALSE)

myGRM <- pcrelateToMatrix(mypcrelate)
myGRM[1:5,1:5]

# run GWAS analysis
# linear mixed model
nullmod_lmm <- fitNullModel(scanAnnot, outcome = "pheno", 
                            covars = c("pc1","pc2","pc3","pc4","pc5","pc6","pc7","pc8","pc9","pc10","sex","age"),
                            cov.mat = myGRM,
                            family = "binomial")

# Run SNP-Phenotype association test
genoload_2 <- GdsGenotypeReader(filename = "TB_GWAS_Brazil_all_merged_duplicate.gds")
fullgeno_2 <- GenotypeData(genoload_2)

genoIterator <- GenotypeBlockIterator(fullgeno_2, snpBlock=50000)

assoc <- assocTestSingle(genoIterator, null.model = nullmod_lmm)
head(assoc)

write.table(assoc, file="GENESIS_Brazil_def1_Final_Raw_summarystats_v3.txt", col.names = T, row.names = F, quote = F, sep = " ")
save.image("GENESIS_Brazil_def1_Final_Raw_summarystats_v3.RData")
