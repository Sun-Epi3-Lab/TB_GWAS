## TB GWAS - annotated list of QC-passing variants
##
## Builds the variant annotation table used to filter each cohort's summary
## statistics. Variants are excluded if MAF < 5% or if the Hardy-Weinberg
## equilibrium p-value is below 1e-4. Imputation quality (R2 > 0.3) was
## applied upstream at the imputation step.

library(SeqArray)
library(SeqVarTools)


## ---- Brazil ----

data = seqOpen("Brazil_genotype.gds")

annot = data.frame(
  variant.id = seqGetData(data, "variant.id"),
  rs = seqGetData(data, "annotation/id"),
  chromosome = seqGetData(data, "chromosome"),
  position = seqGetData(data, "position"),
  allele = seqGetData(data, "allele"),
  alt = seqGetData(data, "$alt"),
  stringsAsFactors = FALSE
)

hwe.res = hwe(data)
hwe_exclude = annot$variant.id[!is.na(hwe.res$p) & hwe.res$p < 1e-4]

maf = seqAlleleFreq(data, minor = TRUE)
maf_exclude = annot$variant.id[maf < 0.05]

excludeSNP = unique(c(maf_exclude, hwe_exclude))
keepSNP = setdiff(annot$variant.id, excludeSNP)

nrow(annot)
length(excludeSNP)
length(keepSNP)

annot_include = annot[annot$variant.id %in% keepSNP, ]

write.table(annot_include, "TB_GWAS_Brazil_includedSNPs_annotated.txt",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = " ")

seqClose(data)


## ---- India ----

data = seqOpen("India_genotype.gds")

annot = data.frame(
  variant.id = seqGetData(data, "variant.id"),
  rs = seqGetData(data, "annotation/id"),
  chromosome = seqGetData(data, "chromosome"),
  position = seqGetData(data, "position"),
  allele = seqGetData(data, "allele"),
  alt = seqGetData(data, "$alt"),
  stringsAsFactors = FALSE
)

hwe.res = hwe(data)
hwe_exclude = annot$variant.id[!is.na(hwe.res$p) & hwe.res$p < 1e-4]

maf = seqAlleleFreq(data, minor = TRUE)
maf_exclude = annot$variant.id[maf < 0.05]

excludeSNP = unique(c(maf_exclude, hwe_exclude))
keepSNP = setdiff(annot$variant.id, excludeSNP)

nrow(annot)
length(excludeSNP)
length(keepSNP)

annot_include = annot[annot$variant.id %in% keepSNP, ]

write.table(annot_include, "TB_GWAS_India_includedSNPs_annotated.txt",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = " ")

seqClose(data)


## ---- South Africa ----

data = seqOpen("SouthAfrica_genotype.gds")

annot = data.frame(
  variant.id = seqGetData(data, "variant.id"),
  rs = seqGetData(data, "annotation/id"),
  chromosome = seqGetData(data, "chromosome"),
  position = seqGetData(data, "position"),
  allele = seqGetData(data, "allele"),
  alt = seqGetData(data, "$alt"),
  stringsAsFactors = FALSE
)

hwe.res = hwe(data)
hwe_exclude = annot$variant.id[!is.na(hwe.res$p) & hwe.res$p < 1e-4]

maf = seqAlleleFreq(data, minor = TRUE)
maf_exclude = annot$variant.id[maf < 0.05]

excludeSNP = unique(c(maf_exclude, hwe_exclude))
keepSNP = setdiff(annot$variant.id, excludeSNP)

nrow(annot)
length(excludeSNP)
length(keepSNP)

annot_include = annot[annot$variant.id %in% keepSNP, ]

write.table(annot_include, "TB_GWAS_SouthAfrica_includedSNPs_annotated.txt",
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = " ")

seqClose(data)
