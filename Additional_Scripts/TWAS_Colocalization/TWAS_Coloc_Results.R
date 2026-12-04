## TWAS / colocalization - results
## COLOC.PP4 is the posterior probability that the GWAS and eQTL signals
## share a causal variant; COLOC.PP3 that they have distinct causal variants.

library(data.table)

res = fread("TB_Whole_Blood_chr13.dat", header = TRUE)
res = res[order(TWAS.P)]

cols = c("ID", "CHR", "P0", "P1", "TWAS.Z", "TWAS.P", "BEST.GWAS.ID", "EQTL.ID",
         "COLOC.PP0", "COLOC.PP1", "COLOC.PP2", "COLOC.PP3", "COLOC.PP4")
res = res[, ..cols]

res

fwrite(res, "TB_Whole_Blood_chr13_results.csv")
