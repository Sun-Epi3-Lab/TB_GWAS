## TB GWAS - LD pruning
## Produces the LD-pruned GDS used for kinship, PC-AiR and PC-Relate
## from the full genotype GDS used for association testing.

library(gdsfmt)
library(SNPRelate)

cohorts = c("Brazil", "India", "SouthAfrica")

for (cohort in cohorts) {

  infile = paste0(cohort, "_genotype.gds")
  outfile = paste0(cohort, "_genotype_pruned.gds")

  geno = snpgdsOpen(infile)

  set.seed(100)
  snpset = snpgdsLDpruning(geno,
                           method = "corr",
                           ld.threshold = 0.2,
                           slide.max.bp = 500000,
                           maf = 0.05,
                           missing.rate = 0.05,
                           autosome.only = TRUE)

  pruned.ids = unlist(snpset, use.names = FALSE)

  print(cohort)
  print(length(pruned.ids))

  snpgdsClose(geno)

  snpgdsCreateGenoSet(infile, outfile, snp.id = pruned.ids)
}
