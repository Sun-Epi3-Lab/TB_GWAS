#!/bin/bash
## TWAS / colocalization - chromosome 13 locus, GTEx v8 whole blood
##
## --coloc_P 1 runs colocalization for every gene in the window regardless of
## TWAS significance, which is appropriate for a small set of genes at a
## single locus.
##
## --GWASN is the total sample size of the GWAS for resistance meta-analysis
## (448 resisters + 2,710 controls).
##
## Set FUSION_DIR to the directory holding the FUSION LDREF and WEIGHTS
## reference data (http://gusevlab.org/projects/fusion/).

#SBATCH --mem=16000
#SBATCH -c 4
#SBATCH -o TWAS_chr13.out
#SBATCH -e TWAS_chr13.err

module load R/4.2.2

FUSION_DIR=/path/to/fusion_twas

Rscript TWAS_Coloc_Association_Test.R \
  --sumstats TB_chr13_TWAS_input.txt \
  --weights Whole_Blood_chr13_window.pos \
  --weights_dir $FUSION_DIR/WEIGHTS \
  --ref_ld_chr $FUSION_DIR/LDREF/1000G.ALL. \
  --chr 13 \
  --coloc_P 1 \
  --GWASN 3158 \
  --out TB_Whole_Blood_chr13.dat
