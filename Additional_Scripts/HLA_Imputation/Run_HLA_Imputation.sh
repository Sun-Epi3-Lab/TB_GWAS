## HLA imputation - HLA-TAPAS / SNP2HLA
##
## Extracts the extended MHC region (chr6:25-35Mb) from each cohort's
## genotype data and imputes classical HLA alleles and amino acid residues
## using the 1000 Genomes reference panel bundled with HLA-TAPAS.
##
## Set PLINK2 and the input prefixes to the paths on your own system.

PLINK2=/path/to/plink2


## ---- Brazil ----

$PLINK2 \
  --bfile Brazil_chr6 \
  --chr 6 \
  --from-mb 25 \
  --to-mb 35 \
  --make-bed \
  --out Brazil_MHC

python3 -m SNP2HLA \
  --target Brazil_MHC \
  --out Brazil_HLA_Imputed \
  --reference resources/1000G.bglv4 \
  --nthreads 4 \
  --mem 4g


## ---- India ----

$PLINK2 \
  --bfile India_chr6 \
  --chr 6 \
  --from-mb 25 \
  --to-mb 35 \
  --make-bed \
  --out India_MHC

python3 -m SNP2HLA \
  --target India_MHC \
  --out India_HLA_Imputed \
  --reference resources/1000G.bglv4 \
  --nthreads 4 \
  --mem 4g


## ---- South Africa ----

$PLINK2 \
  --bfile SouthAfrica_chr6 \
  --chr 6 \
  --from-mb 25 \
  --to-mb 35 \
  --make-bed \
  --out SouthAfrica_MHC

python3 -m SNP2HLA \
  --target SouthAfrica_MHC \
  --out SouthAfrica_HLA_Imputed \
  --reference resources/1000G.bglv4 \
  --nthreads 4 \
  --mem 4g
