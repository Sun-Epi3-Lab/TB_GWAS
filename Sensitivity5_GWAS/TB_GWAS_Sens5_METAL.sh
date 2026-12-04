## TB GWAS - Sensitivity Analysis #5 - meta-analysis of Brazil and India only
## Uses the same cohort-level inputs as the main Mtb infection analysis,
## restricted to Brazil and India.

metal

GENOMICCONTROL ON
AVERAGEFREQ ON
SCHEME STDERR
MARKER ID
WEIGHT N
ALLELE ALLELE0 ALLELE1
FREQ FREQ
EFFECT BETA
STDERR SE
PVAL P

PROCESS GENESIS_TB_Brazil_Infection_Metal_input.txt
PROCESS GENESIS_TB_India_Infection_Metal_input.txt

OUTFILE META_GENESIS_TB_GWAS_Sens5_ .tbl
ANALYZE HETEROGENEITY

QUIT
