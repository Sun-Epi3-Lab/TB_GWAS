# Novel Genetic Locus Associated with Resistance to *M. tuberculosis* Infection: A Multi-Ancestry Genome-Wide Association Study

Analysis code for the manuscript by Gandhi et al.

This repository contains the scripts used for the genome-wide association analyses, meta-analyses, and post-GWAS analyses reported in the manuscript.

**Data availability**

- Individual-level genotype and phenotype data: dbGaP accession `phs004974.v1`
- Full summary statistics: GWAS Catalog accessions `GCST91009805` (GWAS for resistance) and `GCST91009806` (GWAS for *Mtb* infection)

---

## Repository structure

Each analysis has its own folder containing one R script per contributing cohort and a single METAL file for the meta-analysis. Cohort scripts are named by analysis and country.

```
Resistance_GWAS/
    TB_GWAS_Resistance_Brazil.R
    TB_GWAS_Resistance_India.R
    TB_GWAS_Resistance_METAL.sh

Infection_GWAS/
    TB_GWAS_Infection_Brazil.R
    TB_GWAS_Infection_India.R
    TB_GWAS_Infection_SouthAfrica.R
    TB_GWAS_Infection_METAL.sh

Sensitivity1_GWAS/
    TB_GWAS_Sens1_Brazil.R
    TB_GWAS_Sens1_India.R
    TB_GWAS_Sens1_METAL.sh

Sensitivity2_GWAS/
    TB_GWAS_Sens2_Brazil.R
    TB_GWAS_Sens2_India.R
    TB_GWAS_Sens2_METAL.sh

Sensitivity3_GWAS/
    TB_GWAS_Sens3_Brazil.R
    TB_GWAS_Sens3_India.R
    TB_GWAS_Sens3_SouthAfrica.R
    TB_GWAS_Sens3_METAL.sh

Sensitivity4_GWAS/
    TB_GWAS_Sens4_Brazil.R
    TB_GWAS_Sens4_India.R
    TB_GWAS_Sens4_SouthAfrica.R
    TB_GWAS_Sens4_METAL.sh

Sensitivity5_GWAS/
    TB_GWAS_Sens5_METAL.sh

Additional_Scripts/
    SNP_Annotation_and_LD_Pruning/
        TB_GWAS_Annotated_SNP_List.R
        TB_GWAS_LD_Pruning.R
    TWAS_Colocalization/
        TWAS_Coloc_Prep.R
        TWAS_Coloc_Association_Test.R
        Run_TWAS_Coloc.sh
        TWAS_Coloc_Results.R
    HLA_Imputation/
        Run_HLA_Imputation.sh
        TB_GWAS_HLA_Association.R
        TB_GWAS_HLA_METAL.sh
```

Sensitivity Analysis #5 uses the same cohort-level results as the main *Mtb* infection analysis, restricted to Brazil and India, and therefore contains only a METAL file.

---

## Analysis workflow

### 1. Phenotype construction

Participants were assigned to one of eight categories using interferon gamma release assay (IGRA) and tuberculin skin test (TST) results, the infectiousness of the index patient, and the degree of exposure to that index patient.

Participants with negative results for all IGRA or TST tests performed were classified into five categories. Those exposed to an index patient with high infectiousness (cavitary disease, smear grade 2+/3+) who also had a high degree of exposure (slept in the same room, or spent five or more hours indoors together) were placed in the Resister categories:

- **Resister A** — both a negative IGRA and a negative TST, with at least one test performed 90 or more days after the index patient's diagnosis.
- **Resister B** — either IGRA results or TST results, but not both; the latest of those results was 90 or more days after the index patient's diagnosis.
- **Resister C** — IGRA or TST results whose latest test was fewer than 90 days after the index patient's diagnosis.
- **Uninfected A** — index patient infectiousness was medium or low, or exposure to the index patient was low.
- **Uninfected B** — index patient infectiousness data or exposure data were missing.

Participants with positive results for all IGRA and TST tests performed, or a history of TB disease, were classified as *Mtb* infected:

- **Infected A** — both IGRA and TST results available.
- **Infected B** — either an IGRA result or a TST result available, but not both.

Participants with both IGRA and TST results available, with at least one positive and one negative result, were classified as **Discordant**.

Each analysis draws its cases and controls from these categories as follows:

| Analysis | Cases | Controls | Cohorts |
|---|---|---|---|
| GWAS for resistance | Resister A/B/C (n=448) | Uninfected A/B, Discordant, Infected A/B (n=2,710) | Brazil, India |
| Sensitivity Analysis #1 | Resister A/B/C (n=448) | Infected A/B, Discordant (n=1,847) | Brazil, India |
| Sensitivity Analysis #2 | Resister A/B (n=334) | Uninfected A/B, Discordant, Infected A/B (n=2,710) | Brazil, India |
| Sensitivity Analysis #3 | Resister A/B/C, Uninfected B (n=957) | All others (n=2,932) | Brazil, India, South Africa |
| GWAS for *Mtb* infection | Infected A/B (n=1,922) | Discordant, Uninfected A/B, Resister A/B/C (n=1,967) | Brazil, India, South Africa |
| Sensitivity Analysis #4 | Infected A/B, Discordant (n=2,274) | All others (n=1,615) | Brazil, India, South Africa |
| Sensitivity Analysis #5 | Infected A/B (n=1,513) | Discordant, Uninfected A/B, Resister A/B/C (n=1,645) | Brazil, India |

Phenotype files are distributed through dbGaP and contain the participant identifier, the phenotype for the relevant analysis, age, sex, and the first ten principal components.

### 2. Genotyping and quality control

Genotyping was performed on the Illumina Global Screening Array v3. Positive control and duplicated samples were included to assess reproducibility. Samples were required to have a call rate above 95%. Samples with a mismatch between genotype-derived sex and reported sex, and duplicated samples, were removed. Of 4,058 enrolled participants, 3,959 were genotyped and 3,889 passed quality control (1,631 India, 1,527 Brazil, 731 South Africa).

### 3. Imputation

Genotype data were uploaded to the NHLBI BioData Catalyst Imputation Server (imputation.biodatacatalyst.nhlbi.nih.gov) and imputed against the TOPMed reference panel using Minimac4. Imputed variants are in GRCh38 and were filtered at imputation quality R² > 0.3.

### 4. Principal components and relatedness

Principal components were derived with the PC-AiR function in GENESIS, using kinship coefficients estimated by KING-robust on LD-pruned genotypes. A genetic relatedness matrix was estimated with PC-Relate using those principal components. To visualize ancestry, study genotypes were merged with the 1000 Genomes Project reference panel. Non-autosomal chromosomes were excluded from all analyses.

### 5. Variant annotation and LD pruning

`Additional_Scripts/SNP_Annotation_and_LD_Pruning/`

`TB_GWAS_Annotated_SNP_List.R` builds the annotated list of variants retained for analysis in each cohort. Variants are excluded if the minor allele frequency is below 5% or the Hardy-Weinberg equilibrium p-value is below 1×10⁻⁴. The resulting file carries the variant identifier, rsID, chromosome, position, and alleles, and is used to filter each cohort's summary statistics before meta-analysis.

`TB_GWAS_LD_Pruning.R` produces the LD-pruned genotype file used for kinship estimation, PC-AiR, and PC-Relate. Variants are pruned at r² < 0.2 in 500kb sliding windows.

### 6. Cohort-level association testing

Each cohort script performs the full per-cohort analysis in one pass:

1. Reads the phenotype file and constructs the covariate set (age, sex, and the top ten principal components).
2. Estimates kinship with KING-robust and derives principal components with PC-AiR, both on the LD-pruned genotypes.
3. Estimates the genetic relatedness matrix with PC-Relate.
4. Fits a null generalized linear mixed model with penalized quasi-likelihood approximation in GENESIS, using a binomial family and the genetic relatedness matrix as a random effect.
5. Tests each variant for association with the outcome.
6. Filters the results to the annotated variant list from step 5 above.
7. Produces a Manhattan plot, a QQ plot, and the genomic inflation factor.
8. Writes the summary statistics in the column format required by METAL.

### 7. Meta-analysis

Each METAL file performs a fixed-effects, inverse-variance-weighted meta-analysis of the cohort-level results, using each study's effect size and standard error. Genomic control is applied to each contributing study prior to meta-analysis, and between-study heterogeneity is assessed with Cochran's Q and the I² statistic.

Cohorts are processed in the order Brazil, India, South Africa. This order determines the per-cohort direction of effect reported in the METAL `Direction` column.

A genome-wide significance threshold of p < 5×10⁻⁸ was used, and a locus was defined as a window of 250,000 base pairs on either side of a sentinel variant.

---

## Post-GWAS analyses

### Functional annotation

To determine whether the chromosome 13 locus had existing evidence of functional or regulatory activity, HaploReg v4.1, RegulomeDB, UK Biobank, the Open Targets Genetics portal, Ensembl VEP, the UCSC Genome Browser, and ENCODE were searched for annotations at the lead variant. These searches were performed through each resource's web interface and are not scripted.

Gene-based annotation was performed with MAGMA in FUMA's SNP2GENE function (v1.5.2) using default parameters.

Chromatin interaction mapping was performed in FUMA's SNP2GENE function using Hi-C data from all 21 available tissue and cell types (GSE87112), applying the default FDR significance threshold of 1×10⁻⁶.

### TWAS and colocalization

`Additional_Scripts/TWAS_Colocalization/`

A transcriptome-wide association study and colocalization analysis were performed with FUSION, using GTEx v8 whole blood expression prediction models for all genes within ±500kb of the lead variant on chromosome 13.

1. `TWAS_Coloc_Prep.R` restricts the meta-analysis summary statistics to chromosome 13, lifts positions from GRCh38 to GRCh37 to match the FUSION LD reference panel, matches variants to reference rsIDs while handling allele order swaps and strand flips, and subsets the whole blood weights to the ±500kb window.
2. `Run_TWAS_Coloc.sh` runs the association test.
3. `TWAS_Coloc_Association_Test.R` is the FUSION association script, with colocalization wrapped so that a failure on one gene does not halt the run.
4. `TWAS_Coloc_Results.R` loads and sorts the results.

Colocalization is run for every gene in the window regardless of TWAS significance.

### HLA imputation and association

`Additional_Scripts/HLA_Imputation/`

1. `Run_HLA_Imputation.sh` extracts the extended MHC region (chr6:25–35Mb) from each cohort's genotype data and imputes classical HLA alleles, amino acid residues, and SNPs using SNP2HLA from the HLA-TAPAS pipeline with the bundled 1000 Genomes reference panel.
2. `TB_GWAS_HLA_Association.R` tests the imputed markers against *Mtb* infection in each cohort, using the same generalized linear mixed model, covariates, and genetic relatedness matrix as the genome-wide analyses. The relatedness matrix is estimated from genome-wide pruned genotypes rather than from the MHC region alone. Markers are retained at imputation quality R² > 0.3 and minor allele frequency ≥ 5%.
3. `TB_GWAS_HLA_METAL.sh` meta-analyses the cohort results.

---

## Software versions

| Software | Version |
|---|---|
| R | 4.2.2 |
| GENESIS | 2.28.0 |
| SNPRelate | 1.32.2 |
| SeqArray | 1.38.0 |
| SeqVarTools | 1.36.0 |
| GWASTools | 1.44.0 |
| qqman | 0.1.9 |
| coloc | 5.1.0 |
| PLINK 2 | v2.00a3LM 64-bit Intel (31 Aug 2020) |
| FUMA | 1.5.2 |
| METAL | Willer et al., *Bioinformatics* 2010 |
| FUSION | Gusev et al., *Nature Genetics* 2016 — http://gusevlab.org/projects/fusion/ |
| HLA-TAPAS | Luo et al., *Nature Genetics* 2021 — https://github.com/immunogenomics/HLA-TAPAS |
| Minimac4 | NHLBI BioData Catalyst Imputation Server v4.1.2 |

METAL, FUSION, and HLA-TAPAS are not released under version numbers and are cited by publication and repository.

---

## External reference data

The following are required by the post-GWAS scripts and are not included in this repository.

| Resource | Used by | Source |
|---|---|---|
| FUSION LD reference panel (1000G) | TWAS / colocalization | http://gusevlab.org/projects/fusion/ |
| GTEx v8 whole blood expression weights | TWAS / colocalization | http://gusevlab.org/projects/fusion/ |
| UCSC chain file `hg38ToHg19.over.chain` | TWAS / colocalization | http://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/ |
| HLA-TAPAS 1000G reference panel (`1000G.bglv4`) | HLA imputation | Bundled with HLA-TAPAS |
| Hi-C data (GSE87112) | Chromatin interaction mapping | Accessed through FUMA |
| TOPMed reference panel | Imputation | imputation.biodatacatalyst.nhlbi.nih.gov |

The chain file must be decompressed before use.

---

## Run order

1. `Additional_Scripts/SNP_Annotation_and_LD_Pruning/TB_GWAS_LD_Pruning.R`
2. `Additional_Scripts/SNP_Annotation_and_LD_Pruning/TB_GWAS_Annotated_SNP_List.R`
3. The cohort scripts for the analysis of interest, one per contributing country.
4. The METAL file for that analysis.

Sensitivity Analysis #5 requires only step 4, run after the main *Mtb* infection cohort scripts.

For the post-GWAS analyses, run after the relevant meta-analysis is complete:

- TWAS and colocalization: `TWAS_Coloc_Prep.R`, then `Run_TWAS_Coloc.sh`, then `TWAS_Coloc_Results.R`
- HLA: `Run_HLA_Imputation.sh`, then `TB_GWAS_HLA_Association.R`, then `TB_GWAS_HLA_METAL.sh`
