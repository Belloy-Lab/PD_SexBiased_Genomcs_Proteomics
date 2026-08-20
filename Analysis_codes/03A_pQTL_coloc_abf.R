## Coloc ABF base script

# Libraries
library(coloc)
library(tidyverse)
library(locuscomparer)


###########################################################################################
## Prepare data for coloc.abf

# D1 (PD GWAS data from merged input file)
D1 <- list(
  pvalues = merged$PD_P, # PD GWAS p-value
  type = "cc", # "cc" for case-control outcome variable
  snp = merged$SNP, # SNP
  position = merged$BP, # SNP basepair position
  N = merged$PD_N, # PD GWAS sample size
  MAF = merged$PD_EAF, # SNP effect allele frequency in PD GWAS
  s = merged_c$s # Number of cases / (number of cases + number of controls)
)

check_dataset(D1)

# D2 (pQTL data from merged input file)
D2 <- list(
  pvalues = merged$QTL_P, # QTL p-value
  type = "quant", # "quant" for quantitative outcome variable
  snp = merged$SNP, # SNP
  position = merged$BP, # SNP basepair position
  N = merged$QTL_N, # QTL data sample size
  MAF = merged$QTL_EAF # SNP effect allele frequency in QTL data
)

check_dataset(D2)


###########################################################################################
## Run Colocalization

# Run coloc.abf (default parameters)
coloc_results_default = coloc.abf(dataset1 = D1, dataset2 = D2)



###########################################################################################
## Create Locus Compare plot

# Get variables for outcome variable 1 (Parkinson's disease) - extract rsID and p-value
pd_comp <- merged %>%
  dplyr::select(SNP, PD_P) %>%
  dplyr::rename(rsid = SNP, pval = PD_P) %>% 
  arrange(pval)

# Get variables for outcome variable 2 (QTL) - extract rsID and p-value
qtl_comp <- merged %>%
  dplyr::select(SNP, QTL_P) %>%
  dplyr::rename(rsid = SNP, pval = QTL_P) %>% 
  arrange(pval)

# Define lead SNP (Top SNP in PD dataset and QTL dataset)
rsID1 = pd_comp$rsid[1]
rsID2 = qtl_comp$rsid[1]

# Create locus compare plot (tagging top PD GWAS variant)
locuscompare(in_fn1 = pd_comp, in_fn2 = qtl_comp, snp = rsID1, title = "PD GWAS", title2 = "QTL", genome = "hg38", lz_ylab_linebreak = T)

# Create locus compare plot (tagging top QTL variant)
locuscompare(in_fn1 = pd_comp, in_fn2 = qtl_comp, snp = rsID2, title = "PD GWAS", title2 = "QTL", genome = "hg38", lz_ylab_linebreak = T)
