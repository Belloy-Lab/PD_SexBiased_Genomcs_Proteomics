## Colocboost base script

# Libraries
library(data.table)
library(tidyverse)
library(colocboost)


# Run colocboost
#' @param gwas_subset Sex-stratified GWAS dataframe
#' @param pqtl_subset Sex-stratified pQTL dataframe; sex-matched to gwas_subset
#' @param pqtl_bothsex_subset Non-sex-stratified pQTL dataframe
#' @param ld_mt_eur LD Matrix for SNPs in subset
res <- colocboost(
  sumstat = list(
    gwas = data.frame(
      variant = gwas_subset$snp,
      z = gwas_subset$Z,
      n = N_gwas
    ),
    pqtl1 = data.frame(
      variant = pqtl_subset$snp,
      z = pqtl_subset$z,
      n = pqtl_subset$N
    ), 
    pqtl2 = data.frame(
      variant = pqtl_bothsex_subset$snp,
      z = pqtl_bothsex_subset$z,
      n = pqtl_bothsex_subset$N
    )
  ),
  LD = ld_mt_eur, 
  focal_outcome_idx = 1
)
if (!is.null(res$cos_summary)) {
  test[[gene_name]] <- res$cos_summary
} else{
  test[[gene_name]] <- NA
}




