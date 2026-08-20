## Coloc SuSiE base script

# Libraries
library(coloc)
library(tidyverse)
library(locuscomparer)


###########################################################################################
## Prepare data for coloc.susie

# PD GWAS coloc.susie preperation
PDl <- as.list(merged[,c("PD_BETA","varbeta_PD","SNP","BP","PD_EAF")])
names(PDl)[1:5] <- c("beta","varbeta","snp","position","MAF")
names(PDl$beta) <- PDl$snp
names(PDl$varbeta) <- PDl$snp
PDl$N <- median(merged$PD_N, na.rm = TRUE)

matching_snps_PDl <- PDl$snp %in% snps
PDl$beta <- PDl$beta[matching_snps_PDl]
PDl$varbeta <- PDl$varbeta[matching_snps_PDl]
PDl$snp <- PDl$snp[matching_snps_PDl]
PDl$position <- PDl$position[matching_snps_PDl]
PDl$MAF <- PDl$MAF[matching_snps_PDl]
PDl$LD <- LD
PDl$type <- "cc"
cc <- PDl

common_snps <- intersect(cc$snp, colnames(cc$LD))
cc_index <- match(common_snps, cc$snp)
ld_index <- match(common_snps, colnames(cc$LD))

cc$beta <- cc$beta[cc_index]
cc$varbeta <- cc$varbeta[cc_index]
cc$snp <- cc$snp[cc_index]
cc$position <- cc$position[cc_index]
cc$MAF <- cc$MAF[cc_index]
cc$LD <- cc$LD[ld_index, ld_index]


# QTL data coloc.susie preperation
traitl <- as.list(merged[,c("QTL_BETA","varbeta_t2","SNP","BP","QTL_EAF")])
names(traitl)[1:5] <- c("beta","varbeta","snp","position","MAF")
names(traitl$beta) <- traitl$snp
names(traitl$varbeta) <- traitl$snp
traitl$N <- round(median(merged$QTL_N, na.rm = TRUE))

matching_snps_traitl <- traitl$snp %in% snps
traitl$beta <- traitl$beta[matching_snps_traitl]
traitl$varbeta <- traitl$varbeta[matching_snps_traitl]
traitl$snp <- traitl$snp[matching_snps_traitl]
traitl$position <- traitl$position[matching_snps_traitl]
traitl$MAF <- traitl$MAF[matching_snps_traitl]
traitl$LD <- LD
traitl$type <- "quant"
eq <- traitl

common_snps <- intersect(eq$snp, colnames(eq$LD))
eq_index <- match(common_snps, eq$snp)
ld_index <- match(common_snps, colnames(eq$LD))

eq$beta <- eq$beta[eq_index]
eq$varbeta <- eq$varbeta[eq_index]
eq$snp <- eq$snp[eq_index]
eq$position <- eq$position[eq_index]
eq$MAF <- eq$MAF[eq_index]
eq$LD <- eq$LD[ld_index, ld_index]


###########################################################################################
## Run coloc.susie with sequenced coverages
coverage_values <- seq(0.95, 0.05, by = -0.1)
for (coverage in coverage_values) {
  cs_length_S1 <- 0
  cs_length_S2 <- 0
  result <- tryCatch({
    S1_tmp <- runsusie(cc, coverage = coverage, max_iter = 10000)
    S2_tmp <- runsusie(eq, coverage = coverage, max_iter = 10000)
    list(S1 = S1_tmp, S2 = S2_tmp)
  }, error = function(e) {
    message("Error encountered at coverage ", coverage, ": ", e)
    NULL
  })
  if (!is.null(result)) {
    cs_length_S1 <- length(result$S1$sets$cs)
    cs_length_S2 <- length(result$S2$sets$cs)
    if (cs_length_S1 > 0 & cs_length_S2 > 0) {
      S1 <- result$S1; S2 <- result$S2
      break
    }
  }
}


# Run coloc.susie and return the maximum posterior probability
out <- coloc.susie(S1, S2)


###########################################################################################
## Get results for maximum PP4
print(out$summary)
index_row <- which.max(out$summary$PP.H4.abf)
coloc_PP0 = out$summary$PP.H0.abf[index_row]
coloc_PP1 = out$summary$PP.H1.abf[index_row]
coloc_PP2 = out$summary$PP.H2.abf[index_row]
coloc_PP3 = out$summary$PP.H3.abf[index_row]
coloc_PP4 = out$summary$PP.H4.abf[index_row]

coloc_hit1 = out$summary$hit1[index_row]
coloc_hit2 = out$summary$hit2[index_row]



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

