## Create PD Miami Plots

library(data.table)
library(tidyverse)
library(CMplot)

# SetWD
setwd("/path/to/output/directory/")


##########################################################################################################
## Female European
f_eur = fread("/path/to/output/PD_Female_gwama.clean")

# Get correct columns
mpf_eur = f_eur %>% 
  dplyr::select(SNP, CHR, BP, P) 


# define top SNPs to highlight
highlight_snps = c("rs..", "rs...")

# Create plot - v1
CMplot(mpf_eur, plot.type="m", LOG10=TRUE, col=c("grey30","grey60"),
       threshold=c(5e-8), threshold.lty=c(1), threshold.lwd=c(1), threshold.col=c("black"),
       highlight = highlight_snps,  # Highlight significant SNPs
       highlight.cex=2, 
       highlight.col="#c04e14",
       file="jpg",
       file.name = "Female_EUR_CMplot", 
       dpi=320,
       file.output=T,
       verbose=TRUE,
       width=20,
       height=8)



##########################################################################################################
## Male European
m_eur = fread("/storage1/fs1/belloy/Active/05_Projects/noahc/PD_PWAS/v2/GWAMA/PD_Male_gwama_clean_filtered.txt")

# Get correct columns
mpm_eur = m_eur %>% 
  dplyr::select(SNP, CHR, BP, P) 


# define top SNPs to highlight
highlight_snps = c("rs...")

# Create plot - v1
CMplot(mpm_eur, plot.type="m", LOG10=TRUE, col=c("grey30","grey60"),
       threshold=c(5e-8), threshold.lty=c(1), threshold.lwd=c(1), threshold.col=c("black"),
       highlight = highlight_snps,  # Highlight significant SNPs
       highlight.cex=2, 
       highlight.col= "dodgerblue", 
       file="jpg",
       file.name = "Male_EUR_CMplot", 
       dpi=320,
       file.output=T,
       verbose=TRUE,
       width=20,
       height=8)



