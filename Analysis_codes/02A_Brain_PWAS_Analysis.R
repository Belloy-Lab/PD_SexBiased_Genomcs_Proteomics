### Prepare data fro PWAS and run Fusion association

# Libraries
library(data.table)
library(rtracklayer)
library(MungeSumstats)


############################################################################################
#  Munge separately for male and female 
for (sex in c("male", "female")) {
  if (sex == "male") {
    sumstats[, `:=`(
      beta = log(male_OR),
      beta_se = log(male_OR) / male_z, 
      p = male_p.value, 
      n = male_n_samples
    )]
  } else{
    sumstats[, `:=`(
      beta = log(female_OR),
      beta_se = log(female_OR) / female_z, 
      p = female_p.value, 
      n = female_n_samples
    )]
  }
  
  mapping <- matrix(c(
    "chromosome", "CHR",
    "position", "BP",
    "SNP", "SNP",
    "reference_allele", "A2",
    "other_allele", "A1",
    "n", "N",
    "eaf", "FRQ",
    "beta", "BETA",
    "beta_se", "SE",
    "p", "P",
    "effect", "DIRECTION"
  ), ncol = 2, byrow = T)
  mapping <- as.data.frame(toupper(mapping))
  colnames(mapping) <- c("Uncorrected", "Corrected")
  
  munged_obj <- format_sumstats(
    path = sumstats[, .(
      chromosome, position, SNP, 
      reference_allele, other_allele, 
      eaf, beta, beta_se, p, n
    )],
    ref_genome = "GRCh37",
    mapping_file = mapping,
    bi_allelic_filter = FALSE,
    flip_frq_as_biallelic = TRUE,
    # Filtering
    FRQ_filter = 0.001,
    save_format = "LDSC",
    save_path = output_paths[[sex]],
    nThread = 4, 
    force_new = TRUE
  )
}


############################################################################################
# Source fusion association to run PWAS analyses
source(github.com/gusevlab/fusion_twas/blob/master/FUSION.assoc_test.R)




