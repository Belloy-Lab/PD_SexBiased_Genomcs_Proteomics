## SMR base script

# Libraries
library(dplyr)

# Set working directory to besd file output
setwd("/path/to/make_besd_file")


# Set the target folder path
target_dir <- "esd_files"

# Create the target folder if it doesn't exist
if (!dir.exists(target_dir)) {
  dir.create(target_dir)
}

# Define source folder paths
source_dirs <- c(
  "../data_clean_for_pQTL/esd_files/"
)

# Loop through each source folder and copy files to the target folder
for (src_dir in source_dirs) {
  if (dir.exists(src_dir)) {
    files <- list.files(src_dir, full.names = TRUE)  # List all files with full paths
    file.copy(files, target_dir, overwrite = TRUE)   # Copy files, overwrite if they already exist
  } else {
    warning(paste("Directory does not exist:", src_dir))  # Show warning if source directory is missing
  }
}

# manually copy and paste esd_files from "2_data_clean_for_pQTL_wingo"
my_flist <- read.table("../data_clean_for_pQTL/my.flist",header = T)

# Save as Linux-readable format
write.table(my_flist, "my.flist",
            sep = "\t",          # Use tab as the separator
            quote = FALSE,       # Do not add quotation marks
            row.names = FALSE,   # Do not include row numbers
            col.names = TRUE,    # Keep column headers
            fileEncoding = "UTF-8",  # Save with UTF-8 encoding
            eol = "\n")          # Use UNIX line endings


# data has been prepared, now running the smr to create besd-format files
system("chmod +x smr")
system("./smr --eqtl-flist my.flist --make-besd-dense --out brain_pQTL_besd")



#################################### SMR analysis ####################################
setwd("/path/to/SMR_analysis")
system("chmod +x smr")


# [1] PD female
system("./smr --bfile /path/to/plink/ld/bfile --gwas-summary ../1_data_clean_for_PD_GWAS/PD_female.ma --beqtl-summary ../data_clean_for_pQTL/esd_files/brain_pQTL_besd --peqtl-smr 1e-3 --out smr_res_female --thread-num 10")
# [2] PD male
system("./smr --bfile /path/to/plink/ld/bfile --gwas-summary ../1_data_clean_for_PD_GWAS/PD_male.ma --beqtl-summary ../data_clean_for_pQTL/esd_files/brain_pQTL_besd --peqtl-smr 1e-3 --out smr_res_male --thread-num 10")





