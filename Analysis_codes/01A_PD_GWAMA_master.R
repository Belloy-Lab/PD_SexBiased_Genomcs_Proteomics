# EUR GWAMA for sex-stratified GWAS of PD

library(data.table)
library(tidyverse)
library(Rfast)

## Establish output directory and GWAMA call
out_dir = "/path/to/output/directory/"
setwd(out_dir)


################################################################################################################################################################
## Female GWAMA
################################################################################
bf = fread(paste0(out_dir, "Blauwendraat_Female_clean_buildGRCh38.txt"), header = T)
fgf = fread(paste0(out_dir, "FinnGen_Female_clean_buildGRCh38.txt"), header = T)

# Make key file
key = bf %>% 
  dplyr::select(rsID, MARKER)

# Make Map file
map = rbind(bf, fgf) %>% 
  distinct(MARKER, .keep_all = T) %>%  
  mutate(EMP = 0) %>% 
  arrange(CHR, POS) 
map = map %>% dplyr::select(CHR, MARKER, EMP, POS)

fwrite(map, paste0(out_dir, "female_gwama.map.txt"), col.names = F, sep="\t")

## Run GWAMA
# list of files to meta-analyze - need to clarify this is just a list of file paths to the appropriate files for GWAMA
gwamaf = paste(paste0(out_dir, "Blauwendraat_Female_clean_buildGRCh38.txt"), 
               paste0(out_dir, "FinnGen_Female_clean_buildGRCh38.txt"),
               collapse = "\n")
gwaman = paste(out_dir, "PD_female_gwama.merge_list.txt", sep="")
writeLines(gwamaf, gwaman)


# Execute this in interactive session command line - Use general-utility:1.0 docker
/usr/bin/GWAMA \
--map "/path/to/out_dir/female_gwama.map.txt" \
--name_marker MARKER \
--indel_alleles \
--filelist "/path/to/out_dir/PD_female_gwama.merge_list.txt" \
--output "/path/to/output/PD_Female_gwama"


################################################################################
## Curate GWAMA output meta-analysis file

# read in the gwama output file
meta1 = fread(paste0(out_dir, "PD_Female_gwama.out"))

# Update variable names
meta2 = meta1 %>% 
  dplyr::rename(CHR = chromosome, BP = position,
                ALLELE1 = reference_allele, ALLELE0 = other_allele, A1FREQ = eaf, P = `p-value`, 
                Q_V = q_statistic, Q_P = `q_p-value`, N_incl = n_samples, META_DIR = effects) %>% 
  mutate(posID = paste(CHR, BP, ALLELE0, ALLELE1, sep = ":"),
         BETA = log(OR), 
         SE = BETA/z) %>% 
  dplyr::select(posID, CHR, BP,  ALLELE1, ALLELE0, A1FREQ, BETA, SE, P, N_incl, Q_V, Q_P, META_DIR)

# Add SNP via key file
meta3 = merge(meta2, key, by = "posID") %>% 
  dplyr::select(posID, SNP, CHR, BP, ALLELE1, ALLELE0, A1FREQ, BETA, SE, P, N_incl, Q_V, Q_P, META_DIR) %>% 
  arrange(CHR, BP)


# Write out results
fwrite(meta3, "/path/to/output/PD_Female_gwama.clean")




################################################################################################################################################################
## Male GWAMA
################################################################################
bm = fread(paste0(out_dir, "Blauwendraat_Male_clean_buildGRCh38.txt"), header = T)
fgm = fread(paste0(out_dir, "FinnGen_Male_clean_buildGRCh38.txt"), header = T)

# Make key file
key = bm %>% 
  dplyr::select(rsID, MARKER)

# Make Map file
map = rbind(bm, fgm) %>% 
  distinct(MARKER, .keep_all = T) %>%  
  mutate(EMP = 0) %>% 
  arrange(CHR, POS) 
map = map %>% dplyr::select(CHR, MARKER, EMP, POS)

fwrite(map, paste0(out_dir, "male_gwama.map.txt"), col.names = F, sep="\t")

## Run GWAMA
# list of files to meta-analyze - need to clarify this is just a list of file paths to the appropriate files for GWAMA
gwamaf = paste(paste0(out_dir, "Blauwendraat_Male_clean_buildGRCh38.txt"), 
               paste0(out_dir, "FinnGen_Male_clean_buildGRCh38.txt"),
               collapse = "\n")
gwaman = paste(out_dir, "PD_male_gwama.merge_list.txt", sep="")
writeLines(gwamaf, gwaman)


# Execute this in interactive session command line - Use general-utility:1.0 docker
/usr/bin/GWAMA \
--map "/path/to/out_dir/male_gwama.map.txt" \
--name_marker MARKER \
--indel_alleles \
--filelist "/path/to/out_dir/PD_male_gwama.merge_list.txt" \
--output "/path/to/output/PD_Male_gwama"


################################################################################
## Curate GWAMA output meta-analysis file

# read in the gwama output file
meta1 = fread(paste0(out_dir, "PD_Male_gwama.out"))

# Update variable names
meta2 = meta1 %>% 
  dplyr::rename(CHR = chromosome, BP = position,
                ALLELE1 = reference_allele, ALLELE0 = other_allele, A1FREQ = eaf, P = `p-value`, 
                Q_V = q_statistic, Q_P = `q_p-value`, N_incl = n_samples, META_DIR = effects) %>% 
  mutate(posID = paste(CHR, BP, ALLELE0, ALLELE1, sep = ":"),
         BETA = log(OR), 
         SE = BETA/z) %>% 
  dplyr::select(posID, CHR, BP,  ALLELE1, ALLELE0, A1FREQ, BETA, SE, P, N_incl, Q_V, Q_P, META_DIR)

# Add SNP via key file
meta3 = merge(meta2, key, by = "posID") %>% 
  dplyr::select(posID, SNP, CHR, BP, ALLELE1, ALLELE0, A1FREQ, BETA, SE, P, N_incl, Q_V, Q_P, META_DIR) %>% 
  arrange(CHR, BP)


# Write out results
fwrite(meta3, "/path/to/output/PD_Male_gwama.clean")

