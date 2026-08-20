# PD PWAS Post-processing script

library(data.table)
library(tidyverse)

## Define base directories
BASE_DIR     <- "/path/to/output/pwas/results/"
EUR_DATA_DIR <- file.path(BASE_DIR, "data", "eur")

######################################################################################################################################
## HELPER FUNCTIONS
######################################################################################################################################

# Run the full discovery pipeline for one discovery sex.
#' @param prim_file Path to primary model file.
#' @param sec_file  Path to secondary model file.
#' @param z_col     Output column name for Best Z.
#' @param fdr_col   Output column name for Best FDR (raw p-value).
run_discovery_pipeline <- function(data_dir, disc_sex, opp_sex) {
  
  pfx       <- "EUR"
  disc_lwr  <- tolower(disc_sex)   # "female" / "male"
  opp_lwr   <- tolower(opp_sex)    # "male"   / "female"
  
  # Column names derived from arguments
  disc_z_raw  <- paste0(pfx, ".", disc_sex, ".Z")
  disc_fdr_raw <- paste0(pfx, ".", disc_sex, ".FDR")
  disc_z_out  <- paste0(pfx, ".", disc_sex, ".Best.Z")
  disc_fdr_out <- paste0(pfx, ".", disc_sex, ".Best.FDR")
  opp_z_out   <- paste0(pfx, ".", opp_sex, ".Best.Z")
  opp_fdr_out <- paste0(pfx, ".", opp_sex, ".Best.FDR")
  
  opp_prim_z  <- paste0(pfx, ".Primary.",   opp_sex, ".Z")
  opp_prim_p  <- paste0(pfx, ".Primary.",   opp_sex, ".P")
  opp_sec_z   <- paste0(pfx, ".Secondary.", opp_sex, ".Z")
  opp_sec_p   <- paste0(pfx, ".Secondary.", opp_sex, ".P")
  opp_opp_z   <- paste0(pfx, ".Opposite.",  opp_sex, ".Z")
  opp_opp_p   <- paste0(pfx, ".Opposite.",  opp_sex, ".P")
  
  # ── 1. Load and FDR-filter discovery primary + secondary ──────────────────
  load_disc <- function(model_label) {
    m1 =  fread(file.path(data_dir, paste0("brain-", disc_lwr, "-", tolower(model_label), "-allchr.dat"))) %>%
      as.data.frame() %>%
      mutate(
        TWAS.FDR            = p.adjust(TWAS.P, method = "fdr"),
        `Discovery Tissue`  = "Brain",
        discovery           = model_label,
        `Discovery Sex`     = disc_sex
      ) %>%
      filter(TWAS.FDR < 0.05)
  }
  
  disc_combined <- dplyr::bind_rows(load_disc("Primary"), load_disc("Secondary")) %>%
    group_by(ID) %>%
    mutate(`Discovery Model` = ifelse(n() > 1, "Primary+Secondary", discovery)) %>%
    filter(TWAS.FDR == min(TWAS.FDR)) %>%
    filter(row_number() == 1L) %>%  
    ungroup() %>%
    as.data.frame() %>%
    dplyr::rename(!!disc_z_raw := TWAS.Z, !!disc_fdr_raw := TWAS.FDR) %>%
    arrange(CHR, P0)
  
  # ── 2. Load opposite-sex reference files (unfiltered) ─────────────────────
  load_ref <- function(model_label, z_col, p_col) {
    fread(file.path(data_dir, paste0("brain-", opp_lwr, "-", tolower(model_label), "-allchr.dat"))) %>%
      as.data.frame() %>%
      mutate(!!z_col := TWAS.Z, !!p_col := TWAS.P) %>%
      dplyr::select(ID, all_of(c(z_col, p_col)))
  }
  
  ref_prim <- load_ref("Primary",   opp_prim_z, opp_prim_p)
  ref_sec  <- load_ref("Secondary", opp_sec_z,  opp_sec_p)
  ref_opp  <- load_ref("Opposite",  opp_opp_z,  opp_opp_p)
  
  merged <- disc_combined %>%
    left_join(ref_prim, by = "ID") %>%
    left_join(ref_sec,  by = "ID") %>%
    left_join(ref_opp,  by = "ID")
  
  # ── 3. Cross-sex specificity filter ───────────────────────────────────────
  # Keep gene if:
  #   Case 1 — no nominal significance in opposite sex, OR
  #   Case 2 — nominally significant in opposite sex but opposite direction
  case1 <- (is.na(merged[[opp_prim_p]]) | merged[[opp_prim_p]] > 0.05) &
    (is.na(merged[[opp_sec_p]])  | merged[[opp_sec_p]]  > 0.05) &
    (is.na(merged[[opp_opp_p]])  | merged[[opp_opp_p]]  > 0.05)
  
  case2 <- (!is.na(merged[[opp_prim_p]]) & merged[[opp_prim_p]] < 0.05 &
              sign(merged[[opp_prim_z]]) != sign(merged[[disc_z_raw]])) |
    (!is.na(merged[[opp_sec_p]])  & merged[[opp_sec_p]]  < 0.05 &
       sign(merged[[opp_sec_z]])  != sign(merged[[disc_z_raw]])) |
    (!is.na(merged[[opp_opp_p]])  & merged[[opp_opp_p]]  < 0.05 &
       sign(merged[[opp_opp_z]])  != sign(merged[[disc_z_raw]]))
  
  filtered <- merged[case1 | case2, ]
  
  # ── 4. Compute opposite-sex Best.Z and Best.FDR (primary vs secondary) ────
  filtered %>%
    dplyr::rename(Start = P0, End = P1,
                  !!disc_z_out  := !!disc_z_raw,
                  !!disc_fdr_out := !!disc_fdr_raw) %>%
    mutate(
      !!opp_fdr_out := case_when(
        is.na(.data[[opp_prim_p]]) & is.na(.data[[opp_sec_p]])  ~ NA_real_,
        !is.na(.data[[opp_prim_p]]) & is.na(.data[[opp_sec_p]]) ~ .data[[opp_prim_p]],
        is.na(.data[[opp_prim_p]]) & !is.na(.data[[opp_sec_p]]) ~ .data[[opp_sec_p]],
        TRUE ~ pmin(.data[[opp_prim_p]], .data[[opp_sec_p]])
      ),
      !!opp_z_out := case_when(
        is.na(.data[[opp_prim_p]]) & is.na(.data[[opp_sec_p]])  ~ NA_real_,
        !is.na(.data[[opp_prim_p]]) & is.na(.data[[opp_sec_p]]) ~ .data[[opp_prim_z]],
        is.na(.data[[opp_prim_p]]) & !is.na(.data[[opp_sec_p]]) ~ .data[[opp_sec_z]],
        .data[[opp_prim_p]] <= .data[[opp_sec_p]]               ~ .data[[opp_prim_z]],
        TRUE                                                      ~ .data[[opp_sec_z]]
      )
    ) %>%
    dplyr::select(ID, CHR, Start, End,
                  `Discovery Sex`, `Discovery Tissue`, `Discovery Model`,
                  all_of(c(paste0(pfx, ".Male.Best.Z"),   paste0(pfx, ".Male.Best.FDR"),
                           paste0(pfx, ".Female.Best.Z"), paste0(pfx, ".Female.Best.FDR"))))
}


#' Load two unfiltered model files and return the best Z + raw P per gene, using the same "lowest p-value wins" logic as the discovery pipeline.
#' @param prim_file Path to primary model file.
#' @param sec_file  Path to secondary model file.
#' @param z_col     Output column name for Best Z.
#' @param fdr_col   Output column name for Best FDR (raw p-value).
compute_best_lookup <- function(prim_file, sec_file, z_col, fdr_col) {
  prim <- fread(prim_file) %>%
    as.data.frame() %>%
    mutate(TWAS.FDR = p.adjust(TWAS.P, method = "fdr")) %>%
    dplyr::select(ID, TWAS.Z, TWAS.FDR) %>%
    dplyr::rename(prim.Z = TWAS.Z, prim.FDR = TWAS.FDR)
  
  sec <- fread(sec_file) %>%
    as.data.frame() %>%
    mutate(TWAS.FDR = p.adjust(TWAS.P, method = "fdr")) %>%
    dplyr::select(ID, TWAS.Z, TWAS.FDR) %>%
    dplyr::rename(sec.Z = TWAS.Z, sec.FDR = TWAS.FDR)
  
  full_join(prim, sec, by = "ID") %>%
    mutate(
      !!fdr_col := case_when(
        is.na(prim.FDR) & is.na(sec.FDR)  ~ NA_real_,
        !is.na(prim.FDR) & is.na(sec.FDR) ~ prim.FDR,
        is.na(prim.FDR) & !is.na(sec.FDR) ~ sec.FDR,
        TRUE                               ~ pmin(prim.FDR, sec.FDR)
      ),
      !!z_col := case_when(
        is.na(prim.FDR) & is.na(sec.FDR)  ~ NA_real_,
        !is.na(prim.FDR) & is.na(sec.FDR) ~ prim.Z,
        is.na(prim.FDR) & !is.na(sec.FDR) ~ sec.Z,
        prim.FDR <= sec.FDR                ~ prim.Z,
        TRUE                               ~ sec.Z
      )
    ) %>%
    dplyr::select(ID, all_of(c(z_col, fdr_col)))
}


######################################################################################################################################
## RUN PIPELINE
######################################################################################################################################

eur_b <- dplyr::bind_rows(
  run_discovery_pipeline(EUR_DATA_DIR, disc_sex = "Female", opp_sex = "Male"),
  run_discovery_pipeline(EUR_DATA_DIR, disc_sex = "Male",   opp_sex = "Female")
) %>% arrange(`Discovery Sex`, CHR, Start)


eur_b2 = eur_b %>% 
  separate(ID, into = c("ens_id", "gene"), sep = "\\.", remove = FALSE) %>%
  relocate(ens_id, gene, .before = 1) %>% 
  dplyr::select(-ID) %>% 
  arrange(`Discovery Sex`, CHR, Start)


fwrite(eur_b2, "/path/to/cleaned/PWAS/results/PD_PWAS_filtered_results.csv")

