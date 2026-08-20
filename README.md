# PD Sex-Biased Genomics & Proteomics

## Background
To elucidate sex differences in Parkinson’s disease (PD), we conducted the largest-to-date sex-stratified genome-wide association study (GWAS) and Proteome-wide association study (PWAS) of PD in brain proteogenomic datasets. This repository provides codes and files related to these analyses and a series of downstream analyses.


## Repository Structure
```
├── Analysis_codes/
│ ├── 01A_PD_GWAMA_master.R # GWAS Meta-analyses: Female and Male (GWAMA)
│ ├── 01B_Miami_Plot.R # Miami Plot Creation
│ ├── 01C_XWAS_circos_plot.R # XWAS: Circos Plot Creation
│ ├── 02A_XWAS_coloc_abf.R # Trait Pleiotropy and xQTL COLOC example script (ABF)
│ ├── 02B_XWAS_coloc_susie.R # Trait Pleiotropy and xQTL COLOC example script (SuSiE)
│ └── 03_bulk_DEG.R # Bulk brain tissue DEG analyses
└── README.md
└── LICENSE
```


## Data availability
Meta-analyzed GWAS summary statistics will be made available upon publication.\
Data used in the GWAS meta-analyses are available upon application to:

- Blauwendraat GWAS results (https://pdgenetics.org/resources)
- FinnGen (https://www.finngen.fi/en)

---

Brain PWAS weights were derived from the following reference:
 1. Wingo, A. P. et al. Sex differences in brain protein expression and disease. Nat Med 29, 2224–2232 (2023).

| Tissue | Download Link                                          |
|--------|--------------------------------------------------------|
| Brain  | https://doi.org/10.7303/syn51150434                    |


## Citation: 
If you use these scripts, please cite our paper:\
https://www.medrxiv.org/content/10.64898/2026.06.23.26356345v1

## License (MIT)
Copyright (c) 2026 Michael Belloy
