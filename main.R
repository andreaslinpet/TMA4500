library(INLA)
# system see: https://www.r-inla.org/download-install
library(dplyr)
library(data.table)
library(MCMCglmm)
library(HDInterval)
# ---- Data paths ----
# File path to morphological phenotype data
pheno_file <- "../QG_and_GP_sparrow_basics/data/AdultMorphology_20241117.csv"
# Check if file exist
stopifnot(file.exists(pheno_file))

# File paths to genomic data
orig_geno_files <-
  paste0("../QG_and_GP_sparrow_basics/data/",
         "combined_200k_70k_helgeland_south_corrected_snpfiltered_2024-02-05",
         c(".map", ".ped", ".fam", ".bim", ".bed"))
# Check if files exist
for (file in orig_geno_files) {
  stopifnot(file.exists(file))
}
# ---- File path to plink program here ----
# The script relies on external calls to the very useful PLINK 1.9 program for
# genomic data handling. Download the version matching your system from here:
# https://www.cog-genomics.org/plink/1.9/
# And make a path to the program file:
get_plink_path <- function() {
  "C:/Program Files/plink/plink.exe"
}
# Check if program file exists
stopifnot(file.exists(get_plink_path()))

# ----  Load some utility functions ----
# Some details are deliberately hidden away inside these functions, so if you
# want to make changes somewhere, it would be wise to check inside these
source("func.R")
set.seed(2) # Set seed for reproducibility
# =============================================================================
#                     Part 1: Quality Control (QC)
# =============================================================================

# Vector of ID codes (ring numbers) for genotyped individuals
genotyped_inds <- get_genotyped_inds(fam_file = orig_geno_files[3], sel = 1)

# Basic quality control of the genomic data
# Remove SNPs and individuals with too much missing data,
# and SNPs with too little genetic variation (maf)
qc_filters <- list(genorate_ind = 0.05,
                   genorate_snp = 0.1,
                   maf = 0.01)
# See inside the do_qc function for more details.
# For more filtering options, see https://www.cog-genomics.org/plink/1.9/filter
qc_overall <- do_qc(fam_file = orig_geno_files[3],
                    ncores = 8,
                    mem = 8 * 6000,
                    qc_filt = qc_filters,
                    keep_inds = genotyped_inds,
                    sys = "",
                    resp = "overall")
genotyped_inds_qc <- get_genotyped_inds(fam_file = qc_overall[2], sel = 1)

# =============================================================================
#                     Part 2: Genomic animal model
# =============================================================================
# ---- Here is a simple genomic animal model for body mass fitted in INLA ----

# ---- Subsetting the phenotype data ----
##### Just body mass measurements
response_colname <- "body_mass"
response <- "mass"
####### Helgeland islands:
isls <- c(20, 22, 23, 24, 26, 27, 28, 33, 331, 332, 34, 35, 38)
sys_name <- "helgeland"
####### Southern islands:
# isls <- c(60, 61, 63, 67, 68),
# sys_name <- "southern"
####### Helgeland and southern together:
# isls <- c(c(20, 22, 23, 24, 26, 27, 28, 33, 331, 332, 34, 35, 38),
#           c(60, 61, 63, 67, 68))
# sys_name <- "all"

# ---- Create data frame of chosen phenotype data ----
pheno_data <- pheno_wrangle(
  filepath = pheno_file,
  genotyped_inds = genotyped_inds_qc,
  islands = isls,
  y_col_name = response_colname,
  # Use this to include only e.g. 250 observations, for fast testing of code
  # (can cause numerical problems if set too low):
  testing = 250
  # Use this to include all observations:
  # testing = NULL
)
# Inspect:
head(pheno_data)

dispersion_data <- pheno_data %>% filter(as.character(island) != as.character(first_island))

