# ------------------------------------------
# SETUP
# ------------------------------------------

# Import necessary libraries
library(dplyr)
library(data.table)
library(lme4)
library(emmeans)

# Set global variables and import utility functions
DATA_PATH <- "../data_gpwild"
set.seed(2)
source("func.R")

# Get files and plink
pheno_file <- paste0(DATA_PATH, "/AdultMorphology_20241117.csv")
orig_geno_files <- paste0(DATA_PATH, "/combined_200k_70k_helgeland_south_corrected_snpfiltered_2024-02-05", c(".map", ".ped", ".fam", ".bim", ".bed"))
get_plink_path <- function() {"C:/Program Files (x86)/plink/plink.exe"}

# Check that paths are correct
stopifnot(file.exists(get_plink_path()))
stopifnot(file.exists(pheno_file))
for (file in orig_geno_files) {stopifnot(file.exists(file))}

# ------------------------------------------
# QUALITY CONTROL
# ------------------------------------------

# Vector of ID codes (ring numbers) for all genotyped individuals
genotyped_inds <- get_genotyped_inds(fam_file = orig_geno_files[3], sel = 1)

# Basic quality control of the genomic data
# Remove SNPs and individuals with too much missing data,
# and SNPs with too little genetic variation (maf)
qc_filters <- list(genorate_ind = 0.05,
                   genorate_snp = 0.1,
                   maf = 0.01)

qc_overall <- do_qc(fam_file = orig_geno_files[3],
                    ncores = 8,
                    mem = 8 * 6000,
                    qc_filt = qc_filters,
                    keep_inds = genotyped_inds,
                    sys = "",
                    resp = "overall")

# Vector of ring numbers for the genotyped individuals meeting the QC requirements
genotyped_inds_qc <- get_genotyped_inds(fam_file = qc_overall[2], sel = 1)

# ------------------------------------------
# DISPERSAL DATA SET
# ------------------------------------------

# Setting the response variable and relevant islands
response <- "dispersal"
sys_name <- "helgeland"
isls <- c(20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 33, 331, 332, 34, 35, 36, 38) # There were some islands not included originally, ask Kenneth why

dispersal_data <- dispersal_wrangle(
  filepath = pheno_file,
  genotyped_inds = genotyped_inds_qc,
  islands = isls,
  testing = NULL # Since we are only making simple GLMs we don't need a smaller data subset for testing
)

# ------------------------------------------
# ANCESTRY DATA
# ------------------------------------------

# The ancestry data consists of two parts:
# 1. The reference data, said to be completely inner, outer or other
# 2. The other birds, with calculated genetic group components
# We start with the second one.
anc_path <- paste0(DATA_PATH, "/2026_08_25_Helgeland_globanc_admixed.global.anc")

anc_df <- read.table(anc_path, header = TRUE, stringsAsFactors = FALSE)
# Make sure ringnr matches the format in our phenotype data
anc_df$SAMPLE <- substr(anc_df$SAMPLE, start = 1, stop = 7)

# Merge the genetic group component data into our dispersal data
dispersal_data <- merge(dispersal_data, anc_df, by.x = "ringnr", by.y = "SAMPLE", all.x = TRUE)

# The reference panel can be added a bit more manually
anc_ref_panel_path <- paste0(DATA_PATH, "/2026_08_25_Helgeland_globanc_ref_panel.txt")
anc_ref_df <- read.table(anc_ref_panel_path, header = FALSE, stringsAsFactors = FALSE, col.names = c("ringnr", "island_type"))
anc_ref_df$ringnr <- substr(anc_ref_df$ringnr, start = 1, stop = 7)

# Check for each row where it fits in the dispersal data and add corresponding info
for (i in 1:nrow(anc_ref_df)) {
  id <- anc_ref_df$ringnr[i]
  type <- anc_ref_df$island_type[i]
  if (id %in% dispersal_data$ringnr) {
    if (type == "outer") {
      dispersal_data$outer[dispersal_data$ringnr == id] <- 1.0
      dispersal_data$inner[dispersal_data$ringnr == id] <- 0.0
      dispersal_data$other[dispersal_data$ringnr == id] <- 0.0
    }
    if (type == "other") {
      dispersal_data$outer[dispersal_data$ringnr == id] <- 0.0
      dispersal_data$inner[dispersal_data$ringnr == id] <- 0.0
      dispersal_data$other[dispersal_data$ringnr == id] <- 1.0
    }
    if (type == "inner") {
      dispersal_data$outer[dispersal_data$ringnr == id] <- 0.0
      dispersal_data$inner[dispersal_data$ringnr == id] <- 1.0
      dispersal_data$other[dispersal_data$ringnr == id] <- 0.0
    }
  }
}

# Check that all sum to 1
stopifnot(
  max(dispersal_data$outer + dispersal_data$other + dispersal_data$inner) - min(dispersal_data$outer + dispersal_data$other + dispersal_data$inner)
  < 0.01)

# We scale the proportions. This means they will sum to 0 for each bird instead of to 1.
dispersal_data$inner <- scale(dispersal_data$inner, scale=FALSE, center=TRUE)
dispersal_data$outer <- scale(dispersal_data$outer, scale=FALSE, center=TRUE)
dispersal_data$other <- scale(dispersal_data$other, scale=FALSE, center=TRUE)

# ------------------------------------------
# GENETIC GROUP COMPONENT MODEL
# ------------------------------------------

# We create three models to compare, one full model, one without interactions and one without any genetic group component data
model <- glmer(
  y ~ sex + (1 | hatch_year) + first_island_type*(inner + outer),
               data = dispersal_data,
               family = binomial)
model_without_interaction <- glmer(
  y ~ sex + (1 | hatch_year) + first_island_type + inner + outer,
               data = dispersal_data,
               family = binomial)
model_without_genetics <- glmer(
  y ~ sex + (1 | hatch_year) + first_island_type,
               data = dispersal_data,
               family = binomial)

summary(model)

# We can start by looking at significance with anova testing
anova(model_without_interaction, model, test = "Chisq")
anova(model_without_genetics, model_without_interaction, test = "Chisq")

# We can also interpret further using emtrends
emtrends(model, "first_island_type", var = "inner")
emtrends(model, "first_island_type", var = "outer")
