# ------------------------------------------
# SETUP
# ------------------------------------------

# Import necessary libraries
library(INLA)
library(dplyr)
library(data.table)
library(Rfast)

# Set global variables and import utility functions
SIZE <- 2500
N_PCs <- 250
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
  testing = SIZE # Crucial for computational speed
)

# ----------------------------------------------
# GENOMIC DATA AND SINGULAR VALUE DECOMPOSITION
# ----------------------------------------------

# We create genomic data files for only the relevant birds
geno_files <- do_qc(fam_file = qc_overall[2],
                    ncores = 8,
                    mem = 8 * 6000,
                    qc_filt = qc_filters,
                    keep_inds = unique(dispersal_data$ringnr),
                    sys = sys_name,
                    resp = response)

# Create files for GRM as we use this to compute the PCs
grm_files <- make_raw_grm(analysis_inds = unique(dispersal_data$ringnr),
                          bfile = gsub(".{4}$", "", geno_files[2]),
                          frq_file = geno_files[5],
                          genorate_ind = qc_filters$genorate_ind,
                          genorate_snp = qc_filters$genorate_snp,
                          ncores = 8,
                          mem = 8 * 6000,
                          maf = qc_filters$maf,
                          response = response,
                          geno_set = paste0(sys_name, "_70K"))

# We get RSpectra svd from the GRM files (which can be reused from GAM)
make_rspectra_grm(
  grm_files = paste0(DATA_PATH, "/grm_dispersal_helgeland_70K"),
  k = N_PCs,
  response = "dispersal",
  geno_set = "helgeland"
)

# ----------------------------------------------
# BPCRR INTERACTION MODEL
# ----------------------------------------------
prior <- (dispersal_data %>% getElement("y") %>% var() %>%
            make_prior(pc_prec_upper_var = . / 3,
                       var_init = . / 5,
                       tau = 0.05))

bpcrr_effect_strs <- # PC and interaction terms are made inside the function
  c("1", # Intercept
    "sex", # Fixed effect of sex
    "month", # Fixed effect of month
    "age", # Fixed effect of age
    "island_type", # Fixed effect accounting for island type
    # Random effect accounting for hatch year
    "f(hatch_year, model = \"iid\", hyper = prior$hyperpar_var)",
    # Random effect accounting for measurement session
    "f(day_session, model = \"iid\", hyper = prior$hyperpar_var)")

tmp.rspectra <- readRDS(paste0(DATA_PATH, "/grm_dispersal_helgeland_70K/tmp_rspectra_dispersal_helgeland.rds"))

bpcrr_interaction <- run_bpcrr_gp(pheno_data = dispersal_data,
                             train_inds = unique(dispersal_data$ringnr),
                             test_inds = character(0),
                             binary = TRUE,
                             pc_data = tmp.rspectra,
                             n_pc = N_PCs,
                             effects_vec = bpcrr_effect_strs,
                             prior = prior,
                             interact = TRUE,
                             verbose = TRUE,
                             control.compute.config = FALSE)

hyp_vars <- do.call(rbind, lapply(bpcrr_interaction$marginals.hyperpar, inla_posterior_variances))
row.names(hyp_vars) <- gsub(pattern = "Precision", replacement = "Variance", x = row.names(hyp_vars))

# ----------------------------------------------
# MODEL EVALUATION
# ----------------------------------------------

prob_interaction <- bpcrr_interaction$summary.fitted.values$mean

ebv_main <- bpcrr_interaction$summary.random$id1$mean[1:SIZE]
ebv_gxe  <- bpcrr_interaction$summary.random$id2$mean

# Total genetic value in the different environments:
total_g_env1 <- ebv_main
total_g_env2 <- ebv_main + ebv_gxe[1:SIZE]
total_g_env3 <- ebv_main + ebv_gxe[(SIZE+N_PCs+1):(2*SIZE+N_PCs)]

# We can compute correlation across the different islands
cor(total_g_env1, total_g_env2)
cor(total_g_env1, total_g_env3)
cor(total_g_env2, total_g_env3)

# ----------------------------------------------
# TRAIN-TEST
# ----------------------------------------------

train_inds <- sample(unique(dispersal_data$ringnr), 0.75*SIZE)
test_inds <- setdiff(unique(dispersal_data$ringnr), train_inds)

bpcrr_interaction_pred <- run_bpcrr_gp(pheno_data = dispersal_data,
                                  train_inds = train_inds,
                                  test_inds = test_inds,
                                  binary = TRUE,
                                  pc_data = tmp.rspectra,
                                  n_pc = N_PCs,
                                  effects_vec = bpcrr_effect_strs,
                                  prior = prior,
                                  interact = TRUE,
                                  verbose = TRUE,
                                  control.compute.config = FALSE)

is_test <- dispersal_data$ringnr %in% test_inds
obs          <- dispersal_data$y[is_test]           # the TRUE y, not y_na
pred_fitted  <- bpcrr_interaction_pred$summary.fitted.values$mean[is_test]

pred_ability <- cor(obs, pred_fitted, use = "complete.obs")
pROC::auc(obs, pred_fitted)
mean((obs - pred_fitted)^2)

