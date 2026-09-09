# ------------------------------------------
# SETUP
# ------------------------------------------

# Import necessary libraries
library(INLA)
library(dplyr)
library(data.table)
library(Rfast)

# Set global variables and import utility functions
SIZE <- 250
N_PCs <- 100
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

# ------------------------------------------
# GENOMIC DATA
# ------------------------------------------

# We create genomic data files for only the relevant birds
geno_files <- do_qc(fam_file = qc_overall[2],
                    ncores = 8,
                    mem = 8 * 6000,
                    qc_filt = qc_filters,
                    keep_inds = unique(dispersal_data$ringnr),
                    sys = sys_name,
                    resp = response)

# Create files for GRM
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

# Load data files GRM, and create its inverse
grm_obj <- compute_grm_obj(frq_file = geno_files[5],
                           rel_file = grm_files[2],
                           id_file = grm_files[1],
                           bim_file = grm_files[3],
                           pheno_data = dispersal_data,
                           id_col = 1)

# ------------------------------------------
# LINEAR GENOMIC ANIMAL MODEL
# ------------------------------------------

# Specify priors for random effect variances. We use a Penalized Complexity (PC) prior.
prior <- (dispersal_data %>% getElement("y") %>% var() %>%
            make_prior(pc_prec_upper_var = . / 3,
                       var_init = . / 5,
                       tau = 0.05))

# Deciding on what fixed and random effects should be done, but this seems fine for now
gam_effect_strs <-
  c("1", # Intercept
    "sex", # Fixed effect of sex
    "month", # Fixed effect of month
    "age", # Fixed effect of age
    "island_type", # Fixed effect accounting for island type
    # Random effect accounting for hatch year
    "f(hatch_year, model = \"iid\", hyper = prior$hyperpar_var)",
    # Random effect accounting for measurement session
    "f(day_session, model = \"iid\", hyper = prior$hyperpar_var)",
    # Random effect for breeding values:
    paste0("f(id1, values = as.numeric(colnames(inverse_relatedness_matrix)),",
           "model = \"generic0\", hyper = prior$hyperpar_var, constr = FALSE,",
           " Cmatrix = inverse_relatedness_matrix)"))


# Fit the model
gam_linear <- run_gam_gp(pheno_data = dispersal_data,
                    train_inds = unique(dispersal_data$ringnr), # Use all inds to fit GAM
                    test_inds = character(0), # No test set in the GAM
                    binary = FALSE,
                    inverse_relatedness_matrix = grm_obj$inv_grm,
                    effects_vec = gam_effect_strs,
                    prior = prior,
                    verbose = TRUE,
                    control.compute.config = FALSE)

# To find posterior statistics for variance components we need to do a transform
hyp_vars_gam_linear <- do.call(rbind, lapply(gam_linear$marginals.hyperpar, inla_posterior_variances))
row.names(hyp_vars_gam_linear) <- gsub(pattern = "Precision", replacement = "Variance", x = row.names(hyp_vars_gam_linear))

# ------------------------------------------
# BINARY GENOMIC ANIMAL MODEL
# ------------------------------------------

# I quite simply made another run_binary_gp function to do this
gam_binary <- run_gam_gp(pheno_data = dispersal_data,
                        train_inds = unique(dispersal_data$ringnr),
                        test_inds = character(0),
                        binary = TRUE,
                        inverse_relatedness_matrix = grm_obj$inv_grm,
                        effects_vec = gam_effect_strs,
                        verbose = TRUE,
                        control.compute.config = FALSE)


hyp_vars_gam_binary <- do.call(rbind, lapply(gam_binary$marginals.hyperpar, inla_posterior_variances))
row.names(hyp_vars_gam_binary) <- gsub(pattern = "Precision", replacement = "Variance", x = row.names(hyp_vars_gam_binary))

# ------------------------------------------
# LINEAR BPCRR MODEL
# ------------------------------------------

make_rspectra_grm(
  grm_files = "../data_gpwild/grm_dispersal_helgeland_70K",
  k = N_PCs,
  response = "dispersal",
  geno_set = "helgeland"
)

bpcrr_effect_strs <- # PC term is made inside the function
  c("1", # Intercept
    "sex", # Fixed effect of sex
    "month", # Fixed effect of month
    "age", # Fixed effect of age
    "island_type", # Fixed effect accounting for island type
    # Random effect accounting for hatch year
    "f(hatch_year, model = \"iid\", hyper = prior$hyperpar_var)",
    # Random effect accounting for measurement session
    "f(day_session, model = \"iid\", hyper = prior$hyperpar_var)")

tmp.rspectra <- readRDS("../data_gpwild/grm_dispersal_helgeland_70K/tmp_rspectra_dispersal_helgeland.rds")

bpcrr_linear <- run_bpcrr_gp(pheno_data = dispersal_data,
                             train_inds = unique(dispersal_data$ringnr),
                             test_inds = character(0),
                             binary = FALSE,
                             pc_data = tmp.rspectra,
                             n_pc = N_PCs,
                             effects_vec = bpcrr_effect_strs,
                             prior = prior,
                             verbose = TRUE,
                             control.compute.config = FALSE)

hyp_vars_bpcrr_linear <- do.call(rbind, lapply(bpcrr_linear$marginals.hyperpar, inla_posterior_variances))
row.names(hyp_vars_bpcrr_linear) <- gsub(pattern = "Precision", replacement = "Variance", x = row.names(hyp_vars_bpcrr_linear))

# ------------------------------------------
# BINARY BPCRR MODEL
# ------------------------------------------

bpcrr_binary <- run_bpcrr_gp(pheno_data = dispersal_data,
                             train_inds = unique(dispersal_data$ringnr),
                             test_inds = character(0),
                             binary = TRUE,
                             pc_data = tmp.rspectra,
                             n_pc = N_PCs,
                             effects_vec = bpcrr_effect_strs,
                             verbose = TRUE,
                             control.compute.config = FALSE)

hyp_vars_bpcrr_binary <- do.call(rbind, lapply(bpcrr_binary$marginals.hyperpar, inla_posterior_variances))
row.names(hyp_vars_bpcrr_binary) <- gsub(pattern = "Precision", replacement = "Variance", x = row.names(hyp_vars_bpcrr_binary))

# ------------------------------------------
# MODEL COMPARISON
# ------------------------------------------

# Extract posterior means for breeding values
ebv_grm_linear   <- gam_linear$summary.random$id1$mean
ebv_grm_binary   <- gam_binary$summary.random$id1$mean
ebv_bpcrr_linear <- bpcrr_linear$summary.random$id1$mean[1:SIZE]
ebv_bpcrr_binary <- bpcrr_binary$summary.random$id1$mean[1:SIZE]

# Check rank agreement (Selection consistency)
mean_corr <- mea(ebv_bpcrr_gauss, ebv_bpcrr_bin, method = "spearman")

# Transform Binomial linear predictor to probability scale
prob_grm_linear   <- gam_linear$summary.fitted.values$mean
prob_grm_binary   <- gam_binary$summary.fitted.values$mean
prob_bpcrr_linear <- bpcrr_linear$summary.fitted.values$mean
prob_bpcrr_binary <- bpcrr_binary$summary.fitted.values$mean
