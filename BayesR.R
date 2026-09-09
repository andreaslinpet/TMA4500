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

# ------------------------------------------
# SNP DATA
# ------------------------------------------

snp_bfile <- make_snp_bed(analysis_inds = unique(df$ringnr),
                          bfile = gsub(".{4}$", "", geno_files[2]),
                          frq_file = geno_files[5],
                          ncores = parallel::detectCores()-1,
                          mem = 8*6000,
                          genorate_ind = qc_filters$genorate_ind,
                          genorate_snp = qc_filters$genorate_snp,
                          maf = 0.01,
                          response = response,
                          geno_set = paste0(sys_name, "_70K"))

bin  <- load_snp_geno(snp_bfile, ncores = parallel::detectCores()-1)
geno <- bin$geno          # big.matrix, individuals x SNPs
fam  <- bin$fam           # fam[,2] = IID, matches your ringnr
map  <- bin$map

model.trait.BayesR <- ibrm(y ~ sex + month + age + island_type
                           + (1|hatch_year),
                           data = df,
                           M = geno,
                           M.id = substr(fam[,2], 1, 7),
                           method = "BayesR",
                           niter = 50000, nburn = 0,
                           thin = 10, printfreq = 100)
