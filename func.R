# =============================================================================================
# Utility functions, written by Kenneth Aase edited and added to by Andreas Lindseth Pettersen
# =============================================================================================

# ------------------------------------------
# DATA QUALITY CONTROL
# ------------------------------------------

get_genotyped_inds <- function(fam_file,
                               sel = 2 # 1: fid; 2: iid
)  {
  fread(fam_file, select = sel, data.table = FALSE, header = FALSE)[, 1]
}

do_qc <- function(fam_file,
                  ncores,
                  mem,
                  qc_filt,
                  keep_inds,
                  sys,
                  resp) {
  # Extract filepath without ".fam"
  file_root <- gsub(pattern = ".fam", replacement = "", x = fam_file)
  # Specify directory where files will be stored
  dir <- paste0("../data_gpwild/qc", "_", resp, "_", sys)
  # Load fam file
  fam <- fread(fam_file, select = c(1, 2), data.table = FALSE, header = FALSE)
  # Specify which individuals in fam file we want to keep
  fam_keep <- fam[fam$V1 %in% keep_inds, ]
  # Exclude samples with high heterozygosity
  fam_keep <- fam_keep[!grepl(pattern = ".*HIGHHET.*", x = fam_keep$V2), ]
  # Exclude samples with mismatches in sex
  fam_keep <- fam_keep[!grepl(pattern = ".*MISSEX.*", x = fam_keep$V2), ]

  # For inds. genotyped multiple times, keep genotyping
  fam_keep <- fam_keep[!duplicated(fam_keep$V1, fromLast = TRUE), ]

  # Create folder where files will be saved
  dir.create(dir, showWarnings = FALSE)

  # Create new fam file with only inds. we want to keep
  write.table(fam_keep,
              file = paste0(dir, "/keep.txt"),
              quote = FALSE,
              row.names = FALSE,
              col.names = FALSE)
  # Call plink
  exit_code <-
    system2(get_plink_path(),
            paste0("--bfile ", file_root, " ",
                   "--make-bed ",
                   # Compute allele frequencies:
                   "--freq ",
                   # Filter by minor allele frequency:
                   "--maf ", qc_filt$maf, " ",
                   # Filter SNPs by call rate:
                   "--geno ", qc_filt$genorate_snp, " ",
                   # Filter inds by call rate:
                   "--mind ", qc_filt$genorate_ind, " ",
                   "--chr-set 32 ", # Sparrow chromosomes
                   "--memory ", mem, " ",
                   "--keep ", dir, "/keep.txt ",
                   "--threads ", ncores, " ",
                   "--out ", dir, "/qc"))

  # Throw error if unsuccessful
  if (exit_code != 0) {
    stop("Error in plink")
  }

  # Return path to new files if successful
  paste0(dir, "/", c("keep.txt", paste0("qc.", c("fam", "bim", "bed", "frq"))))
}

# ------------------------------------------
# MODEL UTILITIES
# ------------------------------------------

make_prior <- function(pc_prec_upper_var,
                       var_init,
                       tau = 0.05,
                       ...)
{
  # PC priors for random effects
  hyperpar_var <- list(
    prec = list(initial = log(1 / var_init),
                prior = "pc.prec",
                param = c(sqrt(pc_prec_upper_var), tau),
                fixed = FALSE))

  lst(hyperpar_var)
}

make_cv_test_sets <- function(analysis_inds,
                              num_folds = 10)
{
  n <- length(analysis_inds)

  # Split individuals into n folds
  scrambled <- sample(n)
  folds <- cut(seq_len(n), num_folds)
  levels(folds) <- seq_len(num_folds)

  # Create list of test individuals in each fold
  lapply(1:num_folds, function(fo) {
    x <- analysis_inds[sort(scrambled[folds == fo])]
    attributes(x) <- list(fo = fo)
    x
  })
}

check_train_test <- function(pheno_data,
                             train_inds,
                             test_inds)
{
  if (class(train_inds) == "character") {
    inds <- unique(pheno_data$ringnr)
  }
  else {
    inds <- unique(pheno_data["ringnr"])
  }
  subset <- rje::is.subset(train_inds, inds) && rje::is.subset(test_inds, inds)
  if (!length(test_inds) == 0) {
    overlap <- length(intersect(train_inds, test_inds)) == 0
    partition <- setequal(union(train_inds, test_inds), inds)
  }
  else {
    overlap <- TRUE
    partition <- setequal(train_inds, inds)
  }

  return(subset && overlap && partition)
}

# ------------------------------------------
# MODEL EVALUATION
# ------------------------------------------

extract_stats <- function(post_sample) {
  mean <- mean(post_sample)
  sd <- sd(post_sample)
  var <- var(post_sample)
  mode <- suppressWarnings(MCMCglmm::posterior.mode(post_sample))
  median <- median(post_sample)
  hpd_lower <- hdi(post_sample)["lower"]
  hpd_upper <- hdi(post_sample)["upper"]
  lst(mean, mode, median, sd, var, hpd_lower, hpd_upper)
}

inla_posterior_variances <- function(prec_marginal) {
  sigma_marg <- INLA::inla.tmarginal(function(x) 1 / x, prec_marginal)
  INLA::inla.zmarginal(sigma_marg, silent = TRUE)
}

# ------------------------------------------
# DATA SET PREPARATION
# ------------------------------------------

dispersal_wrangle <- function(filepath,
                              genotyped_inds,
                              islands,
                              testing = NULL) {
  # Load data
  dat <- fread(file = filepath, header = TRUE, data.table = FALSE) %>%
    # Keep only the...
    dplyr::filter(ringnr %in% genotyped_inds) %>% # genotyped individuals,
    dplyr::filter(locality %in% islands) %>%
    dplyr::filter(first_locality %in% islands) # and measurements in the system
  # Merge Lurøy and Onøy (This has no effect as no have 331 or 332)
  dat$first_locality <- ifelse(dat$first_locality %in% c(331, 332),
                               33,
                               dat$first_locality)

  # Do some checks
  stopifnot(all(dat$adult_sex %in% c(1, 2)))

  # Create phenotype data frame, create factors where relevant
  dat <- data.frame(ringnr = dat$ringnr,
                    sex = factor(ifelse(dat$adult_sex == 1, "m", "f")),
                    y = ifelse(dat$locality == dat$first_locality, 0, 1),
                    year = factor(dat$year),
                    month = factor(dat$month),
                    island = factor(dat$locality),
                    hatch_year = factor(dat$hatch_year),
                    first_island = factor(dat$first_locality),
                    age = dat$year - dat$hatch_year,
                    day_session = interaction(dat$ringnr,
                                              dat$year,
                                              dat$month,
                                              dat$day,
                                              drop = TRUE),
                    id1 = match(dat$ringnr, unique(dat$ringnr)),
                    id2 = match(dat$ringnr, unique(dat$ringnr)))

  dat <- dat %>%
    arrange(ringnr, year, month) %>%
    distinct(ringnr, .keep_all = TRUE)

  # Define which islands are of which type
  inner <- c("20", "26", "27", "28", "38")
  outer <- c("22", "23", "24")
  other <- levels(dat$first_island)[!levels(dat$first_island) %in% c(inner, outer)]

  # Set the island types, as these are the environmental variables we will use
  dat <- dat %>%
    mutate(
      island_type = factor(
        case_when(
          island %in% inner ~ "inner",
          island %in% outer ~ "outer",
          .default = "other"
        ),
        levels = c("other", "outer", "inner")
      )
    )

  dat <- dat %>%
    mutate(
      first_island_type = factor(
        case_when(
          first_island %in% inner ~ "inner",
          first_island %in% outer ~ "outer",
          .default = "other"
        ),
        levels = c("other", "outer", "inner")
      )
    )

  if (!is.null(testing)) {
    s <- sort(sample(dim(dat)[1], testing))
    while (any(summary(dat$island_type[s]) == 0)) {
      s <- sample(dim(dat)[1], testing)
    }
    dat <- dat[s, ]
    dat$id1 <- dat$id2 <- match(dat$ringnr, unique(dat$ringnr))
  }

  # Return data frame
  dat
}

# ------------------------------------------
# GENOMIC ANIMAL MODEL (GAM)
# ------------------------------------------

make_raw_grm <- function(analysis_inds,
                         bfile,
                         frq_file,
                         test_islands = NULL,
                         train_islands = NULL,
                         ncores,
                         mem,
                         genorate_ind,
                         genorate_snp,
                         maf,
                         response,
                         geno_set,
                         rel_cutoff = 1 - 1e-8) {

  dir <- paste0("../data_gpwild/grm_", response, "_", geno_set)

  if (!is.null(train_islands)) {
    dir <- paste0(dir, "_train", train_islands$code)
  }
  if (!is.null(test_islands)) {
    dir <- paste0(dir, "_test", test_islands$code)
  }

  dir.create(dir, showWarnings = FALSE)

  fam <- fread(file = paste0(bfile, ".fam"), header = FALSE)

  write.table(fam[fam$V1 %in% analysis_inds, ],
              file = paste0(dir, "/keep.txt"),
              quote = FALSE,
              row.names = FALSE,
              col.names = FALSE)

  exit_code <- system2(get_plink_path(),
                       paste0("--bfile ", bfile, " ",
                              "--maf ", maf, " ",
                              "--keep ", dir, "/keep.txt ",
                              "--geno ", genorate_snp, " ",
                              "--mind ", genorate_ind, " ",
                              "--chr-set 32 ",
                              "--memory ", mem, " ",
                              "--read-freq ", frq_file, " ",
                              "--rel-cutoff ", rel_cutoff, " ",
                              "--make-rel square bin cov ", # calculate raw GRM
                              "--make-just-bim ", # to know which SNPS were kept
                              "--threads ", ncores, " ",
                              "--out ", dir, "/grm"))

  if (exit_code != 0) {
    stop("Error in plink")
  }

  paste0(dir, "/grm.", c("rel.id", "rel.bin", "bim"))
}

compute_grm_obj <- function(frq_file,
                            rel_file,
                            id_file,
                            bim_file,
                            pheno_data,
                            id_col) {

  snps <- fread(file = bim_file, select = 2, data.table = FALSE, header = FALSE)
  frq <- fread(file = frq_file, select = c("SNP", "MAF"), header = TRUE)
  frq_inc <- frq[frq$SNP %in% snps$V2]
  ids <- fread(file = id_file,
               select = id_col,
               data.table = FALSE,
               header = FALSE)[, 1]
  n <- length(ids)

  vr_grm <- matrix(readBin(rel_file,
                           "numeric",
                           n ^ 2),
                   nrow = n) *
    (dim(frq_inc)[1] - 1) / # convert from sample covariance
    (2 * sum(frq_inc$MAF * (1 - frq_inc$MAF))) # vanRaden scaling

  # Rename columns for INLA
  dimnames(vr_grm)[[1]] <- dimnames(vr_grm)[[2]] <-
    pheno_data[match(ids, pheno_data$ringnr), "id1"]

  # Check symmetry
  if (!isSymmetric(vr_grm))
    stop("GRM not symmetric")

  # Compute eigenvalues
  e_vals <- eigen(vr_grm, only.values = TRUE)$values
  # Add small value to diagonal to get pos. def. matrix
  add_val <- ifelse(tail(e_vals, 1) < 0, - tail(e_vals, 1), 0) + 1e-9
  vr_grm <- vr_grm + diag(add_val, nrow(vr_grm))

  # Check positive defitiveness:
  e_vals_new <- eigen(vr_grm, only.values = TRUE)$values
  if (!all(Im(e_vals_new) == 0 & Re(e_vals_new) > 0))
    stop("GRM not positive definite")

  lst(grm = vr_grm, inv_grm = solve(vr_grm), add_val)
}

run_gam_gp <- function(pheno_data,
                   train_inds,
                   test_inds,
                   binary = FALSE,
                   inverse_relatedness_matrix = NULL,
                   effects_vec,
                   prior = NULL,
                   verbose = TRUE,
                   control.compute.config = TRUE)
{
  stopifnot("Train-test indices check"= check_train_test(pheno_data, train_inds, test_inds))
  n_test <- length(test_inds)
  n_train <- length(train_inds)
  n <- n_test + n_train

  inla_formula <- stats::reformulate(effects_vec, response = "y_na")

  pheno_data$y_na <- pheno_data$y
  pheno_data$y_na[pheno_data$ringnr %in% test_inds] <- NA

  # Let's explain this quickly:
  # 1. This fits a linear (gaussian error) inla model
  # 2. control.compute.config = TRUE will store the latent field for post-run sampling
  # 3. control.family is set for the residual term automatically included as family = "gaussian"
  if (!binary) {
    if (is.null(prior)) {
      stop("Provide prior for error term")
    }
    res <- INLA::inla(inla_formula,
               family = "gaussian",
               data = pheno_data,
               verbose = verbose,
               control.compute = list(config = control.compute.config),
               control.family = list(hyper = prior$hyperpar_var))
  }
  else {
    res <- INLA::inla(inla_formula,
               family = "binomial",
               data = pheno_data,
               verbose = verbose,
               control.compute = list(config = control.compute.config))
  }
  res %>%
    INLA::inla.rerun() %>%
    INLA::inla.rerun()
}

# ------------------------------------------------------------------------
# BAYESIAN PRINCIPAL COMPONENT RIDGE REGRESSION (BPCRR) MODEL
# ------------------------------------------------------------------------

# Using the GRM files from GAM modeling allows for quick svd decomposition
make_rspectra_grm <- function(grm_files,
                              k,
                              response,
                              geno_set,
                              scale_const = NULL) { # divisor used when building GRM, if known

  # Since the GRM is just
  id_file  <- paste0(grm_files, "/grm.rel.id")
  bin_file <- paste0(grm_files, "/grm.rel.bin")
  dir <- dirname(bin_file)

  ids <- fread(id_file, header = FALSE)
  n <- nrow(ids)

  grm <- readBin(bin_file, what = "numeric", n = n * n, size = 8)
  grm <- matrix(grm, nrow = n, ncol = n, byrow = TRUE)

  eig <- RSpectra::eigs_sym(grm, k = k, which = "LA")

  d <- sqrt(pmax(eig$values, 0))
  if (!is.null(scale_const)) d <- d * sqrt(scale_const)

  tmp.rspectra <- list(
    d  = d,
    u  = eig$vectors,
    v  = NULL,
    nu = k,
    nv = k
  )

  out_file <- paste0(dir, "/tmp_rspectra_", response, "_", geno_set, ".rds")
  saveRDS(tmp.rspectra, file = out_file)
  out_file
}

run_bpcrr_gp <- function(pheno_data,
                         train_inds,
                         test_inds,
                         binary = FALSE,
                         pc_data = NULL,
                         n_pc = 100,
                         effects_vec = NULL,
                         prior = NULL,
                         interact = FALSE,
                         verbose = TRUE,
                         control.compute.config = TRUE)
{
  stopifnot("Train-test indices check"= check_train_test(pheno_data, train_inds, test_inds))

  XX <- pc_data$u[, 1:n_pc, drop = FALSE] %*% diag(pc_data$d[1:n_pc], nrow = n_pc)
  XX <- XX * (1 / sqrt(var(XX[, 1])))
  rownames(XX) <- pc_data$ringnr

  PCvar <- colVars(XX)
  tot_PCvar <- sum(PCvar)
  varG <- 1 # Prior genetic variance scaling parameter
  u.prior.var <- varG / tot_PCvar

  pheno_data$y_na <- pheno_data$y
  pheno_data$y_na[pheno_data$ringnr %in% test_inds] <- NA

  z_term <- paste0(
    "f(id1, model = \"z\", Z = XX, hyper = list(prec = list(initial = ",
    log(1 / u.prior.var),
    ", fixed = TRUE)))"
  )

  if (interact) {
    # Set the reference island type and do some feature engineering to treat this as a reference
    ref_island <- levels(pheno_data$island_type)[1]
    is_ref <- pheno_data$island_type == ref_island

    # reference island type rows get NA -> no interaction contribution at all
    pheno_data$id2[is_ref] <- NA

    # group only defined over the two non-reference levels
    pheno_data$island_group <- NA_real_
    pheno_data$island_group[!is_ref] <- as.numeric(droplevels(pheno_data$island_type[!is_ref]))

    # The prior variance should be adjusted
    int_term <- paste0("f(id2, model = \"z\", Z = XX, hyper = list( ",
                       "prec = list(initial = ", log(1 / u.prior.var), ", fixed = TRUE)",
                       "), group = as.numeric(island_group), control.group = list(model = \"iid\"))"
    )
    full_effects <- c(
      effects_vec,
      z_term,
      int_term
    )
  }
  else {
    full_effects <- c(
      effects_vec,
      z_term
    )
  }

  inla_formula <- stats::reformulate(full_effects, response = "y_na")

  if (!binary) {
    if (is.null(prior)) {
      stop("Provide prior for error term")
    }

    res <- INLA::inla(
      formula = inla_formula,
      family = "gaussian",
      data = pheno_data,
      verbose = verbose,
      control.compute = list(config = control.compute.config),
      control.family = list(hyper = prior$hyperpar_var)
    )
  } else {
    res <- INLA::inla(
      formula = inla_formula,
      family = "binomial",
      data = pheno_data,
      verbose = verbose,
      control.compute = list(config = control.compute.config),
      control.predictor = list(compute = TRUE, link = 1),
    )
  }
  res %>%
    INLA::inla.rerun() %>%
    INLA::inla.rerun()
}

# ------------------------------------------------------------------------
# MARKER BASED REGRESSION MODEL (BayesR)
# ------------------------------------------------------------------------

make_snp_bed <- function(analysis_inds,
                         bfile,
                         frq_file,
                         ncores,
                         mem,
                         genorate_ind,
                         genorate_snp,
                         maf,
                         response,
                         geno_set) {

  dir <- paste0("../data_gpwild/snp_", response, "_", geno_set)
  dir.create(dir, showWarnings = FALSE)

  fam <- fread(file = paste0(bfile, ".fam"), header = FALSE)
  write.table(fam[fam$V1 %in% analysis_inds, ],
              file = paste0(dir, "/keep.txt"),
              quote = FALSE, row.names = FALSE, col.names = FALSE)

  exit_code <- system2(get_plink_path(),
                       paste0("--bfile ", bfile, " ",
                              "--maf ", maf, " ",
                              "--keep ", dir, "/keep.txt ",
                              "--geno ", genorate_snp, " ",
                              "--mind ", genorate_ind, " ",
                              "--chr-set 32 ",
                              "--memory ", mem, " ",
                              "--read-freq ", frq_file, " ",
                              "--make-bed ",             # <- filtered bed/bim/fam, not a raw matrix
                              "--threads ", ncores, " ",
                              "--out ", dir, "/snps"))

  if (exit_code != 0) stop("Error in plink")

  paste0(dir, "/snps") # bfile prefix, ready for hibayes::read_plink
}

load_snp_geno <- function(bfile_filtered, ncores = 8) {
  bin <- read_plink(bfile_filtered, threads = ncores) # impute = TRUE by default
  bin  # list: $geno (big.matrix), $fam, $map
}

