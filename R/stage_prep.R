# ======================================================
# Functions for preparation of dispersal data
# ======================================================

# The four models that can be switched on in config$models: each method with
# and without GxE-terms (bpcrr, bpcrr_interact, gam, gam_interact).
# Family (gaussian/binomial) and the redundant GAM variant are not part of the
# grid, they follow from the config in make_spec_grid().
METHODS <- c("bpcrr", "gam")
SIM_SCENARIOS <- c("model", "model_inverse", "equal_variance", "mean_shift", "scale_only")
BPCRR_PRIORS  <- c("fixed", "gamma", "pc", "vague")

# Functions for the 5 first stages
stage_setup <- function(state, config)
{
  # Decide which models to fit (family and variants follow from the config)
  # and fail early if the config is inconsistent
  state$specs <- make_spec_grid(config)
  validate_config(config, state$specs)

  data_path <- config$data_path
  state$pheno_file <- file.path(data_path, "dispdata_all_fraMathilde_20251024_fix_withFROH_new_order.csv")
  state$orig_geno_files <- paste0(
    data_path, "/combined_200k_70k_helgeland_south_corrected_snpfiltered_2024-02-05",
    c(".map", ".ped", ".fam", ".bim", ".bed"))
  state$data_path <- data_path

  # Check that paths are correct
  stopifnot(file.exists(get_plink_path(config)))
  stopifnot(file.exists(state$pheno_file))
  stopifnot(all(file.exists(state$orig_geno_files)))

  # One sub-folder per run, tagged with what distinguishes the run + a timestamp
  state$run_id <- make_run_id(config, state$specs)
  state$results_dir <- file.path("results", state$run_id)
  dir.create(state$results_dir, recursive = TRUE, showWarnings = FALSE)
  cat(sprintf("Results will be saved to: %s\n", state$results_dir))

  # Save the config and the resulting model specs so all hyper-parameters are stored
  saveRDS(list(config = config, specs = state$specs,
               run_id = state$run_id, timestamp = Sys.time()),
          file.path(state$results_dir, "metadata.rds"))
  state
}

stage_qc <- function(state, config)
{
  # Get ring numbers of all genotyped individuals
  genotyped_inds <- get_genotyped_inds(fam_file = state$orig_geno_files[3], sel = 1)

  # Basic quality control of the genomic data:
  # remove SNPs/individuals with too much missing data, and SNPs with too little variation (maf)
  state$qc_filters <- list(genorate_ind = 0.05,
                           genorate_snp = 0.1,
                           maf = 0.01)

  # Perform quality control
  state$qc_overall <- do_qc(fam_file = state$orig_geno_files[3],
                            ncores = config$threads,
                            mem = 8000,
                            qc_filt = state$qc_filters,
                            keep_inds = genotyped_inds,
                            sys = "",
                            resp = "overall",
                            config = config)

  # Get ring numbers for the genotyped individuals meeting the quality control requirements
  state$genotyped_inds_qc <- get_genotyped_inds(fam_file = state$qc_overall[2], sel = 1)
  state
}

stage_data <- function(state, config)
{
  # User defined list of islands used (based on number of measurements)
  isls <- c(20, 22, 23, 24, 26, 27, 28, 30, 33, 34, 35, 36, 38)

  # Call the data wrangle function
  state$dispersal_data <- dispersal_wrangle(filepath = state$pheno_file,
                                            genotyped_inds = state$genotyped_inds_qc,
                                            islands = isls,
                                            testing = config$size)

  # List and save the ring numbers of the individuals used in the study for replicability
  state$analysis_inds <- unique(state$dispersal_data$ringnr)
  saveRDS(state$analysis_inds, file.path(state$results_dir, "ringnr_list.rds"))
  state
}

stage_geno <- function(state, config)
{
  # Get the files for genetic data of just the chosen phenotyped birds
  state$geno_files <- do_qc(fam_file = state$qc_overall[2],
                            ncores = config$threads,
                            mem = 8 * 6000,
                            qc_filt = state$qc_filters,
                            keep_inds = state$analysis_inds,
                            sys = "helgeland",
                            resp = "dispersal",
                            config = config)

  # Get the GRM files for the phenotyped birds
  state$grm_files <- make_raw_grm(analysis_inds = state$analysis_inds,
                                  bfile = gsub(".{4}$", "", state$geno_files[2]),
                                  frq_file = state$geno_files[5],
                                  ncores = config$threads,
                                  mem = 8000,
                                  qc_filt = state$qc_filters,
                                  resp = "dispersal",
                                  sys = "helgeland",
                                  config = config)
  state
}

stage_grm <- function(state, config)
{
  # Compute the GRM based on the GRM files
  grm_obj <- compute_grm_obj(frq_file = state$geno_files[5],
                             rel_file = state$grm_files[2],
                             id_file = state$grm_files[1],
                             bim_file = state$grm_files[3],
                             pheno_data = state$dispersal_data,
                             id_col = 1)

  # Compute PC data based on the GRM (only needed by the BPCRR models)
  pc_data <- if (spec_uses(state$specs, "bpcrr")) {
    make_rspectra_grm(grm_files = file.path(state$data_path, "grm_dispersal_helgeland"),
                      k = config$bpcrr_spec$npcs)
  } else NULL

  # Phenotype rows must follow the GRM column order
  ord <- match(colnames(grm_obj$grm), state$dispersal_data$idx)
  stopifnot("GRM individuals missing in phenotype data" = !anyNA(ord))
  dd <- state$dispersal_data[ord, ]

  # Save the GRM, PC data and ordered phenotype+environmental data
  state$grm_obj <- grm_obj
  state$pc_data <- pc_data
  state$dispersal_data <- dd
  state
}

# Helper functions
dispersal_wrangle <- function(filepath,
                              genotyped_inds,
                              islands,
                              testing = NULL)
{
  dat <- fread(file = filepath, header = TRUE, data.table = FALSE) %>%
    # Keep only the...
    dplyr::filter(dispersal %in% !(is.na(dispersal))) %>%
    dplyr::filter(ringnr %in% genotyped_inds) %>% # genotyped individuals,
    dplyr::filter(AdultIsland %in% islands) %>%
    dplyr::filter(NatalIsland %in% islands) # and measurements in the system

  # Do some checks
  stopifnot(all(dat$Sex %in% c(1, 2)))

  # Create phenotype data frame, create factors where relevant
  dat <- data.frame(ringnr = dat$ringnr,
                    y = dat$dispersal,
                    sex = factor(ifelse(dat$Sex == 1, "m", "f")),
                    hatch_year = factor(dat$HatchYear),
                    F_ROH = dat$FROH,
                    first_island = factor(dat$NatalIsland),
                    idx = match(dat$ringnr, unique(dat$ringnr)))

  # Define which islands are of which type
  # inner <- c("20", "26", "27", "28", "38")
  # outer <- c("22", "23", "24")
  # other <- islands[!(islands %in% c(inner, outer))]

  # Define which islands are of which type
  outer <- c("22", "23", "24")
  inner <- islands[!(islands %in% c(outer))]

  # Set the island types, as these are the environmental variables we will use
  dat <- dat %>%
    mutate(
      first_island_type = factor(
        case_when(
          first_island %in% outer ~ "outer",
          .default = "inner"
        ),
        levels = c("inner", "outer")
      )
    )

  if (!is.null(testing)) {
    s <- sort(sample(dim(dat)[1], testing))
    while (any(summary(dat$first_island_type[s]) == 0)) {
      s <- sample(dim(dat)[1], testing)
    }
    dat <- dat[s, ]
    dat$idx <- match(dat$ringnr, unique(dat$ringnr))
  }
  # Return data frame
  dat
}

# Binary (binomial) models are fitted to real data, and to simulated data only
# if the simulation produces a binary response. Otherwise the models are gaussian.
is_binary_run <- function(config)
{
  !isTRUE(config$simulate) || isTRUE(config$sim$binary)
}

# Does any of the specs use the given method ("gam" or "bpcrr")?
spec_uses <- function(specs, method)
{
  any(vapply(specs, function(s) s$method == method, logical(1)))
}

# Genetic components (index columns / random effects) a model contains:
# "main" only, main + non-reference environments, or main + all environments
spec_components <- function(spec, md)
{
  if (!isTRUE(spec$interact)) return("main")
  if (isTRUE(spec$redundant)) {
    stopifnot("Redundant components missing, see prepare_gam_data()" =
                !is.null(md$components_redundant))
    return(md$components_redundant)
  }
  md$components
}

make_spec_grid <- function(config)
{
  # The four selectable models (names are the keys of config$models)
  grid <- expand.grid(method = METHODS, interact = c(FALSE, TRUE),
                      stringsAsFactors = FALSE)
  grid$key <- ifelse(grid$interact, paste0(grid$method, "_interact"), grid$method)

  flags   <- vapply(config$models, function(x) isTRUE(as.numeric(x) == 1), logical(1))
  unknown <- setdiff(names(flags), grid$key)
  if (length(unknown) > 0) {
    stop("Unknown model(s) in config$models: ", paste(unknown, collapse = ", "),
         ". Valid names: ", paste(grid$key, collapse = ", "))
  }

  on <- names(flags)[flags]
  stopifnot("No models switched on in config$models" = length(on) > 0)

  # Family is shared by all models in a run
  family <- if (is_binary_run(config)) "binomial" else "gaussian"

  # Redundant (GxE-term for every environment) only applies to the GAM with GxE
  redundant <- isTRUE(config$gam_spec$redundant)
  if (redundant && !("gam_interact" %in% on)) {
    warning("config$gam_spec$redundant is TRUE, but gam_interact is not switched on. ",
            "The setting has no effect.")
  }

  chosen <- grid[match(on, grid$key), ]          # keeps config order
  specs  <- lapply(seq_len(nrow(chosen)), function(i) {
    red <- redundant && chosen$method[i] == "gam" && chosen$interact[i]
    list(name      = if (red) paste0(chosen$key[i], "_red") else chosen$key[i],
         method    = chosen$method[i],
         family    = family,
         interact  = chosen$interact[i],
         redundant = red)
  })
  setNames(specs, vapply(specs, function(s) s$name, character(1)))
}

make_run_id <- function(config, specs)
{
  # Name of the result folder. Contains what typically differs between runs:
  # an optional user tag, the data (real or simulation scenario), whether the
  # redundant GAM is used, mode, size and seed. Everything else is in metadata.rds.
  data_tag <- if (isTRUE(config$simulate)) {
    paste(c("sim", gsub("_", "-", config$sim$scenario),
            if (isTRUE(config$sim$binary)) "bin"), collapse = "-")
  } else "real"
  redundant <- any(vapply(specs, function(s) isTRUE(s$redundant), logical(1)))

  parts <- c(data_tag,
             if (redundant) "red",
             config$mode,
             paste0("n", config$size %||% "all"),
             paste0("seed", config$seed),
             format(Sys.time(), "%Y%m%d_%H%M%S"))
  gsub("[^A-Za-z0-9_.-]+", "-", paste(parts, collapse = "_"))
}

validate_config <- function(config, specs)
{
  # Fail early (before any plink call) if the config is inconsistent
  chk <- function(ok, msg) if (!isTRUE(ok)) stop("config: ", msg, call. = FALSE)
  num <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x)
  prob <- function(x) num(x) && x > 0 && x < 1

  chk(config$mode %in% c("inference", "traintest", "cv"),
      "mode must be 'inference', 'traintest' or 'cv'")
  chk(is.null(config$size) || (num(config$size) && config$size > 1),
      "size must be null or a number > 1")
  chk(prob(config$prior_heritability), "prior_heritability must be in (0, 1)")
  chk(prob(config$prior_gxe_heritability), "prior_gxe_heritability must be in (0, 1)")
  if (isTRUE(config$simulate)) {
    chk(config$sim$scenario %in% SIM_SCENARIOS,
        paste0("sim$scenario must be one of: ", paste(SIM_SCENARIOS, collapse = ", ")))
  }

  if (spec_uses(specs, "bpcrr")) {
    b <- config$bpcrr_spec
    chk(!is.null(b), "bpcrr_spec is missing (needed by the bpcrr models)")
    chk(num(b$npcs) && b$npcs >= 1, "bpcrr_spec$npcs must be a positive number")
    chk(is.null(config$size) || b$npcs < config$size,
        "bpcrr_spec$npcs must be smaller than size")
    chk(b$bpcrr_prior %in% BPCRR_PRIORS,
        paste0("bpcrr_spec$bpcrr_prior must be one of: ", paste(BPCRR_PRIORS, collapse = ", ")))
  }
  if (spec_uses(specs, "gam")) {
    g <- config$gam_spec
    chk(!is.null(g), "gam_spec is missing (needed by the gam models)")
    chk(num(g$upper) && g$upper > 0, "gam_spec$upper must be a positive number")
    chk(is.logical(g$redundant) && length(g$redundant) == 1 && !is.na(g$redundant),
        "gam_spec$redundant must be true or false")
  }

  p <- config$parallel
  if (!is.null(p) && length(specs) > 1 && p$workers * p$threads_per_model > config$threads) {
    warning("parallel$workers * parallel$threads_per_model exceeds threads")
  }
  invisible(TRUE)
}

# ====================================================
# Input and output functionalities
# ====================================================

get_genotyped_inds <- function(fam_file,
                               sel = 2)
{
  #' Extract IDs from a given family file
  #'
  #' @param fam_file A filepath to a .fam file
  #' @param sel Choice of index, 1 will give FID (ringnr), 2 IID
  #'
  #' @return The chosen ID for the individuals in fam_file
  #' @export
  fread(fam_file, select = sel, data.table = FALSE, header = FALSE)[, 1]
}

do_qc <- function(fam_file,
                  ncores,
                  mem,
                  qc_filt,
                  keep_inds,
                  sys,
                  resp,
                  config)
{
  #' Perform quality control using plink
  #'
  #' @param fam_file A file path to a .fam file
  #' @param ncores The number of threads passed to plink
  #' @param mem The amount of memory passed to plink (in MB)
  #' @param qc_filt A list with thresholds for minor allele frequency,
  #' SNP call rate and individual call rate
  #' @param keep_inds List of FIDs (ringnrs) for individuals used as input
  #' @param sys The island system used, only for name of new files
  #' @param resp The response variable (phenotype), only for name of new files
  #'
  #' @return file paths to new files after successful quality control
  #' @export
  file_root <- gsub(pattern = ".fam", replacement = "", x = fam_file)
  dir <- paste0("../data_gpwild/qc", "_", resp, "_", sys)

  fam <- fread(fam_file, select = c(1, 2), data.table = FALSE, header = FALSE)
  fam_keep <- fam[fam$V1 %in% keep_inds, ]
  fam_keep <- fam_keep[!grepl(pattern = ".*HIGHHET.*", x = fam_keep$V2), ]
  fam_keep <- fam_keep[!grepl(pattern = ".*MISSEX.*", x = fam_keep$V2), ]
  fam_keep <- fam_keep[!duplicated(fam_keep$V1, fromLast = TRUE), ]

  dir.create(dir, showWarnings = FALSE)
  write.table(fam_keep,
              file = paste0(dir, "/keep.txt"),
              quote = FALSE,
              row.names = FALSE,
              col.names = FALSE)
  exit_code <-
    system2(get_plink_path(config),
            paste0("--bfile ", file_root, " ",
                   "--make-bed ",
                   "--freq ",
                   "--maf ", qc_filt$maf, " ",
                   "--geno ", qc_filt$genorate_snp, " ",
                   "--mind ", qc_filt$genorate_ind, " ",
                   "--chr-set 32 ",
                   "--memory ", mem, " ",
                   "--keep ", dir, "/keep.txt ",
                   "--threads ", ncores, " ",
                   "--out ", dir, "/qc"))

  if (exit_code != 0) {
    stop("Error in plink")
  }

  paste0(dir, "/", c("keep.txt", paste0("qc.", c("fam", "bim", "bed", "frq"))))
}

make_raw_grm <- function(analysis_inds,
                         bfile,
                         frq_file,
                         ncores,
                         mem,
                         qc_filt,
                         sys,
                         resp,
                         rel_cutoff = 1 - 1e-8,
                         config)
{
  #' Make genomic relationship matrix with plink
  #'
  #' @param analysis_inds A list of FIDs (ringnrs) for individuals included
  #' @param bfile A .bim file, typically created from the quality control function
  #' @param freq_file A corresponding .frq file
  #' @param ncores Number of threads passed to plink
  #' @param mem Amount of memory (MB) passed to plink
  #' @param qc_filt Quality control thresholds
  #' @param sys The island system used, only for name of new files
  #' @param resp Response variable (phenotype), only used for file path name
  #' @param rel_cutoff Relative cutoff variable passed to plink
  #'
  #' @return file paths to new grm files as long as plink was successful
  #' @export
  dir <- paste0("../data_gpwild/grm_", resp, "_", sys)
  dir.create(dir, showWarnings = FALSE)

  fam <- fread(file = paste0(bfile, ".fam"), header = FALSE)
  write.table(fam[fam$V1 %in% analysis_inds, ],
              file = paste0(dir, "/keep.txt"),
              quote = FALSE,
              row.names = FALSE,
              col.names = FALSE)

  exit_code <- system2(get_plink_path(config),
                       paste0("--bfile ", bfile, " ",
                              "--maf ", qc_filt$maf, " ",
                              "--keep ", dir, "/keep.txt ",
                              "--geno ", qc_filt$genorate_snp, " ",
                              "--mind ", qc_filt$genorate_ind, " ",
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
                            id_col)
{
  #' Function computing genomic relationship matrix from plink generated files
  #'
  #' @param frq_file A .frq file from do_qc call
  #' @param rel_file A .rel.bin file from make_raw_grm call
  #' @param id_file A .rel.id file from make_raw_grm call
  #' @param bim_file A .bim file from make_raw_grm call
  #' @param pheno_data Phenotype data set with "ringnr" for column renaming
  #' @param id_col Index to find ids from id_file
  #'
  #' @return List with GRM, inverted GRM and value added for positive definiteness
  #' @export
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
    pheno_data[match(ids, pheno_data$ringnr), "idx"]

  # Check symmetry
  if (!isSymmetric(vr_grm))
    stop("GRM not symmetric")

  # Compute eigenvalues
  eigen_floor <- 1e-2 # for scale of inv_grm
  e_vals <- eigen(vr_grm, only.values = TRUE)$values
  # Add small value to diagonal to get pos. def. matrix
  add_val <- ifelse(tail(e_vals, 1) < 0, - tail(e_vals, 1), 0) + eigen_floor
  vr_grm <- vr_grm + diag(add_val, nrow(vr_grm))

  # Check positive defitiveness:
  e_vals_new <- eigen(vr_grm, only.values = TRUE)$values
  if (!all(Im(e_vals_new) == 0 & Re(e_vals_new) > 0))
    stop("GRM not positive definite")

  lst(grm = vr_grm, inv_grm = solve(vr_grm), add_val, eigen_floor)
}

make_rspectra_grm <- function(grm_files,
                              k,
                              scale_const = NULL,
                              id_col = 1)
{
  #' Function for extracting SVD decomposition from GRM
  #'
  #' @param grm_files file path to GRM files resulting from make_raw_grm call
  #' @param k Number of PCs for SVD
  #' @param scale_const Optional constant for scaling of eigenvalues
  #' @param id_col Column of the .rel.id file matching pheno_data$ringnr
  #'   (same as id_col in compute_grm_obj)
  #'
  #' @returns List with eigenvalues, eigenvectors and ringnr (row order of u)
  id_file  <- paste0(grm_files, "/grm.rel.id")
  bin_file <- paste0(grm_files, "/grm.rel.bin")
  dir <- dirname(bin_file)

  ids <- fread(id_file, header = FALSE, data.table = FALSE)
  n <- nrow(ids)
  ringnr <- as.character(ids[[id_col]])

  grm <- readBin(bin_file, what = "numeric", n = n * n, size = 8)
  grm <- matrix(grm, nrow = n, ncol = n, byrow = TRUE)

  eig <- RSpectra::eigs_sym(grm, k = k, which = "LA")
  stopifnot(nrow(eig$vectors) == length(ringnr))

  d <- sqrt(pmax(eig$values, 0))
  if (!is.null(scale_const)) d <- d * sqrt(scale_const)

  tmp.rspectra <- list(
    d      = d,
    u      = eig$vectors,
    v      = NULL,
    nu     = k,
    nv     = k,
    ringnr = ringnr        # row i of u belongs to ringnr[i]
  )

  out_file <- paste0(dir, "/tmp_rspectra.rds")
  saveRDS(tmp.rspectra, file = out_file)
  tmp.rspectra
}
