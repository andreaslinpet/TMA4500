# ======================================================
# Functions for preparation of dispersal data
# ======================================================

METHODS  <- c("bpcrr", "gam")
VARIANTS <- list(
  linear   = list(family = "gaussian", interact = FALSE),
  binary   = list(family = "binomial", interact = FALSE),
  interact = list(family = "binomial", interact = TRUE)   # interaction is always binomial
)

dispersal_wrangle <- function(filepath,
                              genotyped_inds,
                              islands,
                              testing = NULL)
{
  #' Parse dispersal data file and return corresponding data frame
  #'
  #' @param filepath File path to the dispersal data file, the function is
  #' specified to the file "dispdata_all_fraMathilde_20251024_fix.csv"
  #' @param genotyped_inds List of FIDs (ringnrs) of possible individuals, i.e.
  #' those that have been genotyped
  #' @param islands List of island codes to filter the data by. Individuals need
  #' both natal and adult island to be in this list
  #' @param testing Number of individuals used for data set. Passing NULL uses
  #' all individuals
  #'
  #' @return Data frame with the relevant columns for genomic prediction
  #' @export
  # Load data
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
                    island = factor(dat$AdultIsland),
                    first_island = factor(dat$NatalIsland),
                    idx = match(dat$ringnr, unique(dat$ringnr)))

  # Define which islands are of which type
  inner <- c("20", "26", "27", "28", "38")
  outer <- c("22", "23", "24")
  other <- islands[!(islands %in% c(inner, outer))]

  # Set the island types, as these are the environmental variables we will use
  dat <- dat %>%
    mutate(
      island_type = factor(
        case_when(
          island %in% other ~ "other",
          island %in% outer ~ "outer",
          .default = "inner"
        ),
        levels = c("inner", "other", "outer")
      )
    )

  dat <- dat %>%
    mutate(
      first_island_type = factor(
        case_when(
          first_island %in% other ~ "other",
          first_island %in% outer ~ "outer",
          .default = "inner"
        ),
        levels = c("inner", "other", "outer")
      )
    )

  if (!is.null(testing)) {
    s <- sort(sample(dim(dat)[1], testing))
    while (any(summary(dat$island_type[s]) == 0)) {
      s <- sample(dim(dat)[1], testing)
    }
    dat <- dat[s, ]
    dat$idx <- match(dat$ringnr, unique(dat$ringnr))
  }
  # Return data frame
  dat
}

make_cv_test_sets <- function(analysis_inds,
                              kfolds = 10)
{
  #' Function to make CV folds from a set of FIDs (ringnrs)
  #'
  #' @param analysis_inds A list of FIDs (ringnrs) for CV folds
  #' @param num_folds The number of folds
  #'
  #' @return A list of test individuals in each fold
  #' @export
  n <- length(analysis_inds)

  # Split individuals into n folds
  scrambled <- sample(n)
  folds <- cut(seq_len(n), kfolds)
  levels(folds) <- seq_len(kfolds)

  # Create list of test individuals in each fold
  lapply(1:kfolds, function(fo) {
    x <- analysis_inds[sort(scrambled[folds == fo])]
    attributes(x) <- list(fo = fo)
    x
  })
}

check_train_test <- function(pheno_data,
                             train_inds,
                             test_inds)
{
  #' Simple function to check validity of train/test split
  #'
  #' @param pheno_data Data frame with id column called "ringnr"
  #' @param train_inds IDs (ringnrs) of individuals in train set
  #' @param test_inds IDs of individuals in test set
  #'
  #' @return Boolean for whether or not the train test split is valid
  #' @export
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

prepare_data <- function(pheno_file,
                         geno_files,
                         config,
                         genotyped_inds_qc)
{
  isls <- c(20, 22, 23, 24, 26, 27, 28, 30, 33, 34, 35, 36, 38)

  dispersal_wrangle(
    filepath = pheno_file,
    genotyped_inds = genotyped_inds_qc,
    islands = isls,
    testing = config$size # Crucial for computational speed
  )
}

make_spec_grid <- function(config)
{
  grid <- expand.grid(method = METHODS, variant = names(VARIANTS),
                      stringsAsFactors = FALSE)
  grid$name <- paste(grid$method, grid$variant, sep = "_")

  flags   <- vapply(config$models, function(x) isTRUE(as.numeric(x) == 1), logical(1))
  unknown <- setdiff(names(flags), grid$name)
  if (length(unknown) > 0) {
    stop("Unknown model(s) in config$models: ", paste(unknown, collapse = ", "),
         ". Valid names: ", paste(grid$name, collapse = ", "))
  }

  on <- names(flags)[flags]
  stopifnot("No models switched on in config$models" = length(on) > 0)

  chosen <- grid[match(on, grid$name), ]          # keeps config order
  specs  <- lapply(seq_len(nrow(chosen)), function(i) {
    v <- VARIANTS[[chosen$variant[i]]]
    list(name     = chosen$name[i],
         method   = chosen$method[i],
         variant  = chosen$variant[i],
         family   = v$family,
         interact = v$interact)
  })
  setNames(specs, chosen$name)
}

stage_setup <- function(state, config)
{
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

  # Basic quality control of the genomic data:
  # remove SNPs/individuals with too much missing data, and SNPs with too little variation (maf)
  state$qc_filters <- list(genorate_ind = 0.05,
                           genorate_snp = 0.1,
                           maf = 0.01)

  # One sub-folder per run, tagged with parameters + a timestamp
  state$run_id <- sprintf("size%s_pcs%d_seed%d_%s",
                          ifelse(is.null(config$size), "ALL", config$size),
                          config$npcs, config$seed, format(Sys.time(), "%Y%m%d_%H%M%S"))
  state$results_dir <- file.path("results", state$run_id)
  dir.create(state$results_dir, recursive = TRUE, showWarnings = FALSE)
  cat(sprintf("Results will be saved to: %s\n", state$results_dir))

  saveRDS(list(size = config$size, n_pcs = config$npcs, seed = config$seed,
               mode = config$mode, models = selected_models(config),
               config = config, run_id = state$run_id, timestamp = Sys.time()),
          file.path(state$results_dir, "metadata.rds"))
  state$specs <- make_spec_grid(config)
  state
}

stage_qc <- function(state, config)
{
  genotyped_inds <- get_genotyped_inds(fam_file = state$orig_geno_files[3], sel = 1)

  state$qc_overall <- do_qc(fam_file = state$orig_geno_files[3],
                            ncores = config$threads,
                            mem = 8000,
                            qc_filt = state$qc_filters,
                            keep_inds = genotyped_inds,
                            sys = "",
                            resp = "overall",
                            config = config)

  # Ring numbers for the genotyped individuals meeting the QC requirements
  state$genotyped_inds_qc <- get_genotyped_inds(fam_file = state$qc_overall[2], sel = 1)
  state
}

stage_data <- function(state, config)
{
  state$dispersal_data <- prepare_data(state$pheno_file,
                                       state$orig_geno_files,
                                       config,
                                       state$genotyped_inds_qc)

  state$analysis_inds <- unique(state$dispersal_data$ringnr)
  saveRDS(state$analysis_inds, file.path(state$results_dir, "ringnr_list.rds"))
  state
}

stage_geno <- function(state, config)
{
  state$geno_files <- do_qc(fam_file = state$qc_overall[2],
                            ncores = config$threads,
                            mem = 8 * 6000,
                            qc_filt = state$qc_filters,
                            keep_inds = state$analysis_inds,
                            sys = "helgeland",
                            resp = "dispersal",
                            config = config)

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

# R-side objects: GRM, PCs, and alignment of the phenotype data to the GRM
stage_grm <- function(state, config)
{
  grm_obj <- compute_grm_obj(frq_file = state$geno_files[5],
                             rel_file = state$grm_files[2],
                             id_file = state$grm_files[1],
                             bim_file = state$grm_files[3],
                             pheno_data = state$dispersal_data,
                             id_col = 1)

  # NOTE: path prefix kept as in the old main.R; check that it matches grm_files
  pc_data <- make_rspectra_grm(grm_files = file.path(state$data_path, "grm_dispersal_helgeland"),
                               k = config$npcs)

  # Phenotype rows must follow the GRM column order, otherwise the random
  # effect indices (id_*) refer to the wrong individuals.
  ord <- match(colnames(grm_obj$grm), state$dispersal_data$idx)
  stopifnot("GRM individuals missing in phenotype data" = !anyNA(ord))
  dd <- state$dispersal_data[ord, ]

  state$grm_obj <- grm_obj
  state$pc_data <- pc_data
  state$dispersal_data <- dd
  state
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
