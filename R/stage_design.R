stage_design <- function(state, config)
{
  # Extract dispersal data and find priors
  dd <- state$dispersal_data
  state$priors <- lapply(state$specs, build_priors, state = state, config = config)

  # List the fixed effects
  if (config$simulate) {
    state$effects_vec <- c("1", "first_island_type")
  } else {
    state$effects_vec <- c("1", "sex", "first_island_type", "F_ROH")
  }

  # Set seed (as this might not have been done if using real data)
  set.seed(config$seed)

  # Find the correct GRM and PC data (for both main and GxE-effects)
  state$gam_data <- prepare_gam_data(state, config)
  state$bpcrr_data <- prepare_bpcrr_data(state, config)

  # Create train/test splits, cv folds or no splits based on mode
  state$splits <- make_splits(config$mode,
                              state$analysis_inds,
                              config$seed,
                              k = config$k_folds %||% 10)
  state
}

make_splits <- function(mode, inds, seed, test_frac = 0.25, k = 10) {
  set.seed(seed)

  switch(mode,
         inference = list(all = list(id = "all", test = character(0))),
         traintest = list(test = list(id = "test", test = sample(inds, round(test_frac * length(inds))))),
         cv = {
           folds <- split(sample(inds), rep(seq_len(k), length.out = length(inds)))
           # Create a named list of lists with both ID and test vector
           setNames(
             lapply(seq_along(folds), function(i) list(id = paste0("fold_", i), test = folds[[i]])),
             paste0("fold_", seq_len(k))
           )
         },
         stop("Unknown mode: ", mode)
  )
}

make_prior <- function(upper_var, tau = 0.05, var_init = NULL)
{
  hyper <- list(prec = list(prior = "pc.prec",
                            param = c(sqrt(upper_var), tau),
                            fixed = FALSE))
  if (!is.null(var_init)) hyper$prec$initial <- log(1 / var_init)
  hyper
}

build_priors <- function(spec, state, config)
{
  if (isTRUE(config$simulate && isTRUE(config$sim$oracle))) {
    vp <- state$var_pars
    V  <- c(main = vp$var_add, gxe = vp$var_gxe)
    resid_var <- vp$var_resid
  } else if (spec$family == "binomial") {
    h <- config$prior_heritability; hg <- config$prior_gxe_heritability
    V <- c(main = h  / (1 - h)  * pi^2 / 3,
           gxe  = hg / (1 - hg) * pi^2 / 3)
    resid_var <- NA
  } else {
    var_y <- var(state$dispersal_data$y)
    V <- c(main = var_y * config$prior_heritability,
           gxe  = var_y * config$prior_gxe_heritability)
    resid_var <- var_y
  }

  env  <- state$dispersal_data$first_island_type
  p_nr <- mean(env != levels(env)[1])
  if (!isTRUE(spec$interact)) V[["main"]] <- V[["main"]] + V[["gxe"]]  # absorbs GxE
  V[["gxe"]] <- V[["gxe"]] / p_nr                                      # pooled -> within-group

  upper <- V * 2 # This could be upped

  list(
    var        = V,
    upper      = upper,
    hyper      = lapply(upper, make_prior),
    residual   = if (spec$family == "gaussian") make_prior(resid_var) else NULL,
    hatch_year = make_prior(V[["main"]]),
    bpcrr_type = if (spec$method == "bpcrr") config$bpcrr_prior else NULL
  )
}

prepare_gam_data <- function(state, config)
{
  dd  <- state$dispersal_data
  grm <- state$grm_obj$grm
  env <- dd$first_island_type
  n   <- nrow(dd)

  index <- data.frame(id_main = seq_len(n))
  Cmat  <- list(main = state$grm_obj$inv_grm)

  for (lvl in levels(env)[-1]) {
    rows <- which(env == lvl)
    stopifnot(length(rows) > 1)

    # inverse of the sub-GRM, NOT the sub-block of the inverse
    Cinv <- chol2inv(chol(grm[rows, rows, drop = FALSE]))
    Cinv <- (Cinv + t(Cinv)) / 2

    idx <- rep(NA_integer_, n)
    idx[rows] <- seq_along(rows)
    index[[paste0("id_", lvl)]] <- idx
    Cmat[[lvl]] <- Cinv
  }

  list(index = index, Cmat = Cmat, components = c("main", levels(env)[-1]))
}

prepare_bpcrr_data <- function(state, config)
{
  dd <- state$dispersal_data
  pc <- state$pc_data
  k  <- config$npcs
  env <- dd$first_island_type
  n   <- nrow(dd)


  XX <- sweep(pc$u[, seq_len(k), drop = FALSE], 2, pc$d[seq_len(k)], "*")

  XX <- XX * (1 / sqrt(var(XX[, 1])))
  rownames(XX) <- pc$ringnr

  index <- data.frame(id_main = seq_len(n))
  for (lvl in levels(env)[-1]) {
    index[[paste0("id_", lvl)]] <- ifelse(env == lvl, seq_len(n), NA_integer_)
  }

  list(index = index, Z = XX, components = c("main", levels(env)[-1]))
}
