stage_design <- function(state, config)
{
  dd <- state$dispersal_data
  var_y <- var(dd$y, na.rm = TRUE)

  state$priors <- lapply(state$specs, build_priors, state = state, config = config)

  if (config$simulate) {
    state$effects_vec <- c("1", "first_island_type")
  } else {
    state$effects_vec <- c("1", "sex", "first_island_type", "F_ROH")
  }

  set.seed(config$seed)
  all_inds <- unique(dd$ringnr)
  state$train_inds <- sample(all_inds, floor(0.75 * length(all_inds)))
  state$test_inds  <- setdiff(all_inds, state$train_inds)

  state$gam_data <- prepare_gam_data(state, config)
  state$bpcrr_data <- prepare_bpcrr_data(state, config)

  state$splits <- make_splits(config$mode,
                              unique(state$dispersal_data$ringnr),
                              config$seed,
                              k = config$k_folds %||% 10)

  state
}

make_splits <- function(mode, inds, seed, test_frac = 0.25, k = 10)
{
  set.seed(seed)
  switch(mode,
         inference = list(list(id = "all", test = character(0))),
         traintest = list(list(id   = "test",
                               test = sample(inds, round(test_frac * length(inds))))),
         cv        = lapply(make_cv_test_sets(inds, k),
                            function(x) list(id   = paste0("fold_", attr(x, "fo")),
                                             test = as.vector(x))),
         stop("Unknown mode: ", mode))
}

build_priors <- function(spec, state, config)
{
  if (isTRUE(config$simulate)) {
    if (spec$family == "binomial") {
      V <- c(main = state$var_pars$var_add,
             gxe = state$var_pars$var_gxe)
    } else {
      var_y <- var(state$dispersal_data$y)
      V <- c(main = sqrt(var_y * config$sim$shares$add),
             gxe = sqrt(var_y * config$sim$shares$gxe))
    }
  } else {
    if (spec$family == "binomial") {
      V <- c(main = sqrt(config$prior_heritability / (1 - config$prior_heritability) * pi^2 / 3),
             gxe = sqrt(config$prior_gxe_heritability / (1 - config$prior_gxe_heritability) * pi^2 / 3))
    } else {
      var_y <- var(state$dispersal_data$y)
      V <- c(main = sqrt(var_y * config$prior_heritability),
             gxe = sqrt(var_y * config$prior_gxe_heritability))
    }
  }

  list(
    var = V,
    hyper = lapply(V, make_prior),
    residual = if (spec$family == "gaussian") make_prior(sd(state$dispersal_data$y) / sqrt(2)) else NULL,
    hatch_year = make_prior(V[["main"]] / 5)
  )
}

make_prior <- function(sd,
                       tau = 0.05)
{
  list(prec = list(prior = "pc.prec",
                   param = c(sd, tau),
                   fixed = FALSE))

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
