# ======================================================
# Functions for fitting the models in parallel
# ======================================================

# A lot of the code in this file becomes a bit more messy,
# this is to allow for models fitting in parallel.
# The stage_fit function creates models via the build_model function

stage_fit <- function(state, config)
{
  stopifnot("state$splits is missing" = length(state$splits) > 0)
  models <- lapply(state$specs, build_model, state = state, config = config)

  p <- config$parallel
  workers <- min(p$workers, length(models))
  threads <- if (workers > 1L) p$threads_per_model else config$threads
  options(future.globals.maxSize = 8 * 1024^3)

  old_plan <- if (workers > 1L) future::plan(future::multisession, workers = workers)
  else future::plan(future::sequential)
  on.exit(future::plan(old_plan), add = TRUE)

  res <- future.apply::future_lapply(
    models,
    fit_model,
    splits = state$splits,
    threads = threads,
    evaluate = isTRUE(config$evaluate),
    truth = if (isTRUE(config$simulate)) data.frame(id = state$dispersal_data$ringnr,
                                                    add = state$effects$g_additive, gxe = state$effects$g_gxe) else NULL,
    future.seed = TRUE,
    future.scheduling = Inf,
    future.packages = c("INLA", "PRROC")
  )

  failed <- vapply(res, function(x) is.character(x$out), logical(1))
  print(data.frame(model   = names(res),
                   seconds = round(vapply(res, function(x) x$seconds, numeric(1))),
                   error   = vapply(res, function(x) if (is.character(x$out)) x$out else "",
                                    character(1)),
                   row.names = NULL))
  if (any(failed)) warning("Failed: ", paste(names(res)[failed], collapse = ", "))

  ok  <- !vapply(res, function(x) is.character(x$out), logical(1))
  out <- lapply(res[ok], `[[`, "out")               # model -> split -> tables (or fit)

  if (isTRUE(config$evaluate)) {
    bind <- function(what) {
      x <- do.call(rbind, lapply(out, function(mod) do.call(rbind, lapply(mod, `[[`, what))))
      rownames(x) <- NULL
      x
    }
    state$results <- list(pred = bind("pred"), metrics = bind("metrics"),
                          variances = bind("variances"))
    saveRDS(state$results, file.path(state$results_dir, "results.rds"))
  } else {
    state$fits <- out
    saveRDS(state, file.path(state$results_dir, "state.rds"))
  }
  state
}

build_model <- function(spec, state, config)
{
  if (spec$method == "gam") {
    md <- state$gam_data
  } else {
    md <- state$bpcrr_data
  }
  priors <- state$priors[[spec$name]]
  data <- cbind(state$dispersal_data, state[[paste0(spec$method, "_data")]]$index)
  terms  <- genetic_terms(spec, data, md, priors)


  extra <- character(0)
  if (isFALSE(config$simulate)) {
    assign("hyper_hatch", priors$hatch_year, envir = terms$env)
    extra <- 'f(hatch_year, model = "iid", hyper = hyper_hatch)'
  }

  formula <- reformulate(c(state$effects_vec, terms$terms, extra), response = "y_na")
  environment(formula) <- terms$env

  list(name = spec$name,
       spec = spec,
       comps = spec_components(spec, md),
       formula = formula,
       data = data,
       args = inla_args(spec, priors, config))
}

gamma_from_quantiles <- function(lo, hi)
{
  target2 <- function(theta, prec.low, prec.up){
    alpha <- exp(theta)
    part1 <- abs(pgamma(prec.low, alpha[1], alpha[2])-0.025)
    part2 <- abs(pgamma(prec.up, alpha[1], alpha[2])-0.975)
    return((part1^2+part2^2))
  }
  res <- optim(log(c(1,.001)), target2, prec.low=lo, prec.up=hi)
  theta <- res$par
  alpha <- exp(theta)
  alpha
}

make_bpcrr_prior <- function(type, V, upper, tot_PCvar, tau = 0.05, fold = 4)
{
  init <- log(tot_PCvar / V)
  switch(type,
         fixed = list(prec = list(initial = init, fixed = TRUE)),
         gamma = {
           ab <- gamma_from_quantiles(lo = tot_PCvar / (fold * V),
                                      hi = tot_PCvar * fold / V)
           list(prec = list(initial = init, prior = "loggamma",
                            param = unname(ab), fixed = FALSE))
         },
         pc = list(prec = list(initial = init, prior = "pc.prec",
                               param = c(sqrt(upper / tot_PCvar), tau), fixed = FALSE)),
         vague = list(prec = list(initial = init, prior = "loggamma",
                                  param = c(1, 5e-5), fixed = FALSE)),
         stop("Unknown bpcrr_prior: ", type))
}

genetic_terms <- function(spec, data, md, priors)
{
  comps <- spec_components(spec, md)
  env   <- new.env(parent = globalenv())

  # GxE components use a shared "gxe" entry if no other is given
  pick <- function(x, comp) if (comp %in% names(x)) x[[comp]] else x[["gxe"]]

  if (spec$method == "bpcrr") {
    stopifnot("Z must have one row per bird" = nrow(md$Z) == nrow(data))
    assign("Z", md$Z, envir = env)
  }

  terms <- character(0)
  for (comp in comps) {
    idx <- paste0("id_", comp)
    stopifnot("Index column missing in data" = idx %in% names(data))

    if (spec$method == "gam") {
      Cmat <- md$Cmat[[comp]]
      stopifnot("Cmatrix size does not match the index" =
                  nrow(Cmat) == max(data[[idx]], na.rm = TRUE))
      assign(paste0("Cmat_", comp),  Cmat,                      envir = env)
      assign(paste0("hyper_", comp), pick(priors$hyper, comp),  envir = env)
      terms[comp] <- sprintf(
        'f(%s, model = "generic0", constr = FALSE, Cmatrix = Cmat_%s, hyper = hyper_%s)',
        idx, comp, comp)

    } else if (spec$method == "bpcrr") {
      V <- pick(priors$var, comp)
      PCvar <- colVars(md$Z)
      tot_PCvar <- sum(PCvar)
      assign(paste0("hyper_", comp),
             make_bpcrr_prior(priors$bpcrr_type, V,
                              pick(priors$upper, comp), tot_PCvar), envir = env)
      terms[comp] <- sprintf('f(%s, model = "z", Z = Z, hyper = hyper_%s)', idx, comp)
    } else stop("Unknown method: ", spec$method)
  }
  list(terms = unname(terms), env = env)
}

inla_args <- function(spec, priors, config)
{
  args <- list(verbose           = isTRUE(config$verbose),
               control.compute   = list(config = isTRUE(config$evaluate)),
               control.predictor = list(compute = TRUE, link = 1),
               family            = spec$family)
  if (spec$family == "gaussian")
    args$control.family <- list(hyper = list(prec = priors$resid$prec))
  args
}

fit_inla <- function(model, test_inds)
{
  data <- model$data
  data$y_na <- data$y
  data$y_na[data$ringnr %in% test_inds] <- NA
  fit <- do.call(INLA::inla, c(list(formula = model$formula, data = data), model$args))
  fit <- INLA::inla.rerun(fit, plain = TRUE)
  return(fit)
}

fit_model <- function(m, splits, threads, evaluate, truth = NULL)
{
  INLA::inla.setOption(num.threads = sprintf("%d:1", as.integer(threads)))
  t0  <- Sys.time()
  out <- tryCatch(
    lapply(splits, function(sp) {
      fit <- fit_inla(m, sp$test)
      if (evaluate) {
        evaluate_fit(fit, m, sp, truth = truth)
      } else {
        fit
      }
    }),
    error = function(e) {
      cl <- conditionCall(e)
      paste0(conditionMessage(e),
             if (!is.null(cl)) paste0(" [in: ", deparse(cl)[1], "]") else "")
    })
  list(out = out, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

# ======================================================
# Evaluation & visualization functions
# ======================================================

auc_roc <- function(y, s)
{
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

auc_pr <- function(y, s)
{
  if (sum(y == 1) == 0 || sum(y == 0) == 0) return(NA_real_)
  PRROC::pr.curve(scores.class0 = s[y == 1], scores.class1 = s[y == 0])$auc.integral
}

set_metrics <- function(df)
{
  # Determine if y is binary (contains only 0, 1, and/or NAs)
  is_binary <- all(df$y[!is.na(df$y)] %in% c(0, 1))

  if (is_binary) {
    data.frame(
      n            = nrow(df),
      n_pos        = sum(df$y == 1, na.rm = TRUE),
      auc_roc      = auc_roc(df$y, df$fitted),
      auc_pr       = auc_pr(df$y, df$fitted),
      cor_fitted_y = cor(df$fitted, df$y, use = "pairwise.complete.obs"),
      cor_ebv_y    = cor(df$ebv_total, df$y, use = "pairwise.complete.obs")
    )
  } else {
    data.frame(
      n            = nrow(df),
      n_pos        = NA_real_,
      auc_roc      = NA_real_,
      auc_pr       = NA_real_,
      cor_fitted_y = cor(df$fitted, df$y, use = "pairwise.complete.obs"),
      cor_ebv_y    = cor(df$ebv_total, df$y, use = "pairwise.complete.obs")
    )
  }
}

component_effects <- function(comp, fit, d)
{
  idx  <- d[[paste0("id_", comp)]]
  re   <- fit$summary.random[[paste0("id_", comp)]]
  rows <- which(!is.na(idx))

  # Handle empty rows safely to avoid length 1 vs 0 data.frame errors
  if (length(rows) == 0) {
    return(data.frame(id = character(0), component = character(0),
                      mean = numeric(0), sd = numeric(0)))
  }

  stopifnot("index points past the individual effects" = max(idx[rows]) <= nrow(d))
  pos  <- match(idx[rows], re$ID)
  stopifnot(!anyNA(pos))

  data.frame(id = d$ringnr[rows], component = rep(comp, length(rows)),
             mean = re$mean[pos], sd = re$sd[pos])
}
cor_or_na <- function(x, y)
  if (sum(is.finite(x) & is.finite(y)) > 2 && sd(x, na.rm = TRUE) > 0 && sd(y, na.rm = TRUE) > 0)
    cor(x, y, use = "complete.obs") else NA_real_

evaluate_fit <- function(fit, m, sp, nsamples = 500, truth = NULL)
{
  d     <- m$data
  env   <- d$first_island_type;  stopifnot(is.factor(env))
  comps <- m$comps   # "main" only for models without GxE, see spec_components()

  pred <- data.frame(model = m$name, split = sp$id, id = d$ringnr,
                     set = ifelse(d$ringnr %in% sp$test, "test", "train"),
                     group = env, y = d$y,
                     fitted = fit$summary.fitted.values$mean,
                     ebv_main = component_effects("main", fit, d)$mean)

  # One GxE column per environment (NA where a model has no such term), so that
  # all models share the same columns when rbind-ed, also when the redundant
  # model adds a term for the reference environment
  gxe_cols <- paste0("gxe_", levels(env))
  for (col in gxe_cols) pred[[col]] <- NA_real_
  for (e in setdiff(comps, "main")) {
    g <- component_effects(e, fit, d)
    if (nrow(g) > 0) {
      pred[match(g$id, d$ringnr), paste0("gxe_", e)] <- g$mean
    }
  }
  pred$ebv_total <- pred$ebv_main + rowSums(pred[gxe_cols], na.rm = TRUE)

  # True simulated effects (only when truth is supplied)
  if (!is.null(truth)) {
    tr <- truth[match(d$ringnr, truth$id), ]
    pred$true_main  <- tr$add
    pred$true_gxe   <- tr$gxe
    pred$true_total <- tr$add + tr$gxe
    # Each bird has at most one GxE-term (its own environment's)
    pred$est_gxe <- ifelse(rowSums(!is.na(pred[gxe_cols])) > 0,
                           rowSums(pred[gxe_cols], na.rm = TRUE), NA_real_)
  }

  cors <- function(p) {
    o <- p$group != levels(env)[1]
    data.frame(cor_main  = cor_or_na(p$ebv_main,  p$true_main),
               cor_total = cor_or_na(p$ebv_total, p$true_total),
               cor_gxe   = cor_or_na(p$est_gxe[o], p$true_gxe[o]))
  }

  metrics <- do.call(rbind, lapply(unique(pred$set), function(s) {
    p   <- pred[pred$set == s, ]
    row <- cbind(model = m$name, split = sp$id, set = s, set_metrics(p))
    if (!is.null(truth)) row <- cbind(row, cors(p))
    row
  }))

  va <- posterior_variances(fit, d, comps, nsamples)
  if (m$spec$method == "gam") {
    mv <- marginal_variances(fit, comps)
    if (nrow(mv) > 0) va <- rbind(va, mv)
  }
  if (nrow(va) > 0) {
    va <- cbind(model = m$name, split = sp$id, va)
  }

  list(pred = pred, metrics = metrics, variances = va)
}

summarize_draws <- function(draws, method)       # draws: quantities x samples
  data.frame(quantity = rownames(draws), method = method,
             post_mean = rowMeans(draws), post_sd = apply(draws, 1, sd),
             q025 = apply(draws, 1, quantile, 0.025),
             q50  = apply(draws, 1, quantile, 0.5),
             q975 = apply(draws, 1, quantile, 0.975), row.names = NULL)

posterior_variances <- function(fit, d, comps, nsamples = 2000)
{
  env       <- d$first_island_type
  samples   <- INLA::inla.posterior.sample(nsamples, fit)
  lat_names <- rownames(samples[[1]]$latent)

  loc <- lapply(setNames(comps, comps), function(cmp) {
    idx  <- d[[paste0("id_", cmp)]]
    rows <- which(!is.na(idx))
    if (length(rows) == 0) return(list(rows = rows, pos = integer(0)))
    pos  <- match(paste0("id_", cmp, ":", idx[rows]), lat_names)
    stopifnot(!anyNA(pos))
    list(rows = rows, pos = pos)
  })

  for (e in setdiff(comps, "main")) {
    if (!is.null(loc[[e]]) && length(loc[[e]]$rows) > 0) {
      stopifnot(identical(loc[[e]]$rows, which(env == e)))
    }
  }

  one <- function(s) {
    lat  <- s$latent[, 1]
    if (length(loc$main$pos) == 0) return(NULL)
    main <- lat[loc$main$pos]
    out  <- c(V_main = var(main, na.rm = TRUE))
    for (e in levels(env)) {
      rows <- which(env == e)
      if (length(rows) == 0) next
      tot  <- main[rows]
      if (e %in% names(loc) && length(loc[[e]]$pos) > 0) {
        g   <- lat[loc[[e]]$pos]
        if (length(g) == length(tot)) {
          tot <- tot + g
          out[paste0("V_gxe_", e)]        <- var(g, na.rm = TRUE)
          out[paste0("cor_main_gxe_", e)] <- cor_or_na(main[rows], g)
        }
      }
      out[paste0("V_total_", e)] <- var(tot, na.rm = TRUE)
      if (e %in% names(loc) && !is.na(out[paste0("V_gxe_", e)]) && !is.na(out[paste0("V_total_", e)])) {
        out[paste0("gxe_to_total_", e)] <- out[[paste0("V_gxe_", e)]] / out[[paste0("V_total_", e)]]
      }
    }
    out
  }

  draws_list <- lapply(samples, one)
  draws_list <- draws_list[!sapply(draws_list, is.null)]
  if (length(draws_list) == 0) {
    return(data.frame(quantity = character(0), method = character(0),
                      post_mean = numeric(0), post_sd = numeric(0),
                      q025 = numeric(0), q50 = numeric(0), q975 = numeric(0),
                      post_mode = numeric(0)))
  }

  draws <- do.call(cbind, draws_list)
  post_mode <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) < 5 || sd(x) == 0) return(median(x))
    d <- density(x, adjust = 1.5)
    d$x[which.max(d$y)]
  }

  res <- summarize_draws(draws, "posterior_sample")
  res$post_mode <- apply(draws, 1, post_mode)[match(res$quantity, rownames(draws))]
  res
}

# GAM only: posterior of the variance parameter sigma^2 = 1 / precision
marginal_variances <- function(fit, comps)
{
  do.call(rbind, lapply(comps, function(cmp) {
    marg <- fit$marginals.hyperpar[[paste0("Precision for id_", cmp)]]
    stopifnot("hyperparameter marginal not found" = !is.null(marg))
    tm <- INLA::inla.tmarginal(function(x) 1 / x, marg)
    z  <- INLA::inla.zmarginal(tm, silent = TRUE)
    # Same columns (and order) as posterior_variances(), so that rbind() works
    data.frame(quantity = paste0("sigma2_", cmp), method = "marginal",
               post_mean = z$mean, post_sd = z$sd, q025 = z$quant0.025,
               q50 = z$quant0.5, q975 = z$quant0.975,
               post_mode = INLA::inla.mmarginal(tm))
  }))
}
