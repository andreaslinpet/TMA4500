# ======================================================
# Functions for fitting the models in parallel
# ======================================================

# A lot of the code in this file becomes a bit more messy,
# this is to allow for models fitting in parallel.
# The stage_fit function at the bottom creates models
# via the build_model function

model_data <- function(spec, state)
{
  cbind(state$dispersal_data, state[[paste0(spec$method, "_data")]]$index)
}

build_model <- function(spec, state, config)
{
  if (spec$method == "gam") {
    md <- state$gam_data
  } else {
    md <- state$bpcrr_data
  }
  priors <- state$priors[[spec$name]]
  data <- model_data(spec, state)
  terms  <- genetic_terms(spec, data, md, priors)

  extra <- character(0)
  if (isFALSE(config$simulate)) {
    assign("hyper_hatch", priors$hatch, envir = terms$env)
    extra <- 'f(hatch_year, model = "iid", hyper = hyper_hatch)'
  }

  formula <- reformulate(c(state$effects_vec, terms$terms, extra), response = "y_na")
  environment(formula) <- terms$env

  list(name = spec$name,
       spec = spec,
       comps = md$components,
       formula = formula,
       data = data,
       args = inla_args(spec, priors, config))
}

genetic_terms <- function(spec, data, md, priors)
{
  comps <- if (isTRUE(spec$interact)) md$components else "main"
  env   <- new.env(parent = globalenv())

  # GxE components use their own prior; fall back to a shared "gxe" entry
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
             list(prec = list(initial = log(tot_PCvar / V), fixed = TRUE)), envir = env)
      terms[comp] <- sprintf('f(%s, model = "z", Z = Z, hyper = hyper_%s)', idx, comp)

      # sprintf('f(%s, model = "z", Z = Z, hyper = list(prec = list(initial=log(0.5), prior = "pc.prec", param = c(1, 0.05), fixed = FALSE)))', idx)
      # sprintf('f(%s, model = "z", Z = Z, hyper = list(prec = list(prior = "loggamma", param = c(1, 5e-5), fixed = FALSE)))', idx)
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
  #do.call(INLA::inla, c(list(formula = model$formula, data = data), model$args))
  fit <- do.call(INLA::inla, c(list(formula = model$formula, data = data), model$args))
  fit <- INLA::inla.rerun(fit, plain = TRUE)
  return(fit)
}

fit_model <- function(m, splits, threads, evaluate)
{
  INLA::inla.setOption(num.threads = sprintf("%d:1", as.integer(threads)))
  t0  <- Sys.time()
  out <- tryCatch(
    lapply(splits, function(sp) {
      fit <- fit_inla(m, sp$test)
      if (evaluate) evaluate_fit(fit, m, sp) else fit     # the fit is dropped when evaluating
    }),
    error = function(e) conditionMessage(e))
  list(out = out, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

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
    saveRDS(out, file.path(state$results_dir, "fits.rds"))
  }
  state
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
  data.frame(n = nrow(df), n_pos = sum(df$y == 1),
             auc_roc = auc_roc(df$y, df$fitted), auc_pr = auc_pr(df$y, df$fitted),
             cor_fitted_y = cor(df$fitted, df$y), cor_ebv_y = cor(df$ebv_total, df$y))
}

component_effects <- function(comp, fit, d)
{
  idx  <- d[[paste0("id_", comp)]]
  re   <- fit$summary.random[[paste0("id_", comp)]]
  rows <- which(!is.na(idx))
  # BPCRR: re = nrow(d) individual effects first, then one row per PC.
  # Indices must stay within the first nrow(d) rows, so PC rows are never used.
  stopifnot("index points past the individual effects" = max(idx[rows]) <= nrow(d))
  pos  <- match(idx[rows], re$ID)
  stopifnot(!anyNA(pos))
  data.frame(id = d$ringnr[rows], component = comp,
             mean = re$mean[pos], sd = re$sd[pos])
}

evaluate_fit <- function(fit, m, sp, nsamples = 500)
{
  d     <- m$data
  env   <- d$first_island_type;  stopifnot(is.factor(env))
  comps <- if (m$spec$interact) m$comps else "main"
  nonref <- levels(env)[-1]

  pred <- data.frame(model = m$name, split = sp$id, id = d$ringnr,
                     set = ifelse(d$ringnr %in% sp$test, "test", "train"),
                     group = env, y = d$y,
                     fitted = fit$summary.fitted.values$mean,
                     ebv_main = component_effects("main", fit, d)$mean)
  for (e in nonref) pred[[paste0("gxe_", e)]] <- NA_real_
  for (e in setdiff(comps, "main")) {
    g <- component_effects(e, fit, d)
    pred[match(g$id, d$ringnr), paste0("gxe_", e)] <- g$mean
  }
  pred$ebv_total <- pred$ebv_main +
    rowSums(pred[paste0("gxe_", nonref)], na.rm = TRUE)

  metrics <- do.call(rbind, lapply(unique(pred$set), function(s)
    cbind(model = m$name, split = sp$id, set = s, set_metrics(pred[pred$set == s, ]))))

  va <- posterior_variances(fit, d, comps, nsamples)
  if (m$spec$method == "gam") va <- rbind(va, marginal_variances(fit, comps))
  va <- cbind(model = m$name, split = sp$id, va)

  list(pred = pred, metrics = metrics, variances = va)
}

summarize_draws <- function(draws, method)       # draws: quantities x samples
  data.frame(quantity = rownames(draws), method = method,
             post_mean = rowMeans(draws), post_sd = apply(draws, 1, sd),
             q025 = apply(draws, 1, quantile, 0.025),
             q50  = apply(draws, 1, quantile, 0.5),
             q975 = apply(draws, 1, quantile, 0.975), row.names = NULL)

posterior_variances <- function(fit, d, comps, nsamples = 500)
{
  env       <- d$first_island_type
  samples   <- INLA::inla.posterior.sample(nsamples, fit)   # needs control.compute config = TRUE
  lat_names <- rownames(samples[[1]]$latent)

  # latent-vector positions of each component's effects, for the birds that have it
  loc <- lapply(setNames(comps, comps), function(cmp) {
    idx  <- d[[paste0("id_", cmp)]]
    rows <- which(!is.na(idx))
    pos  <- match(paste0("id_", cmp, ":", idx[rows]), lat_names)
    stopifnot(!anyNA(pos))
    list(rows = rows, pos = pos)
  })
  for (e in setdiff(comps, "main")) stopifnot(identical(loc[[e]]$rows, which(env == e)))

  one <- function(s) {
    lat  <- s$latent[, 1]
    main <- lat[loc$main$pos]                       # one value per bird, data order
    out  <- c(V_main = var(main))
    for (e in levels(env)) {
      rows <- which(env == e)
      tot  <- main[rows]
      if (e %in% names(loc)) {                      # environment with its own GxE component
        g   <- lat[loc[[e]]$pos]
        tot <- tot + g
        out[paste0("V_gxe_", e)]        <- var(g)
        out[paste0("cor_main_gxe_", e)] <- cor(main[rows], g)
      }
      out[paste0("V_total_", e)] <- var(tot)
      if (e %in% names(loc))
        out[paste0("gxe_to_total_", e)] <- out[[paste0("V_gxe_", e)]] / out[[paste0("V_total_", e)]]
    }
    out
  }
  summarize_draws(sapply(samples, one), "posterior_sample")
}

# GAM only: posterior of the variance parameter sigma^2 = 1 / precision
marginal_variances <- function(fit, comps)
{
  do.call(rbind, lapply(comps, function(cmp) {
    marg <- fit$marginals.hyperpar[[paste0("Precision for id_", cmp)]]
    stopifnot("hyperparameter marginal not found" = !is.null(marg))
    z <- INLA::inla.zmarginal(INLA::inla.tmarginal(function(x) 1 / x, marg), silent = TRUE)
    data.frame(quantity = paste0("sigma2_", cmp), method = "marginal",
               post_mean = z$mean, post_sd = z$sd, q025 = z$quant0.025,
               q50 = z$quant0.5, q975 = z$quant0.975)
  }))
}
