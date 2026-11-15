library(ggplot2)

linear <- TRUE
p_nonref <- (1123 + 939) / 4592

load_run <- function(dir) {
  md <- readRDS(file.path(dir, "metadata.rds"))$config
  ev <- readRDS(file.path(dir, "evaluation.rds"))
  s  <- md$sim$shares
  V  <- md$sim$resid_var / (1 - s$add - s$gxe - s$env)
  cbind(run = sub("_seed.*", "", basename(dir)), seed = md$seed,
        add_share = s$add, gxe_share = s$gxe, V_main_theory = s$add * V,
        V_gxe_pooled_theory = s$gxe * V, ev$variances)
}

add_truth <- function(v, add, gxe, resid = 1) {
  V <- resid / (1 - add - gxe)                      # env share = 0 in all runs
  v <- v[v$method == "posterior_sample" &
           v$quantity %in% c("V_main", "V_gxe_outer", "V_gxe_other"), ]
  v$truth <- ifelse(v$quantity != "V_main", gxe * V / p_nonref,
                    ifelse(grepl("interact", v$model), add * V, (add + gxe) * V))
  v
}

if (linear) {
  runs <- do.call(rbind, lapply(list.dirs("linear_results", recursive = FALSE), load_run))
} else {
  runs <- do.call(rbind, lapply(list.dirs("binary_results", recursive = FALSE), load_run))
}

runs <- do.call(rbind, lapply(list.dirs("real_data_results", recursive = FALSE), load_run))

d <- do.call(rbind, lapply(split(runs, list(runs$run, runs$seed), drop = TRUE),
                           function(r) add_truth(r, r$add_share[1], r$gxe_share[1], ifelse(linear, 1, pi^2 / 3))))
d$h2 <- 1
d$h2   <- d$add_share + d$gxe_share
d$scen <- sprintf("add %.2f / gxe %.2f", d$add_share, d$gxe_share)

plot_var <- function(d, target_h2, include_linear = TRUE, prior = NULL) {
  dd <- d[abs(d$h2 - target_h2) < 1e-6, ]
  if (!include_linear) dd <- dd[grepl("interact", dd$model), ]
  stopifnot("No rows for this h2" = nrow(dd) > 0)

  dd$method <- ifelse(grepl("^bpcrr", dd$model), "BPCRR", "GAM")
  dd$lab <- if (include_linear)
    paste0(dd$method, ifelse(grepl("interact", dd$model), " + GxE", "")) else dd$method
  dd$lab <- factor(dd$lab, levels = intersect(
    c("BPCRR", "BPCRR + GxE", "GAM", "GAM + GxE"), dd$lab))

  g <- ggplot(dd, aes(lab, post_mean, colour = factor(seed)))
  if (!is.null(prior)) {
    pr <- merge(unique(dd[, c("lab", "method", "quantity", "scen")]), prior)
    g <- g +
      geom_linerange(data = pr, aes(x = lab, ymin = prior_lo, ymax = prior_hi),
                     inherit.aes = FALSE, linewidth = 8, colour = "grey85") +
      geom_errorbar(data = pr, aes(x = lab, ymin = prior_mean, ymax = prior_mean),
                    inherit.aes = FALSE, width = 0.7, colour = "grey40", linetype = "dashed")
  }
  g +
    geom_pointrange(aes(ymin = q025, ymax = q975),
                    position = position_dodge(0.6), size = 0.3) +
    geom_errorbar(aes(x = lab, ymin = truth, ymax = truth), width = 0.7,
                  linewidth = 0.8, colour = "black", inherit.aes = FALSE) +
    facet_grid(quantity ~ scen, scales = "free_y") +
    labs(x = NULL, colour = "Seed",
         y = "Posterior mean (95% interval); black = truth, grey = prior") +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
}

pc_interval <- function(upper, alpha = 0.05) {
  lam <- -log(alpha) / sqrt(upper)             # sd ~ Exp(lam)
  q <- function(p) (-log(1 - p) / lam)^2       # variance quantile
  c(lo = q(0.025), mid = q(0.5), hi = q(0.975))
}

prior_df <- function(var_y, p_nr, h = 0.2, hg = 0.1, mult = 1, fold = 4,
                     bpcrr_type = "gamma", pooled_main = TRUE) {
  V <- c(main_lin = var_y * (h + if (pooled_main) hg else 0),
         main_int = var_y * h,
         gxe      = var_y * hg / p_nr)
  spec <- data.frame(v = c("main_lin", "main_int", "gxe", "gxe"),
                     quantity = c("V_main", "V_main", "V_gxe_outer", "V_gxe_other"),
                     interact = c(FALSE, TRUE, TRUE, TRUE))
  rows <- list()
  for (m in c("BPCRR", "GAM")) for (i in seq_len(nrow(spec))) {
    is_gamma <- m == "BPCRR" && bpcrr_type == "gamma"
    v  <- V[[spec$v[i]]]
    iv <- if (is_gamma) c(lo = v / fold, mid = v, hi = v * fold) else pc_interval(v * mult)
    rows[[length(rows) + 1]] <- data.frame(
      method = m, quantity = spec$quantity[i], interact = spec$interact[i],
      prior_type = if (is_gamma) "gamma" else "PC",
      prior_lo = iv[["lo"]], prior_mean = iv[["mid"]], prior_hi = iv[["hi"]])
  }
  do.call(rbind, rows)
}

# One block per scenario (var_y = resid_var / (1 - shares), with resid_var = 1)
sc   <- unique(d[, c("scen", "add_share", "gxe_share")])
prior <- do.call(rbind, lapply(seq_len(nrow(sc)), function(i)
  cbind(scen = sc$scen[i],
        prior_df(var_y = (pi^2/3) / (0.7), p_nr = p_nonref))))

load_metrics <- function(dir) {
  md <- readRDS(file.path(dir, "metadata.rds"))$config
  m  <- readRDS(file.path(dir, "evaluation.rds"))$metrics

  # Ensure m is a data frame and remove AUC if present
  m <- as.data.frame(m)
  if ("AUC" %in% names(m)) {
    m$AUC <- NULL
  }

  data.frame(
    run = sub("_seed.*", "", basename(dir)),
    seed = md$seed,
    add_share = md$sim$shares$add,
    gxe_share = md$sim$shares$gxe,
    m,
    stringsAsFactors = FALSE
  )
}

if (linear) {
  perf <- do.call(rbind, lapply(list.dirs("linear_results", recursive = FALSE), load_metrics))
} else {
  perf <- do.call(rbind, lapply(list.dirs("binary_results", recursive = FALSE), load_metrics))
}
perf <- do.call(rbind, lapply(list.dirs("real_data_results", recursive = FALSE), load_metrics))

perf$h2 <- 1

plot_perf <- function(perf, metric = "cor_fitted_y", set = "test", facet_by = NULL) {
  d <- perf[perf$set == set, ]
  d$value <- d[[metric]]
  d <- d[!is.na(d$value), ]

  d$method <- ifelse(grepl("^bpcrr", d$model), "BPCRR", "GAM")
  d$lab    <- paste0(d$method, ifelse(grepl("interact", d$model), " + GxE", ""))

  p <- ggplot(d, aes(x = lab, y = value)) +
    geom_point(aes(colour = factor(seed)), position = position_dodge(0.4), size = 2) +
    stat_summary(fun = mean, geom = "point", shape = 95, size = 8, color = "black") +
    labs(x = NULL, y = paste(metric, "-", set), colour = "Seed") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  if (!is.null(facet_by)) {
    p <- p + facet_wrap(as.formula(paste("~", facet_by)))
  }

  return(p)
}

plot_perf_sim <- function(perf, h2_level, metric = "cor_fitted_y", set = "test", facet_by = NULL) {
  # Filter by set and the specific h2 level
  d <- perf[perf$set == set & abs(perf$h2 - h2_level) < 1e-6, ]

  if (nrow(d) == 0) {
    stop(paste("No data found for set =", set, "and h2_level =", h2_level))
  }

  d$value <- d[[metric]]
  d <- d[!is.na(d$value), ]

  d$method <- ifelse(grepl("^bpcrr", d$model), "BPCRR", "GAM")
  d$lab    <- paste0(d$method, ifelse(grepl("interact", d$model), " + GxE", ""))

  # Create a descriptive label for the different share splits
  d$share_lab <- paste0("Add share: ", d$add_share, " | GxE share: ", d$gxe_share)

  p <- ggplot(d, aes(x = lab, y = value)) +
    geom_point(aes(colour = factor(seed)), position = position_dodge(0.4), size = 2) +
    stat_summary(fun = mean, geom = "point", shape = 95, size = 8, color = "black") +
    labs(
      x = NULL,
      y = paste(metric, "-", set),
      colour = "Seed",
      title = paste0("Performance for h2 = ", h2_level)
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1),
      legend.position = "bottom"
    )

  # Handle faceting: prioritize user-defined facet_by, otherwise facet by share combinations
  if (!is.null(facet_by)) {
    p <- p + facet_wrap(as.formula(paste("~", facet_by)))
  } else {
    p <- p + facet_wrap(~ share_lab)
  }

  return(p)
}

# Gain from adding GxE terms: interaction minus non-interaction, per seed, all runs
plot_perf_diff <- function(perf, metric = "cor_total", set = "test") {
  d <- perf[perf$set == set, ]
  d$value  <- d[[metric]]
  d$method <- ifelse(grepl("^bpcrr", d$model), "BPCRR", "GAM")
  d$type   <- ifelse(grepl("interact", d$model), "int", "lin")
  w <- tidyr::pivot_wider(d[, c("seed", "run", "h2", "gxe_share", "method", "type", "value")],
                          names_from = type, values_from = value)
  w$diff   <- w$int - w$lin
  w$gshare <- round(w$gxe_share / w$h2, 2)       # GxE share of genetic variance (pooled)
  ggplot(w, aes(factor(gshare), diff)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_point(aes(colour = factor(seed)), position = position_dodge(0.3), size = 2) +
    stat_summary(fun = mean, geom = "point", shape = 95, size = 8) +
    facet_grid(method ~ h2, labeller = label_both) +
    labs(x = "GxE share of genetic variance", colour = "Seed",
         y = paste("Gain in", metric, "from GxE terms"))
}
plot_perf(perf, metric = "cor_ebv_y")
