# ======================================================
# Overall run evaluation, per-fit evaluation is in the
# fit stage
# ======================================================

stage_evaluate <- function(state, config)
{
  res <- state$results
  stopifnot("No results: run stage_fit with evaluate: true" = !is.null(res))
  mode <- config$mode
  out  <- list(variances = res$variances)

  if (mode == "inference") {
    out$metrics <- res$metrics                                  # in-sample only
  } else {
    out$metrics  <- res$metrics                                 # train and test, per fold in cv
    if (isTRUE(config$sim$binary)){
      out$auc_boot <- bootstrap_auc(res$pred)                     # CIs on the (pooled) test set
    }
    if (mode == "cv") {
      out$metrics_cv <- cv_metric_summary(res$metrics[res$metrics$set == "test", ])
      out$variances_cv <- res$variances %>%
        group_by(model, quantity, method) %>%
        summarise(fold_sd = sd(post_mean), across(c(post_mean, post_sd, q025, q50, q975), mean),
                  .groups = "drop")
    }
  }

  pred  <- res$pred
  plots <- list(variances = plot_variances(res$variances))

  if (isTRUE(config$simulate)) {
    # Simulation: compare estimated effects with the true simulated effects
    ref <- levels(state$dispersal_data$first_island_type)[1]
    out$effect_recovery <- effect_recovery_table(pred, ref)
    out$truth <- list(scenario = state$sim_scenario, var_pars = state$var_pars)
    plots$recovery_main  <- plot_effect_recovery(pred, "ebv_main", "true_main", "Main effect")
    plots$recovery_total <- plot_effect_recovery(pred, "ebv_total", "true_total", "Total genetic effect")
    plots$recovery_gxe   <- plot_effect_recovery(pred[pred$group != ref, ], "est_gxe", "true_gxe",
                                                 "GxE effect (non-reference birds)")
  } else {
    for (v in c("ebv_main", "ebv_total")) for (f in c("y", "group"))
      plots[[paste(v, "by", f, sep = "_")]] <- plot_effect_density(pred, v, f)
    for (g in grep("^gxe_", names(pred), value = TRUE))
      if (any(!is.na(pred[[g]]))) plots[[paste0(g, "_by_y")]] <- plot_effect_density(pred, g, "y")
  }

  saveRDS(out, file.path(state$results_dir, "evaluation.rds"))
  for (nm in names(plots))
    ggplot2::ggsave(file.path(state$results_dir, paste0(nm, ".png")), plots[[nm]],
                    width = 9, height = 6)
  if (isTRUE(config$sim$binary)){
    print(out[intersect(c("metrics_cv", "auc_boot", "metrics"), names(out))])
  } else {
    print(out[intersect(c("metrics_cv", "metrics"), names(out))])
  }
  state$evaluation <- out
  state
}

plot_effect_density <- function(pred, value, fill)
{
  d <- pred[!is.na(pred[[value]]) & !is.na(pred[[fill]]), ]

  is_continuous_numeric <- is.numeric(d[[fill]]) &&
    !(length(unique(d[[fill]])) <= 5 && all(d[[fill]] %% 1 == 0, na.rm = TRUE))

  if (is_continuous_numeric) {
    ggplot(d, aes(x = .data[[fill]], y = .data[[value]])) +
      geom_point(alpha = 0.4, size = 1) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red", alpha = 0.7) +
      geom_smooth(method = "lm", color = "blue", se = TRUE, linewidth = 0.8) +
      facet_grid(rows = vars(model), cols = vars(set), scales = "free") +
      labs(
        x = paste("True", fill),
        y = paste("Predicted", value),
        title = paste("Predicted", value, "vs True", fill),
        subtitle = "Red dashed line = Ideal 1:1 | Blue line = Fitted LM"
      ) +
      theme_minimal()
  } else {
    d[[fill]] <- factor(d[[fill]])
    ggplot(d, aes(x = .data[[value]], fill = .data[[fill]])) +
      geom_density(alpha = 0.4) +
      facet_grid(rows = vars(model), cols = vars(set), scales = "free") +
      labs(x = value, fill = fill) +
      theme_minimal()
  }
}

plot_variances <- function(va) {
  # desired_order <- c(
  #   "V_main",         "V_total_inner",
  #   "V_gxe_outer",    "V_total_outer",
  #   "V_gxe_other",    "V_total_other"
  # )
  desired_order <- c(
    "V_main",             "V_total_inner",
    "V_gxe_outer",        "V_total_outer",
    "cor_main_gxe_outer", "gxe_to_total_outer"
  )
  va <- va[va$quantity %in% desired_order, ]
  va$quantity <- factor(va$quantity, levels = desired_order)

  ggplot(va, aes(x = model, y = post_mean, ymin = q025, ymax = q975,
                 colour = method, group = split)) +
    geom_pointrange(position = position_dodge(0.6), size = 0.4) +
    facet_wrap(~ quantity, ncol = 2, scales = "free_y") +
    coord_flip() +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.y = element_text(size = 9, hjust = 1),
      strip.text = element_text(size = 9, face = "bold"),
      panel.spacing = unit(1, "lines"),
      legend.position = "bottom"
    ) +
    labs(
      x = NULL,
      y = "Posterior Mean & 95% Interval",
      colour = "Method"
    )
}

cv_metric_summary <- function(m_test)
{
  m_test %>%
    tidyr::pivot_longer(c(auc_roc, auc_pr, cor_fitted_y, cor_ebv_y), names_to = "metric") %>%
    group_by(model, metric) %>%
    summarise(k = sum(!is.na(value)), fold_mean = mean(value, na.rm = TRUE),
              fold_sd = sd(value, na.rm = TRUE), .groups = "drop") %>%
    mutate(se = fold_sd / sqrt(k),
           lo = fold_mean - qt(0.975, k - 1) * se,
           hi = fold_mean + qt(0.975, k - 1) * se)
}

bootstrap_auc <- function(pred, B = 1000, seed = 1)
{
  test <- pred[pred$set == "test", c("id", "model", "y", "fitted")]
  wide <- tidyr::pivot_wider(test, id_cols = c(id, y), names_from = model, values_from = fitted)
  models <- setdiff(names(wide), c("id", "y"))
  set.seed(seed)
  boot <- t(replicate(B, {
    i <- sample(nrow(wide), replace = TRUE)
    vapply(models, function(m) auc_roc(wide$y[i], wide[[m]][i]), numeric(1))
  }))
  q <- function(x) unname(quantile(x, c(0.025, 0.975), na.rm = TRUE))

  single <- do.call(rbind, lapply(models, function(m)
    data.frame(model = m, auc = auc_roc(wide$y, wide[[m]]),
               lo = q(boot[, m])[1], hi = q(boot[, m])[2])))
  pairs <- combn(models, 2, simplify = FALSE)
  diffs <- do.call(rbind, lapply(pairs, function(p)
    data.frame(a = p[1], b = p[2], diff = auc_roc(wide$y, wide[[p[1]]]) - auc_roc(wide$y, wide[[p[2]]]),
               lo = q(boot[, p[1]] - boot[, p[2]])[1], hi = q(boot[, p[1]] - boot[, p[2]])[2])))
  list(single = single, paired_diff = diffs)
}

plot_effect_recovery <- function(d, est, truth, title)
{
  d <- d[!is.na(d[[est]]) & !is.na(d[[truth]]), ]
  ggplot(d, aes(x = .data[[truth]], y = .data[[est]], colour = group)) +
    geom_point(alpha = 0.25, size = 0.6) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "black") +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.8) +
    facet_grid(rows = vars(model), cols = vars(set)) +        # shared axes, so shrinkage is visible
    labs(x = paste("True", tolower(title)), y = paste("Estimated", tolower(title)),
         colour = "Natal island type",
         title = title, subtitle = "Dashed = 1:1 line | Coloured lines = linear fit per island type") +
    theme_minimal()
}

effect_recovery_table <- function(pred, ref)
{
  targets <- data.frame(target = c("main", "total", "gxe"),
                        est    = c("ebv_main", "ebv_total", "est_gxe"),
                        truth  = c("true_main", "true_total", "true_gxe"))
  rows <- lapply(seq_len(nrow(targets)), function(i) {
    d <- pred
    d$est_v <- d[[targets$est[i]]];  d$tru_v <- d[[targets$truth[i]]]
    d <- d[!is.na(d$est_v) & !is.na(d$tru_v), ]
    if (targets$target[i] == "gxe") d <- d[d$group != ref, ]   # GxE only exists outside the reference
    d %>%
      group_by(model, set, group) %>%
      summarise(n = n(), cor = cor(est_v, tru_v),
                slope = cov(est_v, tru_v) / var(tru_v),        # < 1: shrinkage toward zero
                bias  = mean(est_v - tru_v),                   # mean offset, e.g. a leaked mean shift
                rmse  = sqrt(mean((est_v - tru_v)^2)), .groups = "drop") %>%
      mutate(target = targets$target[i], .before = 1)
  })
  do.call(rbind, rows)
}
