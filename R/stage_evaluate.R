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
    out$auc_boot <- bootstrap_auc(res$pred)                     # CIs on the (pooled) test set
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
  for (v in c("ebv_main", "ebv_total")) for (f in c("y", "group"))
    plots[[paste(v, "by", f, sep = "_")]] <- plot_effect_density(pred, v, f)
  for (g in grep("^gxe_", names(pred), value = TRUE))
    if (any(!is.na(pred[[g]]))) plots[[paste0(g, "_by_y")]] <- plot_effect_density(pred, g, "y")

  saveRDS(out, file.path(state$results_dir, "evaluation.rds"))
  for (nm in names(plots))
    ggplot2::ggsave(file.path(state$results_dir, paste0(nm, ".png")), plots[[nm]],
                    width = 9, height = 6)
  print(out[intersect(c("metrics_cv", "auc_boot", "metrics"), names(out))])
  state$evaluation <- out
  state
}

plot_effect_density <- function(pred, value, fill)
{
  d <- pred[!is.na(pred[[value]]), ]
  d[[fill]] <- factor(d[[fill]])
  ggplot(d, aes(.data[[value]], fill = .data[[fill]])) +
    geom_density(alpha = 0.4) +
    facet_grid(rows = vars(model), cols = vars(set), scales = "free") +
    labs(x = value, fill = fill) + theme_minimal()
}

plot_variances <- function(va)
  ggplot(va, aes(model, post_mean, ymin = q025, ymax = q975,
                 colour = method, group = split)) +
  geom_pointrange(position = position_dodge(0.6), size = 0.3) +
  facet_wrap(vars(quantity), scales = "free_y") +
  coord_flip() + theme_minimal()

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
