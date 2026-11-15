library(ggplot2)

variance_density <- function(fit, term, tot_PCvar, prior_param = NULL, n = 500) {
  m  <- fit$marginals.hyperpar[[paste("Precision for", term)]]
  mv <- INLA::inla.tmarginal(function(tau) tot_PCvar / tau, m)
  rng <- range(mv[, "x"])
  if (!is.null(prior_param))
    rng <- range(rng, tot_PCvar / qgamma(c(0.99, 0.01), prior_param[1], prior_param[2]))
  v   <- seq(rng[1], rng[2], length.out = n)
  out <- data.frame(v = v, density = INLA::inla.dmarginal(v, mv), what = "posterior")
  if (!is.null(prior_param))
    out <- rbind(out, data.frame(v = v, what = "prior",
                                 density = dgamma(tot_PCvar / v, prior_param[1], prior_param[2]) * tot_PCvar / v^2))
  out$term <- term
  out
}

plot_variance_posteriors <- function(fit, tot_PCvar, prior_param = NULL, truth = NULL) {
  # tot_PCvar, prior_param, truth: named lists, e.g. names "id_main", "id_outer", "id_other"
  d <- do.call(rbind, lapply(names(tot_PCvar), function(t)
    variance_density(fit, t, tot_PCvar[[t]], prior_param[[t]])))
  g <- ggplot(d, aes(v, density, colour = what)) +
    geom_line() +
    facet_wrap(~ term, ncol = 1, scales = "free") +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom") +
    labs(x = "Variance", y = "Density", colour = NULL)
  if (!is.null(truth))
    g <- g + geom_vline(data = data.frame(term = names(truth), t = unlist(truth)),
                        aes(xintercept = t), linetype = "dashed", inherit.aes = FALSE)
  g
}

# Example
plot_variance_posteriors(
  state$fits$bpcrr_linear$test,
  tot_PCvar   = list(id_main = state$tot_PCvar),
  prior_param = list(id_main  = state$fits$bpcrr_linear$test$all.hyper$random[[1]]$hyper$theta$param),
  truth = list(id_main = state$var_pars$var_add)
)

plot_variance_posteriors(
  state$fits$bpcrr_linear_interact$test,
  tot_PCvar   = list(id_main = state$tot_PCvar, id_outer = state$tot_PCvar),
  prior_param = list(id_main  = state$fits$bpcrr_linear_interact$test$all.hyper$random[[1]]$hyper$theta$param,
                     id_outer  = state$fits$bpcrr_linear_interact$test$all.hyper$random[[2]]$hyper$theta$param),
  truth = list(id_main = state$var_pars$var_add, id_outer = state$var_pars$var_gxe * (length(state$dispersal_data$idx) / sum(state$dispersal_data$first_island_type != "inner")))
)

m  <- state$fits$bpcrr_linear_interact$test$marginals.hyperpar[["Precision for id_main"]]
mV <- INLA::inla.tmarginal(function(tau) tot_PCvar / tau, m)
hp <- state$fits$bpcrr_linear_interact$test$summary.hyperpar["Precision for id_main", c("mean", "sd")]
2 * (hp$mean / hp$sd)^2

m  <- state$fits$bpcrr_linear_interact$test$marginals.hyperpar[["Precision for id_outer"]]
mV <- INLA::inla.tmarginal(function(tau) tot_PCvar / tau, m)
hp <- state$fits$bpcrr_linear_interact$test$summary.hyperpar["Precision for id_outer", c("mean", "sd")]
2 * (hp$mean / hp$sd)^2

m  <- state$fits$gam_linear_interact$test$marginals.hyperpar[["Precision for id_main"]]
mV <- INLA::inla.tmarginal(function(tau) tot_PCvar / tau, m)
hp <- state$fits$gam_linear_interact$test$summary.hyperpar["Precision for id_main", c("mean", "sd")]
2 * (hp$mean / hp$sd)^2

m  <- state$fits$gam_linear_interact$test$marginals.hyperpar[["Precision for id_outer"]]
mV <- INLA::inla.tmarginal(function(tau) tot_PCvar / tau, m)
hp <- state$fits$gam_linear_interact$test$summary.hyperpar["Precision for id_outer", c("mean", "sd")]
2 * (hp$mean / hp$sd)^2
