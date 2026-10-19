make_snp_bed <- function(analysis_inds,
                         bfile,
                         frq_file,
                         mem,
                         qc_filt,
                         response,
                         geno_set,
                         config)
{

  dir <- paste0("../data_gpwild/snp_", response, "_", geno_set)
  dir.create(dir, showWarnings = FALSE)

  fam <- fread(file = paste0(bfile, ".fam"), header = FALSE)
  write.table(fam[fam$V1 %in% analysis_inds, ],
              file = paste0(dir, "/keep.txt"),
              quote = FALSE, row.names = FALSE, col.names = FALSE)

  exit_code <- system2(get_plink_path(config),
                       paste0("--bfile ", bfile, " ",
                              "--maf ", qc_filt$maf, " ",
                              "--keep ", dir, "/keep.txt ",
                              "--geno ", qc_filt$genorate_snp, " ",
                              "--mind ", qc_filt$genorate_ind, " ",
                              "--fill-missing-a2 ",
                              "--chr-set 32 ",
                              "--memory ", mem, " ",
                              "--read-freq ", frq_file, " ",
                              "--make-bed ",
                              "--threads ", config$threads, " ",
                              "--out ", dir, "/snps"))

  if (exit_code != 0) stop("Error in plink")

  paste0(dir, "/snps")
}

stage_sim <- function(state, config)
{
  if (!config$simulate) {
    return(state)
  }

  dd <- state$dispersal_data[, c(1, 10)]

  snp_bfile <- make_snp_bed(unique(dd$ringnr),
                            bfile = gsub(".{4}$", "", state$geno_files[2]),
                            frq_file = state$geno_files[5],
                            mem = 8000,
                            qc_filt = state$qc_filters,
                            response = "dispersal",
                            geno_set = "Helgeland",
                            config = config)

  plink_data <- hibayes::read_plink(snp_bfile, impute = TRUE)

  fam_ids <- plink_data$fam[[1]]

  dd <- dd %>%
    filter(ringnr %in% fam_ids) %>%
    slice(match(fam_ids, ringnr))

  keep_idx <- plink_data$fam[[1]] %in% dd$ringnr
  geno_mat <- plink_data$geno[keep_idx, ]
  fam_sub  <- plink_data$fam[keep_idx, ]

  rownames(geno_mat) <- fam_sub[[1]]
  geno_mat <- scale(geno_mat, scale = TRUE, center = TRUE)

  var_pars <- liability_pars(c(config$sim$shares$add, config$sim$shares$gxe, config$sim$shares$env))

  dd$idx <- match(dd$ringnr, unique(dd$ringnr))

  causal_idx <- sample(dd$idx, floor(config$sim$prop_causal * nrow(dd)))
  gxe_idx <- sample(causal_idx, floor(config$sim$prop_gxe * length(causal_idx)))
  env_indicator <- build_env_indicator(dd, c("outer", "other"))

  add_effects <- draw_additive_effects(geno_mat, causal_idx, var_pars$var_add)
  gxe_effects <- draw_gxe_effects(geno_mat, gxe_idx, var_pars$var_gxe, env_indicator)
  env_effects <- draw_env_effects(env_indicator, var_pars$var_env)

  effects <- make_effects(geno_mat, env_indicator, add_effects, gxe_effects, env_effects)
  prob <- make_probs(effects$total)

  phenotype <- rbinom(n = length(prob$prob), size = 1, prob = prob$prob)

  dd <- data.frame(dd$ringnr, dd$first_island_type, dd$idx, phenotype)
  colnames(dd) <- c("ringnr", "first_island_type", "idx", "y")

  state$dispersal_data <- dd
  state$var_pars <- var_pars
  state
}

# ======================================================
# Utility function for simulations
# ======================================================


default_sim_pars <- function() {
  list(
    # architecture
    prop_causal = 0.10,   # share of SNPs with non-zero additive effect
    prop_gxe    = 0.50,   # share of *causal* SNPs that also carry a GxE effect
    rho_gxe     = 0,      # correlation of GxE effects across island types
    # variance components, latent (logit) scale
    var_add     = 1.0,
    var_gxe     = 0.5,
    var_env     = 0.5,
    # environment definition (island types not listed = reference, effect 0)
    gxe_envs    = c("other", "outer"),
    # phenotype
    prevalence  = 0.20,   # realized mean(y)
    # FALSE: variances hold in expectation (realistic, fluctuate ~1%)
    # TRUE:  one explicit calibration so realized variance == target
    exact_var   = FALSE
  )
}

merge_pars <- function(over = list(), base = default_sim_pars()) {
  stopifnot(all(names(over) %in% names(base)))
  modifyList(base, over)
}

## Optional: specify shares of *liability* variance instead -----------
liability_pars <- function(shares) {   # c(add, gxe, env); residual = rest
  stopifnot(sum(shares) < 1)
  V_total <- (pi^2 / 3) / (1 - sum(shares))
  list(var_add = shares[1] * V_total,
       var_gxe = shares[2] * V_total,
       var_env = shares[3] * V_total)
}

## ---- explicit variance tools (no hidden centering) ------------------
set_var <- function(x, target_var) {
  v <- var(x)
  stopifnot(is.finite(v), v > 0)
  x * sqrt(target_var / v)
}

## ---- effect draws ---------------------------------------------------
draw_additive_effects <- function(geno_std, causal_idx, var_add) {
  # E[Var(X beta)] = sigma^2 * n_causal (trace identity) -> sigma from target
  sigma <- sqrt(var_add / length(causal_idx))
  beta <- numeric(ncol(geno_std))
  beta[causal_idx] <- rnorm(length(causal_idx), 0, sigma)
  list(beta = beta, sigma = sigma)
}

draw_gxe_effects <- function(geno_std, gxe_idx, var_gxe, env_ind, rho_gxe = 0) {
  n_gxe <- length(gxe_idx)
  p_gxe <- mean(rowSums(env_ind) > 0)        # share of birds in a GxE env
  sigma <- sqrt(var_gxe / (n_gxe * p_gxe))   # mixture variance hits target
  shared <- rnorm(n_gxe)                     # consumed even if rho = 0
  w_shared <- sign(rho_gxe) * sqrt(abs(rho_gxe))
  w_indep  <- sqrt(1 - abs(rho_gxe))
  deltas <- lapply(colnames(env_ind), function(env) {
    d <- numeric(ncol(geno_std))
    d[gxe_idx] <- sigma * (w_shared * shared +
                             w_indep * rnorm(n_gxe))
    d
  })
  names(deltas) <- colnames(env_ind)
  list(deltas = deltas, sigma = sigma)
}

draw_env_effects <- function(env_ind, var_env) {
  envs  <- colnames(env_ind)
  p_env <- colMeans(env_ind)          # P(bird in this specific env)
  p_ref <- 1 - sum(p_env)

  dir <- sample(c(-1, 1), length(envs), replace = TRUE)
  raw_eff <- setNames(dir, envs)

  pop_mean <- sum(p_env * raw_eff)                          # reference contributes 0
  pop_var  <- p_ref * pop_mean^2 + sum(p_env * (raw_eff - pop_mean)^2)

  scaled_eff <- raw_eff * sqrt(var_env / pop_var)
  per_bird   <- as.numeric(env_ind %*% scaled_eff)          # 0 for reference birds

  list(deltas = per_bird, eff = scaled_eff, var_env = var_env)
}

build_env_indicator <- function(data, envs, env_col = "first_island_type") {
  stopifnot(env_col %in% names(data))
  ind <- sapply(envs, function(e) as.numeric(data[[env_col]] == e))
  colnames(ind) <- envs
  ind
}

make_effects <- function(snp_matrix, env_ind, additive_effects, gxe_effects, env_effects) {
  g_additive <- as.numeric(snp_matrix %*% additive_effects$beta)

  g_gxe_by_env <- sapply(colnames(env_ind), function(env) {
    (as.numeric(snp_matrix %*% gxe_effects$deltas[[env]])) * env_ind[, env]
  })
  g_gxe <- rowSums(g_gxe_by_env)

  list(
    g_additive = g_additive,
    g_gxe      = g_gxe,
    g_env      = env_effects$deltas,      # already per-bird from the fix above
    total      = g_additive + g_gxe + env_effects$deltas
  )
}

make_probs <- function(effects, dispersal_rate = 0.2) {
  target <- function(mu) mean(plogis(mu + effects)) - dispersal_rate
  mu <- uniroot(target, c(-15, 15))$root
  list(eta = mu + effects, prob = plogis(mu + effects), intercept = mu)
}
