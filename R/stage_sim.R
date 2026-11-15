# ======================================================
# Functions for simulation of phenotype
# ======================================================

# If config$simulate is true the natal dispersal phenotype will be overwritten
# by a simulated phenotype that can be binary or continuous and whose variance
# components are known.

stage_sim <- function(state, config)
{
  # Skip the simulation step if real natal dispersal data is to be used
  if (!config$simulate) {
    return(state)
  }

  set.seed(config$seed)

  # The only environmental variable we will keep is natal island type, as this
  # is what will be used for GxE-interactions. Adding on other sources of variation
  # could of course be of interest later
  dd <- state$dispersal_data[, c("ringnr", "first_island_type", "idx")]

  # Extract the SNP matrix, as this is needed for simulating phenotypes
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

  # Do some checks to make sure that no individuals have suddenly failed the QC requirements
  stopifnot(
    length(fam_ids) == nrow(dd),
    identical(dd$ringnr, fam_ids)
  )

  # Get the centered and scaled SNP matrix
  geno_mat <- as.matrix(plink_data$geno)
  geno_mat <- scale(geno_mat, scale = TRUE, center = TRUE)
  rownames(geno_mat) <- fam_ids

  # Find the variation parameters based on type of trait and heritability
  binary <- isTRUE(config$sim$binary)
  var_pars <- liability_pars(c(config$sim$shares$add, config$sim$shares$gxe, config$sim$shares$env),
                             resid_var = if (binary) pi^2 / 3 else config$sim$resid_var)

  env <- dd$first_island_type
  stopifnot(is.factor(env), nlevels(env) == 2)

  p <- ncol(geno_mat)
  causal_idx <- sample.int(p, floor(config$sim$prop_causal * p))
  gxe_idx    <- sample(causal_idx, floor(config$sim$prop_gxe * length(causal_idx)))

  # Pick the scenario (defaults to the original scheme)
  scenario <- config$sim$scenario %||% "model"
  sim_fun  <- match.fun(paste0("sim_", scenario))
  G <- sim_fun(geno_mat, env, var_pars, list(causal = causal_idx, gxe = gxe_idx), config)

  env_indicator <- build_env_indicator(dd, levels(env)[-1])
  effects <- assemble_effects(G, env, env_indicator, var_pars)

  if (binary) {
    prob <- make_probs(effects$total, config$sim$prevalence %||% 0.2)
    phenotype <- rbinom(length(prob$prob), 1, prob$prob)
  } else {
    phenotype <- effects$total + rnorm(nrow(dd), 0, sqrt(var_pars$var_resid))
  }

  # Realized within-environment truths (design values are only expectations)
  is_nr <- env != levels(env)[1]
  var_pars$realized <- c(V_total_ref    = var(G$g_ref[!is_nr]),
                         V_total_nonref = var(G$g_nonref[is_nr]),
                         cor_ref_nonref = cor(G$g_ref, G$g_nonref))

  state$dispersal_data <- data.frame(ringnr = dd$ringnr, first_island_type = dd$first_island_type,
                                     idx = dd$idx, y = phenotype)
  state$var_pars <- var_pars
  state$effects  <- effects
  state$sim_scenario <- scenario
  state
}

# ======================================================
# Utility function for simulations
# ======================================================

liability_pars <- function(shares, resid_var = pi^2 / 3) {
  stopifnot(all(shares >= 0), sum(shares) < 1, resid_var > 0)
  V_total <- resid_var / (1 - sum(shares))
  list(var_add = shares[1] * V_total,
       var_gxe = shares[2] * V_total,
       var_env = shares[3] * V_total,
       var_resid = resid_var)
}

draw_beta <- function(p, idx, var_total) {
  b <- numeric(p)
  b[idx] <- rnorm(length(idx), 0, sqrt(var_total / length(idx)))   # E[Var(Z b)] = var_total
  b
}

assemble_effects <- function(G, env, env_indicator, vp) {
  is_nr <- env != levels(env)[1]
  g_obs <- ifelse(is_nr, G$g_nonref, G$g_ref)
  g_env <- draw_env_effects(env_indicator, vp$var_env)$deltas
  list(g_additive = G$g_ref,                                  # model-equivalent main effect
       g_gxe      = ifelse(is_nr, G$g_nonref - G$g_ref, 0),   # model-equivalent GxE effect
       g_env      = g_env,
       total      = g_obs + g_env,
       g_counterfactual = cbind(ref = G$g_ref, nonref = G$g_nonref))
}

draw_env_effects <- function(env_ind, var_env)
{
  envs  <- colnames(env_ind)
  p_env <- colMeans(env_ind)
  p_ref <- 1 - sum(p_env)

  dir <- sample(c(-1, 1), length(envs), replace = TRUE)
  raw_eff <- setNames(dir, envs)

  pop_mean <- sum(p_env * raw_eff)
  pop_var  <- p_ref * pop_mean^2 + sum(p_env * (raw_eff - pop_mean)^2)

  scaled_eff <- raw_eff * sqrt(var_env / pop_var)
  per_bird   <- as.numeric(env_ind %*% scaled_eff)

  list(deltas = per_bird, eff = scaled_eff, var_env = var_env)
}

build_env_indicator <- function(data, envs, env_col = "first_island_type")
{
  stopifnot(env_col %in% names(data))
  ind <- sapply(envs, function(e) as.numeric(data[[env_col]] == e))
  colnames(ind) <- envs
  ind
}

make_effects <- function(snp_matrix, env_ind, additive_effects, gxe_effects, env_effects)
{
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

make_probs <- function(effects, dispersal_rate = 0.2)
{
  target <- function(mu) mean(plogis(mu + effects)) - dispersal_rate
  mu <- uniroot(target, c(-15, 15))$root
  list(eta = mu + effects, prob = plogis(mu + effects), intercept = mu)
}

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

# ------------------------------------------------------------------------------
# Simulation scenarios
# ------------------------------------------------------------------------------

# 1. The original scheme: extra independent term in the non-reference environment
sim_model <- function(Z, env, vp, idx, config) {
  p_nr   <- mean(env != levels(env)[1])
  g_main <- as.numeric(Z %*% draw_beta(ncol(Z), idx$causal, vp$var_add))
  g_dev  <- as.numeric(Z %*% draw_beta(ncol(Z), idx$gxe, vp$var_gxe / p_nr))
  list(g_ref = g_main, g_nonref = g_main + g_dev)
}

# 2. "Wrong" reference: the extra term sits on the reference environment instead,
#    so the model's main effect has to absorb it with a negative GxE term
sim_model_inverse <- function(Z, env, vp, idx, config) {
  p_ref  <- mean(env == levels(env)[1])
  g_main <- as.numeric(Z %*% draw_beta(ncol(Z), idx$causal, vp$var_add))
  g_dev  <- as.numeric(Z %*% draw_beta(ncol(Z), idx$gxe, vp$var_gxe / p_ref))
  list(g_ref = g_main + g_dev, g_nonref = g_main)
}

# 3. Equal variance: independent deviations in both environments, same variance each
#    (V_ref = V_nonref = var_add + var_gxe, genetic correlation var_add / (var_add + var_gxe))
sim_equal_variance <- function(Z, env, vp, idx, config) {
  g_main <- as.numeric(Z %*% draw_beta(ncol(Z), idx$causal, vp$var_add))
  g_dev1 <- as.numeric(Z %*% draw_beta(ncol(Z), idx$gxe, vp$var_gxe))
  g_dev2 <- as.numeric(Z %*% draw_beta(ncol(Z), idx$gxe, vp$var_gxe))
  list(g_ref = g_main + g_dev1, g_nonref = g_main + g_dev2)
}

# 4. Same genetic effects, scaled up in the non-reference environment
sim_scale_only <- function(Z, env, vp, idx, config) {
  kappa <- 2
  p_nr  <- mean(env != levels(env)[1])
  v_ref <- (vp$var_add + vp$var_gxe) / ((1 - p_nr) + p_nr * kappa^2)   # pooled variance matches config
  g_ref <- as.numeric(Z %*% draw_beta(ncol(Z), idx$causal, v_ref))
  list(g_ref = g_ref, g_nonref = kappa * g_ref)
}

# 5. Mean difference through GxE-effects
sim_mean_difference <- function(X, env, vp, idx, config) {
  is_nr  <- env != levels(env)[1]
  p_nr   <- mean(is_nr)
  d      <- 1

  g_main <- as.numeric(X %*% draw_beta(ncol(X), idx$causal, vp$var_add))     # same draws, same order
  g_dev  <- as.numeric(X %*% draw_beta(ncol(X), idx$gxe, vp$var_gxe / p_nr)) # as in sim_model

  xbar  <- colMeans(X[is_nr, idx$gxe, drop = FALSE])                 # SNP means in non-reference birds
  g_dir <- as.numeric(X[, idx$gxe, drop = FALSE] %*% xbar)           # genotype-mediated direction
  g_dev <- g_dev + d * sd(g_dev[is_nr]) / mean(g_dir[is_nr]) * g_dir # mean(g_dir[is_nr]) = sum(xbar^2) > 0

  list(g_ref = g_main, g_nonref = g_main + g_dev)
}
