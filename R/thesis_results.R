# =====================================================================
# make_results.R  --  Thesis figures and summary tables
# =====================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(latex2exp)
})

# ---------------------------------------------------------------------
# 0. CONFIGURATION & EXPECTED FOLDER STRUCTURE
# ---------------------------------------------------------------------
# Expected directory layout under RES_ROOT:
#   <RES_ROOT>/
#     linear_results/          <run>_seed<N>/{metadata.rds, results.rds|evaluation.rds}
#     binary_results/          <run>_seed<N>/{metadata.rds, results.rds|evaluation.rds}
#     sim_scenarios/
#       <scen>_results/        <run>_seed<N>/{metadata.rds, results.rds|evaluation.rds}
#       red_<scen>_results/    <run>_seed<N>/{metadata.rds, results.rds|evaluation.rds}
#     real_data_results/
#       real[_inverse|_red]_(inference|traintest)[_seed<N>]/results.rds [metadata.rds]

RES_ROOT          <- "../OneDrive - NTNU/NTNUniPd/H2026/TMA4500/Results"
FIG_DIR           <- "Images"
TAB_DIR           <- "Tables"
TEXTWIDTH_IN      <- 6.3
METRIC_S1         <- "cor_total"
MIN_SEEDS_FOR_BOX <- 5
MIN_HALF_GAIN     <- 0.05
P_NONREF_FALLBACK <- (1123 + 939) / 4592
CENTRE            <- "q50"

# Real-data specific options
ISLANDS_BY        <- c("All", "inner", "outer")
PRED_COLS         <- list(y = "y", fitted = "fitted")  # NULL = autodetect
REMAP_INVERSE_GXE <- TRUE

dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---------------------------------------------------------------------
# 1. LABELS, PALETTES & AXIS / LEGEND TEXT (EDIT HERE)
# ---------------------------------------------------------------------
SCEN_LAB <- c(
  model          = "Scenario 1",
  equal_variance = "Scenario 2",
  inverse_model  = "Scenario 3"
)

MODEL_NAME <- c(
  "BPCRR|No GxE"    = "BPCRR-0",
  "BPCRR|Reference" = "BPCRR-ref",
  "BPCRR|Redundant" = "BPCRR-red",
  "GAM|No GxE"      = "GAM-0",
  "GAM|Reference"   = "GAM-ref",
  "GAM|Redundant"   = "GAM-red"
)

REAL_MODEL_NAME <- c(
  "GAM|No GxE"         = "GAM-0",
  "GAM|Reference"      = "GAM-ref (out)",
  "GAM|Reference (in)" = "GAM-ref (in)",
  "GAM|Redundant"      = "GAM-red"
)

S1_MODELS   <- unname(MODEL_NAME[c("BPCRR|No GxE", "BPCRR|Reference", "GAM|No GxE", "GAM|Reference")])
REAL_LEVELS <- unname(REAL_MODEL_NAME)

QLAB_FULL <- c(
  V_total_inner      = "Total genetic variance, inner island",
  V_total_outer      = "Total genetic variance, outer island",
  V_main             = "Main effect",
  V_gxe_outer        = "Outer GxE effect",
  V_gxe_inner        = "Inner GxE effect",
  cor_main_gxe_outer = "Correlation of main and outer GxE effect"
)
QLAB_S1 <- c(V_main = "Main effect", V_gxe_outer = "GxE effect")

METRIC_LAB <- c(
  cor_ebv_y    = "Correlation(EGV, y), test set",
  cor_fitted_y = "Correlation(fitted, y), test set",
  cor_total    = "Correlation with true genetic value, test birds"
)
METRIC_REAL_LAB  <- c(cor_fitted_y = "Correlation(fitted, y)", auc_pr = "PR-AUC")
METRIC_REAL_AXIS <- c(
  cor_fitted_y = "Correlation between fitted values and response, test set",
  auc_pr          = "PR-AUC, test set"
)
ISLAND_LAB <- c(
  All   = "All individuals",
  inner = "Inner island individuals",
  outer = "Outer island individuals"
)

TXT <- list(
  x_gshare              = TeX(r"(GxE share, $s$)"),
  y_interval            = "Posterior median (95% interval)",
  y_median              = "Posterior median",
  y_ratio               = "R (log scale)",
  x_raw                 = "True variance",
  y_gain                = TeX(r"(Gain, $\Delta$r)"),
  y_perf                = "Test set performance",
  y_boxes               = "Estimated variance (black = target)",
  x_truth_fmt           = "Target value (%s)",
  legend_model          = "Model",
  legend_h2             = "Heritability",
  legend_island         = "Island type",
  label_baseline_fmt    = "%s: %.2f",
  label_engine_base_fmt = "%s\n(%s: %.2f)"
)

model_name      <- function(engine, type) unname(MODEL_NAME[paste(engine, type, sep = "|")])
real_model_name <- function(type) unname(REAL_MODEL_NAME[paste("GAM", type, sep = "|")])
island_label    <- function(x) { l <- unname(ISLAND_LAB[x]); l[is.na(l)] <- x[is.na(l)]; l }

PAL_METHOD <- setNames(
  c("#E69F00", "#D55E00", "#CC79A7", "#9EC0EB", "#0072B2", "#009E73"),
  unname(MODEL_NAME)
)
PAL_ENGINE <- c("BPCRR" = "#D55E00", "GAM" = "#0072B2")
PAL_GROUP  <- c("inner" = "grey60", "outer" = "black")
PAL_TYPE   <- PAL_METHOD[unname(MODEL_NAME[c("GAM|No GxE", "GAM|Reference", "GAM|Redundant")])]
PAL_TYPE_2 <- setNames(
  c("#9EC0EB", "#0072B2"),
  unname(MODEL_NAME[c("GAM|No GxE", "GAM|Reference")])
)
PAL_REAL <- c(
  setNames(c("#9EC0EB", "#0072B2", "#6A3D9A", "#009E73"), REAL_LEVELS),
  PAL_METHOD[setdiff(names(PAL_METHOD), REAL_LEVELS)]
)

# ---------------------------------------------------------------------
# 2. SHARED THEME, FORMATTING & I/O HELPERS
# ---------------------------------------------------------------------
theme_thesis <- function(base_size = 9, tilt_x = FALSE) {
  g <- theme_minimal(base_size = base_size) +
    theme(
      panel.background = element_rect(fill = "grey95", colour = NA),
      panel.border     = element_rect(fill = NA, colour = "grey40", linewidth = 0.4),
      panel.grid.major = element_line(colour = "white", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.spacing    = unit(0.7, "lines"),
      strip.background = element_rect(fill = "grey85", colour = "grey40", linewidth = 0.4),
      strip.text       = element_text(face = "bold", size = base_size - 0.5),
      legend.position  = "bottom",
      legend.key.size  = unit(0.8, "lines"),
      plot.margin      = margin(4, 6, 4, 4)
    )
  if (tilt_x) g <- g + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  g
}

h2_labeller <- as_labeller(function(vals) {
  vapply(vals, function(v) as.character(TeX(sprintf("$h^2_{tot} = %s$", v))), character(1))
}, default = label_parsed)

save_fig <- function(p, name, frac = 0.9, height = 4) {
  dev <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else "pdf"
  f <- file.path(FIG_DIR, paste0(name, ".pdf"))
  ggsave(f, p, width = frac * TEXTWIDTH_IN, height = height, units = "in", device = dev)
  message("saved ", f)
  invisible(p)
}

write_table <- function(tbl, name) {
  write.csv(tbl, file.path(TAB_DIR, paste0(name, ".csv")), row.names = FALSE)
  if (requireNamespace("knitr", quietly = TRUE)) {
    tex <- knitr::kable(tbl, format = "latex", booktabs = TRUE, digits = 3, linesep = "")
    writeLines(tex, file.path(TAB_DIR, paste0(name, ".tex")))
  }
  message("saved table ", name)
}

safe <- function(label, expr) {
  tryCatch(expr, error = function(e) message("[FAILED] ", label, ": ", conditionMessage(e)))
}

sym_limits <- function(x, min_half = MIN_HALF_GAIN) {
  L <- max(min_half, max(abs(x), na.rm = TRUE) * 1.1)
  c(-L, L)
}

frac_lab <- function(x) {
  x <- round(x, 2); out <- as.character(x)
  out[x == 0] <- "0"; out[x == 0.2] <- "1/5"; out[x == 0.33] <- "1/3"; out[x == 0.5] <- "1/2"
  out
}

add_cfg_labels <- function(d) {
  g <- round(d$gshare, 2)
  h <- round(d$h2, 2)
  d$gshare_f <- factor(frac_lab(g), levels = frac_lab(sort(unique(g))))
  d$h2_lab   <- factor(h, levels = sort(unique(h)))
  d
}

cor_na   <- function(x, y) { ok <- complete.cases(x, y); if (sum(ok) < 3) NA_real_ else cor(x[ok], y[ok]) }
slope_na <- function(x, y) { ok <- complete.cases(x, y); if (sum(ok) < 3) NA_real_ else cov(x[ok], y[ok]) / var(y[ok]) }
to01     <- function(y) if (is.logical(y)) as.numeric(y) else suppressWarnings(as.numeric(as.character(y)))

pr_auc_score <- function(score, y) {
  ok <- complete.cases(score, y)
  score <- score[ok]
  y <- y[ok]
  n1 <- sum(y == 1)
  if (n1 == 0 || sum(y == 0) == 0) return(NA_real_)
  
  ord <- order(score, decreasing = TRUE, method = "radix")
  y_ord <- y[ord]
  tp <- cumsum(y_ord == 1)
  fp <- cumsum(y_ord == 0)
  
  # Keep precision at each true-positive step (handling ties conservatively or directly)
  prec <- tp / (tp + fp)
  # Average precision style step-wise integration over recall
  rec_prev <- c(0, head(tp, -1)) / n1
  rec_curr <- tp / n1
  is_pos <- y_ord == 1
  sum((rec_curr[is_pos] - rec_prev[is_pos]) * prec[is_pos])
}

# Reusable paired-gain layer builder for S1, scenario, and real-data gain plots
plot_paired_gain <- function(w, x_var, colour_var, palette, legend_title = NULL,
                             min_half = MIN_HALF_GAIN, facet_formula = NULL,
                             labeller_arg = label_value, ann_df = NULL, tilt_x = FALSE) {
  dg <- position_dodge(0.5)
  g <- ggplot(w, aes(.data[[x_var]], diff, colour = .data[[colour_var]])) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30", linewidth = 0.4) +
    geom_point(position = dg, size = 1.2, alpha = 0.7) +
    stat_summary(fun = mean, geom = "point", shape = 95, size = 6, position = dg, show.legend = FALSE) +
    scale_colour_manual(values = palette, name = legend_title) +
    labs(x = if (x_var == "gshare_f") TXT$x_gshare else NULL, y = TXT$y_gain) +
    theme_thesis(tilt_x = tilt_x)
  
  if (!is.null(ann_df) && nrow(ann_df)) {
    g <- g +
      geom_text(data = ann_df, aes(x = -Inf, y = Inf, label = label, colour = .data[[colour_var]], vjust = vj),
                hjust = -0.05, size = 2.3, inherit.aes = FALSE, show.legend = FALSE) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.3)))
  } else {
    g <- g + coord_cartesian(ylim = sym_limits(w$diff, min_half))
  }
  
  if (!is.null(facet_formula)) {
    g <- g + facet_grid(facet_formula, scales = if (x_var == "gshare_f") "free_x" else "fixed",
                        space = if (x_var == "gshare_f") "free_x" else "fixed",
                        labeller = labeller_arg)
  }
  g
}

# ---------------------------------------------------------------------
# 3. DATA LOADING
# ---------------------------------------------------------------------
VAR_COLS <- c("model", "quantity", "method", "post_mean", "post_sd", "q025", "q50", "q975")
KEEP_Q   <- c("V_main", "V_total_inner", "V_total_outer", "V_gxe_outer", "V_gxe_inner", "cor_main_gxe_outer", "cor_main_gxe_inner")

theory_table <- function(scenario, add, gxe, env, resid, p_out) {
  S  <- add + gxe + env
  VA <- add * resid / (1 - S)
  VG <- gxe * resid / (1 - S)
  th <- switch(scenario,
               model = , red_model = c(V_total_inner = VA, V_total_outer = VA + VG / p_out,
                                       V_gxe_outer = VG / p_out, V_main_int = VA),
               inverse_model  = c(V_total_inner = VA + VG / (1 - p_out), V_total_outer = VA,
                                  V_gxe_outer = VG / (1 - p_out), V_main_int = VA + VG / (1 - p_out)),
               equal_variance = c(V_total_inner = VA + VG, V_total_outer = VA + VG,
                                  V_gxe_outer = 2 * VG, V_main_int = VA + VG)
  )
  c(th, V_main_lin = VA + VG)
}

classify <- function(d, redundant_folder = FALSE) {
  m <- d$model
  d$model_raw  <- m
  d$engine     <- ifelse(grepl("^bpcrr", m), "BPCRR", "GAM")
  d$type       <- ifelse(grepl("_red($|_)", m), "Redundant",
                         ifelse(grepl("interact", m), "Reference", "No GxE"))
  d$base_model <- sub("_?interact", "", sub("_red$", "", m))
  if (redundant_folder) {
    if (any(d$type == "Redundant")) {
      d <- d[d$type == "Redundant", ]
    } else {
      d <- d[d$type == "Reference", ]
      d$type <- rep("Redundant", nrow(d))
    }
  }
  if (!nrow(d)) return(d)
  d$model_lab <- model_name(d$engine, d$type)
  d$type_lab  <- factor(d$model_lab, levels = unname(MODEL_NAME))
  d$type      <- factor(d$type, levels = c("No GxE", "Reference", "Redundant"))
  d
}

find_runs <- function(root) {
  if (!dir.exists(root)) stop("Folder not found: ", root)
  f <- list.files(root, "^(results|evaluation)\\.rds$", recursive = TRUE, full.names = TRUE)
  d <- unique(dirname(f))
  d[file.exists(file.path(d, "metadata.rds"))]
}

load_run <- function(dir, layout = c("flat", "scenario"), trait = NA_character_) {
  layout <- match.arg(layout)
  cfg <- readRDS(file.path(dir, "metadata.rds"))$config
  res <- if (file.exists(file.path(dir, "results.rds"))) readRDS(file.path(dir, "results.rds")) else NULL
  ev  <- if (file.exists(file.path(dir, "evaluation.rds"))) readRDS(file.path(dir, "evaluation.rds")) else NULL
  
  if (layout == "scenario") {
    folder <- sub("_results$", "", basename(dirname(dir)))
    scenario <- sub("^red_", "", folder)
    redundant <- startsWith(folder, "red_")
  } else {
    scenario <- "model"; redundant <- FALSE
  }
  
  seed <- suppressWarnings(as.integer(sub(".*seed([0-9]+).*", "\\1", basename(dir))))
  if (is.na(seed)) seed <- cfg$seed %||% NA_integer_
  
  sh    <- cfg$sim$shares
  add   <- sh$add %||% NA_real_
  gxe   <- sh$gxe %||% NA_real_
  resid <- if (identical(trait, "Binary")) pi^2 / 3 else (cfg$sim$resid_var %||% 1)
  
  meta <- data.frame(
    trait = trait, scenario = scenario, redundant = redundant,
    run = sub("_seed.*", "", basename(dir)), seed = seed,
    add_share = add, gxe_share = gxe, h2 = add + gxe,
    gshare = ifelse(!is.na(add + gxe) & add + gxe > 0, gxe / (add + gxe), NA_real_),
    stringsAsFactors = FALSE
  )
  
  pred <- res$pred
  has_truth <- !is.null(pred) && all(c("model", "group", "true_total", "true_main", "true_gxe") %in% names(pred))
  p1 <- if (has_truth) pred[pred$model == pred$model[1], ] else NULL
  p_nr <- if (has_truth && all(p1$group %in% c("inner", "outer"))) mean(p1$group == "outer") else P_NONREF_FALLBACK
  
  vsrc <- res$variances %||% ev$variances
  v <- NULL
  if (!is.null(vsrc)) {
    v <- as.data.frame(vsrc)
    if (!"method" %in% names(v)) v$method <- "posterior_sample"
    v[setdiff(VAR_COLS, names(v))] <- NA_real_
    v <- v[v$method == "posterior_sample" & v$quantity %in% KEEP_Q, VAR_COLS]
    v$method <- NULL
    v <- classify(v, redundant)
    if (nrow(v)) {
      th <- if (!is.null(sh) && !anyNA(c(sh$add, sh$gxe))) {
        theory_table(scenario, sh$add, sh$gxe, sh$env %||% 0, resid, p_nr)
      } else NULL
      key <- ifelse(v$quantity == "V_main", ifelse(v$type == "No GxE", "V_main_lin", "V_main_int"), v$quantity)
      v$theory <- if (is.null(th)) NA_real_ else unname(th[key])
      if (has_truth) {
        o <- p1$group == "outer"
        truth <- c(
          V_total_inner = var(p1$true_total[!o]), V_total_outer = var(p1$true_total[o]),
          V_gxe_outer = var(p1$true_gxe[o]), cor_main_gxe_outer = cor(p1$true_main[o], p1$true_gxe[o])
        )
        v$truth <- unname(truth[v$quantity])
        im <- v$quantity == "V_main"
        v$truth[im] <- ifelse(v$type[im] != "No GxE", var(p1$true_main), var(p1$true_total))
      } else {
        v$truth <- v$theory
      }
    }
  }
  
  perf <- NULL
  need <- c("set", "group", "model", "ebv_total", "true_total", "ebv_main", "true_main", "est_gxe", "true_gxe")
  if (!is.null(pred) && all(need %in% names(pred))) {
    perf <- pred %>%
      filter(set == "test") %>%
      group_by(model, group) %>%
      summarise(
        cor_total = cor_na(ebv_total, true_total), slope_total = slope_na(ebv_total, true_total),
        cor_main = cor_na(ebv_main, true_main), cor_gxe = cor_na(est_gxe, true_gxe),
        .groups = "drop"
      ) %>%
      as.data.frame()
    perf <- classify(perf, redundant)
  }
  
  mt <- NULL
  msrc <- ev$metrics %||% res$metrics
  if (!is.null(msrc)) {
    m <- as.data.frame(msrc)
    m <- m[, !vapply(m, is.list, logical(1)), drop = FALSE]
    if ("model" %in% names(m)) mt <- classify(m, redundant)
  }
  
  wrap <- function(x) if (!is.null(x) && nrow(x) > 0) cbind(meta, x) else NULL
  list(var = wrap(v), perf = wrap(perf), metrics = wrap(mt))
}

load_collection <- function(root, layout, trait) {
  dirs <- find_runs(root)
  if (layout == "scenario") {
    sc <- sub("^red_", "", sub("_results$", "", basename(dirname(dirs))))
    skip <- !sc %in% names(SCEN_LAB)
    if (any(skip)) message("skipping ", sum(skip), " runs from unused scenarios: ", paste(unique(sc[skip]), collapse = ", "))
    dirs <- dirs[!skip]
  }
  if (!length(dirs)) stop("No runs found under ", root)
  runs <- lapply(dirs, function(d) tryCatch(load_run(d, layout, trait), error = function(e) {
    warning("Skipping ", d, ": ", conditionMessage(e), call. = FALSE); NULL
  }))
  out <- lapply(c(var = "var", perf = "perf", metrics = "metrics"), function(k) bind_rows(lapply(runs, `[[`, k)))
  lapply(out, function(d) {
    if (!nrow(d)) return(d)
    d$scenario <- factor(SCEN_LAB[as.character(d$scenario)], levels = SCEN_LAB)
    d
  })
}

load_or_null <- function(sub, layout, trait) {
  tryCatch(load_collection(file.path(RES_ROOT, sub), layout, trait),
           error = function(e) { message("[LOAD FAILED] ", sub, ": ", conditionMessage(e)); NULL })
}

# ---- Real-data loader ----
.real_env <- new.env()

pick_col <- function(pred, override, candidates, what) {
  if (!is.null(override)) {
    if (!override %in% names(pred)) stop(what, " column '", override, "' not in pred.")
    return(override)
  }
  hit <- intersect(candidates, names(pred))
  if (length(hit)) hit[1] else NA_character_
}

perf_from_pred <- function(pred) {
  if (is.null(pred)) stop("no $pred in results.rds")
  p <- as.data.frame(pred)
  ycol <- pick_col(p, PRED_COLS$y, c("y", "y_obs", "y_true", "obs", "observed", "pheno", "phenotype", "dispersal", "response"), "outcome")
  fcol <- pick_col(p, PRED_COLS$fitted, c("fitted", "fitted_y", "y_hat", "yhat", "fit", "mu", "prob", "p_hat"), "fitted-value")
  if (is.na(ycol)) stop("cannot find observed 0/1 outcome in pred.")
  if (is.na(fcol)) {
    if (!"ebv_total" %in% names(p)) stop("cannot find fitted-value column in pred.")
    fcol <- "ebv_total"
  }
  if (!isTRUE(.real_env$told)) {
    message("pred columns used: outcome = '", ycol, "', fitted = '", fcol, "'")
    .real_env$told <- TRUE
  }
  if ("set" %in% names(p)) p <- p[p$set == "test", ]
  p$.y <- to01(p[[ycol]]); p$.f <- p[[fcol]]
  grp <- if ("group" %in% names(p)) as.character(p$group) else rep("All", nrow(p))
  islands <- c("All", sort(setdiff(unique(grp), "All")))
  do.call(rbind, lapply(islands, function(g) {
    q <- if (g == "All") p else p[grp == g, ]
    do.call(rbind, lapply(split(q, as.character(q$model)), function(r) data.frame(
      model = as.character(r$model[1]), island = g,
      cor_fitted_y = suppressWarnings(cor_na(r$.f, r$.y)), auc_pr = pr_auc_score(r$.f, r$.y),
      stringsAsFactors = FALSE
    )))
  }))
}

metrics_all <- function(m) {
  if (is.null(m)) return(NULL)
  m <- as.data.frame(m)
  m <- m[, !vapply(m, is.list, logical(1)), drop = FALSE]
  if (!all(c("model", "cor_fitted_y", "auc_pr") %in% names(m)) || all(is.na(m$AUC))) return(NULL)
  if ("set" %in% names(m)) m <- m[m$set == "test", ]
  data.frame(model = as.character(m$model), island = "All", cor_fitted_y = m$cor_fitted_y, auc_pr = m$auc_pr, stringsAsFactors = FALSE)
}

relabel_real <- function(d, inverse) {
  if (is.null(d) || !nrow(d)) return(d)
  d$type <- as.character(d$type)
  if (inverse) {
    keep <- d$type == "Reference"
    if (!any(keep)) keep <- rep(TRUE, nrow(d))
    d <- d[keep, ]
    d$type <- "Reference (in)"
  }
  new <- unname(REAL_MODEL_NAME[paste(d$engine, d$type, sep = "|")])
  d$model_lab <- ifelse(is.na(new), d$model_lab, new)
  d
}

load_real <- function(root = file.path(RES_ROOT, "real_data_results")) {
  if (!dir.exists(root)) stop("Folder not found: ", root)
  dirs <- unique(dirname(list.files(root, "^results\\.rds$", recursive = TRUE, full.names = TRUE)))
  if (!length(dirs)) stop("No results.rds found under ", root)
  runs <- lapply(dirs, function(dir) tryCatch({
    base    <- basename(dir)
    red     <- grepl("^real_red_", base)
    inverse <- grepl("inverse", base)
    kind    <- if (grepl("inference", base)) "inference" else if (grepl("traintest|seed[0-9]+", base)) "traintest" else "other"
    res     <- readRDS(file.path(dir, "results.rds"))
    f_md    <- file.path(dir, "metadata.rds")
    cfg     <- if (file.exists(f_md)) readRDS(f_md)$config else NULL
    seed    <- cfg$seed %||% suppressWarnings(as.integer(sub(".*seed([0-9]+).*", "\\1", base)))
    if (length(seed) != 1 || is.na(seed)) seed <- NA_integer_
    meta    <- data.frame(run = base, kind = kind, seed = seed, stringsAsFactors = FALSE)
    wrap    <- function(x) if (!is.null(x) && nrow(x) > 0) cbind(meta, x) else NULL
    
    v <- NULL
    if (!is.null(res$variances)) {
      v <- as.data.frame(res$variances)
      if ("method" %in% names(v)) v <- v[v$method == "posterior_sample", ]
      v[setdiff(VAR_COLS, names(v))] <- NA_real_
      v <- v[v$quantity %in% KEEP_Q, VAR_COLS]
      if (inverse && REMAP_INVERSE_GXE && nrow(v)) {
        for (m in unique(v$model)) {
          q <- v$quantity[v$model == m]
          if ("V_gxe_outer" %in% q && !"V_gxe_inner" %in% q)
            v$quantity[v$model == m & v$quantity == "V_gxe_outer"] <- "V_gxe_inner"
        }
      }
      v <- relabel_real(classify(v, red), inverse)
    }
    
    perf <- NULL
    if (kind == "traintest") {
      pp <- tryCatch(perf_from_pred(res$pred), error = function(e) NULL)
      mt <- metrics_all(res$metrics)
      perf <- if (!is.null(mt)) bind_rows(mt, if (!is.null(pp)) pp[pp$island != "All", ]) else pp
      if (!is.null(perf)) perf <- relabel_real(classify(perf, red), inverse)
    }
    list(var = wrap(v), perf = wrap(perf))
  }, error = function(e) { warning("Skipping ", dir, ": ", conditionMessage(e), call. = FALSE); NULL }))
  
  out <- lapply(c(var = "var", perf = "perf"), function(k) bind_rows(lapply(runs, `[[`, k)))
  for (k in names(out)) if (nrow(out[[k]])) {
    out[[k]]$model_f <- factor(out[[k]]$model_lab, levels = c(REAL_LEVELS, setdiff(unique(out[[k]]$model_lab), REAL_LEVELS)))
  }
  out
}

# ---------------------------------------------------------------------
# 4. PLOTTING & TABLE FUNCTIONS
# ---------------------------------------------------------------------
plot_s1_variance <- function(v, trait_name, quantities = c("V_main", "V_gxe_outer"), annotate_null = TRUE) {
  d0 <- v %>%
    filter(.data$trait == trait_name, quantity %in% quantities, !is.na(truth), !is.na(gshare), model_lab %in% S1_MODELS) %>%
    add_cfg_labels()
  if (!nrow(d0)) stop("No rows for trait ", trait_name)
  d0$model_f      <- factor(d0$model_lab, levels = S1_MODELS)
  d0$quantity_lab <- factor(QLAB_S1[d0$quantity], levels = QLAB_S1[quantities])
  d0$est          <- d0[[CENTRE]]
  
  nm <- length(S1_MODELS)
  step <- 0.8 / nm
  d0$xbase <- as.integer(d0$gshare_f) + (as.integer(d0$model_f) - (nm + 1) / 2) * step
  
  d  <- d0 %>% filter(truth > 1e-12) %>% mutate(ratio = est / truth) %>% filter(ratio > 0)
  gm <- d %>% group_by(quantity_lab, h2_lab, model_f, gshare_f) %>%
    summarise(x = mean(xbase), y = exp(mean(log(ratio))), .groups = "drop")
  
  g <- ggplot(d, aes(xbase, ratio, colour = model_f)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey30", linewidth = 0.4) +
    geom_point(size = 1, alpha = 0.6) +
    geom_segment(data = gm, aes(x = x - step * 0.45, xend = x + step * 0.45, y = y, yend = y, colour = model_f),
                 inherit.aes = FALSE, linewidth = 0.9)
  
  if (annotate_null) {
    null_ann <- d0 %>% filter(truth <= 1e-12) %>%
      group_by(quantity_lab, h2_lab, model_f) %>%
      summarise(est = median(est), .groups = "drop") %>%
      group_by(quantity_lab, h2_lab) %>%
      mutate(vj = 1.5 + 1.6 * (row_number() - 1), label = sprintf("%.3f", est),
             x = which(levels(d0$gshare_f) == "0")) %>%
      ungroup()
    if (nrow(null_ann)) {
      g <- g + geom_text(data = null_ann, aes(x = x, y = Inf, label = label, colour = model_f, vjust = vj),
                         size = 2.3, inherit.aes = FALSE, show.legend = FALSE)
    }
  }
  
  g +
    scale_x_continuous(breaks = seq_along(levels(d0$gshare_f)), labels = levels(d0$gshare_f)) +
    scale_y_log10(expand = expansion(mult = c(0.05, 0.15))) +
    scale_colour_manual(values = PAL_METHOD, name = NULL) +
    facet_grid(quantity_lab ~ h2_lab, scales = "free_x", space = "free_x",
               labeller = labeller(h2_lab = h2_labeller, .default = label_value)) +
    labs(x = TXT$x_gshare, y = TXT$y_ratio) +
    guides(colour = guide_legend(nrow = 1)) +
    theme_thesis()
}

plot_s1_raw <- function(v, trait_name, quantities = c("V_main", "V_gxe_outer"),
                        intervals = TRUE, show_prior = TRUE) {
  d <- v %>%
    filter(.data$trait == trait_name, quantity %in% quantities,
           !is.na(truth), !is.na(gshare), model_lab %in% S1_MODELS)
  if (!nrow(d)) stop("No rows for trait ", trait_name)
  
  d$model_f      <- factor(d$model_lab, levels = S1_MODELS)
  d$quantity_lab <- factor(QLAB_S1[d$quantity], levels = QLAB_S1[quantities])
  
  all_panels     <- as.vector(t(outer(QLAB_S1[quantities], S1_MODELS, paste, sep = ": ")))
  present_panels <- unique(paste0(d$quantity_lab, ": ", d$model_f))
  ordered_panels <- intersect(all_panels, present_panels)
  lv <- c(
    ordered_panels[grepl("^[^:]+:\\s*BPCRR", ordered_panels)],
    ordered_panels[grepl("^[^:]+:\\s*GAM", ordered_panels)],
    setdiff(ordered_panels, ordered_panels[grepl("^[^:]+:\\s*(BPCRR|GAM)", ordered_panels)])
  )
  
  d$panel <- factor(paste0(d$quantity_lab, ": ", d$model_f), levels = lv)
  d$est   <- d[[CENTRE]]
  d$h2_f  <- factor(round(d$h2, 2))
  
  resid <- if (identical(trait_name, "Binary")) pi^2 / 3 else 1
  prior_map <- c(V_main = (0.2 / 0.8) * resid, V_gxe_outer = (0.1 / 0.9) * resid / P_NONREF_FALLBACK)
  
  prior_df <- NULL
  if (show_prior) {
    prior_df <- d %>%
      distinct(panel, quantity) %>%
      mutate(prior_val = unname(prior_map[quantity])) %>%
      filter(!is.na(prior_val))
  }
  
  hi_src <- if (intervals) c("truth", "q975") else c("truth", "est")
  lim <- d %>%
    group_by(panel) %>%
    summarise(hi = max(unlist(across(all_of(hi_src))), na.rm = TRUE), .groups = "drop")
  if (!is.null(prior_df) && nrow(prior_df)) {
    lim <- lim %>%
      left_join(select(prior_df, panel, prior_val), by = "panel") %>%
      mutate(hi = pmax(hi, prior_val, na.rm = TRUE))
  }
  lim <- lim %>% mutate(hi = hi * 1.05)
  
  blank <- bind_rows(
    transmute(lim, panel, truth = 0, est = 0),
    transmute(lim, panel, truth = hi, est = hi)
  )
  
  g <- ggplot(d, aes(truth, est, colour = h2_f)) +
    geom_blank(data = blank, inherit.aes = FALSE, aes(truth, est)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey30")
  
  if (!is.null(prior_df) && nrow(prior_df)) {
    g <- g + geom_hline(
      data = prior_df,
      aes(yintercept = prior_val),
      linetype = "dotted", colour = "grey20", linewidth = 0.5, inherit.aes = FALSE
    )
  }
  
  g <- g + if (intervals) {
    geom_pointrange(aes(ymin = q025, ymax = q975), size = 0.2, linewidth = 0.25, alpha = 0.7)
  } else {
    geom_point(size = 1, alpha = 0.7)
  }
  
  g +
    scale_colour_viridis_d(end = 0.85, name = TXT$legend_h2) +
    facet_wrap(~ panel, ncol = 3, nrow = 2, scales = "free") +
    labs(x = TXT$x_raw, y = if (intervals) TXT$y_interval else TXT$y_median) +
    theme_thesis(tilt_x = TRUE) +
    theme(aspect.ratio = 1)
}

plot_s1_gain <- function(m, trait_name, metric = METRIC_S1) {
  d <- m %>% filter(.data$trait == trait_name, !is.na(gshare), type %in% c("No GxE", "Reference"))
  if (!nrow(d)) stop("No metric rows for trait ", trait_name)
  
  w <- d %>%
    mutate(type = as.character(type), value = .data[[metric]]) %>%
    select(run, seed, h2, gshare, engine, type, value) %>%
    pivot_wider(names_from = type, values_from = value, values_fn = mean) %>%
    filter(!is.na(.data[["Reference"]]), !is.na(.data[["No GxE"]])) %>%
    mutate(diff = .data[["Reference"]] - .data[["No GxE"]]) %>%
    add_cfg_labels()
  if (!nrow(w)) stop("No paired rows for trait ", trait_name)
  
  ann <- w %>%
    group_by(h2_lab, engine) %>%
    summarise(base = mean(.data[["No GxE"]]), .groups = "drop") %>%
    mutate(
      label = sprintf(TXT$label_baseline_fmt, model_name(engine, "No GxE"), base),
      vj    = 1.4 + 1.4 * (as.integer(factor(engine)) - 1)
    )
  
  plot_paired_gain(
    w, x_var = "gshare_f", colour_var = "engine", palette = PAL_ENGINE,
    facet_formula = . ~ h2_lab,
    labeller_arg = labeller(h2_lab = h2_labeller, .default = label_value),
    ann_df = ann
  )
}

plot_pred_gain <- function(perf, from, to, metric = "cor_total", min_half = MIN_HALF_GAIN) {
  w <- perf %>%
    filter(type %in% c(from, to)) %>%
    mutate(value = .data[[metric]], type = as.character(type)) %>%
    select(scenario, seed, group, type, value) %>%
    pivot_wider(names_from = type, values_from = value, values_fn = mean) %>%
    filter(!is.na(.data[[from]]), !is.na(.data[[to]])) %>%
    mutate(diff = .data[[to]] - .data[[from]])
  if (!nrow(w)) stop("No paired cells for ", to, " - ", from)
  
  plot_paired_gain(
    w, x_var = "scenario", colour_var = "group", palette = PAL_GROUP,
    legend_title = TXT$legend_island, min_half = min_half
  )
}

plot_var_boxes <- function(v, types, quantities = c("V_total_inner", "V_total_outer"),
                           adjust = TRUE, min_seeds_box = MIN_SEEDS_FOR_BOX, palette = PAL_TYPE) {
  d <- v[v$type %in% types & v$quantity %in% quantities, ]
  d$quantity_lab <- factor(QLAB_FULL[as.character(d$quantity)], levels = QLAB_FULL[quantities])
  d$est <- d[[CENTRE]]
  if (adjust) d$est <- d$est * d$theory / d$truth
  d <- d[!is.na(d$est), ]
  
  dg    <- position_dodge(0.75)
  n_min <- min(count(d, scenario, quantity_lab, type_lab)$n)
  
  des <- d %>% filter(!is.na(theory)) %>%
    group_by(scenario, quantity_lab, type_lab) %>%
    summarise(theory = mean(theory), .groups = "drop") %>%
    group_by(scenario, quantity_lab) %>%
    mutate(common = (max(theory) - min(theory)) < 1e-6 * max(1, max(abs(theory)))) %>%
    ungroup()
  des_all <- des %>% filter(common) %>% group_by(scenario, quantity_lab) %>% summarise(theory = mean(theory), .groups = "drop")
  des_mod <- des %>% filter(!common)
  
  g <- ggplot(d, aes(scenario, est, colour = type_lab, fill = type_lab))
  if (n_min >= min_seeds_box) {
    g <- g +
      geom_boxplot(alpha = 0.3, width = 0.6, outlier.shape = NA, position = dg, linewidth = 0.4) +
      geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75), size = 0.8, alpha = 0.7)
  } else {
    g <- g +
      geom_point(position = dg, size = 1, alpha = 0.7) +
      stat_summary(fun = median, fun.min = median, fun.max = median, geom = "errorbar",
                   width = 0.6, linewidth = 0.7, position = dg)
  }
  
  g <- g + geom_errorbar(data = des_all, aes(x = scenario, ymin = theory, ymax = theory),
                         inherit.aes = FALSE, width = 0.85, linewidth = 0.7, colour = "black")
  if (nrow(des_mod)) {
    g <- g + geom_errorbar(data = des_mod, aes(x = scenario, ymin = theory, ymax = theory, group = type_lab),
                           inherit.aes = FALSE, position = dg, width = 0.6, linewidth = 0.7, colour = "black")
  }
  
  g +
    facet_wrap(~ quantity_lab, ncol = 1, scales = "free_y") +
    scale_colour_manual(values = palette, name = TXT$legend_model) +
    scale_fill_manual(values = palette, name = TXT$legend_model) +
    expand_limits(y = 0) +
    labs(x = NULL, y = TXT$y_boxes) +
    theme_thesis()
}

plot_est_vs_truth <- function(v, type = "Reference", quantity = "cor_main_gxe_outer", common = FALSE) {
  d <- v[v$type == type & v$quantity == quantity & !is.na(v$truth), ]
  if (!nrow(d)) stop("No rows for ", type, " / ", quantity)
  d$est <- d[[CENTRE]]
  rng <- function(x) if (any(x < 0, na.rm = TRUE)) { L <- max(abs(x), na.rm = TRUE) * 1.1; c(-L, L) }
  else c(0, max(x, na.rm = TRUE) * 1.1)
  
  lim <- d %>% group_by(scenario) %>%
    summarise(lo = rng(c(truth, q025, q975))[1], hi = rng(c(truth, q025, q975))[2], .groups = "drop")
  if (common) { lim$lo <- min(lim$lo); lim$hi <- max(lim$hi) }
  blank <- bind_rows(transmute(lim, scenario, truth = lo, est = lo), transmute(lim, scenario, truth = hi, est = hi))
  
  ggplot(d, aes(truth, est)) +
    geom_blank(data = blank) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey30") +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_pointrange(aes(ymin = q025, ymax = q975), colour = unname(PAL_METHOD[model_name("GAM", type)]),
                    size = 0.25, linewidth = 0.3) +
    facet_wrap(~ scenario, nrow = 1, scales = "free") +
    labs(x = sprintf(TXT$x_truth_fmt, tolower(QLAB_FULL[quantity])), y = TXT$y_interval) +
    theme_thesis(tilt_x = TRUE) +
    theme(aspect.ratio = 1)
}

plot_real_var <- function(v, quantities) {
  d <- v %>% filter(quantity %in% quantities) %>% mutate(est = .data[[CENTRE]])
  if (!nrow(d)) stop("None of ", paste(quantities, collapse = ", "), " found in real variance results")
  have <- quantities[quantities %in% d$quantity]
  d$quantity_lab <- factor(QLAB_FULL[d$quantity], levels = QLAB_FULL[have])
  
  ggplot(d, aes(model_f, est, colour = model_f)) +
    geom_pointrange(aes(ymin = q025, ymax = q975), size = 0.5, linewidth = 0.7) +
    scale_colour_manual(values = PAL_REAL, guide = "none") +
    expand_limits(y = 0) +
    facet_wrap(~ quantity_lab, scales = "free", nrow = 1, labeller = label_wrap_gen(24)) +
    labs(x = NULL, y = TXT$y_interval) +
    theme_thesis(tilt_x = TRUE)
}

plot_real_perf <- function(perf, metrics, islands = "All", connect = TRUE, min_seeds_box = MIN_SEEDS_FOR_BOX) {
  islands <- islands[islands %in% perf$island]
  if (!length(islands)) stop("None of the requested islands found in performance results")
  d <- perf %>%
    filter(island %in% islands) %>%
    pivot_longer(all_of(metrics), names_to = "metric", values_to = "value") %>%
    filter(!is.na(value))
  d$metric_lab <- factor(METRIC_REAL_LAB[d$metric], levels = METRIC_REAL_LAB[metrics])
  d$island_lab <- factor(island_label(d$island), levels = island_label(islands))
  n_min <- min(count(d, metric, island, model_f)$n)
  
  g <- ggplot(d, aes(model_f, value, colour = model_f, fill = model_f))
  if (connect) g <- g + geom_line(aes(group = seed), colour = "grey60", linewidth = 0.25, alpha = 0.8)
  g <- if (n_min >= min_seeds_box) {
    g + geom_boxplot(alpha = 0.3, width = 0.6, outlier.shape = NA, linewidth = 0.4)
  } else {
    g + stat_summary(fun = mean, fun.min = mean, fun.max = mean, geom = "errorbar", width = 0.6, linewidth = 0.7)
  }
  g <- g +
    geom_point(size = 1.4, alpha = 0.8) +
    scale_colour_manual(values = PAL_REAL, guide = "none") +
    scale_fill_manual(values = PAL_REAL, guide = "none")
  
  g <- if (length(metrics) > 1 && length(islands) > 1) {
    g + facet_grid(metric_lab ~ island_lab, scales = "free_y")
  } else if (length(metrics) > 1) {
    g + facet_wrap(~ metric_lab, nrow = 1, scales = "free_y")
  } else {
    g + facet_wrap(~ island_lab, nrow = 1)
  }
  
  g +
    labs(x = NULL, y = if (length(metrics) > 1) TXT$y_perf else METRIC_REAL_AXIS[metrics]) +
    theme_thesis(tilt_x = TRUE)
}

ratio_table <- function(v, by) {
  v %>%
    filter(grepl("^V_", quantity), !is.na(truth), truth > 0) %>%
    mutate(ratio = q50 / truth, covered = q025 <= truth & truth <= q975) %>%
    group_by(across(all_of(by))) %>%
    summarise(n_seeds = n(), mean_ratio = mean(ratio), se = sd(ratio) / sqrt(n()), coverage = mean(covered), .groups = "drop")
}

# ---------------------------------------------------------------------
# 5. LOAD DATA
# ---------------------------------------------------------------------
SIM  <- load_or_null("sim_scenarios", "scenario", "Continuous")
LIN  <- load_or_null("linear_results", "flat", "Continuous")
BIN  <- load_or_null("binary_results", "flat", "Binary")
REAL <- tryCatch(load_real(), error = function(e) { message("[LOAD FAILED] real data: ", conditionMessage(e)); NULL })

S1 <- list(
  var     = bind_rows(LIN$var, BIN$var),
  metrics = bind_rows(LIN$metrics, BIN$metrics)
)

# ---------------------------------------------------------------------
# 6. RUN PIPELINE: EXP 1 -> EXP 2 -> EXP 3 -> REAL DATA
# ---------------------------------------------------------------------

# ---- Experiment 1: Scenario 1 (Continuous & Binary) -----------------
if (nrow(S1$var)) {
  for (tr in c("Continuous", "Binary")) {
    safe(paste("exp1_variance_recovery", tr),
         save_fig(plot_s1_variance(S1$var, tr), paste0("exp1_variance_recovery_", tolower(tr)), frac = 1, height = 4.3))
    # Supplementary: raw variance recovery
    safe(paste("exp1_raw_variance", tr),
         save_fig(plot_s1_raw(S1$var, tr), paste0("exp1_raw_variance_", tolower(tr)), frac = 1, height = 4.8))
  }
  safe("exp1_variance_summary",
       write_table(ratio_table(S1$var, c("trait", "h2", "gshare", "model_lab", "quantity")), "exp1_variance_summary"))
}

if (nrow(S1$metrics)) {
  for (tr in c("Continuous", "Binary")) {
    safe(paste("exp1_pred_gain", tr),
         save_fig(plot_s1_gain(S1$metrics, tr), paste0("exp1_pred_gain_", tolower(tr)), frac = 1, height = 3))
  }
}

# ---- Experiment 2: GAM across scenarios (No GxE vs Reference) --------
if (!is.null(SIM) && nrow(SIM$var)) {
  T2 <- c("No GxE", "Reference")
  safe("exp2_var_recovery",
       save_fig(plot_var_boxes(SIM$var, T2, c("V_total_inner", "V_total_outer", "V_main", "V_gxe_outer"), palette = PAL_TYPE_2),
                "exp2_var_recovery", frac = 0.75, height = 7.5))
  safe("exp2_correlation",
       save_fig(plot_est_vs_truth(SIM$var, "Reference", "cor_main_gxe_outer"),
                "exp2_correlation", frac = 1, height = 2.8))
  if (nrow(SIM$perf)) {
    safe("exp2_pred_gain",
         save_fig(plot_pred_gain(SIM$perf, "No GxE", "Reference"), "exp2_pred_gain", frac = 0.75, height = 3.5))
  }
  safe("exp2_variance_summary",
       write_table(ratio_table(SIM$var %>% filter(type %in% T2), c("scenario", "quantity", "model_lab")),
                   "exp2_variance_summary"))
  
  # ---- Experiment 3: Redundancy (all models) -------------------------
  T3 <- c("No GxE", "Reference", "Redundant")
  if (any(SIM$var$type == "Redundant")) {
    safe("exp3_var_recovery",
         save_fig(plot_var_boxes(SIM$var, T3), "exp3_var_recovery", frac = 0.9, height = 6))
    if (nrow(SIM$perf)) {
      safe("exp3_pred_gain",
           save_fig(plot_pred_gain(SIM$perf, "Reference", "Redundant"), "exp3_pred_gain", frac = 0.75, height = 3.5))
    }
    safe("exp3_variance_summary",
         write_table(ratio_table(SIM$var %>% filter(type %in% T3, quantity %in% c("V_total_inner", "V_total_outer")),
                                 c("scenario", "quantity", "model_lab")), "exp3_variance_summary"))
  }
}

# ---- Real Data ------------------------------------------------------
if (!is.null(REAL)) {
  vi <- if (nrow(REAL$var)) REAL$var %>% filter(kind == "inference") else NULL
  if (!is.null(vi) && nrow(vi)) {
    safe("real_data_variance_components",
         save_fig(plot_real_var(vi, c("V_main", "V_gxe_outer", "V_gxe_inner")),
                  "real_data_variance_components", frac = 1, height = 3.4))
    safe("real_data_variance_totals",
         save_fig(plot_real_var(vi, c("V_total_inner", "V_total_outer")),
                  "real_data_variance_totals", frac = 0.8, height = 3.4))
    safe("real_data_variance_table",
         write_table(vi %>% transmute(model = model_lab, quantity, median = q50, lower_2.5 = q025, upper_97.5 = q975, post_mean) %>%
                       arrange(quantity, model),
                     "real_data_variance_table"))
  }
  
  pf <- REAL$perf
  if (!is.null(pf) && nrow(pf)) {
    safe("real_data_perf_overall",
         save_fig(plot_real_perf(pf, c("cor_fitted_y", "auc_pr"), "All"),
                  "real_data_perf_overall", frac = 0.8, height = 3.4))
    # Supplementary: performance by island
    if (any(pf$island != "All")) {
      safe("real_data_perf_cor_by_island",
           save_fig(plot_real_perf(pf, "cor_fitted_y", ISLANDS_BY),
                    "real_data_perf_cor_by_island", frac = 1, height = 3.4))
      safe("real_data_perf_auc_by_island",
           save_fig(plot_real_perf(pf, "auc_pr", ISLANDS_BY),
                    "real_data_perf_auc_by_island", frac = 1, height = 3.4))
    }
  }
}

# 1. Create synthetic reaction norm data for 6 genotypes across 2 environments
# Env 1 = Environment 1 (e.g., Baseline / Low stress)
# Env 2 = Environment 2 (e.g., Altered / High stress)

genotypes <- paste0("G", 1:6)

# Base genetic values (centered around 10)
base_g <- c(7.5, 8.5, 9.5, 10.5, 11.5, 12.5)

df <- bind_rows(
  # A: Genetic variance, no plasticity, no GxE
  tibble(
    panel = "A: No E, no G×E",
    genotype = genotypes,
    env1 = base_g,
    env2 = base_g
  ),
  # B: Plasticity, no GxE (uniform shift across all genotypes)
  tibble(
    panel = "B: E, no G×E",
    genotype = genotypes,
    env1 = base_g + 2.0,
    env2 = base_g - 2.0
  ),
  # C: Crossover GxE (rank order reverses between environments)
  tibble(
    panel = "C: G×E (same phenotypic variance)",
    genotype = genotypes,
    env1 = c(13.0, 12.0, 11.0, 9.0, 8.0, 7.0),
    env2 = c(7.0,  8.0,  9.0,  11.0, 12.0, 13.0)
  ),
  # D: GxE (genetic variance changes across environments)
  tibble(
    panel = "D: G×E (scaling)",
    genotype = genotypes,
    env1 = 10 + 0.3 * (base_g - 10),
    env2 = 10 + 2.2 * (base_g - 10)
  )
) %>%
  pivot_longer(
    cols = c(env1, env2),
    names_to = "environment",
    values_to = "phenotype"
  ) %>%
  mutate(
    panel = factor(
      panel,
      levels = c(
        "A: No E, no G×E",
        "B: E, no G×E",
        "C: G×E (same phenotypic variance)",
        "D: G×E (scaling)"
      )
    ),
    environment = factor(
      environment,
      levels = c("env1", "env2"),
      labels = c("Environment 1", "Environment 2")
    )
  )

# 2. Plot with ggplot2
p <- ggplot(df, aes(x = environment, y = phenotype, group = genotype, color = genotype)) +
  geom_line(linewidth = 1.1, alpha = 0.9) +
  geom_point(size = 2.5) +
  facet_wrap(~ panel, ncol = 2) +
  scale_color_viridis_d(option = "mako", end = 0.85) +
  labs(
    x = NULL,
    y = "Phenotypic value",
    color = "Genotype"
  ) +
  theme_thesis(base_size = 12)


# 3. Save as high-resolution vector (PDF/SVG) and PNG for your thesis
name <- "gxe_reaction_norms"
f <- file.path(FIG_DIR, paste0(name, ".pdf"))
dev <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else "pdf"
ggsave(f, p, width = TEXTWIDTH_IN * 1.1, height = 5.5, units = "in", device = dev)


