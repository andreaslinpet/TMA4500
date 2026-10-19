PROJECT_FILES <- c("R/pipeline.R",
                   "R/utils.R",
                   "R/models.R",
                   "R/stage_design.R",
                   "R/stage_evaluate.R",
                   "R/stage_prep.R",
                   "R/stage_sim.R")

ensure_project_loaded <- function()
{
  if (!isTRUE(getOption("tma4500.project_loaded"))) {
    for (f in PROJECT_FILES) source(f, local = globalenv())
    options(tma4500.project_loaded = TRUE)
  }
}

`%||%` <- function(a, b) if (is.null(a)) b else a

get_plink_path <- function(config)
{
  config$plink_path
}

resolve_config <- function(config_str)
{
  config <- read_yaml(config_str)
  errors <- c()

  if (!is.null(config$size) && !is.na(config$size) && !is.numeric(config$size)) {
    errors <- c(errors, "'size' must be integer or NA")
  }

  if (!is.numeric(config$npcs)) {
    errors <- c(errors, "'npcs' must be integer")
  }

  if (!config$mode %in% c("inference", "traintest", "cv")) {
    errors <- c(errors, "'mode' must be either 'inference', 'traintest' or 'cv'")
  }

  if (config$mode == "cv" && is.null(config$k_folds)) {
    errors <- c(errors, "specify the number of folds for cross validation")
  }

  if (length(errors) > 0) {
    stop("Configuration validation failed:\n  - ", paste(errors, collapse = "\n  - "), call. = FALSE)
  }

  return(config)
}

selected_models <- function(config)
{
  flags <- vapply(config$models, function(x) isTRUE(as.numeric(x) == 1), logical(1))
  names(config$models)[flags]
}
