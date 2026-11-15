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

selected_models <- function(config)
{
  flags <- vapply(config$models, function(x) isTRUE(as.numeric(x) == 1), logical(1))
  names(config$models)[flags]
}
