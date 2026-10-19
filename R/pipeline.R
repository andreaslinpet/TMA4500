# ======================================================
# Pipeline
# ======================================================

PIPELINE_STAGES <- c("setup", "qc", "data", "geno", "grm", "sim", "design", "fit", "evaluate")

run_pipeline <- function(config,
                         state = list(),
                         from = "setup")
{
  if (isTRUE(config$evaluate)) {
    stages <- PIPELINE_STAGES
  } else {
    stages <- PIPELINE_STAGES[-length(PIPELINE_STAGES)]
  }

  for (stage in stages) {
    cat(sprintf("\n=== Stage: %s ===\n", stage))
    state <- get(paste0("stage_", stage), mode = "function")(state, config)
  }
  invisible(state)
}
