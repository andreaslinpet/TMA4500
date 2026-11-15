# ======================================================
# Pipeline
# ======================================================

PIPELINE_STAGES <- c("setup", "qc", "data", "geno", "grm", "sim", "design", "fit", "evaluate")

run_pipeline <- function(config,
                         state = list(),
                         stages = PIPELINE_STAGES)
{
  if (isTRUE(config$evaluate)) {
    stages <- stages
  } else {
    stages <- stages[-length(stages)]
  }

  for (stage in stages) {
    cat(sprintf("\n=== Stage: %s ===\n", stage))
    state <- get(paste0("stage_", stage), mode = "function")(state, config)
  }
  invisible(state)
}
