# ======================================================
# Main file running code as specified in config.yml
# ======================================================

suppressPackageStartupMessages({
  library(data.table)
  library(docstring)
  library(dplyr)
  library(INLA)
  library(Rfast)
  library(yaml)
  library(future)
  library(future.apply)
  library(ggplot2)
})

source("R/pipeline.R")
source("R/stage_design.R")
source("R/stage_evaluate.R")
source("R/stage_fit.R")
source("R/stage_prep.R")
source("R/stage_sim.R")
source("R/utils.R")

config <- resolve_config("config.yml")
DATA_PATH <- config$data_path

state <- run_pipeline(config)
