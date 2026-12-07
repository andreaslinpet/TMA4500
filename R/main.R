# ======================================================
# Main file running code as specified in config.yml
#
# The following files are needed in the folder at config$data_path
# - combined_200k_70k_helgeland_south_corrected_snpfiltered_2024-02-05.bed
# - combined_200k_70k_helgeland_south_corrected_snpfiltered_2024-02-05.bim
# - combined_200k_70k_helgeland_south_corrected_snpfiltered_2024-02-05.fam
# - combined_200k_70k_helgeland_south_corrected_snpfiltered_2024-02-05.map
# - combined_200k_70k_helgeland_south_corrected_snpfiltered_2024-02-05.ped
# - dispersal_data.csv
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

config <- read_yaml("config.yml")
DATA_PATH <- config$data_path

state <- run_pipeline(config)
