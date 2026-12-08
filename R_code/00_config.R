# =============================================================================
# 00_config.R  --  shared settings, packages and helper functions
# Spatial analysis and multilevel determinants of hypertension in Zambia
# (2017 WHO STEPS survey)
#
# Run all scripts from the project root (the folder that contains Raw_data/):
#   Rscript R_code/00_run_all.R
# =============================================================================

suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(tidyr)
  library(survey)
  library(lme4)
  library(sf)
  library(spdep)
  library(ggplot2)
  library(ggspatial)
  library(patchwork)
  library(jsonlite)
})

# ---- paths ------------------------------------------------------------------
# The STEPS microdata are third-party data and are NOT redistributed with the
# code (see README.md). Point STEPS_DATA at your licensed copy of STEPS.dta.
DATA_PATH  <- Sys.getenv("STEPS_DATA", unset = "Raw_data/STEPS.dta")
OUT_DIR    <- Sys.getenv("STEPS_OUT",  unset = "R_code/output")
GEO_DIR    <- Sys.getenv("STEPS_GEO",  unset = "R_code/geodata")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(GEO_DIR, showWarnings = FALSE, recursive = TRUE)

# UTF-8 is needed because factor labels contain en dashes and >= signs
invisible(suppressWarnings(Sys.setlocale("LC_ALL", "en_US.UTF-8")))

SEED <- 20260101
set.seed(SEED)

# survey package: single-PSU strata are handled conservatively
options(survey.lonely.psu = "adjust")

# ---- province look-up (STEPS province codes are alphabetical) ----------------
PROV_LEVELS <- c("Central", "Copperbelt", "Eastern", "Luapula", "Lusaka",
                 "Muchinga", "Northern", "North-Western", "Southern", "Western")

# ---- helpers ------------------------------------------------------------------
na_codes <- function(x, codes = c(77, 88, 99, 777, 888, 999)) {
  x <- as.numeric(x)
  x[x %in% codes] <- NA
  x
}

fmt_pct <- function(x, d = 1) formatC(100 * x, format = "f", digits = d)
fmt_n   <- function(x) formatC(x, format = "d", big.mark = ",")
fmt_p   <- function(p) ifelse(is.na(p), "",
                       ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))

# results store (written to results.json at the end of each script)
RESULTS_FILE <- file.path(OUT_DIR, "results.json")
store_result <- function(name, value) {
  res <- if (file.exists(RESULTS_FILE)) fromJSON(RESULTS_FILE, simplifyVector = TRUE) else list()
  res[[name]] <- value
  write_json(res, RESULTS_FILE, auto_unbox = TRUE, pretty = TRUE, digits = NA)
}
