# =============================================================================
# 00_run_all.R  --  reproduce every number, table and figure in the manuscript
#
# Usage (from the project root, i.e. the folder that contains Raw_data/):
#   Rscript R_code/00_run_all.R
#
# Environment variables (optional):
#   STEPS_DATA  path to the licensed STEPS.dta file   (default Raw_data/STEPS.dta)
#   STEPS_OUT   output folder                          (default R_code/output)
#   STEPS_GEO   folder with geoBoundaries geojson      (default R_code/geodata)
# Run time: about 5 minutes (the four GLMMs dominate).
# =============================================================================
t0 <- Sys.time()
out <- Sys.getenv("STEPS_OUT", unset = "R_code/output")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
if (file.exists(file.path(out, "results.json"))) file.remove(file.path(out, "results.json"))

scripts <- c("R_code/01_data_prep.R", "R_code/02_descriptives.R", "R_code/03_multilevel.R",
             "R_code/04_spatial.R", "R_code/05_figures.R", "R_code/06_manuscript_numbers.R")
for (s in scripts) {
  cat("\n========== ", s, " ==========\n")
  source(s, echo = FALSE)   # global environment, identical to running each script on its own
}
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("\nAll done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "minutes\n")
