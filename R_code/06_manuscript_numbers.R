# =============================================================================
# 06_manuscript_numbers.R  --  collect every number quoted in the manuscript text
# into one human-readable file (output/manuscript_numbers.txt), so that each
# value in the Abstract / Results can be traced to the analysis output.
# =============================================================================
source("R_code/00_config.R")
res <- fromJSON(RESULTS_FILE, simplifyVector = FALSE)

con <- file(file.path(OUT_DIR, "manuscript_numbers.txt"), "w")
w <- function(...) writeLines(sprintf(...), con)

w("PARTICIPANT FLOW")
w("  records in dataset               : %d", res$flow$A_records)
w("  no classifiable BP (excluded)    : %d", res$flow$B_no_valid_bp)
w("  descriptive analysis             : %d (%d hypertensive)", res$flow$B_descriptive, res$n_hypertensive_unweighted)
w("  spatial analysis                 : %d (excluded: missing GPS %d)", res$flow$C_spatial, res$flow$C_missing_gps)
w("  multilevel analysis              : %d participants, %d PSUs", res$flow$D_multilevel, res$n_psu_multilevel)

w("\nPREVALENCE (WHO definition, complex survey design)")
w("  overall: %.1f%% (95%% CI %.1f-%.1f)", res$prevalence_overall$est, res$prevalence_overall$lo, res$prevalence_overall$hi)
for (p in names(res$province_prevalence)) {
  x <- res$province_prevalence[[p]]
  w("  %-14s %.1f%% (%.1f-%.1f)  n = %d", p, x$est, x$lo, x$hi, x$n)
}

w("\nALTERNATIVE BP DEFINITIONS (S1 Table)")
print_df <- capture.output(print(read.csv(file.path(OUT_DIR, "S1_table_definitions.csv")), row.names = FALSE))
writeLines(print_df, con)

w("\nMULTILEVEL MODELS")
fs <- read.csv(file.path(OUT_DIR, "glmm_fit_statistics.csv"), row.names = 1)
writeLines(capture.output(print(round(fs, 4))), con)
w("  LRT null vs full: chi2(%d) = %.1f, p = %.2e", res$lrt_null_vs_full$df, res$lrt_null_vs_full$chisq, res$lrt_null_vs_full$p)

w("\nSINGLE-LEVEL SENSITIVITY MODEL")
g <- res$glm_sens
w("  logLik = %.2f; AIC = %.1f; BIC = %.1f; McFadden R2 = %.3f; LR chi2(%d) = %.1f, p = %.2e",
  g$logLik, g$AIC, g$BIC, g$mcfadden_r2, g$lr_df, g$lr_chisq, g$lr_p)

w("\nSPATIAL")
m <- res$moran_individual
w("  individual-level Moran's I (k = %d, n = %d): I = %.4f, E[I] = %.5f, z = %.2f, one-sided p = %.4f; %d disconnected components",
  m$k, m$n, m$I, m$expected, m$z, m$p, m$components)
for (k in names(res$moran_psu)) {
  x <- res$moran_psu[[k]]
  w("  PSU-level Moran's I (k = %d, %d PSUs): I = %.4f, z = %.2f, one-sided p = %.4f", x$k, x$n_psu, x$I, x$z, x$p)
}
w("  LISA, respondent level: %s", paste(names(res$lisa_counts), unlist(res$lisa_counts), sep = " = ", collapse = "; "))
w("  LISA, PSU level       : %s", paste(names(res$lisa_psu_counts), unlist(res$lisa_psu_counts), sep = " = ", collapse = "; "))

w("\nMARITAL STATUS (S3 Table)")
writeLines(capture.output(print(read.csv(file.path(OUT_DIR, "S3a_marital_or.csv")), digits = 3, row.names = FALSE)), con)
close(con)
cat("Wrote", file.path(OUT_DIR, "manuscript_numbers.txt"), "\n")
