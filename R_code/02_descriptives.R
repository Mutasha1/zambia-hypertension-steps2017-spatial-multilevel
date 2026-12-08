# =============================================================================
# 02_descriptives.R  --  complex-survey descriptive analysis (Table 1, S1 Table)
# =============================================================================
source("R_code/00_config.R")
d <- readRDS(file.path(OUT_DIR, "analysis_data.rds"))

# ---- Complex survey design -----------------------------------------------------
# STEPS is a stratified (urban/rural), two-stage cluster sample.
#   ids     = primary sampling unit (enumeration area)   : psu
#   strata  = urban/rural sampling stratum              : stratum
#   weights = STEPS Step-2 (physical measurement) weight: wstep2
# PSU numbers are unique across strata, nest = TRUE is used for safety.
dd <- d %>% filter(in_desc) %>%
  mutate(htn_f = factor(htn, 0:1, c("No hypertension", "Hypertension")))
des <- svydesign(ids = ~psu, strata = ~stratum, weights = ~wstep2, nest = TRUE, data = dd)

# ---- overall prevalence ----------------------------------------------------------
ci_prev <- function(design) {
  p <- svyciprop(~I(htn == 1), design, method = "logit")
  c(est = as.numeric(coef(p)) * 100, lo = attr(p, "ci")[[1]] * 100, hi = attr(p, "ci")[[2]] * 100)
}
overall <- ci_prev(des)
store_result("prevalence_overall", as.list(round(overall, 2)))
store_result("n_descriptive", nrow(dd))
store_result("n_hypertensive_unweighted", sum(dd$htn == 1))
cat(sprintf("Overall prevalence: %.1f%% (%.1f-%.1f); n = %d, hypertensive n = %d\n",
            overall[1], overall[2], overall[3], nrow(dd), sum(dd$htn == 1)))

# ---- Table 1 --------------------------------------------------------------------
vars <- list(
  "Age group (years)"            = "age_grp",
  "Sex"                          = "sex_f",
  "Education"                    = "edu_f",
  "Marital status"               = "marital_f",
  "Occupation"                   = "occ_f",
  "Alcohol consumption"          = "alc_f",
  "Daily smoking"                = "smk_f",
  "Cooking oil type"             = "oil_f",
  "Physical activity (vigorous)" = "pa_f",
  "Salt added to food"           = "salt_f",
  "High cholesterol"             = "chol_f",
  "BMI category"                 = "bmi_f",
  "Waist circumference (cm)"     = "waist",
  "Diabetes (HbA1c)"             = "dm_f",
  "Fruit and vegetable intake"   = "fv_f",
  "Residence"                    = "resid_f",
  "Province"                     = "prov_f"
)
# row order in the manuscript table (reference level first for display)
level_order <- list(
  edu_f = c("No primary", "Primary", "Secondary", "Tertiary"),
  salt_f = c("Always", "Often", "Sometimes", "Rarely", "Never"),
  bmi_f = c("Normal weight", "Underweight", "Overweight", "Obese"),
  fv_f = c("\u22655 servings/day", "<5 servings/day", "Not reported"),
  pa_f = c("Active", "Inactive")
)

rows <- list()
add_row <- function(...) rows[[length(rows) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)

add_row(Characteristic = "Total sample", Level = "", n = fmt_n(nrow(dd)),
        NonHTN = sprintf("%s (%s%%)", fmt_n(sum(dd$htn == 0)),
                         fmt_pct(1 - overall[1] / 100)),
        HTN = sprintf("%s (%s%%)", fmt_n(sum(dd$htn == 1)), fmt_pct(overall[1] / 100)),
        Prev = sprintf("%.1f (%.1f\u2013%.1f)", overall[1], overall[2], overall[3]), p = "")
pvals <- list()

for (lab in names(vars)) {
  v <- vars[[lab]]
  sub <- subset(des, !is.na(des$variables[[v]]))
  if (v == "waist") {
    sub <- subset(des, !is.na(waist))
    q <- svyby(~waist, ~htn_f, sub, svyquantile, quantiles = c(.25, .5, .75), ci = FALSE, keep.var = FALSE)
    qq <- as.data.frame(q)
    med <- function(i) sprintf("%.1f (%.1f\u2013%.1f)", qq[i, 3], qq[i, 2], qq[i, 4])
    pw <- tryCatch(svyranktest(waist ~ htn_f, sub, test = "wilcoxon")$p.value, error = function(e) NA)
    pvals[[v]] <- as.numeric(pw)
    n_w <- sum(!is.na(dd$waist))
    add_row(Characteristic = lab, Level = "Median (IQR)", n = fmt_n(n_w),
            NonHTN = med(1), HTN = med(2), Prev = "\u2014", p = fmt_p(as.numeric(pw)))
    next
  }
  f <- sub$variables[[v]]
  lv <- if (v %in% names(level_order)) level_order[[v]] else levels(f)
  # weighted column % by outcome
  tb <- svytable(~ f + htn_f, sub); cp <- prop.table(tb, 2)
  # prevalence by level with logit CI
  sub$variables$.f <- f
  pr <- svyby(~I(htn == 1), ~.f, sub, svyciprop, vartype = "ci", method = "logit")
  pr <- as.data.frame(pr); rownames(pr) <- pr$.f
  pv <- tryCatch(svychisq(~htn_f + .f, sub, statistic = "Chisq")$p.value, error = function(e) NA)
  pvals[[v]] <- as.numeric(pv)
  first <- TRUE
  for (l in lv) {
    nn <- sum(dd[[v]] == l, na.rm = TRUE)
    n0 <- sum(dd[[v]] == l & dd$htn == 0, na.rm = TRUE)
    n1 <- sum(dd[[v]] == l & dd$htn == 1, na.rm = TRUE)
    add_row(Characteristic = if (first) lab else "", Level = l, n = fmt_n(nn),
            NonHTN = sprintf("%s (%s%%)", fmt_n(n0), fmt_pct(cp[l, "No hypertension"])),
            HTN    = sprintf("%s (%s%%)", fmt_n(n1), fmt_pct(cp[l, "Hypertension"])),
            Prev   = sprintf("%.1f (%.1f\u2013%.1f)", 100 * pr[l, 2], 100 * pr[l, 3], 100 * pr[l, 4]),
            p = if (first) fmt_p(as.numeric(pv)) else "")
    first <- FALSE
  }
}
t1 <- do.call(rbind, rows)
write.csv(t1, file.path(OUT_DIR, "table1.csv"), row.names = FALSE, fileEncoding = "UTF-8")
store_result("table1_pvalues", pvals)

# ---- Provincial / residence / sex / age prevalence for the text -----------------------
prev_by <- function(v) {
  r <- svyby(~I(htn == 1), as.formula(paste0("~", v)), des, svyciprop, vartype = "ci", method = "logit")
  data.frame(level = as.character(r[[1]]), est = 100 * r[[2]], lo = 100 * r[[3]], hi = 100 * r[[4]])
}
prov <- prev_by("prov_f")
prov$n <- as.integer(table(dd$prov_f)[prov$level])
prov$n_htn <- as.integer(table(dd$prov_f[dd$htn == 1])[prov$level])
write.csv(prov, file.path(OUT_DIR, "province_prevalence.csv"), row.names = FALSE)
store_result("province_prevalence", split(prov, prov$level) |> lapply(function(x) as.list(round(x[, -1], 6))))
cat("\nProvincial prevalence (weighted %):\n"); print(prov, digits = 3)

# ---- S1 Table: prevalence under alternative blood-pressure definitions ---------------------
def_tab <- function(label, var, wt = "wstep2", na_as_zero = FALSE) {
  x <- d %>% mutate(h = .data[[var]])
  if (na_as_zero) x$h[is.na(x$h)] <- 0L
  x <- x %>% filter(!is.na(h))
  ds <- svydesign(ids = ~psu, strata = ~stratum, weights = as.formula(paste0("~", wt)), nest = TRUE, data = x)
  p <- svyciprop(~I(h == 1), ds, method = "logit")
  data.frame(Definition = label, n = nrow(x), n_hypertensive = sum(x$h == 1),
             Prevalence = sprintf("%.1f (%.1f\u2013%.1f)", 100 * coef(p), 100 * attr(p, "ci")[1], 100 * attr(p, "ci")[2]),
             stringsAsFactors = FALSE)
}
s1 <- rbind(
  def_tab("Primary: mean of readings 2 and 3, or on treatment (WHO STEPS convention)", "htn"),
  def_tab("Mean of all three readings, or on treatment", "htn_123"),
  def_tab("Mean of readings 1 and 2, or on treatment; missing BP classed as non-hypertensive (first submission)", "htn_v1")
)
write.csv(s1, file.path(OUT_DIR, "S1_table_definitions.csv"), row.names = FALSE, fileEncoding = "UTF-8")
print(s1)
store_result("alt_definitions", s1)
cat("\nTable 1 written.\n")
print(t1, row.names = FALSE)

# ---- Weighted distribution of the sample (text of the Results) ---------------------------------
dist1 <- function(v) {
  r <- svymean(as.formula(paste0("~", v)), des, na.rm = TRUE)
  out <- 100 * coef(r); names(out) <- sub(paste0("^", v), "", names(out)); as.list(round(out, 2))
}
store_result("weighted_distribution", list(sex = dist1("sex_f"), age = dist1("age_grp"), resid = dist1("resid_f")))

# ---- Share of all hypertensive adults living in each province (weighted) ---------------------------
htn_tot <- tapply(dd$wstep2 * (dd$htn == 1), dd$prov_f, sum)
store_result("province_share_of_hypertensives", as.list(round(100 * htn_tot / sum(htn_tot), 1)))

# ---- Awareness, treatment and control among hypertensive adults ---------------------------------------
# aware   : ever told by a doctor/health worker that BP was raised (H2a = yes)
# treated : on antihypertensive medication in the previous two weeks (H3 or M7)
# controlled: treated AND mean BP < 140/90 mmHg
dd$aware <- as.integer(coalesce(as.numeric(dd$h2a) == 1, FALSE) | dd$bp_med == 1)
dd$treated <- as.integer(dd$bp_med == 1)
dd$controlled <- as.integer(dd$treated == 1 & dd$bp_valid & dd$sbp < 140 & dd$dbp < 90)
des_h <- subset(svydesign(ids = ~psu, strata = ~stratum, weights = ~wstep2, nest = TRUE, data = dd), htn == 1)
cp <- function(f) { r <- svyciprop(f, des_h, method = "logit")
  list(est = 100 * as.numeric(coef(r)), lo = 100 * attr(r, "ci")[[1]], hi = 100 * attr(r, "ci")[[2]]) }
cascade <- list(n_hypertensive = nrow(dd[dd$htn == 1, ]),
                aware = cp(~I(aware == 1)), treated = cp(~I(treated == 1)), controlled = cp(~I(controlled == 1)))
# treatment among the aware, control among the treated
des_a <- subset(des_h, aware == 1); des_t <- subset(des_h, treated == 1)
r1 <- svyciprop(~I(treated == 1), des_a, method = "logit"); r2 <- svyciprop(~I(controlled == 1), des_t, method = "logit")
cascade$treated_among_aware <- list(est = 100 * as.numeric(coef(r1)), lo = 100 * attr(r1, "ci")[[1]], hi = 100 * attr(r1, "ci")[[2]])
cascade$controlled_among_treated <- list(est = 100 * as.numeric(coef(r2)), lo = 100 * attr(r2, "ci")[[1]], hi = 100 * attr(r2, "ci")[[2]])
store_result("cascade", cascade)
cat("\nHypertension care cascade (weighted %):\n"); str(cascade)
