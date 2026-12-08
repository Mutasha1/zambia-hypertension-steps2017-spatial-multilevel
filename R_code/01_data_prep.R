# =============================================================================
# 01_data_prep.R  --  data cleaning, variable derivation, participant flow
# =============================================================================
source("R_code/00_config.R")

raw <- read_dta(DATA_PATH)
N_raw <- nrow(raw)
cat("Records in STEPS.dta:", N_raw, "\n")

d <- raw %>% mutate(row_id = row_number())

# ---- 1. Blood pressure (WHO STEPS convention) ---------------------------------
# Three seated readings were taken. Following the WHO STEPS data-analysis guide
# the FIRST reading is discarded and the mean of readings 2 and 3 is used.
bp_clean <- function(x, lo, hi) {
  x <- as.numeric(x)
  x[x %in% c(777, 888, 999)] <- NA
  x[!is.na(x) & (x < lo | x > hi)] <- NA
  x
}
d <- d %>% mutate(
  sbp1 = bp_clean(m4a, 70, 270), dbp1 = bp_clean(m4b, 30, 150),
  sbp2 = bp_clean(m5a, 70, 270), dbp2 = bp_clean(m5b, 30, 150),
  sbp3 = bp_clean(m6a, 70, 270), dbp3 = bp_clean(m6b, 30, 150)
)
# a reading is only usable when both its SBP and DBP are valid and SBP > DBP
for (k in 1:3) {
  s <- paste0("sbp", k); b <- paste0("dbp", k)
  bad <- is.na(d[[s]]) | is.na(d[[b]]) | d[[s]] <= d[[b]]
  d[[s]][bad] <- NA; d[[b]][bad] <- NA
}
# mean of readings 2 and 3 (both required)
d <- d %>% mutate(
  sbp = ifelse(!is.na(sbp2) & !is.na(sbp3), (sbp2 + sbp3) / 2, NA_real_),
  dbp = ifelse(!is.na(dbp2) & !is.na(dbp3), (dbp2 + dbp3) / 2, NA_real_)
)

# antihypertensive medication in the previous two weeks
# (H3 in Step 1 and M7 in Step 2 of the STEPS questionnaire)
d <- d %>% mutate(
  bp_med = as.integer(coalesce(as.numeric(h3) == 1, FALSE) |
                      coalesce(as.numeric(m7) == 1, FALSE))
)

# ---- 2. Hypertension outcome ---------------------------------------------------
# Hypertension: SBP >= 140 and/or DBP >= 90 mmHg (mean of readings 2 and 3),
# or taking antihypertensive medication in the previous two weeks.
# People on treatment are classified as hypertensive even if BP is missing;
# people with no valid BP who are not on treatment cannot be classified.
d <- d %>% mutate(
  bp_valid = !is.na(sbp) & !is.na(dbp),
  htn = case_when(
    bp_med == 1                          ~ 1L,
    bp_valid & (sbp >= 140 | dbp >= 90)  ~ 1L,
    bp_valid                             ~ 0L,
    TRUE                                 ~ NA_integer_
  )
)

# --- alternative definitions (sensitivity / reconciliation only) ---------------
mean2 <- function(a, b) ifelse(!is.na(a) & !is.na(b), (a + b) / 2, NA_real_)
d <- d %>% mutate(
  # (a) mean of all three readings
  s_123 = ifelse(rowSums(!is.na(cbind(sbp1, sbp2, sbp3))) == 3, (sbp1 + sbp2 + sbp3) / 3, NA_real_),
  d_123 = ifelse(rowSums(!is.na(cbind(dbp1, dbp2, dbp3))) == 3, (dbp1 + dbp2 + dbp3) / 3, NA_real_),
  htn_123 = case_when(bp_med == 1 ~ 1L,
                      !is.na(s_123) & !is.na(d_123) & (s_123 >= 140 | d_123 >= 90) ~ 1L,
                      !is.na(s_123) & !is.na(d_123) ~ 0L, TRUE ~ NA_integer_),
  # (b) mean of readings 1 and 2 with missing BP counted as non-hypertensive
  #     (the rule used in the first version of the manuscript)
  s_12 = mean2(sbp1, sbp2), d_12 = mean2(dbp1, dbp2),
  htn_v1 = as.integer(bp_med == 1 | coalesce(s_12 >= 140, FALSE) | coalesce(d_12 >= 90, FALSE))
)

# ---- 3. Covariates --------------------------------------------------------------
d <- d %>% mutate(
  age_num = as.numeric(age),
  age_grp = cut(age_num, c(17, 29, 44, 59, 69), labels = c("18\u201329", "30\u201344", "45\u201359", "60\u201369")),
  sex_f   = factor(as.character(sex), levels = c("Men", "Women")),

  edu_f = factor(case_when(na_codes(c5) %in% 1:2 ~ "No primary",
                           na_codes(c5) == 3     ~ "Primary",
                           na_codes(c5) %in% 4:5 ~ "Secondary",
                           na_codes(c5) %in% 6:7 ~ "Tertiary"),
                 levels = c("Tertiary", "No primary", "Primary", "Secondary")),
  marital_f = factor(case_when(na_codes(c7) %in% c(2, 6) ~ "Married/cohabiting",
                               na_codes(c7) == 1         ~ "Single",
                               na_codes(c7) %in% 3:5     ~ "Formerly married"),
                     levels = c("Married/cohabiting", "Single", "Formerly married")),
  occ_f = factor(case_when(na_codes(c8) %in% 1:3       ~ "Employed",
                           na_codes(c8) %in% c(4, 7, 8, 9) ~ "Unemployed",
                           na_codes(c8) %in% 5:6       ~ "Student/homemaker"),
                 levels = c("Employed", "Unemployed", "Student/homemaker")),

  # current alcohol use: any alcohol in the past 30 days (A5)
  alc = case_when(as.numeric(a5) == 1 ~ 1L,
                  as.numeric(a1) == 2 | as.numeric(a2) == 2 | as.numeric(a5) == 2 ~ 0L),
  alc_f = factor(alc, 0:1, c("No", "Yes")),

  # daily smoking of tobacco (T2)
  smk = case_when(as.numeric(t2) == 1 ~ 1L,
                  as.numeric(t2) == 2 | as.numeric(t1) == 2 ~ 0L),
  smk_f = factor(smk, 0:1, c("No", "Yes")),

  oil_f = factor(case_when(na_codes(d12) == 1         ~ "Vegetable/palm oil",
                           na_codes(d12) %in% 2:4     ~ "Animal/solid fats",
                           na_codes(d12) %in% 5:7     ~ "Other or none"),
                 levels = c("Vegetable/palm oil", "Animal/solid fats", "Other or none")),

  # any vigorous-intensity activity at work (P1) or in leisure time (P10)
  pa = case_when(as.numeric(p1) == 1 | as.numeric(p10) == 1 ~ 1L,
                 as.numeric(p1) == 2 & as.numeric(p10) == 2 ~ 0L),
  pa_f = factor(pa, c(1, 0), c("Active", "Inactive")),

  salt_f = factor(c("Always", "Often", "Sometimes", "Rarely", "Never")[na_codes(d5)],
                  levels = c("Never", "Always", "Often", "Sometimes", "Rarely")),

  # fruit & vegetable servings per day = (days x servings fruit + days x servings veg) / 7
  # "77" (don't know) on the number of days or servings makes that component unknown.
  # 29% of respondents answered "don't know" for fruit days, so these are kept as a
  # separate "Not reported" category rather than dropped (<5 servings is assigned only
  # when both components are known; >=5 servings only needs the known part to reach 5).
  fd = na_codes(d1), fs = ifelse(fd == 0, 0, na_codes(d2)),
  vd = na_codes(d3), vs = ifelse(vd == 0, 0, na_codes(d4)),
  fv_known = (ifelse(is.na(fd * fs), 0, fd * fs) + ifelse(is.na(vd * vs), 0, vd * vs)) / 7,
  fv_complete = !is.na(fd * fs) & !is.na(vd * vs),
  fv_f = factor(case_when(fv_known >= 5   ~ "\u22655 servings/day",
                          fv_complete     ~ "<5 servings/day",
                          TRUE            ~ "Not reported"),
                levels = c("\u22655 servings/day", "<5 servings/day", "Not reported")),

  # total cholesterol (mmol/L): raised if >= 5.0
  chol = na_codes(b8),
  chol_f = factor(ifelse(is.na(chol), NA, ifelse(chol >= 5.0, "Yes", "No")), levels = c("No", "Yes")),

  # anthropometry (pregnant women excluded from BMI / waist)
  preg = as.numeric(m8) == 1,
  height = ifelse(na_codes(m11) < 100 | na_codes(m11) > 250, NA, na_codes(m11)),
  weight = ifelse(na_codes(m12) < 20  | na_codes(m12) > 300, NA, na_codes(m12)),
  bmi = ifelse(coalesce(preg, FALSE), NA, weight / (height / 100)^2),
  bmi_f = factor(case_when(bmi < 18.5 ~ "Underweight", bmi < 25 ~ "Normal weight",
                           bmi < 30 ~ "Overweight", bmi >= 30 ~ "Obese"),
                 levels = c("Normal weight", "Underweight", "Overweight", "Obese")),
  waist = ifelse(coalesce(preg, FALSE), NA, ifelse(na_codes(m14) < 40 | na_codes(m14) > 200, NA, na_codes(m14))),

  # HbA1c (%) >= 7.0 (threshold retained from the original submission)
  hba1c = na_codes(b5),
  dm_f = factor(ifelse(is.na(hba1c), NA, ifelse(hba1c >= 7, "Diabetes (HbA1c \u22657%)", "No diabetes (HbA1c <7%)")),
                levels = c("No diabetes (HbA1c <7%)", "Diabetes (HbA1c \u22657%)")),

  resid_f = factor(as.numeric(residence), 1:2, c("Rural", "Urban")),
  prov_f  = factor(as.numeric(province), 1:10, PROV_LEVELS),

  lat = as.numeric(geopoint_latitude), lon = as.numeric(geopoint_longitude),
  gps_ok = !is.na(lat) & !is.na(lon) & lat < -8 & lat > -19 & lon > 21 & lon < 34
)
d$waist_c <- d$waist - mean(d$waist, na.rm = TRUE)   # re-centred on the analytic sample below

# ---- 4. Participant flow ------------------------------------------------------------
# Stage A  all records
# Stage B  descriptive analysis  : htn classifiable
# Stage C  spatial analysis       : B + valid GPS
# Stage D  multilevel analysis     : B + complete data on all model covariates
model_vars <- c("age_grp", "sex_f", "edu_f", "marital_f", "occ_f", "alc_f", "smk_f", "oil_f",
                "pa_f", "salt_f", "chol_f", "bmi_f", "dm_f", "fv_f", "waist", "resid_f", "prov_f")

flow <- list()
flow$A_records <- N_raw
flow$B_no_valid_bp <- sum(is.na(d$htn))
flow$B_missing_bp_not_treated_breakdown <- list(
  step2_not_done = sum(is.na(d$htn) & as.numeric(d$step2chk) != 1, na.rm = TRUE),
  incomplete_or_invalid_readings = sum(is.na(d$htn) & (as.numeric(d$step2chk) == 1 | is.na(d$step2chk)))
)
dB <- d %>% filter(!is.na(htn))
flow$B_descriptive <- nrow(dB)
flow$B_on_treatment_without_valid_bp <- sum(dB$bp_med == 1 & !dB$bp_valid)

flow$C_missing_gps <- sum(!dB$gps_ok)
dC <- dB %>% filter(gps_ok)
flow$C_spatial <- nrow(dC)

# sequential exclusions for the multilevel sample
seq_ex <- list(); cur <- dB
step <- function(cur, cond, label) {
  keep <- cond(cur)
  seq_ex[[label]] <<- sum(!keep)
  cur[keep, ]
}
cur <- step(cur, function(x) !coalesce(x$preg, FALSE), "pregnant (BMI and waist not valid)")
for (v in model_vars) {
  cur <- step(cur, function(x) !is.na(x[[v]]), paste0("missing: ", v))
}
flow$D_sequential_exclusions <- seq_ex
flow$D_multilevel <- nrow(cur)
dD <- cur
dB$in_ml <- dB$row_id %in% dD$row_id
d$in_desc <- d$row_id %in% dB$row_id
d$in_spatial <- d$row_id %in% dC$row_id
d$in_ml <- d$row_id %in% dD$row_id

# missingness per covariate among the descriptive sample (not sequential)
miss_tab <- sapply(model_vars, function(v) sum(is.na(dB[[v]])))
flow$missing_by_variable_in_descriptive_sample <- as.list(miss_tab)

# centre waist on the multilevel sample
d$waist_c <- ifelse(d$in_ml, d$waist - mean(d$waist[d$in_ml]), NA)

saveRDS(d, file.path(OUT_DIR, "analysis_data.rds"))
store_result("flow", flow)
write.csv(data.frame(stage = c("Records in STEPS dataset", "No classifiable BP status (excluded)",
                               "Descriptive analysis", "Missing GPS coordinates (excluded from spatial)",
                               "Spatial analysis (Moran's I)", "Excluded from multilevel (sum, see log)",
                               "Multilevel analysis"),
                 n = c(N_raw, flow$B_no_valid_bp, flow$B_descriptive, flow$C_missing_gps, flow$C_spatial,
                       flow$B_descriptive - flow$D_multilevel, flow$D_multilevel)),
          file.path(OUT_DIR, "flow_counts.csv"), row.names = FALSE)

# ---- 5. Quick console summary ------------------------------------------------------
cat("\n--- Participant flow ---\n")
str(flow)
des <- svydesign(ids = ~psu, strata = ~stratum, weights = ~wstep2, nest = TRUE, data = dB)
prev <- svyciprop(~I(htn == 1), des, method = "logit")
cat(sprintf("\nWeighted hypertension prevalence (WHO definition): %.1f%% (95%% CI %.1f-%.1f)\n",
            100 * coef(prev), 100 * attr(prev, "ci")[1], 100 * attr(prev, "ci")[2]))
