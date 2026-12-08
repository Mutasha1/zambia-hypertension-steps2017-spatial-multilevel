# =============================================================================
# 03_multilevel.R  --  multilevel logistic models (Table 2), single-level and
#                      design-based sensitivity analyses (S2 Table), and the
#                      marital-status / age investigation (S3 Table)
# =============================================================================
source("R_code/00_config.R")
d <- readRDS(file.path(OUT_DIR, "analysis_data.rds"))

dm <- d %>% filter(in_ml)
# Step-3 weight is used because the models contain biochemical covariates.
# Weights are rescaled to have mean 1 in the analytic sample (lme4 convention).
dm$w <- dm$wstep3 / mean(dm$wstep3)
cat("Multilevel sample:", nrow(dm), "participants in", n_distinct(dm$psu), "PSUs\n")
store_result("n_multilevel", nrow(dm))
store_result("n_psu_multilevel", n_distinct(dm$psu))

indiv <- c("age_grp", "sex_f", "edu_f", "marital_f", "occ_f", "alc_f", "smk_f", "oil_f",
           "pa_f", "salt_f", "chol_f", "bmi_f", "dm_f", "fv_f", "waist_c")
commu <- c("resid_f", "prov_f")
f0 <- htn ~ 1 + (1 | psu)
fI <- reformulate(c(indiv, "(1 | psu)"), response = "htn")
fC <- reformulate(c(commu, "(1 | psu)"), response = "htn")
fF <- reformulate(c(indiv, commu, "(1 | psu)"), response = "htn")

ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
fit <- function(f) suppressWarnings(glmer(f, data = dm, family = binomial, weights = w,
                                          nAGQ = 1, control = ctrl))
m0 <- fit(f0); mI <- fit(fI); mC <- fit(fC); mF <- fit(fF)
models <- list(Null = m0, I = mI, II = mC, Full = mF)
saveRDS(models, file.path(OUT_DIR, "glmm_models.rds"))

# ---- fit statistics -------------------------------------------------------------
fitstats <- function(m) {
  vp <- as.numeric(VarCorr(m)$psu[1])
  c(N = nobs(m), logLik = as.numeric(logLik(m)), AIC = AIC(m), BIC = BIC(m),
    Var = vp, ICC = vp / (vp + pi^2 / 3), MOR = exp(sqrt(2 * vp) * qnorm(0.75)),
    singular = as.integer(isSingular(m)))
}
fs <- t(sapply(models, fitstats))
print(round(fs, 4))
write.csv(fs, file.path(OUT_DIR, "glmm_fit_statistics.csv"))
lrt <- anova(m0, mF)
store_result("glmm_fit", split(as.data.frame(fs), rownames(fs)) |> lapply(as.list))
store_result("lrt_null_vs_full", list(chisq = lrt$Chisq[2], df = lrt$Df[2], p = lrt$`Pr(>Chisq)`[2]))
cat("LRT null vs full: chi2 =", round(lrt$Chisq[2], 1), " df =", lrt$Df[2], " p =", lrt$`Pr(>Chisq)`[2], "\n")

# ---- Table 2 ----------------------------------------------------------------------------------
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))
or_ci <- function(m) {
  co <- summary(m)$coefficients
  data.frame(term = rownames(co), or = exp(co[, 1]),
             lo = exp(co[, 1] - 1.96 * co[, 2]), hi = exp(co[, 1] + 1.96 * co[, 2]),
             p = co[, 4], stringsAsFactors = FALSE)
}
est <- lapply(models, or_ci)

# term -> (characteristic, level) map built from factor levels
layout <- list(
  list("Age group (years)", "age_grp"), list("Sex", "sex_f"), list("Education", "edu_f"),
  list("Marital status", "marital_f"), list("Occupation", "occ_f"),
  list("Alcohol consumption", "alc_f"), list("Daily smoking", "smk_f"),
  list("Cooking oil type", "oil_f"), list("Physical activity (vigorous)", "pa_f"),
  list("Salt added to food", "salt_f"), list("High cholesterol", "chol_f"),
  list("BMI category", "bmi_f"), list("Diabetes (HbA1c)", "dm_f"),
  list("Fruit and vegetable intake", "fv_f"), list("Waist circumference (cm)", "waist_c"),
  list("Residence", "resid_f"), list("Province", "prov_f")
)
cell <- function(model, term) {
  e <- est[[model]]; r <- e[e$term == term, ]
  if (nrow(r) == 0) return("\u2014")
  sprintf("%.2f (%.2f \u2013 %.2f)%s", r$or, r$lo, r$hi, stars(r$p))
}
t2 <- list()
for (L in layout) {
  v <- L[[2]]
  if (v == "waist_c") {
    t2[[length(t2) + 1]] <- data.frame(Characteristic = L[[1]], Level = "Per 1 cm increase (grand-mean centred)",
      Null = "\u2014", I = cell("I", v), II = "\u2014", Full = cell("Full", v))
    next
  }
  lv <- levels(dm[[v]]); first <- TRUE
  for (l in lv) {
    term <- paste0(v, l)
    ref <- l == lv[1]
    inI <- any(est$I$term == paste0(v, lv[2])); inC <- any(est$II$term == paste0(v, lv[2]))
    t2[[length(t2) + 1]] <- data.frame(
      Characteristic = if (first) L[[1]] else "", Level = if (ref) paste(l, "(Ref.)") else l,
      Null = "\u2014",
      I = if (ref) { if (inI) "1.00" else "\u2014" } else cell("I", term),
      II = if (ref) { if (inC) "1.00" else "\u2014" } else cell("II", term),
      Full = if (ref) "1.00" else cell("Full", term))
    first <- FALSE
  }
}
t2 <- do.call(rbind, t2)
write.csv(t2, file.path(OUT_DIR, "table2.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(do.call(rbind, lapply(names(est), function(n) cbind(model = n, est[[n]]))),
          file.path(OUT_DIR, "glmm_estimates_long.csv"), row.names = FALSE)

# key numbers for the text
keyf <- est$Full
store_result("glmm_full_or", lapply(split(keyf, keyf$term), function(x) as.list(round(x[, -1], 4))))
store_result("glmm_II_or", lapply(split(est$II, est$II$term), function(x) as.list(round(x[, -1], 4))))
store_result("glmm_I_or", lapply(split(est$I, est$I$term), function(x) as.list(round(x[, -1], 4))))

# ---- S2 Table: single-level and design-based sensitivity analyses ---------------------------------
rhs <- c(indiv, commu)
f_glm <- reformulate(rhs, response = "htn")
g0 <- glm(htn ~ 1, data = dm, family = binomial)
g1 <- glm(f_glm, data = dm, family = binomial)                     # standard logistic regression
mcf <- 1 - as.numeric(logLik(g1)) / as.numeric(logLik(g0))        # McFadden pseudo-R2
lr  <- 2 * (as.numeric(logLik(g1)) - as.numeric(logLik(g0)))
lr_df <- length(coef(g1)) - 1
lr_p <- pchisq(lr, lr_df, lower.tail = FALSE)
store_result("glm_sens", list(logLik = as.numeric(logLik(g1)), AIC = AIC(g1), BIC = BIC(g1),
                              mcfadden_r2 = mcf, lr_chisq = lr, lr_df = lr_df, lr_p = lr_p))
cat(sprintf("Single-level GLM: logLik = %.2f, McFadden R2 = %.3f, LR chi2(%d) = %.1f, p = %s\n",
            as.numeric(logLik(g1)), mcf, lr_df, lr, format.pval(lr_p)))

des3 <- svydesign(ids = ~psu, strata = ~stratum, weights = ~wstep3, nest = TRUE, data = dm)
sg <- svyglm(f_glm, design = des3, family = quasibinomial())
sg_est <- {
  co <- summary(sg)$coefficients
  data.frame(term = rownames(co), or = exp(co[, 1]), lo = exp(co[, 1] - 1.96 * co[, 2]),
             hi = exp(co[, 1] + 1.96 * co[, 2]), p = co[, 4])
}
g_est <- {
  co <- summary(g1)$coefficients
  data.frame(term = rownames(co), or = exp(co[, 1]), lo = exp(co[, 1] - 1.96 * co[, 2]),
             hi = exp(co[, 1] + 1.96 * co[, 2]), p = co[, 4])
}
mk <- function(e, term) { r <- e[e$term == term, ]
  if (nrow(r) == 0) "" else sprintf("%.2f (%.2f \u2013 %.2f)%s", r$or, r$lo, r$hi, stars(r$p)) }
s2 <- list()
for (L in layout) {
  v <- L[[2]]
  terms <- if (v == "waist_c") "waist_c" else paste0(v, levels(dm[[v]])[-1])
  labs  <- if (v == "waist_c") "Per 1 cm increase" else levels(dm[[v]])[-1]
  for (i in seq_along(terms))
    s2[[length(s2) + 1]] <- data.frame(Characteristic = if (i == 1) L[[1]] else "", Level = labs[i],
      GLMM_full = mk(keyf, terms[i]), GLM_single_level = mk(g_est, terms[i]),
      Survey_logistic = mk(sg_est, terms[i]))
}
s2 <- do.call(rbind, s2)
write.csv(s2, file.path(OUT_DIR, "S2_table_sensitivity.csv"), row.names = FALSE, fileEncoding = "UTF-8")
store_result("svyglm_or", lapply(split(sg_est, sg_est$term), function(x) as.list(round(x[, -1], 4))))
store_result("glm_or", lapply(split(g_est, g_est$term), function(x) as.list(round(x[, -1], 4))))

# ---- S3 Table: marital status, age and hypertension (reviewer comment 8) ---------------------------
dm$age3 <- cut(dm$age_num, c(17, 29, 44, 69), labels = c("18\u201329", "30\u201344", "45\u201369"))
des3 <- update(des3, age3 = dm$age3)
mar <- list()
m_crude <- svyglm(htn ~ marital_f, des3, family = quasibinomial())
m_age   <- svyglm(htn ~ marital_f + age_grp, des3, family = quasibinomial())
m_as    <- svyglm(htn ~ marital_f + age_grp + sex_f, des3, family = quasibinomial())
m_full  <- svyglm(f_glm, des3, family = quasibinomial())
or1 <- function(m, term) { co <- summary(m)$coefficients[term, ]; c(or = exp(co[1]), lo = exp(co[1] - 1.96 * co[2]),
                                                                  hi = exp(co[1] + 1.96 * co[2]), p = co[4]) }
sm <- rbind(
  data.frame(Model = "Crude", Category = "Single", t(or1(m_crude, "marital_fSingle"))),
  data.frame(Model = "Crude", Category = "Formerly married", t(or1(m_crude, "marital_fFormerly married"))),
  data.frame(Model = "Adjusted for age", Category = "Single", t(or1(m_age, "marital_fSingle"))),
  data.frame(Model = "Adjusted for age", Category = "Formerly married", t(or1(m_age, "marital_fFormerly married"))),
  data.frame(Model = "Adjusted for age and sex", Category = "Single", t(or1(m_as, "marital_fSingle"))),
  data.frame(Model = "Adjusted for age and sex", Category = "Formerly married", t(or1(m_as, "marital_fFormerly married"))),
  data.frame(Model = "Fully adjusted (survey logistic)", Category = "Single", t(or1(m_full, "marital_fSingle"))),
  data.frame(Model = "Fully adjusted (survey logistic)", Category = "Formerly married", t(or1(m_full, "marital_fFormerly married")))
)
rownames(sm) <- NULL
agedist <- svyby(~age3, ~marital_f, des3, svymean)
agedist <- data.frame(Marital = agedist$marital_f, `18-29` = 100 * agedist[["age318\u201329"]],
                      `30-44` = 100 * agedist[["age330\u201344"]], `45-69` = 100 * agedist[["age345\u201369"]], check.names = FALSE)
prev_age <- svyby(~I(htn == 1), ~marital_f + age3, des3, svyciprop, vartype = "ci", method = "logit")
prev_age <- data.frame(Marital = prev_age$marital_f, Age = prev_age$age3, Prevalence = 100 * prev_age[[3]],
                       lo = 100 * prev_age[[4]], hi = 100 * prev_age[[5]],
                       n = as.integer(table(dm$marital_f, dm$age3)[cbind(as.character(prev_age$marital_f), as.character(prev_age$age3))]))
write.csv(sm, file.path(OUT_DIR, "S3a_marital_or.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(agedist, file.path(OUT_DIR, "S3b_marital_age_distribution.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(prev_age, file.path(OUT_DIR, "S3c_marital_by_age_prevalence.csv"), row.names = FALSE, fileEncoding = "UTF-8")
store_result("marital_or", split(sm, paste(sm$Model, sm$Category, sep = " | ")) |> lapply(function(x) as.list(round(x[, 3:6], 3))))
store_result("marital_age_dist", split(agedist, agedist$Marital) |> lapply(function(x) as.list(round(x[, -1], 1))))
print(sm, digits = 3); print(agedist, digits = 3); print(prev_age, digits = 3)

cat("\nTable 2:\n"); print(t2, row.names = FALSE)
