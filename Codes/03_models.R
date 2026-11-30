# =============================================================================
# 03_models.R — multilevel models, ICC/MOR, Shapley variance decomposition,
#               within- vs between-hospital decomposition of temporal change
# -----------------------------------------------------------------------------
# Random-effects structure (all outcomes): (1|hosp) + (1|hosp:year)
#   sigma2_H  = persistent between-hospital variance (stable across waves)
#   sigma2_HY = hospital-by-wave variance (hospital deviations that change between waves)
# Prescription-level models add (1|pid) (patient) — prescriptions nested in patients.
# Latent-scale variance for logistic models: pi^2/3 (Nakagawa & Schielzeth).
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(lme4)})
setwd("/Users/kasimallelhenriquez/Dropbox/B_Projects/0_PUC/PPS_Chile/All years/analysis")
rx <- readRDS("data/rx.rds"); pt <- readRDS("data/pt.rds"); cell <- readRDS("data/cell.rds"); hosp <- readRDS("data/hosp.rds")
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
adult_cells <- c("Adult medical","Adult surgical","Adult ICU","Haematology-oncology/transplant")

hv <- hosp %>% select(hosp, year, sector, subtype, teaching, region, pattern, all_wards)
cell <- cell %>% filter(patients > 0) %>% left_join(hv, by = c("hosp","year")) %>%
  mutate(fyear = factor(year), hy = paste(hosp, year), cid = row_number(),
         subtype2 = ifelse(subtype == "Tertiary care hospital", "Tertiary", "Other"))
abx <- rx %>% filter(is_abx) %>% left_join(hv, by = c("hosp","year")) %>%
  mutate(fyear = factor(year), hy = paste(hosp, year), subtype2 = ifelse(subtype == "Tertiary care hospital", "Tertiary", "Other"), access = as.integer(aware == "Access"),
         watchres = as.integer(aware %in% c("Watch","Reserve")), stoprev = as.integer(stopreview == "Yes"),
         targeted = coalesce(as.integer(treatment == "TARGETED"), 0L), age_grp = factor(coalesce(age_grp, "Adult 18-64 y")),  # 21 Rx with missing intent -> empirical
         ind_grp = factor(ind_grp, c("Community-acquired infection","Healthcare-associated infection","Surgical prophylaxis","Medical prophylaxis","Other/unknown")),
         sex = coalesce(sex, "Unknown"))
pa <- pt %>% filter(any_abx) %>% left_join(hv, by = c("hosp","year")) %>%
  mutate(fyear = factor(year), hy = paste(hosp, year), age_grp = factor(coalesce(age_grp, "Adult 18-64 y")),
         ind_grp = factor(ind_grp, levels(abx$ind_grp)), sex = coalesce(sex, "Unknown"),
         multi = as.integer(n_abx >= 2), reserve = as.integer(any_reserve), targeted = as.integer(targeted))

or_tab <- function(m, model, outcome) {
  b <- fixef(m); se <- sqrt(diag(as.matrix(vcov(m))))
  tibble(outcome = outcome, model = model, term = names(b), est = exp(b), lo = exp(b - 1.96*se), hi = exp(b + 1.96*se),
         p = 2 * pnorm(-abs(b/se)))
}
vc <- function(m) { v <- as.data.frame(VarCorr(m)); setNames(v$vcov, v$grp) }
mor <- function(s2) exp(sqrt(2 * s2) * qnorm(0.75))
lin_var <- function(m) var(as.vector(model.matrix(m) %*% fixef(m)))
r2_parts <- function(m, resid = pi^2/3) {   # latent-scale variance partition
  v <- vc(m); f <- lin_var(m); tot <- f + sum(v) + resid
  c(fixed = f/tot, hospital = unname(v["hosp"])/tot, hosp_wave = unname(v["hosp:year"])/tot,
    patient = ifelse("pid" %in% names(v), unname(v["pid"])/tot, 0), residual = resid/tot,
    icc_hosp = (unname(v["hosp"]) + unname(v["hosp:year"])) / (sum(v[c("hosp","hosp:year")]) + resid))
}

# ------------------------------------------------------------------------------------
# A. PREVALENCE of antibiotic use (ward-type cells within hospital-waves; binomial)
#    Patient-level covariates are not available for untreated patients (Global-PPS design),
#    so adjustment is limited to ward type and hospital characteristics.
# ------------------------------------------------------------------------------------
fA0 <- glmer(cbind(n_abx, patients - n_abx) ~ 1 + (1|hosp) + (1|hosp:year) + (1|cid), cell, binomial, control = ctrl)
fA1 <- update(fA0, . ~ . + fyear)
fA2 <- update(fA1, . ~ . + ward_type)
fA3 <- update(fA2, . ~ . + sector + subtype2 + teaching + region)
# within-hospital (hospital fixed effects) vs marginal year effects
fA2fe <- glmer(cbind(n_abx, patients - n_abx) ~ fyear + ward_type + factor(hosp) + (1|cid), cell, binomial, control = ctrl)

# ------------------------------------------------------------------------------------
# B. ACCESS vs non-Access (prescription level, antibiotic prescriptions)
# ------------------------------------------------------------------------------------
fB0 <- glmer(access ~ 1 + (1|hosp) + (1|hosp:year) + (1|pid), abx, binomial, control = ctrl)
fB1 <- update(fB0, . ~ . + fyear)
fB2 <- update(fB1, . ~ . + age_grp + sex)
fB3 <- update(fB2, . ~ . + ward_type)
fB4 <- update(fB3, . ~ . + ind_grp + targeted)
fB5 <- update(fB4, . ~ . + sector + subtype2 + teaching + region)
fBfe <- glmer(access ~ fyear + age_grp + sex + ward_type + ind_grp + targeted + factor(hosp) + (1|pid), abx, binomial, control = ctrl)

# ------------------------------------------------------------------------------------
# C. RESERVE use (patient level), D. >=2 antibiotics (patient level),
# E. DDDs/day (adult patients on adult wards; log-normal LMM), F. stop/review date (Rx level)
# ------------------------------------------------------------------------------------
covP <- ~ fyear + age_grp + sex + ward_type + ind_grp + targeted
fC <- glmer(update(covP, reserve ~ . + (1|hosp) + (1|hosp:year)), pa, binomial, control = ctrl)
fC0 <- glmer(reserve ~ 1 + (1|hosp) + (1|hosp:year), pa, binomial, control = ctrl)
fD <- glmer(update(covP, multi ~ . + (1|hosp) + (1|hosp:year)), pa, binomial, control = ctrl)
fD0 <- glmer(multi ~ 1 + (1|hosp) + (1|hosp:year), pa, binomial, control = ctrl)
pad <- pa %>% filter(!is.na(ddd_day), ddd_day > 0, !is.na(age), age >= 18, ward_type %in% adult_cells) %>% mutate(ward_type = droplevels(ward_type), age_grp = droplevels(age_grp))
fE <- lmer(log(ddd_day) ~ fyear + age_grp + sex + ward_type + ind_grp + targeted + (1|hosp) + (1|hosp:year), pad, REML = TRUE)
fE0 <- lmer(log(ddd_day) ~ 1 + (1|hosp) + (1|hosp:year), pad, REML = TRUE)
fF <- glmer(stoprev ~ fyear + age_grp + sex + ward_type + ind_grp + targeted + (1|hosp) + (1|hosp:year) + (1|pid), abx, binomial, control = ctrl)
fF0 <- glmer(stoprev ~ 1 + (1|hosp) + (1|hosp:year) + (1|pid), abx, binomial, control = ctrl)

# ------------------------------------------------------------------------------------
# (random-slope LRTs and cluster-robust comparison: see 03b_decomposition.R)
# Tables of effects
# ------------------------------------------------------------------------------------
ors <- bind_rows(
  or_tab(fA1, "Unadjusted", "Antibiotic prevalence"), or_tab(fA2, "Adjusted (ward type)", "Antibiotic prevalence"),
  or_tab(fA3, "Adjusted (+hospital)", "Antibiotic prevalence"), or_tab(fA2fe, "Within-hospital (hospital FE)", "Antibiotic prevalence"),
  or_tab(fB1, "Unadjusted", "Access prescription"), or_tab(fB4, "Adjusted (case-mix)", "Access prescription"),
  or_tab(fB5, "Adjusted (+hospital)", "Access prescription"), or_tab(fBfe, "Within-hospital (hospital FE)", "Access prescription"),
  or_tab(fC, "Adjusted (case-mix)", "Any Reserve (patient)"), or_tab(fD, "Adjusted (case-mix)", ">=2 antibiotics (patient)"),
  or_tab(fF, "Adjusted (case-mix)", "Stop/review documented"),
  { b <- fixef(fE); se <- sqrt(diag(as.matrix(vcov(fE)))); tibble(outcome = "DDDs/day per adult patient (ratio)", model = "Adjusted (case-mix)",
     term = names(b), est = exp(b), lo = exp(b-1.96*se), hi = exp(b+1.96*se), p = 2*pnorm(-abs(b/se))) })
write.csv(ors, "output/model_effects.csv", row.names = FALSE)

# variance components, ICC, MOR, PCV (sequential models)
seq_models <- list(A0 = fA0, A1 = fA1, A2 = fA2, A3 = fA3, B0 = fB0, B1 = fB1, B2 = fB2, B3 = fB3, B4 = fB4, B5 = fB5,
                   C0 = fC0, C = fC, D0 = fD0, D = fD, F0 = fF0, F = fF)
vtab <- bind_rows(lapply(names(seq_models), function(n) { m <- seq_models[[n]]; v <- vc(m)
  tibble(model = n, s2_hosp = v["hosp"], s2_hy = v["hosp:year"], s2_pid = ifelse("pid" %in% names(v), v["pid"], NA),
         s2_cell = ifelse("cid" %in% names(v), v["cid"], NA), mor_hosp = mor(v["hosp"] + v["hosp:year"]),
         icc_hosp = r2_parts(m)["icc_hosp"], r2_fixed = r2_parts(m)["fixed"], aic = AIC(m)) }))
vE <- vc(fE); vE0 <- vc(fE0)
vtab <- bind_rows(vtab, tibble(model = c("E0","E"), s2_hosp = c(vE0["hosp"], vE["hosp"]), s2_hy = c(vE0["hosp:year"], vE["hosp:year"]),
  icc_hosp = c(sum(vE0[1:2])/sum(vE0), sum(vE[c("hosp","hosp:year")])/sum(vE))))
write.csv(vtab, "output/variance_components.csv", row.names = FALSE)

# Shapley decomposition: see 03c_shapley.R
# ------------------------------------------------------------------------------------
# Wave-specific between-hospital heterogeneity (separate null + case-mix models per wave)
# ------------------------------------------------------------------------------------
het <- bind_rows(lapply(c(2015, 2017, 2025), function(y) {
  a <- abx %>% filter(year == y); c0 <- cell %>% filter(year == y)
  m1 <- glmer(access ~ age_grp + sex + ward_type + ind_grp + targeted + (1|hosp) + (1|pid), a, binomial, control = ctrl)
  m2 <- glmer(cbind(n_abx, patients - n_abx) ~ ward_type + (1|hosp) + (1|cid), c0, binomial, control = ctrl)
  tibble(year = y, n_hosp = n_distinct(a$hosp),
         s2_access = vc(m1)["hosp"], mor_access = mor(vc(m1)["hosp"]),
         s2_prev = vc(m2)["hosp"], mor_prev = mor(vc(m2)["hosp"])) }))
write.csv(het, "output/heterogeneity_by_wave.csv", row.names = FALSE)

# ------------------------------------------------------------------------------------
# Risk-standardised hospital Access share (indirect standardisation, case-mix model fB4
# without hospital effects): RS = O/E x national mean. 95% CI from Poisson approximation on O.
# ------------------------------------------------------------------------------------
abx$p_exp <- plogis(predict(fB4, re.form = NA))
rs <- abx %>% group_by(hosp, year) %>% summarise(n = n(), O = sum(access), E = sum(p_exp), .groups = "drop") %>%
  group_by(year) %>% mutate(nat = sum(O) / sum(n) * 100) %>% ungroup() %>%
  mutate(obs = 100 * O / n, rs = O / E * nat, rs_lo = qchisq(0.025, 2*O)/2 / E * nat, rs_hi = qchisq(0.975, 2*(O+1))/2 / E * nat) %>%
  left_join(hosp %>% select(hosp, year, hcode, pattern), by = c("hosp","year"))
saveRDS(rs, "output/risk_standardised_access.rds")
write.csv(rs %>% select(-hosp), "output/risk_standardised_access.csv", row.names = FALSE)

# Decomposition of temporal change, prevalence interaction models, slope LRTs and the
# clustering comparison are in 03b_decomposition.R (split out so that each step can be rerun alone).
cat("03_models done\n")
