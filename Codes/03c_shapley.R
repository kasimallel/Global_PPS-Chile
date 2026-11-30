# =============================================================================
# 03c_shapley.R (Shapley decomposition; split from 03_models.R) — multilevel models, ICC/MOR, Shapley variance decomposition,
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

pad <- pa %>% filter(!is.na(ddd_day), ddd_day > 0, !is.na(age), age >= 18, ward_type %in% adult_cells) %>% mutate(ward_type = droplevels(ward_type), age_grp = droplevels(age_grp))
# ------------------------------------------------------------------------------------
# SHAPLEY decomposition of explained latent variance across factor groups + hospital share
#   groups: Wave (fyear); Patient (age, sex); Ward (ward type); Indication (indication, targeted)
#   Value function v(S) = variance of the fixed-effect linear predictor of the model with groups S,
#   expressed as a share of the total latent variance of the FULL model (so components sum, with
#   the hospital, hospital-wave, patient and residual shares, to 100%).
#   Submodels fitted with nAGQ = 0 for speed (point estimates essentially identical).
# ------------------------------------------------------------------------------------
shapley <- function(data, resp, groups, re, family = binomial, resid = pi^2/3, lmm = FALSE) {
  g <- names(groups); subsets <- c(list(character(0)), unlist(lapply(1:length(g), function(k) combn(g, k, simplify = FALSE)), recursive = FALSE))
  fit_s <- function(S) { rhs <- paste(c(if (length(S)) unlist(groups[S]) else "1", re), collapse = " + ")
    fo <- as.formula(paste(resp, "~", rhs))
    if (lmm) lmer(fo, data, REML = FALSE) else glmer(fo, data, family, control = ctrl, nAGQ = 0) }
  fits <- lapply(subsets, fit_s); kf <- function(S) if (length(S)) paste(sort(S), collapse = "|") else "<none>"   # R cannot index by an empty name
  key <- sapply(subsets, kf)
  full <- fits[[length(fits)]]; v <- vc(full); if (lmm) resid <- unname(v["Residual"])
  tot <- lin_var(full) + sum(v[names(v) != "Residual"]) + resid
  val <- setNames(sapply(fits, lin_var) / tot, key); val["<none>"] <- 0   # empty set: no fixed-effect variance
  phi <- sapply(g, function(j) { others <- setdiff(g, j); k <- length(g)
    sum(sapply(c(list(character(0)), if (length(others)) unlist(lapply(1:length(others), function(m) combn(others, m, simplify = FALSE)), recursive = FALSE)), function(S) {
      w <- factorial(length(S)) * factorial(k - length(S) - 1) / factorial(k)
      w * (val[kf(c(S, j))] - val[kf(S)]) })) })
  vv <- v[names(v) != "Residual"] / tot
  c(phi, setNames(vv, paste0("RE_", names(vv))), Residual = resid / tot)
}
grpB <- list(Wave = "fyear", Patient = c("age_grp","sex"), Ward = "ward_type", Indication = c("ind_grp","targeted"))
sh <- list(
  `Access prescription` = shapley(abx, "access", grpB, c("(1|hosp)","(1|hosp:year)","(1|pid)")),
  `Any Reserve (patient)` = shapley(pa, "reserve", grpB, c("(1|hosp)","(1|hosp:year)")),
  `>=2 antibiotics (patient)` = shapley(pa, "multi", grpB, c("(1|hosp)","(1|hosp:year)")),
  `Stop/review documented` = shapley(abx, "stoprev", grpB, c("(1|hosp)","(1|hosp:year)","(1|pid)")),
  `DDDs/day (adult patient)` = shapley(pad, "log(ddd_day)", grpB, c("(1|hosp)","(1|hosp:year)"), lmm = TRUE),
  `Antibiotic prevalence (ward level)` = shapley(cell, "cbind(n_abx, patients - n_abx)", list(Wave = "fyear", Ward = "ward_type",
       Hospital_characteristics = c("sector","subtype2","teaching","region")), c("(1|hosp)","(1|hosp:year)","(1|cid)")))
shd <- bind_rows(lapply(names(sh), function(n) tibble(outcome = n, component = names(sh[[n]]), share = unname(sh[[n]]))))
write.csv(shd, "output/shapley_decomposition.csv", row.names = FALSE)

cat("shapley done\n"); print(shd, n = 100)
