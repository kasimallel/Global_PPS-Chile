# =============================================================================
# 03d_stopreview.R — stop/review documentation model without a patient random effect.
# The prescription-level model with (1|patient) was degenerate (patient variance ~745): stop/review
# documentation is almost always identical for all prescriptions of a patient (quasi-separation).
# Specification: prescription level, (1|hosp) + (1|hosp:year); wave + case-mix.
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(lme4)})
setwd("/Users/kasimallelhenriquez/Dropbox/B_Projects/0_PUC/PPS_Chile/All years/analysis")
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
abx <- readRDS("data/rx.rds") %>% filter(is_abx) %>% mutate(fyear = factor(year), stoprev = as.integer(stopreview == "Yes"),
  targeted = coalesce(as.integer(treatment == "TARGETED"), 0L), age_grp = factor(coalesce(age_grp, "Adult 18-64 y")), sex = coalesce(sex, "Unknown"))
m0 <- glmer(stoprev ~ 1 + (1|hosp) + (1|hosp:year), abx, binomial, control = ctrl)
m1 <- glmer(stoprev ~ fyear + age_grp + sex + ward_type + ind_grp + targeted + (1|hosp) + (1|hosp:year), abx, binomial, control = ctrl)
vc <- function(m) { v <- as.data.frame(VarCorr(m)); setNames(v$vcov, v$grp) }
mor <- function(s2) exp(sqrt(2 * s2) * qnorm(0.75))
b <- fixef(m1); se <- sqrt(diag(as.matrix(vcov(m1))))
out <- list(effects = tibble(term = names(b), OR = exp(b), lo = exp(b - 1.96*se), hi = exp(b + 1.96*se)) %>% filter(grepl("fyear", term)),
  vc = bind_rows(lapply(list(null = m0, adjusted = m1), function(m) { v <- vc(m); tibble(s2_hosp = v["hosp"], s2_hy = v["hosp:year"],
     icc = sum(v) / (sum(v) + pi^2/3), icc_persistent = v["hosp"] / (sum(v) + pi^2/3), mor = mor(sum(v))) }), .id = "model"))
saveRDS(out, "output/stopreview_model.rds"); print(out)
