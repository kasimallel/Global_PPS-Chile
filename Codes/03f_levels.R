# =============================================================================
# 03f_levels.R — how much of the BETWEEN-hospital and WITHIN-hospital variance is explained,
# and by which factors (Figure 3B).
# Full multilevel logistic models (latent scale). The fixed-effect linear predictor eta is split into
#   between-hospital part: variance of hospital-wave means of eta
#   within-hospital part:  variance of deviations of eta from their hospital-wave mean
# Unexplained between = sigma2_hospital + sigma2_hospital x wave; unexplained within = sigma2_patient + pi^2/3.
# Each factor group's share at a level = cov(eta_group, eta) at that level (covariance partition; the
# group contributions sum exactly to the explained variance at that level).
# Level share = level total / (between total + within total).
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(lme4)})
setwd("/Users/kasimallelhenriquez/Dropbox/B_Projects/0_PUC/PPS_Chile/All years/analysis")
rx <- readRDS("data/rx.rds"); pt <- readRDS("data/pt.rds"); hosp <- readRDS("data/hosp.rds")
hv <- hosp %>% select(hosp, year, sector, subtype, teaching, region) %>% mutate(subtype2 = ifelse(subtype == "Tertiary care hospital", "Tertiary", "Other"))
prep <- function(d) d %>% left_join(hv, by = c("hosp","year")) %>% mutate(fyear = factor(year), hy = paste(hosp, year),
  age_grp = coalesce(age_grp, "Adult 18-64 y"), sex = coalesce(sex, "Unknown"), ward_type = as.character(ward_type))
abx <- prep(rx %>% filter(is_abx)) %>% mutate(access = as.integer(aware == "Access"), targeted = coalesce(as.integer(treatment == "TARGETED"), 0L))
pa <- prep(pt %>% filter(any_abx)) %>% mutate(reserve = as.integer(any_reserve), targeted = as.integer(targeted))
grp <- list(`Survey wave` = "fyear", `Age and sex` = c("age_grp","sex"), `Ward type` = "ward_type",
            `Indication and intent` = c("ind_grp","targeted"), `Hospital characteristics` = c("sector","subtype2","teaching","region"))
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
levels_partition <- function(d, resp, re) {
  fo <- as.formula(paste(resp, "~", paste(c(unlist(grp), re), collapse = " + ")))
  m <- glmer(fo, d, binomial, control = ctrl, nAGQ = 0)
  # full design matrix with coefficients mapped by name (glmer drops rank-deficient columns)
  X <- model.matrix(as.formula(paste("~", paste(unlist(grp), collapse = " + "))), d); asg <- attr(X, "assign")
  trm <- attr(terms(as.formula(paste("~", paste(unlist(grp), collapse = " + ")))), "term.labels")
  b <- setNames(rep(0, ncol(X)), colnames(X)); fe <- fixef(m); b[names(fe)[names(fe) %in% colnames(X)]] <- fe[names(fe) %in% colnames(X)]
  eta_g <- sapply(grp, function(vars) { idx <- which(c("(Intercept)", trm)[asg + 1] %in% vars); as.vector(X[, idx, drop = FALSE] %*% b[idx]) })
  eta <- rowSums(eta_g); cl <- d$hy
  mb <- ave(eta, cl); mg <- apply(eta_g, 2, function(z) ave(z, cl))
  cov_b <- apply(mg, 2, function(z) cov(z, mb)); cov_w <- apply(eta_g - mg, 2, function(z) cov(z, eta - mb))
  v <- as.data.frame(VarCorr(m)); un_b <- sum(v$vcov[v$grp %in% c("hosp","hosp:year")]); un_w <- sum(v$vcov[v$grp == "pid"]) + pi^2/3
  tb <- sum(cov_b) + un_b; tw <- sum(cov_w) + un_w
  bind_rows(tibble(level = "Between hospitals", component = c(names(cov_b), "Unexplained"), share = 100 * c(cov_b, un_b) / tb, level_share = 100 * tb / (tb + tw)),
            tibble(level = "Within hospitals", component = c(names(cov_w), "Unexplained"), share = 100 * c(cov_w, un_w) / tw, level_share = 100 * tw / (tb + tw)))
}
out <- bind_rows(levels_partition(abx, "access", c("(1|hosp)","(1|hosp:year)","(1|pid)")) %>% mutate(outcome = "Access share of prescriptions"),
                 levels_partition(pa, "reserve", c("(1|hosp)","(1|hosp:year)")) %>% mutate(outcome = "Treated patients receiving a Reserve agent"))
write.csv(out, "output/variance_levels_explained.csv", row.names = FALSE)
print(out %>% mutate(across(where(is.numeric), ~ round(.x, 1))), n = 40)
