# =============================================================================
# 03b_decomposition.R — (i) prevalence models with wave x ward-group interaction,
# (ii) random-slope likelihood-ratio tests, (iii) clustering comparison,
# (iv) Oaxaca–Blinder (Fairlie-type) composition decomposition, (v) Kitagawa decomposition.
#
# Why (i): crude prevalence rose on adult general wards but fell in ICUs and neonatal units
# (output/stratified_wardtype.csv). A model with one common wave effect averages these opposite
# movements on the logit scale across ward-type cells and is therefore mis-specified for the
# national question; wave effects are estimated separately by ward group.
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(lme4); library(sandwich)})
setwd("/Users/kasimallelhenriquez/Dropbox/B_Projects/0_PUC/PPS_Chile/All years/analysis")
rx <- readRDS("data/rx.rds"); pt <- readRDS("data/pt.rds"); cell <- readRDS("data/cell.rds"); hosp <- readRDS("data/hosp.rds")
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
grp <- function(w) case_when(w %in% c("Adult medical","Adult surgical","Haematology-oncology/transplant") ~ "Adult non-ICU",
                             w == "Adult ICU" ~ "Adult ICU", w %in% c("Paediatric medical","Paediatric surgical","Paediatric ICU") ~ "Paediatric",
                             TRUE ~ "Neonatal")
cell <- cell %>% filter(patients > 0) %>% mutate(fyear = factor(year), cid = row_number(), wgrp = factor(grp(ward_type), c("Adult non-ICU","Adult ICU","Paediatric","Neonatal")))

# (i) prevalence: wave x ward-group interaction (random effects as in 03_models.R)
fI <- glmer(cbind(n_abx, patients - n_abx) ~ wgrp * fyear + ward_type + (1|hosp) + (1|hosp:year) + (1|cid), cell, binomial, control = ctrl)
fIfe <- glmer(cbind(n_abx, patients - n_abx) ~ wgrp * fyear + ward_type + factor(hosp) + (1|cid), cell, binomial, control = ctrl)
fC <- glmer(cbind(n_abx, patients - n_abx) ~ fyear + ward_type + (1|hosp) + (1|hosp:year) + (1|cid), cell, binomial, control = ctrl)
lrt_inter <- anova(fC, fI)
wave_or <- function(m, label) {
  b <- fixef(m); V <- as.matrix(vcov(m)); out <- list()
  for (g in levels(cell$wgrp)) for (y in c("2017","2025")) {
    L <- setNames(rep(0, length(b)), names(b)); L[paste0("fyear", y)] <- 1
    it <- paste0("wgrp", g, ":fyear", y); if (it %in% names(b)) L[it] <- 1
    est <- sum(L * b); se <- sqrt(as.numeric(t(L) %*% V %*% L))
    out[[length(out) + 1]] <- tibble(model = label, ward_group = g, contrast = paste(y, "vs 2015"), OR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))
  }
  bind_rows(out)
}
prev_int <- bind_rows(wave_or(fI, "Random hospital effects"), wave_or(fIfe, "Within-hospital (hospital FE)"))
write.csv(prev_int, "output/prevalence_wave_by_wardgroup.csv", row.names = FALSE)

# (ii) random slopes for the 2025 wave
abx <- rx %>% filter(is_abx) %>% mutate(fyear = factor(year), access = as.integer(aware == "Access"),
  targeted = coalesce(as.integer(treatment == "TARGETED"), 0L), age_grp = factor(coalesce(age_grp, "Adult 18-64 y")),
  ind_grp = factor(ind_grp), sex = coalesce(sex, "Unknown"))
fA2 <- glmer(cbind(n_abx, patients - n_abx) ~ fyear + ward_type + (1|hosp) + (1|hosp:year) + (1|cid), cell, binomial, control = ctrl)
fA2s <- glmer(cbind(n_abx, patients - n_abx) ~ fyear + ward_type + (1 + I(year == 2025)|hosp) + (1|hosp:year) + (1|cid), cell, binomial, control = ctrl)
fB4 <- glmer(access ~ fyear + age_grp + sex + ward_type + ind_grp + targeted + (1|hosp) + (1|hosp:year) + (1|pid), abx, binomial, control = ctrl, nAGQ = 0)
fBs <- glmer(access ~ fyear + age_grp + sex + ward_type + ind_grp + targeted + (1 + I(year == 2025)|hosp) + (1|hosp:year) + (1|pid), abx, binomial, control = ctrl, nAGQ = 0)
slopes <- tibble(outcome = c("Antibiotic prevalence", "Access prescription"),
  chisq = c(anova(fA2, fA2s)$Chisq[2], anova(fB4, fBs)$Chisq[2]), df = c(anova(fA2, fA2s)$Df[2], anova(fB4, fBs)$Df[2]),
  p = c(anova(fA2, fA2s)$`Pr(>Chisq)`[2], anova(fB4, fBs)$`Pr(>Chisq)`[2]),
  slope_sd = c(attr(VarCorr(fA2s)$hosp, "stddev")[2], attr(VarCorr(fBs)$hosp, "stddev")[2]))
write.csv(slopes, "output/random_slope_tests.csv", row.names = FALSE)

# (iii) does ignoring clustering change inference? single-level GLM, naive vs cluster-robust SE
gA <- glm(cbind(n_abx, patients - n_abx) ~ wgrp * fyear + ward_type, cell, family = binomial)
gB <- glm(access ~ fyear + age_grp + sex + ward_type + ind_grp + targeted, abx, family = binomial)
cl <- function(g, lab) { b <- coef(g); b <- b[!is.na(b)]          # drop aliased (nested) terms
  tibble(model = lab, term = names(b), OR = exp(b), se_naive = sqrt(diag(vcov(g)))[names(b)],
         se_cluster = sqrt(diag(vcovCL(g, cluster = ~ hosp)))[names(b)]) %>% mutate(inflation = se_cluster / se_naive) }
clus <- bind_rows(cl(gA, "Prevalence"), cl(gB, "Access")) %>% filter(grepl("fyear", term))
write.csv(clus, "output/clustering_se_comparison.csv", row.names = FALSE)

# (iv) Oaxaca–Blinder / Fairlie composition decomposition (Access, Reserve)
# 'Unknown' sex occurs only in 2025 (n = 150 Rx) -> those rows excluded from this decomposition.
pa <- pt %>% filter(any_abx) %>% mutate(age_grp = factor(coalesce(age_grp, "Adult 18-64 y")), ind_grp = factor(ind_grp),
  reserve = as.integer(any_reserve), targeted = as.integer(targeted))
covs <- c("age_grp","sex","ward_type","ind_grp","targeted")
ob <- function(d0, d1, resp) {
  fo <- as.formula(paste(resp, "~", paste(covs, collapse = "+")))
  m0 <- glm(fo, d0, family = binomial); m1 <- glm(fo, d1, family = binomial)
  P <- function(m, d) mean(predict(m, newdata = d, type = "response"))
  tot <- mean(d1[[resp]]) - mean(d0[[resp]]); comp <- 0.5 * ((P(m0, d1) - P(m0, d0)) + (P(m1, d1) - P(m1, d0)))
  c(total = 100 * tot, composition = 100 * comp, within = 100 * (tot - comp))
}
prep <- function(d) d %>% filter(!is.na(sex), sex != "Unknown") %>% mutate(sex = factor(sex), ward_type = droplevels(factor(ward_type)))
ob_boot <- function(dat, resp, y0, y1, B = 500) {
  dat <- prep(dat) %>% filter(year %in% c(y0, y1))
  # restrict to ward types present in both waves (needed for counterfactual prediction)
  keep <- intersect(unique(dat$ward_type[dat$year == y0]), unique(dat$ward_type[dat$year == y1])); dat <- dat %>% filter(ward_type %in% keep) %>% mutate(ward_type = droplevels(ward_type))
  sp <- split(dat, dat$hosp); H <- names(sp)
  est <- ob(dat[dat$year == y0, ], dat[dat$year == y1, ], resp)
  bs <- t(replicate(B, { d <- bind_rows(sp[sample(H, replace = TRUE)])
    tryCatch(suppressWarnings(ob(d[d$year == y0, ], d[d$year == y1, ], resp)), error = function(e) rep(NA, 3)) }))
  tibble(component = names(est), est = est, lo = apply(bs, 2, quantile, .025, na.rm = TRUE), hi = apply(bs, 2, quantile, .975, na.rm = TRUE),
         n_failed = sum(is.na(bs[, 1])))
}
set.seed(7)
obres <- bind_rows(
  ob_boot(abx, "access", 2015, 2025) %>% mutate(outcome = "Access share of prescriptions", contrast = "2015-2025"),
  ob_boot(abx, "access", 2017, 2025) %>% mutate(outcome = "Access share of prescriptions", contrast = "2017-2025"),
  ob_boot(pa, "reserve", 2015, 2025) %>% mutate(outcome = "Patients receiving Reserve", contrast = "2015-2025"),
  ob_boot(pa, "reserve", 2017, 2025) %>% mutate(outcome = "Patients receiving Reserve", contrast = "2017-2025"))
write.csv(obres, "output/oaxaca_composition.csv", row.names = FALSE)

# (v) Kitagawa decomposition of crude prevalence by ward type
kit <- function(y0, y1) {
  a <- cell %>% filter(year %in% c(y0, y1)) %>% group_by(year, ward_type) %>% summarise(N = sum(patients), n = sum(n_abx), .groups = "drop") %>%
    group_by(year) %>% mutate(share = N / sum(N), rate = n / N) %>% ungroup() %>% select(year, ward_type, share, rate) %>%
    pivot_wider(names_from = year, values_from = c(share, rate), values_fill = 0)
  s0 <- a[[paste0("share_", y0)]]; s1 <- a[[paste0("share_", y1)]]; r0 <- a[[paste0("rate_", y0)]]; r1 <- a[[paste0("rate_", y1)]]
  c(total = 100 * (sum(s1*r1) - sum(s0*r0)), ward_mix = 100 * sum((s1 - s0) * (r0 + r1)/2), within_ward = 100 * sum((r1 - r0) * (s0 + s1)/2))
}
kitres <- rbind(`2015-2025` = kit(2015, 2025), `2017-2025` = kit(2017, 2025), `2015-2017` = kit(2015, 2017))
write.csv(kitres, "output/kitagawa_prevalence.csv")
print(prev_int); print(lrt_inter); print(slopes); print(clus); print(obres); print(kitres)
