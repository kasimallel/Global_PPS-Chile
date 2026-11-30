# =============================================================================
# 03e_explained.R — factor-specific explanations for Figure 3
# (1) Detailed Oaxaca–Blinder decomposition (linear probability model, pooled coefficients,
#     Neumark 1988) of the 2015–2025 change in Access share (prescriptions) and Reserve use
#     (treated patients): composition contribution of each factor group + within-stratum change.
#     Hospital-cluster bootstrap 95% CIs (500 replicates).
# (2) Shapley decomposition of the between-hospital variance explained by each factor group:
#     v(S) = 1 - sigma2_hospital(S) / sigma2_hospital(null), sigma2_hospital = hospital + hospital x wave
#     variance from GLMMs (nAGQ = 0), groups = wave, age and sex, ward type, indication and intent,
#     hospital characteristics.
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(lme4)})
setwd("/Users/kasimallelhenriquez/Dropbox/B_Projects/0_PUC/PPS_Chile/All years/analysis")
rx <- readRDS("data/rx.rds"); pt <- readRDS("data/pt.rds"); hosp <- readRDS("data/hosp.rds")
hv <- hosp %>% select(hosp, year, sector, subtype, teaching, region) %>% mutate(subtype2 = ifelse(subtype == "Tertiary care hospital", "Tertiary", "Other"))
abx <- rx %>% filter(is_abx) %>% left_join(hv, by = c("hosp","year")) %>% mutate(access = as.integer(aware == "Access"),
  targeted = coalesce(as.integer(treatment == "TARGETED"), 0L), age_grp = coalesce(age_grp, "Adult 18-64 y"), sex = coalesce(sex, "Unknown"),
  ward_type = as.character(ward_type), fyear = factor(year))
pa <- pt %>% filter(any_abx) %>% left_join(hv, by = c("hosp","year")) %>% mutate(reserve = as.integer(any_reserve), targeted = as.integer(targeted),
  age_grp = coalesce(age_grp, "Adult 18-64 y"), sex = coalesce(sex, "Unknown"), ward_type = as.character(ward_type), fyear = factor(year))
groups <- list(`Indication` = "ind_grp", `Ward type` = "ward_type", `Age and sex` = c("age_grp", "sex"), `Treatment intent` = "targeted")

# ---- (1) detailed Oaxaca–Blinder (LPM, pooled coefficients) ----
detail <- function(d, resp) {
  d <- d %>% filter(year %in% c(2015, 2025))
  X <- model.matrix(as.formula(paste("~", paste(unlist(groups), collapse = "+"))), d)
  b <- coef(lm(d[[resp]] ~ X - 1)); b[is.na(b)] <- 0
  m1 <- colMeans(X[d$year == 2025, , drop = FALSE]); m0 <- colMeans(X[d$year == 2015, , drop = FALSE])
  tot <- mean(d[[resp]][d$year == 2025]) - mean(d[[resp]][d$year == 2015])
  comp <- sapply(groups, function(g) { idx <- unlist(lapply(g, function(v) grep(paste0("^", v), colnames(X)))); sum((m1[idx] - m0[idx]) * b[idx]) })
  100 * c(Total = tot, comp, `Within strata` = tot - sum(comp))
}
boot_detail <- function(d, resp, B = 500) {
  est <- detail(d, resp); sp <- split(d, d$hosp); H <- names(sp)
  bs <- t(replicate(B, tryCatch(detail(bind_rows(sp[sample(H, replace = TRUE)]), resp), error = function(e) rep(NA, length(est)))))
  tibble(component = names(est), est = est, lo = apply(bs, 2, quantile, .025, na.rm = TRUE), hi = apply(bs, 2, quantile, .975, na.rm = TRUE))
}
set.seed(42)
det <- bind_rows(boot_detail(abx, "access") %>% mutate(outcome = "Access share of prescriptions"),
                 boot_detail(pa, "reserve") %>% mutate(outcome = "Treated patients receiving a Reserve agent"))
write.csv(det, "output/oaxaca_detailed.csv", row.names = FALSE)

# ---- (2) Shapley decomposition of between-hospital variance ----
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
g2 <- c(list(Wave = "fyear"), groups[c("Age and sex","Ward type")], list(`Indication and intent` = c("ind_grp","targeted"),
        `Hospital characteristics` = c("sector","subtype2","teaching","region")))
hshap <- function(d, resp, re) {
  g <- names(g2); subs <- c(list(character(0)), unlist(lapply(seq_along(g), function(k) combn(g, k, simplify = FALSE)), recursive = FALSE))
  kf <- function(S) if (length(S)) paste(sort(S), collapse = "|") else "<none>"
  s2 <- sapply(subs, function(S) { fo <- as.formula(paste(resp, "~", paste(c(if (length(S)) unlist(g2[S]) else "1", re), collapse = " + ")))
    v <- as.data.frame(VarCorr(glmer(fo, d, binomial, control = ctrl, nAGQ = 0))); sum(v$vcov[v$grp %in% c("hosp","hosp:year")]) })
  names(s2) <- sapply(subs, kf); val <- 1 - s2 / s2["<none>"]
  phi <- sapply(g, function(j) { o <- setdiff(g, j); k <- length(g)
    sum(sapply(c(list(character(0)), unlist(lapply(seq_along(o), function(m) combn(o, m, simplify = FALSE)), recursive = FALSE)), function(S)
      factorial(length(S)) * factorial(k - length(S) - 1) / factorial(k) * (val[kf(c(S, j))] - val[kf(S)]))) })
  c(phi, Unexplained = 1 - sum(phi), s2_null = unname(s2["<none>"]))
}
hs <- bind_rows(
  tibble(outcome = "Access share of prescriptions", component = names(x <- hshap(abx, "access", c("(1|hosp)","(1|hosp:year)","(1|pid)"))), value = x),
  tibble(outcome = "Treated patients receiving a Reserve agent", component = names(y <- hshap(pa, "reserve", c("(1|hosp)","(1|hosp:year)"))), value = y))
write.csv(hs, "output/hospital_variance_shapley.csv", row.names = FALSE)
print(det, n = 50); print(hs, n = 50)
