# =============================================================================
# 03g_pooled_factors.R — factors associated with AWaRe composition and with antibiotic volume
# Pooled multilevel models across the three waves (2015, 2017, 2025).
#  (1) Access vs non-Access prescription   — logistic GLMM, prescription level
#  (2) Reserve vs non-Reserve prescription — logistic GLMM, prescription level
#  (3) Survey-day DDDs per treated adult   — linear mixed model on log(DDDs); exp(beta) = ratio of geometric means
# Random intercepts: hospital, hospital-by-wave (and patient for prescription-level models).
# Covariates: survey wave, age group, sex, ward function, indication, infection syndrome (treatment
# prescriptions only; prophylaxis and other indications share the reference level, so syndrome effects
# are contrasts among treated infections), treatment intent, hospital sector, type, teaching status, region.
# Output: output/pooled_factors.csv, tables/AppTable_pooled_factors.csv, output/log_03g.txt
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(lme4)})
setwd("/Users/kasimallelhenriquez/Dropbox/B_Projects/0_PUC/PPS_Chile/All years/analysis")
sink("output/log_03g.txt", split = TRUE)
rx <- readRDS("data/rx.rds"); pt <- readRDS("data/pt.rds"); hosp <- readRDS("data/hosp.rds")
hv <- hosp %>% transmute(hosp, year,
  sector = factor(sector, c("Public (SNSS)", "Private", "Other public")),
  tertiary = factor(ifelse(subtype == "Tertiary care hospital", "Tertiary", "Secondary or specialised"), c("Tertiary", "Secondary or specialised")),
  teaching = factor(teaching, c("No", "Yes")),
  region = factor(ifelse(region == "Santiago Metropolitan", "Santiago Metropolitan Region", "Other regions"), c("Santiago Metropolitan Region", "Other regions")))
ward_fn <- function(w) factor(case_when(
  w %in% c("Adult medical", "Paediatric medical", "Neonatal ward") ~ "Medical",
  w %in% c("Adult surgical", "Paediatric surgical") ~ "Surgical",
  w %in% c("Adult ICU", "Paediatric ICU", "Neonatal ICU") ~ "Intensive care",
  w == "Haematology-oncology/transplant" ~ "Haematology-oncology or transplant"),
  c("Medical", "Surgical", "Intensive care", "Haematology-oncology or transplant"))
synd <- function(site, ind) factor(case_when(
  !ind %in% c("Community-acquired infection", "Healthcare-associated infection") ~ "Other site, no defined site or not treatment",
  site == "RESP" ~ "Respiratory", site == "UTI" ~ "Urinary tract", site == "GI" ~ "Gastrointestinal",
  site == "SSTBJ" ~ "Skin, soft tissue, bone and joint", TRUE ~ "Other site, no defined site or not treatment"),
  c("Other site, no defined site or not treatment", "Respiratory", "Urinary tract", "Gastrointestinal", "Skin, soft tissue, bone and joint"))
indf <- function(x) factor(x, c("Community-acquired infection", "Healthcare-associated infection", "Surgical prophylaxis", "Medical prophylaxis", "Other/unknown"))
agef <- function(x) factor(x, c("Adult 18-64 y", "Adult >=65 y", "Child (28 days-17 y)", "Neonate (<28 days)"))

a <- rx %>% filter(is_abx) %>% left_join(hv, by = c("hosp", "year")) %>%
  mutate(wave = factor(year), hy = paste(hosp, year), access = as.integer(aware == "Access"), reserve = as.integer(aware == "Reserve"),
         age = agef(coalesce(age_grp, "Adult 18-64 y")), sex = factor(coalesce(sex, "Unknown"), c("F", "M", "Unknown")),
         ward = ward_fn(ward_type), ind = indf(ind_grp), syn = synd(diag_site, ind_grp),
         intent = factor(ifelse(treatment %in% "TARGETED", "Targeted", "Empirical"), c("Empirical", "Targeted")))
cat("Prescriptions:", nrow(a), " Access:", sum(a$access), " Reserve:", sum(a$reserve), "\n")
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
rhs <- "wave + age + sex + ward + ind + syn + intent + sector + tertiary + teaching + region"
m_acc <- glmer(as.formula(paste("access ~", rhs, "+ (1|hosp) + (1|hosp:year) + (1|pid)")), a, binomial, control = ctrl)
# Reserve: prescription-level model with a patient random effect is degenerate (240 Reserve prescriptions);
# modelled at patient level instead (treated patients receiving >=1 Reserve agent), as in Table 4.
main_site_all <- rx %>% filter(is_abx) %>% count(pid, diag_site) %>% group_by(pid) %>% slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup() %>% select(pid, main_site = diag_site)
pr <- pt %>% filter(any_abx) %>% left_join(hv, by = c("hosp", "year")) %>% left_join(main_site_all, by = "pid") %>%
  mutate(wave = factor(year), reserve = as.integer(any_reserve), age = agef(coalesce(age_grp, "Adult 18-64 y")),
         sex = factor(coalesce(sex, "Unknown"), c("F", "M", "Unknown")), ward = ward_fn(ward_type), ind = indf(ind_grp),
         syn = synd(main_site, ind_grp), intent = factor(ifelse(targeted, "Targeted", "Empirical"), c("Empirical", "Targeted")))
cat("Treated patients:", nrow(pr), " with Reserve:", sum(pr$reserve), "\n"); print(table(pr$age, pr$reserve))
m_res <- glmer(as.formula(paste("reserve ~", gsub("age \\+ ", "age2 + ", rhs), "+ (1|hosp) + (1|hosp:year)")),
               pr %>% mutate(age2 = factor(ifelse(age %in% c("Child (28 days-17 y)", "Neonate (<28 days)"), "<18 years", as.character(age)),
                                           c("Adult 18-64 y", "Adult >=65 y", "<18 years"))), binomial, control = ctrl)
print(summary(m_acc)$varcor); print(summary(m_res)$varcor)
cat("Singular fits:", isSingular(m_acc), isSingular(m_res), "\n")

# Volume: survey-day DDDs per treated adult on adult wards
adult_cells <- c("Adult medical", "Adult surgical", "Adult ICU", "Haematology-oncology/transplant")
main_site <- rx %>% filter(is_abx) %>% count(pid, diag_site, ind_grp) %>% group_by(pid) %>% slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup() %>% select(pid, main_site = diag_site)
p <- pt %>% filter(any_abx, !is.na(age), age >= 18, ward_type %in% adult_cells, !is.na(ddd_day), ddd_day > 0) %>%
  left_join(hv, by = c("hosp", "year")) %>% left_join(main_site, by = "pid") %>%
  mutate(wave = factor(year), age = agef(age_grp), sex = factor(coalesce(sex, "Unknown"), c("F", "M", "Unknown")),
         ward = droplevels(ward_fn(ward_type)), ind = indf(ind_grp), syn = synd(main_site, ind_grp),
         intent = factor(ifelse(targeted, "Targeted", "Empirical"), c("Empirical", "Targeted")))
p$age <- droplevels(p$age)
cat("Treated adults with DDDs:", nrow(p), "; median DDDs", median(p$ddd_day), "\n")
m_ddd <- lmer(as.formula(paste("log(ddd_day) ~", rhs, "+ (1|hosp) + (1|hosp:year)")), p, control = lmerControl(optimizer = "bobyqa"))
print(summary(m_ddd)$varcor)

est <- function(m, lab, link_exp = TRUE) {
  b <- fixef(m); se <- sqrt(diag(as.matrix(vcov(m))))
  tibble(outcome = lab, term = names(b), est = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)))
}
res <- bind_rows(est(m_acc, "Access"), est(m_res, "Reserve"), est(m_ddd, "DDDs")) %>% filter(term != "(Intercept)")
write.csv(res, "output/pooled_factors.csv", row.names = FALSE)

# ---------- appendix table ----------
lab <- c(wave2017 = "Survey wave: 2017 vs 2015", wave2025 = "Survey wave: 2025 vs 2015",
  `age Adult >=65 y` = "Age: ≥65 vs 18–64 years", `ageChild (28 days-17 y)` = "Age: 28 days–17 years vs 18–64 years", `ageNeonate (<28 days)` = "Age: <28 days vs 18–64 years", `age2<18 years` = "Age: <18 vs 18–64 years‡",
  sexM = "Sex: male vs female", sexUnknown = "Sex: not recorded vs female",
  wardSurgical = "Ward: surgical vs medical", `wardIntensive care` = "Ward: intensive care vs medical", `wardHaematology-oncology or transplant` = "Ward: haematology–oncology or transplant vs medical",
  `indHealthcare-associated infection` = "Indication: health-care-associated vs community-acquired infection", `indSurgical prophylaxis` = "Indication: surgical prophylaxis vs community-acquired infection",
  `indMedical prophylaxis` = "Indication: medical prophylaxis vs community-acquired infection", `indOther/unknown` = "Indication: other or unknown vs community-acquired infection",
  synRespiratory = "Syndrome: respiratory†", `synUrinary tract` = "Syndrome: urinary tract†", synGastrointestinal = "Syndrome: gastrointestinal†",
  `synSkin, soft tissue, bone and joint` = "Syndrome: skin, soft tissue, bone and joint†",
  intentTargeted = "Treatment intent: targeted vs empirical", sectorPrivate = "Hospital sector: private vs public (SNSS)", `sectorOther public` = "Hospital sector: other public vs public (SNSS)",
  `tertiarySecondary or specialised` = "Hospital type: secondary or specialised vs tertiary", teachingYes = "Teaching hospital: yes vs no",
  `regionOther regions` = "Region: other regions vs Santiago Metropolitan Region")
names(lab) <- gsub(" ", "", names(lab)); res$key <- sub("^age2Adult", "ageAdult", gsub(" ", "", res$term))
fmt <- function(e, l, h) ifelse(is.na(e), "—", sprintf("%.2f (%.2f–%.2f)", e, l, h))
tab <- res %>% mutate(v = fmt(est, lo, hi)) %>% select(key, outcome, v) %>% pivot_wider(names_from = outcome, values_from = v) %>%
  mutate(Factor = lab[key]) %>% filter(!is.na(Factor)) %>% mutate(o = match(key, names(lab))) %>% arrange(o) %>%
  transmute(Factor, `Access prescription, OR (95% CI)` = coalesce(Access, "—"), `Treated patient receiving a Reserve agent, OR (95% CI)` = coalesce(Reserve, "—"),
            `DDDs per treated adult, ratio (95% CI)` = coalesce(DDDs, "—"))
write.csv(tab, "tables/AppTable_pooled_factors.csv", row.names = FALSE)
print(tab, n = 40, width = 200)
cat("N Access/Reserve models:", nobs(m_acc), "prescriptions,", n_distinct(a$pid), "patients,", n_distinct(a$hosp), "hospitals; DDD model:", nobs(m_ddd), "adults\n")
sink()
