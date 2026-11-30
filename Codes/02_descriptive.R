# =============================================================================
# 02_descriptive.R — wave-level indicators with hospital-cluster bootstrap 95% CIs
# Tables 1-3 (patient/hospital characteristics; prescribing; AWaRe and targets)
# Uncertainty: non-parametric cluster bootstrap resampling HOSPITALS (all of a
# hospital's waves travel together, preserving within-hospital correlation for
# between-wave contrasts). B = 2000. Percentile intervals.
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(data.table)})
setwd("/Users/kasimallelhenriquez/Dropbox/B_Projects/0_PUC/PPS_Chile/All years/analysis")
rx <- readRDS("data/rx.rds"); pt <- readRDS("data/pt.rds"); cell <- readRDS("data/cell.rds")
ward <- readRDS("data/ward.rds"); hosp <- readRDS("data/hosp.rds")
yrs <- c(2015, 2017, 2025); set.seed(20251124); B <- 2000

abx <- rx %>% filter(is_abx)
adult_cells <- c("Adult medical","Adult surgical","Adult ICU","Haematology-oncology/transplant")

# ---------- indicator function: returns a named vector for ONE data realisation ----------
indic <- function(cell, pt, abx) {
  out <- c()
  for (y in yrs) {
    cy <- cell[cell$year == y, ]; py <- pt[pt$year == y, ]; ay <- abx[abx$year == y, ]
    N <- sum(cy$patients); adN <- sum(cy$patients[cy$ward_type %in% adult_cells])
    ay_ad <- ay[!is.na(ay$age) & ay$age >= 18 & ay$ward_type %in% adult_cells, ]
    pa <- py[py$any_abx, ]
    v <- c(
      prev_any   = sum(cy$treated_any) / N * 100,
      prev_abx   = sum(cy$n_abx) / N * 100,
      prev_j01   = sum(cy$n_j01) / N * 100,
      rx_per100  = nrow(ay) / N * 100,
      nabx_mean  = mean(pa$n_abx),
      p_2plus    = mean(pa$n_abx >= 2) * 100,
      p_3plus    = mean(pa$n_abx >= 3) * 100,
      # DDD: adult patients on adult wards; denominator = adult-ward inpatients
      ddd_per100 = sum(ay_ad$ddd_day[!ay_ad$ddd_flag], na.rm = TRUE) / adN * 100,
      ddd_per_pt = mean(py$ddd_day[py$any_abx & !is.na(py$age) & py$age >= 18 & py$ward_type %in% adult_cells], na.rm = TRUE),
      parenteral = mean(ay$route %in% c("P","IM")) * 100,
      targeted   = mean(ay$treatment == "TARGETED", na.rm = TRUE) * 100,
      # AWaRe — share of antibiotic prescriptions (all categories in denominator)
      acc_rx  = mean(ay$aware == "Access") * 100, wat_rx = mean(ay$aware == "Watch") * 100,
      res_rx  = mean(ay$aware == "Reserve") * 100, nr_rx = mean(ay$aware %in% c("Not recommended","Unclassified")) * 100,
      acc_rx_awr = sum(ay$aware == "Access") / sum(ay$aware %in% c("Access","Watch","Reserve")) * 100,
      acc_ddd = sum(ay_ad$ddd_day[ay_ad$aware == "Access" & !ay_ad$ddd_flag], na.rm = TRUE) / sum(ay_ad$ddd_day[!ay_ad$ddd_flag], na.rm = TRUE) * 100,
      # AWaRe — share of PATIENTS (among antibiotic-treated patients) receiving >=1 agent of the class
      acc_pt = mean(pa$any_access) * 100, wat_pt = mean(pa$any_watch) * 100, res_pt = mean(pa$any_reserve) * 100,
      onlyacc_pt = mean(pa$only_access) * 100,
      # AWaRe — per 100 inpatients
      wat_per100 = sum(pa$any_watch) / N * 100, res_per100 = sum(pa$any_reserve) / N * 100,
      a_to_w = sum(ay$aware == "Access") / sum(ay$aware == "Watch"),
      carbapenem_rx = mean(grepl("^J01DH", ay$atc5_h)) * 100,
      ceftriaxone_rx = mean(ay$atc5_h == "J01DD04") * 100,
      # quality indicators (prescription level)
      reason   = mean(ay$reason == "Yes") * 100,
      stoprev  = mean(ay$stopreview == "Yes") * 100,
      guide_c  = sum(ay$guideline == "YES") / sum(ay$guideline %in% c("YES","NO")) * 100,
      sp_prol  = mean(ay$sp_prolonged[!is.na(ay$sp_prolonged)]) * 100,
      pt_hai   = mean(pa$ind_grp == "Healthcare-associated infection") * 100,
      pt_cai   = mean(pa$ind_grp == "Community-acquired infection") * 100,
      pt_sp    = mean(pa$ind_grp == "Surgical prophylaxis") * 100,
      pt_mp    = mean(pa$ind_grp == "Medical prophylaxis") * 100)
    names(v) <- paste0(names(v), "_", y); out <- c(out, v)
  }
  # between-wave contrasts (absolute and relative)
  base <- unique(sub("_\\d{4}$", "", names(out)))
  for (b in base) for (pr in list(c(2015,2025), c(2017,2025), c(2015,2017))) {
    a <- out[paste0(b,"_",pr[1])]; z <- out[paste0(b,"_",pr[2])]
    out[paste0(b,"_diff_",pr[1],"_",pr[2])] <- z - a
    out[paste0(b,"_ratio_",pr[1],"_",pr[2])] <- z / a
  }
  out
}

est <- indic(cell, pt, abx)
H <- unique(hosp$hosp)
split_by <- function(df) split(df, df$hosp)
cs <- split_by(cell); ps <- split_by(pt); as <- split_by(abx)
boot <- matrix(NA, B, length(est), dimnames = list(NULL, names(est)))
for (b in 1:B) {
  s <- sample(H, length(H), replace = TRUE)
  boot[b, ] <- indic(bind_rows(cs[s]), bind_rows(ps[s]), bind_rows(as[s]))
}
res <- tibble(indicator = names(est), est = est,
              lo = apply(boot, 2, quantile, 0.025, na.rm = TRUE), hi = apply(boot, 2, quantile, 0.975, na.rm = TRUE))
saveRDS(res, "output/indicators_boot.rds"); write.csv(res, "output/indicators_boot.csv", row.names = FALSE)

# ---------------- simple counts for Table 1 (no CIs needed) -----------------------
t1 <- list()
t1$hosp <- hosp %>% group_by(year) %>% summarise(hospitals = n(), tertiary = sum(subtype == "Tertiary care hospital"),
   paediatric = sum(subtype == "Paediatric hospital"), secondary_spec = sum(subtype %in% c("Secondary care hospital","Specialized hospital")),
   public_snss = sum(sector == "Public (SNSS)"), private = sum(sector == "Private"), other_public = sum(sector == "Other public"),
   teaching = sum(teaching == "Yes"), santiago = sum(region == "Santiago Metropolitan"), all_wards = sum(all_wards == "Yes"),
   in_all_three = sum(pattern == "111"))
t1$wards <- ward %>% group_by(year) %>% summarise(wards = n(), inpatients = sum(patients), beds = sum(beds, na.rm = TRUE),
   occupancy = round(100 * sum(patients) / sum(beds, na.rm = TRUE), 1),
   median_pts_per_hosp = NA_real_, new_only_pts = sum(patients[new_only]))
t1$wards$median_pts_per_hosp <- ward %>% group_by(year, hosp) %>% summarise(n = sum(patients), .groups = "drop") %>%
   group_by(year) %>% summarise(m = paste0(median(n), " (", min(n), "-", max(n), ")")) %>% pull(m)
t1$wardmix <- cell %>% group_by(year, ward_type) %>% summarise(n = sum(patients), .groups = "drop") %>%
   group_by(year) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup()
t1$treated <- pt %>% filter(any_abx) %>% group_by(year) %>% summarise(n = n(), age_median = median(age, na.rm = TRUE),
   age_iqr = paste(round(quantile(age, c(.25,.75), na.rm = TRUE)), collapse = "-"),
   female = round(100 * mean(sex == "F", na.rm = TRUE), 1), sex_missing = sum(is.na(sex)),
   neonate = round(100*mean(age_grp == "Neonate (<28 days)", na.rm=TRUE),1), child = round(100*mean(age_grp == "Child (28 days-17 y)", na.rm=TRUE),1),
   a1864 = round(100*mean(age_grp == "Adult 18-64 y", na.rm=TRUE),1), a65 = round(100*mean(age_grp == "Adult >=65 y", na.rm=TRUE),1))
saveRDS(t1, "output/table1_parts.rds")

# ---------------- agents & classes (prescription shares) --------------------------
agents <- abx %>% mutate(agent = case_when(atc5_h == "J01CR01" ~ "Ampicillin-sulbactam", atc5_h == "J01CR05" ~ "Piperacillin-tazobactam",
   atc5_h == "J01DH51" ~ "Imipenem-cilastatin", atc5_h == "J01EE01" ~ "Co-trimoxazole", atc5_h == "J01CR02" ~ "Amoxicillin-clavulanate",
   atc5_h == "J01DD52" ~ "Ceftazidime-avibactam", atc5_h %in% c("J01XD01","P01AB01") ~ "Metronidazole",
   atc5_h %in% c("J01XA01","A07AA09") ~ "Vancomycin", TRUE ~ name)) %>%
   group_by(year, agent) %>% summarise(n = n(), aware = names(sort(table(aware), dec = TRUE))[1], .groups = "drop") %>%
   group_by(year) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()
saveRDS(agents, "output/agents_by_year.rds")

# hospital-level indicators (point estimates; used for heterogeneity figures)
hl <- cell %>% group_by(hosp, year) %>% summarise(N = sum(patients), n_abx = sum(n_abx), n_j01 = sum(n_j01), .groups = "drop") %>%
  left_join(abx %>% group_by(hosp, year) %>% summarise(n_rx = n(), acc = sum(aware == "Access"), wat = sum(aware == "Watch"),
     res = sum(aware == "Reserve"), .groups = "drop"), by = c("hosp","year")) %>%
  mutate(prev_abx = 100 * n_abx / N, prev_j01 = 100 * n_j01 / N, acc_pct = 100 * acc / n_rx, res_pct = 100 * res / n_rx,
         wat_pct = 100 * wat / n_rx) %>% left_join(hosp %>% select(hosp, year, hcode, pattern, sector, subtype, all_wards), by = c("hosp","year"))
saveRDS(hl, "output/hospital_level.rds")
write.csv(hl %>% select(-hosp), "output/hospital_level_anonymised.csv", row.names = FALSE)
cat("Hospitals meeting Access >=60% / >=70% by wave:\n"); print(hl %>% group_by(year) %>% summarise(n = n(), ge60 = sum(acc_pct >= 60), ge70 = sum(acc_pct >= 70),
  med = median(acc_pct), q1 = quantile(acc_pct, .25), q3 = quantile(acc_pct, .75), min = min(acc_pct), max = max(acc_pct)))
print(res %>% filter(!grepl("diff|ratio", indicator)) %>% mutate(across(where(is.numeric), ~ round(.x, 2))), n = 200)
