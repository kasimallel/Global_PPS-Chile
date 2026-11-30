# =============================================================================
# 05_economic.R — antibiotic acquisition cost (CENABAST) and bed-day expenditure
# -----------------------------------------------------------------------------
# Perspective: public health-care payer; price year 2025 CLP (CPI-adjusted); US$ at the
# 2025 average official rate. All results describe the SURVEY DAY (point prevalence):
# they are daily expenditure rates for the surveyed inpatient census, not annual totals.
#
# CENABAST source: "Histórico de Compras Cenabast" (public export behind the CENABAST
# "Compras Cenabast" Power BI dashboard; CENABAST GitHub repository usuariocenabast/
# Resguardo_Excel; downloaded 2026-11-24). Unit = purchase line (orden de compra).
#   unit price  = Valor_neto_CLP / Cantidad_unit  (net of VAT; CENABAST intermediation price)
#   price/gram  = sum(Valor_neto_CLP) / sum(Cantidad_unit x grams of main component per unit)
#                 by ATC x route x purchase year (quantity-weighted)
#   cost/DDD    = price/gram x WHO DDD (g)       [colistin: price per MU x 9 MU]
# Main component: penicillin/cephalosporin/carbapenem component of beta-lactamase-inhibitor
# combinations (as in WHO DDD definitions); co-trimoxazole = SMX + TMP combined (consistent
# with the 1.92 g operational DDD used in 01_clean.R).
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(stringr)})
setwd("/Users/kasimallelhenriquez/Dropbox/B_Projects/0_PUC/PPS_Chile/All years/analysis")
rx <- readRDS("data/rx.rds"); pt <- readRDS("data/pt.rds"); cell <- readRDS("data/cell.rds"); ward <- readRDS("data/ward.rds")
mac <- read.csv("data/macro_chile_worldbank.csv"); cpi <- setNames(mac$cpi_2010_100, mac$year); fx25 <- mac$clp_per_usd[mac$year == 2025]
infl <- function(v, y) v * cpi["2025"] / cpi[as.character(y)]
adult_cells <- c("Adult medical","Adult surgical","Adult ICU","Haematology-oncology/transplant")

cen <- read.csv("data/cenabast/cenabast_antibiotics.csv", check.names = FALSE, encoding = "UTF-8") %>%
  transmute(atc = gsub("[[:space:]]", "", `Código ATC`), year = Anio_compra, product = Nombre_producto_generico,
            dosis = Dosis, form = toupper(`Forma Farmacéutica`), units = Cantidad_unit, value = Valor_neto_CLP,
            mechanism = Mecanismo_compra, denom = Denominacion) %>%
  filter(units > 0, value > 0)

# ---- route of the presentation ----
cen <- cen %>% mutate(route = case_when(
  grepl("INYECT|INY\\.|PERFUS|LIOFILIZ|POLVO PARA SOLUC|CONCENTRADO", form) | grepl("FAM|AM$|AM/|BOLSA| IV", product) & !grepl("SUSP|JAR|ORAL|INH|NEB", form) ~ "P",
  grepl("COMPRIM|CÁPSUL|CAPSUL|GRAGEA", form) ~ "O",
  TRUE ~ "other"))        # suspensions, syrups, nebulised, topical: excluded

# ---- grams (or MU) of main component per purchase unit ----
parse_amount <- function(dosis, product, atc) {
  s <- toupper(gsub(",", ".", dosis)); pr <- toupper(gsub(",", ".", product))
  if (grepl("U\\.?I", s) || grepl("UI", pr) && atc %in% c("J01XB01","J01CE01","J01CE08")) {
    n <- as.numeric(gsub("\\.", "", str_extract(ifelse(grepl("U\\.?I", s), s, pr), "[0-9.]+(?=\\.?\\s*U)")))
    if (atc == "J01XB01") return(n / 1e6)      # MU
    return(n / 1e6 * 0.6)                       # benzylpenicillins: 1 MU = 0.6 g
  }
  if (atc == "J01XB01") return(4.5)            # colistimethate 150 mg CBA = 4.5 MU
  m <- str_match_all(s, "([0-9.]+)\\s*(MG|G)(?![A-Z])")[[1]]
  if (!nrow(m)) return(NA_real_)
  g <- as.numeric(m[,2]) * ifelse(m[,3] == "MG", 1e-3, 1)
  if (grepl("^[0-9.]+\\s*MG/\\s*ML$", s)) {     # concentration only: use amount in product name
    m2 <- str_match(pr, "([0-9.]+)\\s*MG/")[,2]; return(as.numeric(m2) / 1000) }
  if (atc == "J01EE01") return(sum(g))         # SMX + TMP combined
  max(g)                                        # single agent, or main component of combinations
}
cen$amount <- mapply(parse_amount, cen$dosis, cen$product, cen$atc)

prices_year <- cen %>% filter(route %in% c("O","P"), !is.na(amount), amount > 0) %>%
  group_by(atc, route, year) %>%
  summarise(n_lines = n(), amount_total = sum(units * amount), unit_price_median = median(value / units),
            value_clp = sum(value), units_total = sum(units), price_per_g = value_clp / amount_total,
            presentations = paste(unique(substr(product, 1, 40)), collapse = " | "), .groups = "drop")

# ---- link to PPS agents: WHO DDD by ATC x route ----
ddd_tab <- rx %>% filter(is_abx, !is.na(ddd_who), atc5_h != "J01EE01") %>% distinct(atc = atc5_h, route2 = ifelse(route %in% c("P","IM"), "P", ifelse(route == "O", "O", route)), ddd_who, ddd_unit) %>%
  bind_rows(tibble(atc = "J01EE01", route2 = c("O","P"), ddd_who = 1.92, ddd_unit = "g")) %>% distinct(atc, route2, .keep_all = TRUE)
# window: wave year +/- 1 (pooled, quantity-weighted); primary = exact year when available
wave_price <- function(w) {
  exact <- prices_year %>% filter(year == w) %>% transmute(atc, route, ppg_exact = price_per_g, ppg_exact_nominal_year = year)
  pooled <- prices_year %>% filter(abs(year - w) <= 1, year <= 2025) %>% # (2026 CPI unavailable)
     mutate(v25 = infl(value_clp, year)) %>% group_by(atc, route) %>%
    summarise(ppg_pooled_2025 = sum(v25) / sum(amount_total), .groups = "drop")
  full_join(exact, pooled, by = c("atc","route")) %>% mutate(wave = w,
    # primary: quantity-weighted pool of purchase years w-1..w+1 (robust to atypical single-year purchases)
    ppg_2025 = coalesce(ppg_pooled_2025, infl(ppg_exact, w)), ppg_exact_2025 = infl(ppg_exact, w),
    price_source = ifelse(!is.na(ppg_pooled_2025), "CENABAST wave year +/-1", "CENABAST same year"))
}
wp <- bind_rows(lapply(c(2015, 2017, 2025), wave_price)) %>% left_join(ddd_tab, by = c("atc", "route" = "route2")) %>%
  mutate(cost_per_ddd_2025 = ppg_2025 * ddd_who)
# fall-backs: (1) same agent, nearest other wave price; (2) same route, other route of same agent
all_agents <- rx %>% filter(is_abx) %>% mutate(route2 = ifelse(route %in% c("P","IM","I"), "P", "O")) %>% distinct(atc = atc5_h, route = route2)
grid <- tidyr::crossing(all_agents, wave = c(2015, 2017, 2025)) %>% left_join(wp %>% select(atc, route, wave, ppg_2025, price_source), by = c("atc","route","wave"))
nearest <- prices_year %>% filter(route %in% c("O","P"), year <= 2025) %>% mutate(ppg25 = infl(price_per_g, year)) %>% select(atc, route, year, ppg25)
fill1 <- function(a, r, w) { z <- nearest %>% filter(atc == a, route == r); if (!nrow(z)) return(NA_real_); z$ppg25[which.min(abs(z$year - w))] }
fill2 <- function(a, r, w) { z <- nearest %>% filter(atc == a); if (!nrow(z)) return(NA_real_); z$ppg25[which.min(abs(z$year - w))] }
grid <- grid %>% rowwise() %>% mutate(
  f1 = ifelse(is.na(ppg_2025), fill1(atc, route, wave), NA), f2 = ifelse(is.na(ppg_2025) & is.na(f1), fill2(atc, route, wave), NA),
  price_source = case_when(!is.na(ppg_2025) ~ price_source, !is.na(f1) ~ "CENABAST nearest year", !is.na(f2) ~ "CENABAST other route", TRUE ~ "No CENABAST price"),
  ppg_2025 = coalesce(ppg_2025, f1, f2)) %>% ungroup() %>% select(-f1, -f2) %>%
  left_join(ddd_tab, by = c("atc", "route" = "route2")) %>% mutate(cost_per_ddd_2025 = ppg_2025 * ddd_who)
write.csv(grid %>% arrange(atc, route, wave), "output/crosswalk_cenabast_price.csv", row.names = FALSE)
write.csv(prices_year, "output/cenabast_prices_by_year.csv", row.names = FALSE)

# ---- prescription-level daily acquisition cost (survey day) ----
rxc <- rx %>% filter(is_abx) %>% mutate(route2 = ifelse(route %in% c("P","IM","I"), "P", "O")) %>%
  left_join(grid %>% select(atc, route, wave, ppg_2025, cost_per_ddd_2025, price_source), by = c("atc5_h" = "atc", "route2" = "route", "year" = "wave")) %>%
  mutate(cost_day = ifelse(!ddd_flag, ddd_day * cost_per_ddd_2025, NA_real_),
         # secondary scenario: all waves at 2025 prices (removes price change)
         adult = !is.na(age) & age >= 18 & ward_type %in% adult_cells)
cat("Antibiotic Rx with a daily cost:", sum(!is.na(rxc$cost_day)), "of", nrow(rxc), "\n")
cov_tab <- rxc %>% group_by(year) %>% summarise(n = n(), priced = mean(!is.na(cost_per_ddd_2025)) * 100, costed = mean(!is.na(cost_day)) * 100,
  src_pool = mean(price_source == "CENABAST wave year +/-1", na.rm = TRUE) * 100)
print(cov_tab)

# ---- expenditure indicators (adult patients on adult wards; denominator adult-ward inpatients) ----
adN <- cell %>% filter(ward_type %in% adult_cells) %>% group_by(year) %>% summarise(N = sum(patients))
econ <- rxc %>% filter(adult) %>% group_by(year) %>% summarise(
  ddd = sum(ddd_day[!ddd_flag], na.rm = TRUE), cost = sum(cost_day, na.rm = TRUE), n_rx = n(), n_pt = n_distinct(pid),
  cost_access = sum(cost_day[aware == "Access"], na.rm = TRUE), cost_watch = sum(cost_day[aware == "Watch"], na.rm = TRUE),
  cost_reserve = sum(cost_day[aware == "Reserve"], na.rm = TRUE),
  ddd_access = sum(ddd_day[aware == "Access" & !ddd_flag], na.rm = TRUE), ddd_watch = sum(ddd_day[aware == "Watch" & !ddd_flag], na.rm = TRUE),
  ddd_reserve = sum(ddd_day[aware == "Reserve" & !ddd_flag], na.rm = TRUE), .groups = "drop") %>%
  left_join(adN, by = "year") %>% mutate(
  cost_per100 = cost / N * 100, cost_per_pt = cost / n_pt, cost_per_rx = cost / n_rx, cost_per_ddd = cost / ddd,
  sh_cost_A = cost_access / cost * 100, sh_cost_W = cost_watch / cost * 100, sh_cost_R = cost_reserve / cost * 100,
  sh_ddd_A = ddd_access / ddd * 100, sh_ddd_W = ddd_watch / ddd * 100, sh_ddd_R = ddd_reserve / ddd * 100,
  cpd_A = cost_access / ddd_access, cpd_W = cost_watch / ddd_watch, cpd_R = cost_reserve / ddd_reserve,
  annualised_per_1000_beddays_clp = cost / N * 1000 * 365 / 365)   # = cost per 1000 occupied bed-days
write.csv(econ, "output/econ_antibiotic_expenditure.csv", row.names = FALSE)

# cluster bootstrap CIs (hospitals) for cost per 100 inpatients and AWaRe cost shares
set.seed(11); H <- unique(rxc$hosp); B <- 1000
bs <- replicate(B, { s <- sample(H, replace = TRUE)
  r <- bind_rows(lapply(s, function(h) rxc[rxc$hosp == h & rxc$adult, ])); n <- bind_rows(lapply(s, function(h) cell[cell$hosp == h & cell$ward_type %in% adult_cells, ]))
  sapply(c(2015, 2017, 2025), function(y) { rr <- r[r$year == y, ]; c(cpp = sum(rr$cost_day, na.rm = TRUE) / sum(n$patients[n$year == y]) * 100,
    shR = sum(rr$cost_day[rr$aware == "Reserve"], na.rm = TRUE) / sum(rr$cost_day, na.rm = TRUE) * 100,
    cpd = sum(rr$cost_day, na.rm = TRUE) / sum(rr$ddd_day[!rr$ddd_flag], na.rm = TRUE)) }) })
ci <- apply(bs, c(1, 2), quantile, c(.025, .975), na.rm = TRUE)
econ_ci <- tibble(year = rep(c(2015, 2017, 2025), each = 3), metric = rep(c("cost_per100","sh_cost_R","cost_per_ddd"), 3),
  lo = as.vector(ci[1,,]), hi = as.vector(ci[2,,]))
write.csv(econ_ci, "output/econ_ci.csv", row.names = FALSE)

# ---- agent-level expenditure (2025) ----
ag25 <- rxc %>% filter(adult, year == 2025) %>% group_by(atc5_h, name, aware) %>% summarise(n_rx = n(), ddd = sum(ddd_day[!ddd_flag], na.rm = TRUE),
  cost = sum(cost_day, na.rm = TRUE), .groups = "drop") %>% mutate(sh_rx = n_rx / sum(n_rx) * 100, sh_cost = cost / sum(cost) * 100,
  cpd = cost / ddd) %>% arrange(desc(cost))
write.csv(ag25, "output/econ_agents_2025.csv", row.names = FALSE)

# ---- Shapley decomposition of change in daily expenditure per 100 adult inpatients ----
# E = P x I x sum_i s_i c_i ; P = antibiotic-treated adult patients per 100 adult inpatients,
# I = DDDs per treated patient, s_i = DDD share of agent-route i, c_i = cost per DDD (2025 CLP).
# Exact Shapley value over the 4 factors (24 orderings), computed on prescriptions with both a
# valid DDD and a price (complete-case basket).
fac <- function(y) {
  r <- rxc %>% filter(adult, year == y, !is.na(cost_day)); N <- adN$N[adN$year == y]
  key <- paste(r$atc5_h, r$route2); q <- tapply(r$ddd_day, key, sum); cpd <- tapply(r$cost_day, key, sum) / q
  list(P = n_distinct(r$pid) / N * 100, I = sum(q) / n_distinct(r$pid), s = q / sum(q), c = cpd)
}
E_of <- function(P, I, s, c) { k <- union(names(s), names(c)); s2 <- setNames(rep(0, length(k)), k); s2[names(s)] <- s
  c2 <- setNames(rep(NA, length(k)), k); c2[names(c)] <- c
  # agents absent in the price-year: use the other year's cost (so that mix changes are valued)
  P * I * sum(s2 * c2, na.rm = TRUE) }
shap4 <- function(y0, y1) {
  f0 <- fac(y0); f1 <- fac(y1); nm <- c("P","I","s","c")
  # fill costs for agents present in only one wave with the other wave's cost
  allk <- union(names(f0$c), names(f1$c)); fillc <- function(a, b) { o <- setNames(a[allk], allk); o[is.na(o)] <- b[allk][is.na(o)]; o }
  f0$c <- fillc(f0$c, f1$c); f1$c <- fillc(f1$c, f0$c)
  val <- function(S) { g <- lapply(nm, function(n) if (n %in% S) f1[[n]] else f0[[n]]); names(g) <- nm; E_of(g$P, g$I, g$s, g$c) }
  perms <- combinat_perm(nm); contrib <- setNames(rep(0, 4), nm)
  for (pm in perms) { S <- c(); for (n in pm) { contrib[n] <- contrib[n] + (val(c(S, n)) - val(S)) / length(perms); S <- c(S, n) } }
  c(E0 = val(c()), E1 = val(nm), contrib)
}
combinat_perm <- function(v) { if (length(v) == 1) return(list(v)); out <- list(); for (i in seq_along(v)) for (p in combinat_perm(v[-i])) out[[length(out)+1]] <- c(v[i], p); out }
dec <- rbind(`2015-2025` = shap4(2015, 2025), `2017-2025` = shap4(2017, 2025), `2015-2017` = shap4(2015, 2017))
colnames(dec) <- c("E_start","E_end","Prevalence","Intensity (DDD/patient)","Agent mix","Price (cost/DDD)")
write.csv(dec, "output/econ_shapley_decomposition.csv")

# ---- Access-target substitution scenarios (2025, adult) ----
# Watch DDDs are re-allocated to Access agents (in proportion to the observed 2025 Access mix)
# until Access reaches 60% / 70% of DDDs; cost per DDD of the substituted Access basket: observed
# 2025 Access mean (base), and the most expensive / cheapest quartile of Access agents (sensitivity).
r25 <- rxc %>% filter(adult, year == 2025, !is.na(cost_day))
DA <- sum(r25$ddd_day[r25$aware == "Access"]); DW <- sum(r25$ddd_day[r25$aware == "Watch"]); DT <- sum(r25$ddd_day)
cA <- sum(r25$cost_day[r25$aware == "Access"]) / DA; cW <- sum(r25$cost_day[r25$aware == "Watch"]) / DW
acc_cpd <- r25 %>% filter(aware == "Access") %>% group_by(atc5_h, route2) %>% summarise(c = sum(cost_day) / sum(ddd_day), d = sum(ddd_day), .groups = "drop")
qhi <- with(acc_cpd, weighted.mean(c[c >= quantile(c, .75)], d[c >= quantile(c, .75)])); qlo <- with(acc_cpd, weighted.mean(c[c <= quantile(c, .25)], d[c <= quantile(c, .25)]))
N25 <- adN$N[adN$year == 2025]
scen <- bind_rows(lapply(c(0.60, 0.70), function(t) { shift <- max(0, t * DT - DA)
  bind_rows(lapply(list(base = cA, high = qhi, low = qlo), function(cc) tibble(target = t, shift_ddd_per100 = shift / N25 * 100,
     delta_cost_per100 = shift * (cc - cW) / N25 * 100))) %>% mutate(assumption = c("Observed Access basket","Costliest Access quartile","Cheapest Access quartile")) }))
write.csv(scen, "output/econ_access_scenarios.csv", row.names = FALSE)

# ---- bed-day expenditure of the surveyed census (FONASA MAI tariffs) ----
# Allel et al. 2024 (Lancet Reg Health Am; Table S7): 2022 CLP per bed-day — general ward 48,310;
# adult intermediate care (UTI) 89,840; adult ICU (UCI) 185,990 (FONASA MAI tariffs).
tariff22 <- c(Ward = 48310, Intermediate = 89840, ICU = 185990); tariff25 <- infl(tariff22, 2022)
tc <- function(wt, dt) ifelse(dt == "High Dependency Unit", "Intermediate", ifelse(wt %in% c("Adult ICU","Paediatric ICU","Neonatal ICU"), "ICU", "Ward"))
ward$tclass <- tc(as.character(ward$ward_type), ward$dept_type)
ptt <- pt %>% mutate(tclass = tc(as.character(ward_type), dept_type))
bed <- ward %>% group_by(year) %>% summarise(N = sum(patients), bedday_cost = sum(patients * tariff25[tclass]), icu_share = sum(patients[tclass == "ICU"]) / N * 100) %>%
  left_join(ptt %>% filter(any_abx) %>% group_by(year) %>% summarise(n_abx = n(), bedday_cost_abx = sum(tariff25[tclass])), by = "year") %>%
  left_join(rxc %>% group_by(year) %>% summarise(abx_cost_all = sum(cost_day, na.rm = TRUE), costed = mean(!is.na(cost_day))), by = "year") %>%
  mutate(bedday_cost_per_pt = bedday_cost / N, bedday_cost_per_abx_pt = bedday_cost_abx / n_abx,
         share_bedday_in_abx_pts = bedday_cost_abx / bedday_cost * 100,
         abx_cost_per_abx_pt = abx_cost_all / n_abx, abx_as_pct_of_bedday_abx = abx_cost_all / bedday_cost_abx * 100)
write.csv(bed, "output/econ_bedday.csv", row.names = FALSE)
# sensitivity: tariffs +/-25%, paediatric/neonatal ICU at intermediate tariff
sens_bed <- bind_rows(lapply(list(base = 1, low = 0.75, high = 1.25), function(m) bed %>% transmute(year, mult = m,
  abx_as_pct = abx_cost_all / (bedday_cost_abx * m) * 100)))
write.csv(sens_bed, "output/econ_bedday_sensitivity.csv", row.names = FALSE)

# elapsed length of stay at survey (2025 only; admission date recorded for a subset) — descriptive
los <- rx %>% filter(year == 2025, !is.na(adm_date)) %>% distinct(pid, .keep_all = TRUE) %>%
  left_join(readRDS("data/ward.rds") %>% group_by(hosp, year) %>% summarise(sd = median(survey_date), .groups = "drop"), by = c("hosp","year")) %>%
  mutate(elapsed = as.numeric(sd - adm_date)) %>% filter(elapsed >= 0, elapsed < 365)
los_sum <- los %>% group_by(ind_grp) %>% summarise(n = n(), median = median(elapsed), q1 = quantile(elapsed, .25), q3 = quantile(elapsed, .75))
write.csv(los_sum, "output/econ_elapsed_los_2025.csv", row.names = FALSE)

# validation against Allel et al. 2024 Table S7 CENABAST prices (2022 US$; reported unit unclear)
saveRDS(list(econ = econ, econ_ci = econ_ci, dec = dec, scen = scen, bed = bed, cov = cov_tab, ag25 = ag25, los = los_sum, tariff25 = tariff25, fx25 = fx25), "output/econ_results.rds")
print(econ %>% select(year, cost_per100, cost_per_ddd, sh_cost_A, sh_cost_W, sh_cost_R, sh_ddd_A, sh_ddd_W, sh_ddd_R, cpd_A, cpd_W, cpd_R))
print(dec); print(scen); print(bed); print(los_sum)
