# =============================================================================
# 04_sensitivity.R — prespecified sensitivity analyses (hospital-cluster bootstrap, B = 1000)
#  S1 hospitals in all three waves (balanced cohort, n = 6)
#  S2 hospitals in 2017 and 2025 (n = 13)
#  S3 excluding hospital-waves that did not survey all wards or had < 50 inpatients
#  S4 core ward types only (excluding ward types introduced by the 2025 protocol)
#  S5 antibacterials for systemic use only (ATC J01) instead of the AWaRe antibiotic scope
#  S6 DDDs including flagged (implausible) daily doses
#  S7 Access share excluding Not-recommended/unclassified from the denominator
#  Ward-type-stratified Access share and prevalence
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr)})
setwd("/Users/kasimallelhenriquez/Dropbox/B_Projects/0_PUC/PPS_Chile/All years/analysis")
rx <- readRDS("data/rx.rds"); pt <- readRDS("data/pt.rds"); cell <- readRDS("data/cell.rds"); hosp <- readRDS("data/hosp.rds")
adult_cells <- c("Adult medical","Adult surgical","Adult ICU","Haematology-oncology/transplant")
small <- cell %>% group_by(hosp, year) %>% summarise(N = sum(patients), .groups = "drop")
excl3 <- hosp %>% left_join(small, by = c("hosp","year")) %>% filter(all_wards == "No" | N < 50) %>% transmute(hy = paste(hosp, year))

core <- function(cell, pt, rx, j01 = FALSE, ddd_all = FALSE) {
  a <- rx %>% filter(if (j01) is_j01 else is_abx)
  sapply(c(2015, 2017, 2025), function(y) {
    cy <- cell[cell$year == y, ]; ay <- a[a$year == y, ]; N <- sum(cy$patients); adN <- sum(cy$patients[cy$ward_type %in% adult_cells])
    ad <- ay[!is.na(ay$age) & ay$age >= 18 & ay$ward_type %in% adult_cells, ]
    num <- if (j01) sum(cy$n_j01) else sum(cy$n_abx)
    c(prev = num / N * 100, access = mean(ay$aware == "Access") * 100, access_awr = sum(ay$aware == "Access") / sum(ay$aware %in% c("Access","Watch","Reserve")) * 100,
      reserve = mean(ay$aware == "Reserve") * 100,
      ddd100 = sum(ad$ddd_day[if (ddd_all) TRUE else !ad$ddd_flag], na.rm = TRUE) / adN * 100) }) |> `colnames<-`(c("2015","2017","2025"))
}
boot_core <- function(cell, pt, rx, B = 1000, ...) {
  est <- core(cell, pt, rx, ...); H <- unique(cell$hosp)
  cs <- split(cell, cell$hosp); rs <- split(rx, rx$hosp)
  bs <- replicate(B, { s <- sample(H, replace = TRUE); core(bind_rows(cs[s]), NULL, bind_rows(rs[s]), ...) })
  lo <- apply(bs, c(1, 2), quantile, .025, na.rm = TRUE); hi <- apply(bs, c(1, 2), quantile, .975, na.rm = TRUE)
  d <- bs[, "2025", ] - bs[, "2015", ]; d2 <- bs[, "2025", ] - bs[, "2017", ]
  out <- as.data.frame(as.table(est)) %>% rename(indicator = Var1, year = Var2, est = Freq) %>%
    mutate(lo = as.vector(lo), hi = as.vector(hi))
  diffs <- tibble(indicator = rownames(est), year = "diff 2015-2025", est = est[, "2025"] - est[, "2015"],
                  lo = apply(d, 1, quantile, .025, na.rm = TRUE), hi = apply(d, 1, quantile, .975, na.rm = TRUE))
  diffs2 <- tibble(indicator = rownames(est), year = "diff 2017-2025", est = est[, "2025"] - est[, "2017"],
                  lo = apply(d2, 1, quantile, .025, na.rm = TRUE), hi = apply(d2, 1, quantile, .975, na.rm = TRUE))
  bind_rows(out %>% mutate(year = as.character(year), indicator = as.character(indicator)), diffs, diffs2)
}
set.seed(2025)
coh3 <- hosp %>% filter(pattern == "111") %>% pull(hosp) %>% unique()
coh2 <- hosp %>% filter(pattern %in% c("111","011")) %>% pull(hosp) %>% unique()
f <- function(h) list(cell = cell %>% filter(hosp %in% h), rx = rx %>% filter(hosp %in% h))
S <- list()
S$`Primary (all hospitals)` <- boot_core(cell, pt, rx)
S$`S1 All-three-wave cohort (6 hospitals)` <- with(f(coh3), boot_core(cell, NULL, rx))
S$`S2 2017-2025 cohort (13 hospitals)` <- with(f(coh2), boot_core(cell, NULL, rx))
S$`S3 Excl. partial surveys / <50 inpatients` <- boot_core(cell %>% filter(!paste(hosp, year) %in% excl3$hy), NULL, rx %>% filter(!paste(hosp, year) %in% excl3$hy))
cell_core <- cell %>% mutate(patients = patients - coalesce(new_only_pts, 0))    # remove inpatients of 2025-only ward types
pt_new <- rx %>% filter(new_only) %>% distinct(hosp, year, ward_type, pid, is_abx, is_j01) %>% group_by(hosp, year, ward_type) %>%
  summarise(n_abx_new = n_distinct(pid[is_abx]), n_j01_new = n_distinct(pid[is_j01]), .groups = "drop")
cell_core <- cell_core %>% left_join(pt_new, by = c("hosp","year","ward_type")) %>%
  mutate(n_abx = n_abx - coalesce(n_abx_new, 0L), n_j01 = n_j01 - coalesce(n_j01_new, 0L))
S$`S4 Core ward types only` <- boot_core(cell_core, NULL, rx %>% filter(!new_only))
S$`S5 Antibacterials ATC J01 only` <- boot_core(cell, NULL, rx, j01 = TRUE)
S$`S6 DDD incl. flagged doses` <- boot_core(cell, NULL, rx, ddd_all = TRUE)
sens <- bind_rows(lapply(names(S), function(n) S[[n]] %>% mutate(analysis = n)))
write.csv(sens, "output/sensitivity_core.csv", row.names = FALSE)
cat("excluded hospital-waves in S3:", nrow(excl3), "\n")

# ward-type-stratified indicators
strat <- rx %>% filter(is_abx) %>% group_by(ward_type, year) %>% summarise(n_rx = n(), access = mean(aware == "Access") * 100,
  reserve = mean(aware == "Reserve") * 100, .groups = "drop") %>%
  left_join(cell %>% group_by(ward_type, year) %>% summarise(N = sum(patients), prev = sum(n_abx) / N * 100, .groups = "drop"), by = c("ward_type","year"))
write.csv(strat, "output/stratified_wardtype.csv", row.names = FALSE)
strat_ind <- rx %>% filter(is_abx) %>% group_by(ind_grp, year) %>% summarise(n_rx = n(), access = mean(aware == "Access") * 100,
  reserve = mean(aware == "Reserve") * 100, .groups = "drop")
write.csv(strat_ind, "output/stratified_indication.csv", row.names = FALSE)
cat("sensitivity done\n")
