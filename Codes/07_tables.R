# =============================================================================
# 07_tables.R — formatted manuscript and appendix tables (CSV -> Word via 08_build_docx.py)
# Every number is read from analysis outputs (no hard-coded results).
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr)})
setwd("/Users/kasimallelhenriquez/Dropbox/B_Projects/0_PUC/PPS_Chile/All years/analysis")
dir.create("tables", showWarnings = FALSE)
res <- readRDS("output/indicators_boot.rds"); t1 <- readRDS("output/table1_parts.rds"); econ <- readRDS("output/econ_results.rds")
hl <- readRDS("output/hospital_level.rds"); pt <- readRDS("data/pt.rds"); rx <- readRDS("data/rx.rds")
Y <- c("2015","2017","2025")
f1 <- function(x, d = 1) formatC(x, format = "f", digits = d, big.mark = ",")
ci <- function(ind, y, d = 1) { r <- res[res$indicator == paste0(ind, "_", y), ]; sprintf("%s (%s–%s)", f1(r$est, d), f1(r$lo, d), f1(r$hi, d)) }
dif <- function(ind, d = 1) { r <- res[res$indicator == paste0(ind, "_diff_2015_2025"), ]; sprintf("%s (%s to %s)", f1(r$est, d), f1(r$lo, d), f1(r$hi, d)) }
rat <- function(ind) { r <- res[res$indicator == paste0(ind, "_ratio_2015_2025"), ]; sprintf("%s (%s–%s)", f1(r$est, 2), f1(r$lo, 2), f1(r$hi, 2)) }
row_ci <- function(label, ind, d = 1, ratio = TRUE) c(label, sapply(Y, function(y) ci(ind, y, d)), dif(ind, d), if (ratio) rat(ind) else "—")
np <- function(n, N) sprintf("%s (%s%%)", f1(n, 0), f1(100 * n / N, 1))

# ---------------- Table 1 ----------------
h <- t1$hosp; w <- t1$wards; tr <- t1$treated
T1 <- rbind(c("", "2015", "2017", "2025"),
  c("**Hospitals**", "", "", ""),
  c("Hospitals, n", h$hospitals),
  c("Tertiary care", sapply(1:3, function(i) np(h$tertiary[i], h$hospitals[i]))),
  c("Paediatric", sapply(1:3, function(i) np(h$paediatric[i], h$hospitals[i]))),
  c("Secondary or specialised", sapply(1:3, function(i) np(h$secondary_spec[i], h$hospitals[i]))),
  c("Public (SNSS)", sapply(1:3, function(i) np(h$public_snss[i], h$hospitals[i]))),
  c("Private", sapply(1:3, function(i) np(h$private[i], h$hospitals[i]))),
  c("Other public (university, armed forces, police)", sapply(1:3, function(i) np(h$other_public[i], h$hospitals[i]))),
  c("Teaching hospital", sapply(1:3, function(i) np(h$teaching[i], h$hospitals[i]))),
  c("Santiago Metropolitan Region", sapply(1:3, function(i) np(h$santiago[i], h$hospitals[i]))),
  c("All wards surveyed", sapply(1:3, function(i) np(h$all_wards[i], h$hospitals[i]))),
  c("Participated in all three waves", sapply(1:3, function(i) np(h$in_all_three[i], h$hospitals[i]))),
  c("**Wards and inpatients**", "", "", ""),
  c("Wards surveyed, n", f1(w$wards, 0)), c("Inpatients surveyed, n", f1(w$inpatients, 0)),
  c("Inpatients per hospital, median (range)", w$median_pts_per_hosp),
  c("Bed occupancy, %", f1(w$occupancy)))
wm <- t1$wardmix %>% mutate(v = sprintf("%s (%s%%)", f1(n, 0), f1(pct))) %>% select(year, ward_type, v) %>% pivot_wider(names_from = year, values_from = v, values_fill = "0")
T1 <- rbind(T1, c("**Inpatients by ward type, n (%)**", "", "", ""), as.matrix(wm %>% mutate(ward_type = as.character(ward_type))))
T1 <- rbind(T1, c("**Antibiotic-treated patients**", "", "", ""),
  c("Patients receiving ≥1 antibiotic, n", f1(tr$n, 0)),
  c("Age, years, median (IQR)", sprintf("%s (%s)", f1(tr$age_median, 0), tr$age_iqr)),
  c("Female, %", f1(tr$female)), c("Neonates, %", f1(tr$neonate)), c("Children (28 days–17 years), %", f1(tr$child)),
  c("Adults 18–64 years, %", f1(tr$a1864)), c("Adults ≥65 years, %", f1(tr$a65)),
  c("Main indication: community-acquired infection, %", sapply(Y, function(y) ci("pt_cai", y))),
  c("Main indication: health-care-associated infection, %", sapply(Y, function(y) ci("pt_hai", y))),
  c("Main indication: surgical prophylaxis, %", sapply(Y, function(y) ci("pt_sp", y))),
  c("Main indication: medical prophylaxis, %", sapply(Y, function(y) ci("pt_mp", y))))
write.table(T1, "tables/Table1.csv", sep = ",", row.names = FALSE, col.names = FALSE, qmethod = "double")

# ---------------- Table 2 ----------------
hdr <- c("Indicator (denominator)", "2015", "2017", "2025", "Absolute difference 2015–2025", "Ratio 2025/2015")
T2 <- rbind(hdr,
  c("**Prevalence**", rep("", 5)),
  row_ci("Any antimicrobial, % (all inpatients)", "prev_any"),
  row_ci("Any antibiotic (AWaRe scope), % (all inpatients)", "prev_abx"),
  row_ci("Any antibacterial ATC J01, % (all inpatients)", "prev_j01"),
  c("**Intensity**", rep("", 5)),
  row_ci("Antibiotic prescriptions per 100 inpatients", "rx_per100"),
  row_ci("Antibiotics per treated patient, mean", "nabx_mean", 2),
  row_ci("Treated patients with ≥2 antibiotics, %", "p_2plus"),
  row_ci("Treated patients with ≥3 antibiotics, %", "p_3plus"),
  row_ci("DDDs per 100 adult inpatients (survey day)", "ddd_per100"),
  row_ci("DDDs per day per treated adult patient", "ddd_per_pt", 2),
  c("**Prescribing characteristics (% of antibiotic prescriptions)**", rep("", 5)),
  row_ci("Parenteral route", "parenteral"), row_ci("Targeted (microbiology-guided)", "targeted"),
  row_ci("Ceftriaxone", "ceftriaxone_rx"), row_ci("Carbapenems", "carbapenem_rx"),
  c("**Quality indicators**", rep("", 5)),
  row_ci("Reason recorded in notes, %", "reason"), row_ci("Stop or review date documented, %", "stoprev"),
  row_ci("Compliant with local guideline, % (assessable prescriptions)", "guide_c"),
  row_ci("Surgical prophylaxis >1 day, % (surgical prophylaxis prescriptions)", "sp_prol"))
write.table(T2, "tables/Table2.csv", sep = ",", row.names = FALSE, col.names = FALSE, qmethod = "double")

# ---------------- Table 3 ----------------
tg <- function(y, t) { a <- res$est[res$indicator == paste0("acc_rx_", y)]; f1(a - t) }
hosp_t <- hl %>% group_by(year) %>% summarise(n = n(), ge60 = sum(acc_pct >= 60), ge70 = sum(acc_pct >= 70),
  med = sprintf("%s (%s–%s)", f1(median(acc_pct)), f1(quantile(acc_pct, .25)), f1(quantile(acc_pct, .75))),
  rng = sprintf("%s–%s", f1(min(acc_pct)), f1(max(acc_pct))))
T3 <- rbind(hdr,
  c("**Share of antibiotic prescriptions, %**", rep("", 5)),
  row_ci("Access", "acc_rx"), row_ci("Watch", "wat_rx"), row_ci("Reserve", "res_rx"), row_ci("Not recommended or unclassified", "nr_rx"),
  row_ci("Access, % of Access+Watch+Reserve", "acc_rx_awr"),
  row_ci("Access-to-Watch ratio (prescriptions)", "a_to_w", 2),
  row_ci("Access share of DDDs, % (adult inpatients)", "acc_ddd"),
  c("**Share of antibiotic-treated patients receiving ≥1 agent, %**", rep("", 5)),
  row_ci("Access", "acc_pt"), row_ci("Watch", "wat_pt"), row_ci("Reserve", "res_pt"), row_ci("Access agents only", "onlyacc_pt"),
  c("**Per 100 inpatients**", rep("", 5)),
  row_ci("Patients receiving Watch", "wat_per100"), row_ci("Patients receiving Reserve", "res_per100"),
  c("**Target attainment (national, prescriptions)**", rep("", 5)),
  c("Distance from 60% Access target, percentage points", sapply(Y, tg, 60), "", ""),
  c("Distance from 70% Access target, percentage points", sapply(Y, tg, 70), "", ""),
  c("**Hospital level**", rep("", 5)),
  c("Hospitals, n", hosp_t$n, "", ""),
  c("Access share, median (IQR), %", hosp_t$med, "", ""), c("Access share, range, %", hosp_t$rng, "", ""),
  c("Hospitals meeting ≥60% Access, n (%)", sprintf("%d (%s%%)", hosp_t$ge60, f1(100 * hosp_t$ge60 / hosp_t$n)), "", ""),
  c("Hospitals meeting ≥70% Access, n (%)", sprintf("%d (%s%%)", hosp_t$ge70, f1(100 * hosp_t$ge70 / hosp_t$n)), "", ""))
write.table(T3, "tables/Table3.csv", sep = ",", row.names = FALSE, col.names = FALSE, qmethod = "double")

# ---------------- Table 4 (models) ----------------
me <- read.csv("output/model_effects.csv"); vc <- read.csv("output/variance_components.csv")
pi_ <- read.csv("output/prevalence_wave_by_wardgroup.csv"); srm <- readRDS("output/stopreview_model.rds")
orc <- function(est, lo, hi) sprintf("%s (%s–%s)", f1(est, 2), f1(lo, 2), f1(hi, 2))
orf <- function(o, m, t = "fyear2025") { r <- me %>% filter(outcome == o, model == m, term == t); if (!nrow(r)) return("—"); orc(r$est, r$lo, r$hi) }
pg <- function(g, m) { r <- pi_ %>% filter(ward_group == g, model == m, contrast == "2025 vs 2015"); orc(r$OR, r$lo, r$hi) }
v <- function(mod, col, d = 2) f1(vc[[col]][vc$model == mod], d)
pcv <- function(a, b) f1(100 * (1 - (vc$s2_hosp[vc$model == b] + vc$s2_hy[vc$model == b]) / (vc$s2_hosp[vc$model == a] + vc$s2_hy[vc$model == a])))
icc <- function(mod) f1(100 * vc$icc_hosp[vc$model == mod])
srv <- srm$vc; sre <- srm$effects %>% filter(term == "fyear2025")
T4 <- rbind(c("Outcome (level)", "Adjusted OR, 2025 vs 2015 (95% CI)*", "Within-hospital OR (hospital fixed effects)", "Median odds ratio: null → adjusted", "Hospital ICC, adjusted (%)", "Hospital variance explained by case-mix (%)"),
  c("**Antibiotic prevalence (ward-type cells)**", "", "", "", "", ""),
  c("Adult medical, surgical and haematology–oncology wards", pg("Adult non-ICU", "Random hospital effects"), pg("Adult non-ICU", "Within-hospital (hospital FE)"), sprintf("%s → %s", v("A0","mor_hosp"), v("A2","mor_hosp")), icc("A2"), pcv("A0","A2")),
  c("Adult intensive care", pg("Adult ICU", "Random hospital effects"), pg("Adult ICU", "Within-hospital (hospital FE)"), "", "", ""),
  c("Paediatric wards and intensive care", pg("Paediatric", "Random hospital effects"), pg("Paediatric", "Within-hospital (hospital FE)"), "", "", ""),
  c("Neonatal wards and intensive care", pg("Neonatal", "Random hospital effects"), pg("Neonatal", "Within-hospital (hospital FE)"), "", "", ""),
  c("**Composition and intensity**", "", "", "", "", ""),
  c("Access vs non-Access (prescription)", orf("Access prescription", "Adjusted (case-mix)"), orf("Access prescription", "Within-hospital (hospital FE)"), sprintf("%s → %s", v("B0","mor_hosp"), v("B4","mor_hosp")), icc("B4"), pcv("B0","B4")),
  c("Any Reserve antibiotic (patient)", orf("Any Reserve (patient)", "Adjusted (case-mix)"), "—", sprintf("%s → %s", v("C0","mor_hosp"), v("C","mor_hosp")), icc("C"), pcv("C0","C")),
  c("≥2 antibiotics (patient)", orf(">=2 antibiotics (patient)", "Adjusted (case-mix)"), "—", sprintf("%s → %s", v("D0","mor_hosp"), v("D","mor_hosp")), icc("D"), pcv("D0","D")),
  c("DDDs per day, adult patients (ratio of geometric means)", orf("DDDs/day per adult patient (ratio)", "Adjusted (case-mix)"), "—", "—", icc("E"), "—"),
  c("**Prescribing quality**", "", "", "", "", ""),
  c("Stop or review date documented (prescription)", orc(sre$OR, sre$lo, sre$hi), "—",
    sprintf("%s → %s", f1(srv$mor[srv$model == "null"], 2), f1(srv$mor[srv$model == "adjusted"], 2)), f1(100 * srv$icc[srv$model == "adjusted"]),
    f1(100 * (1 - (srv$s2_hosp[2] + srv$s2_hy[2]) / (srv$s2_hosp[1] + srv$s2_hy[1])))))
write.table(T4, "tables/Table4.csv", sep = ",", row.names = FALSE, col.names = FALSE, qmethod = "double")
sh <- read.csv("output/shapley_decomposition.csv") %>% mutate(share = round(100 * share, 1)) %>% pivot_wider(names_from = outcome, values_from = share)
write.csv(sh, "tables/AppTable_shapley.csv", row.names = FALSE, na = "—")
ob <- read.csv("output/oaxaca_composition.csv") %>% transmute(outcome, contrast, component, value = sprintf("%s (%s to %s)", f1(est), f1(lo), f1(hi)))
write.csv(ob %>% pivot_wider(names_from = component, values_from = value), "tables/AppTable_oaxaca.csv", row.names = FALSE)

# ---------------- Table 5 (economics) ----------------
e <- econ$econ; eci <- econ$econ_ci; b <- econ$bed; dec <- econ$dec; sc <- econ$scen; fx <- econ$fx25
k <- function(x) f1(x / 1000, 1)
eciF <- function(m, y, s = 1000) { r <- eci %>% filter(metric == m, year == y); sprintf("%s–%s", f1(r$lo / s, 1), f1(r$hi / s, 1)) }
T5 <- rbind(c("", "2015", "2017", "2025"),
  c("**Antibiotic acquisition (CENABAST prices, adults on adult wards)**", "", "", ""),
  c("Daily acquisition cost per 100 adult inpatients, thousand CLP (95% CI)", sapply(c(2015, 2017, 2025), function(y) sprintf("%s (%s)", k(e$cost_per100[e$year == y]), eciF("cost_per100", y)))),
  c("Same, US$ (2025)", sapply(c(2015, 2017, 2025), function(y) f1(e$cost_per100[e$year == y] / fx, 0))),
  c("Mean acquisition cost per DDD, CLP", f1(e$cost_per_ddd, 0)),
  c("Daily acquisition cost per treated adult patient, CLP", f1(e$cost_per_pt, 0)),
  c("Daily acquisition cost per prescription, CLP", f1(e$cost_per_rx, 0)),
  c("Cost per DDD: Access / Watch / Reserve, CLP", sprintf("%s / %s / %s", f1(e$cpd_A, 0), f1(e$cpd_W, 0), f1(e$cpd_R, 0))),
  c("Access: share of DDDs vs share of expenditure, %", sprintf("%s vs %s", f1(e$sh_ddd_A), f1(e$sh_cost_A))),
  c("Watch: share of DDDs vs share of expenditure, %", sprintf("%s vs %s", f1(e$sh_ddd_W), f1(e$sh_cost_W))),
  c("Reserve: share of DDDs vs share of expenditure, %", sprintf("%s vs %s", f1(e$sh_ddd_R), f1(e$sh_cost_R))),
  c("Prescriptions with a CENABAST-based cost, %", f1(100 * econ$cov$costed / 100)),
  c("**Bed-day expenditure of the surveyed census (FONASA MAI tariffs)**", "", "", ""),
  c("Inpatients in ICU-tariff beds, %", f1(b$icu_share)),
  c("Mean bed-day tariff per inpatient, CLP", f1(b$bedday_cost_per_pt, 0)),
  c("Mean bed-day tariff per antibiotic-treated inpatient, CLP", f1(b$bedday_cost_per_abx_pt, 0)),
  c("Share of census bed-day expenditure in antibiotic-treated patients, %", f1(b$share_bedday_in_abx_pts)),
  c("Antibiotic acquisition as % of bed-day tariff (treated patients, all ages)", f1(b$abx_as_pct_of_bedday_abx, 2)))
d1 <- dec["2015-2025", ]; d2 <- dec["2017-2025", ]
T5b <- rbind(c("Component of change in daily cost per 100 adult inpatients (thousand CLP)", "2015–2025", "2017–2025"),
  c("Starting value", k(d1["E_start"]), k(d2["E_start"])), c("Antibiotic prevalence", k(d1["Prevalence"]), k(d2["Prevalence"])),
  c("Intensity (DDDs per treated patient)", k(d1["Intensity (DDD/patient)"]), k(d2["Intensity (DDD/patient)"])),
  c("Agent mix (composition of DDDs)", k(d1["Agent mix"]), k(d2["Agent mix"])), c("Price per DDD (real)", k(d1["Price (cost/DDD)"]), k(d2["Price (cost/DDD)"])),
  c("End value (2025)", k(d1["E_end"]), k(d2["E_end"])))
T5c <- rbind(c("Scenario (2025, adult inpatients)", "Watch DDDs replaced per 100 inpatients", "Change in daily cost per 100 inpatients, thousand CLP"),
  as.matrix(sc %>% transmute(s = sprintf("Access %s%% of DDDs — %s", 100 * target, assumption), a = f1(shift_ddd_per100), b = k(delta_cost_per100))))
write.table(T5, "tables/Table5.csv", sep = ",", row.names = FALSE, col.names = FALSE, qmethod = "double")
write.table(T5b, "tables/Table5b.csv", sep = ",", row.names = FALSE, col.names = FALSE, qmethod = "double")
write.table(T5c, "tables/Table5c.csv", sep = ",", row.names = FALSE, col.names = FALSE, qmethod = "double")

# ---------------- Appendix tables ----------------
xw <- read.csv("output/crosswalk_atc_ddd_aware.csv")
write.csv(xw %>% transmute(ATC = atc5, Agent = agent, Route = route, AWaRe = aware, `WHO DDD` = ifelse(is.na(ddd_who), "n/a", paste(ddd_who, ddd_unit)),
  `Rx 2015` = n_2015, `Rx 2017` = n_2017, `Rx 2025` = n_2025, `Median DDD/day` = median_ddd_day), "tables/AppTable_ATC_DDD_AWaRe.csv", row.names = FALSE)
pc <- read.csv("output/crosswalk_cenabast_price.csv") %>% mutate(cpd = round(cost_per_ddd_2025)) %>%
  select(atc, route, wave, ppg_2025, cpd, price_source) %>% mutate(ppg_2025 = round(ppg_2025, 1)) %>%
  pivot_wider(names_from = wave, values_from = c(ppg_2025, cpd, price_source))
write.csv(pc, "tables/AppTable_CENABAST_price.csv", row.names = FALSE)
sens <- read.csv("output/sensitivity_core.csv") %>% filter(year %in% c("2015","2025","diff 2015-2025","diff 2017-2025")) %>%
  mutate(v = sprintf("%s (%s to %s)", f1(est), f1(lo), f1(hi)), indicator = recode(indicator, prev = "Prevalence, %", access = "Access, % Rx",
   access_awr = "Access, % of A+W+R", reserve = "Reserve, % Rx", ddd100 = "DDDs/100 adult inpatients")) %>%
  select(analysis, indicator, year, v) %>% pivot_wider(names_from = year, values_from = v)
write.csv(sens, "tables/AppTable_sensitivity.csv", row.names = FALSE)
ag <- readRDS("output/agents_by_year.rds") %>% group_by(year) %>% slice_max(n, n = 10) %>% ungroup() %>%
  mutate(v = sprintf("%s (%s%%, %s)", agent, f1(pct), aware)) %>% group_by(year) %>% mutate(rank = row_number()) %>% select(year, rank, v) %>%
  pivot_wider(names_from = year, values_from = v)
write.csv(ag, "tables/AppTable_top_agents.csv", row.names = FALSE)
cat("tables written\n")

# ---------------- Table 4 (continued): what explains change and hospital variation ----------------
dt <- read.csv("output/oaxaca_detailed.csv"); vl <- read.csv("output/variance_levels_explained.csv")
oc <- c("Access share of prescriptions", "Treated patients receiving a Reserve agent")
dc <- function(comp) sapply(oc, function(o) { r <- dt %>% filter(outcome == o, component == comp); sprintf("%s (%s to %s)", f1(r$est), f1(r$lo), f1(r$hi)) })
vv <- function(lev, comp) sapply(oc, function(o) { r <- vl %>% filter(outcome == o, level == lev, component == comp); f1(max(r$share, 0)) })
ex <- function(lev) sapply(oc, function(o) f1(100 - vl$share[vl$outcome == o & vl$level == lev & vl$component == "Unexplained"]))
ls_ <- function(lev) sapply(oc, function(o) f1(unique(vl$level_share[vl$outcome == o & vl$level == lev])))
T4b <- rbind(c("", "Access share of antibiotic prescriptions", "Treated patients receiving a Reserve agent"),
  c("**Decomposition of the 2015–2025 change, percentage points (95% CI)**", "", ""),
  c("Total change", dc("Total")), c("Case-mix: indication", dc("Indication")), c("Case-mix: ward type", dc("Ward type")),
  c("Case-mix: age and sex", dc("Age and sex")), c("Case-mix: treatment intent", dc("Treatment intent")),
  c("Change within comparable strata", dc("Within strata")),
  c("**Variance between hospitals**", "", ""),
  c("Share of total variance, %", ls_("Between hospitals")), c("Explained by measured factors, %", ex("Between hospitals")),
  c("  Indication and treatment intent, %", vv("Between hospitals", "Indication and intent")),
  c("  Hospital characteristics, %", vv("Between hospitals", "Hospital characteristics")),
  c("  Age and sex, %", vv("Between hospitals", "Age and sex")), c("  Ward type, %", vv("Between hospitals", "Ward type")),
  c("  Survey wave, %", vv("Between hospitals", "Survey wave")),
  c("**Variance within hospitals**", "", ""),
  c("Share of total variance, %", ls_("Within hospitals")), c("Explained by measured factors, %", ex("Within hospitals")),
  c("  Indication and treatment intent, %", vv("Within hospitals", "Indication and intent")),
  c("  Age and sex, %", vv("Within hospitals", "Age and sex")), c("  Ward type, %", vv("Within hospitals", "Ward type")))
write.table(T4b, "tables/Table4b.csv", sep = ",", row.names = FALSE, col.names = FALSE, qmethod = "double")
cat("Table 4b written\n")
