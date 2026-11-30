# =============================================================================
# 01_clean.R  —  Global-PPS Chile 2015/2017/2025: import, validation, harmonisation
# -----------------------------------------------------------------------------
# Input : ../Export-Multi_Inpatients 2015-2017-2025 Filtered.xlsx
# Output: data/rx.rds        prescription-level file (one row per antimicrobial prescription)
#         data/pt.rds        patient-level file (antimicrobial-treated patients only)
#         data/ward.rds      ward-level denominators (all admitted inpatients)
#         data/hosp.rds      hospital x wave file
#         output/crosswalk_atc_ddd_aware.csv  agent-level ATC / DDD / AWaRe crosswalk
#         output/data_dictionary.csv, output/validation_log.txt
# Structure of the Global-PPS export (verified in the audit):
#   * "Patients" sheet = one row per antimicrobial prescription, ONLY for patients
#     receiving >=1 antimicrobial at 08:00 on the survey day (numerator data).
#   * "Departments" sheet = ward-level counts of all admitted inpatients
#     (denominator) and of antimicrobial-treated patients.
#   Untreated patients therefore have no individual-level covariates.
# =============================================================================
suppressPackageStartupMessages({library(readxl); library(dplyr); library(tidyr); library(stringr)})
setwd("/Users/kasimallelhenriquez/Dropbox/B_Projects/0_PUC/PPS_Chile/All years/analysis")
f <- "../Export-Multi_Inpatients 2015-2017-2025 Filtered.xlsx"
log <- file("output/validation_log.txt", "w"); L <- function(...) {cat(..., "\n", file = log); cat(..., "\n")}

p  <- read_excel(f, "Patients",     guess_max = 20000, col_types = "text")
d  <- read_excel(f, "Departments",  guess_max = 5000)
ins<- read_excel(f, "Institutions")
L("Rows: patients sheet", nrow(p), "| departments", nrow(d), "| institutions", nrow(ins))

num <- function(x) suppressWarnings(as.numeric(x))

# ---- Hospital file -----------------------------------------------------------
# Sector classified by the analysts from the institution name (NOT in export) —
# requires investigator confirmation (audit trail item).
sector_map <- c(
  "2596"="Public (SNSS)","2610"="Public (SNSS)","2617"="Public (SNSS)","2626"="Public (SNSS)",
  "2627"="Public (SNSS)","2628"="Public (SNSS)","2644"="Public (SNSS)","304"="Public (SNSS)",
  "306"="Public (SNSS)","338"="Public (SNSS)","339"="Public (SNSS)","340"="Public (SNSS)",
  "350"="Public (SNSS)","410"="Public (SNSS)","411"="Public (SNSS)","735"="Public (SNSS)",
  "739"="Public (SNSS)","743"="Public (SNSS)","744"="Public (SNSS)","749"="Public (SNSS)",
  "750"="Public (SNSS)","751"="Public (SNSS)","753"="Public (SNSS)",
  "2620"="Private","264"="Private","265"="Private","403"="Private","737"="Private",
  "745"="Private","747"="Private","748"="Private","830"="Private","746"="Private",
  "305"="Other public","409"="Other public","752"="Other public")
hosp <- ins %>% transmute(hosp = as.character(`Institution ID`), year = as.integer(`Year of survey`),
         subtype = Subtype, teaching = Teaching, all_wards = `Surveyed all wards`,
         protocol = Protocol, region = ifelse(grepl("Metropolitana", Region), "Santiago Metropolitan", "Other regions"),
         sector = unname(sector_map[as.character(`Institution ID`)]))
stopifnot(!any(is.na(hosp$sector)))
part <- hosp %>% group_by(hosp) %>% summarise(pattern = paste0(as.integer(c(2015,2017,2025) %in% year), collapse=""), n_waves = n())
hosp <- left_join(hosp, part, by = "hosp")
# anonymised codes (H01..H36) ordered by participation pattern then ID; names never exported
codes <- part %>% arrange(desc(n_waves), desc(pattern), as.numeric(hosp)) %>% mutate(hcode = sprintf("H%02d", row_number()))
hosp <- left_join(hosp, codes %>% select(hosp, hcode), by = "hosp")

# ---- Ward-type harmonisation (2025 "new protocol" has finer categories) --------
harm_ward <- function(t) case_when(
  t %in% c("General or mixed Adult Medical Ward","Cardiology","Dermatology Ward","Geriatrics","Nephrology",
           "Neurology","Psychiatry","Rehabilitation","Isolation ward, e.g. COVID patients") ~ "Adult medical",
  t %in% c("General or mixed Adult Surgical Ward","Digestive tract surgery","Ear-nose-throat surg.","Neurosurgery",
           "Orthopaedics-Trauma surg.","Urological surg.","gynaecology-obstetrics") ~ "Adult surgical",
  t %in% c("General or mixed Adult Intensive Care Unit","Cardiac AICU","Medical AICU","Surgical AICU",
           "High Dependency Unit") ~ "Adult ICU",
  t %in% c("Haematology-Oncology AMW","Haematology-Oncology PMW","Transplant (BMT/solid) AMW",
           "Transplant (BMT/Solid) PMW") ~ "Haematology-oncology/transplant",
  t == "Paediatric Medical Ward" ~ "Paediatric medical",
  t == "Paediatric Surgical Ward" ~ "Paediatric surgical",
  t == "Paediatric Intensive Care Unit" ~ "Paediatric ICU",
  t == "Neonatal Medical Ward" ~ "Neonatal ward",
  t == "Neonatal Intensive Care Unit" ~ "Neonatal ICU", TRUE ~ NA_character_)
# ward types introduced only by the 2025 protocol (used for the "core wards" sensitivity analysis)
new_only <- c("Cardiology","Dermatology Ward","Geriatrics","Nephrology","Neurology","Psychiatry","Rehabilitation",
              "Isolation ward, e.g. COVID patients","Digestive tract surgery","Ear-nose-throat surg.","Neurosurgery",
              "Orthopaedics-Trauma surg.","Urological surg.","gynaecology-obstetrics","High Dependency Unit",
              "Transplant (BMT/solid) AMW")
ward_levels <- c("Adult medical","Adult surgical","Adult ICU","Haematology-oncology/transplant","Paediatric medical",
                 "Paediatric surgical","Paediatric ICU","Neonatal ward","Neonatal ICU")
# bed-day tariff class used in the economic analysis (FONASA MAI tariffs, see 05_economic.R)
tariff_class <- function(w, t) case_when(w %in% c("Adult ICU","Paediatric ICU","Neonatal ICU") & t != "High Dependency Unit" ~ "ICU",
                                         t == "High Dependency Unit" ~ "Intermediate", TRUE ~ "Ward")

ward <- d %>% transmute(hosp = as.character(`Institution ID`), year = as.integer(`Year of survey`),
          dept_type = `Department type`, ward_type = factor(harm_ward(`Department type`), ward_levels),
          new_only = `Department type` %in% new_only, patients = Patients, beds = Beds,
          treated_any = `Treated patients`, survey_date = as.Date(`Survey date`))
L("Unmapped ward types:", sum(is.na(ward$ward_type)))
L("Wards with 0 patients (retained, contribute nothing):", sum(ward$patients == 0))

# ---- Prescription-level file ---------------------------------------------------
rx <- p %>% transmute(
  hosp = `Institution ID`, year = as.integer(`Year of survey`), pid = paste(hosp, year, `Survey Number`, sep = "_"),
  dept_type = `Department type`, ward_type = factor(harm_ward(`Department type`), ward_levels),
  new_only = `Department type` %in% new_only, activity = Activity,
  age_y = num(`Age years`), age_m = num(`Age months`), age_d = num(`Age days`), sex = Sex,
  name = `Antimicrobial name`, atc5 = ATC5, atc2 = ATC2, route = Route,
  dose = num(`Single Unit Dose`), unit = Unit, ndoses = num(`N Doses/day`),
  ddd_export = num(DDD), ddd_unit_export = `DDD unit`, aware_export = AWaRe,
  diag = Diagnosis, diag_site = `Diagnosis site`, indication = Indication, reason = `Reason in notes`,
  guideline = `Guideline Compliance`, stopreview = `Is a stop/review date documented`, treatment = Treatment,
  biomarker = `Treatment based on biomarker data`, culture = `Culture to lab (Yes/No)`,
  mdr_any = if_any(c(MRSA, MRCoNS, VRE, `ESBL-producing Enterobacteriaceae`,
     `3rd generation cephalosporin resistant Enterobacteriaceae non-ESBL producing or ESBL status unknown`,
     `Carbapenem-resistant Enterobacteriaceae`, `ESBL-producing non fermenter Gram-negative bacilli`,
     `Carbapenem-resistant non fermenter Gram-negative bacilli`, `Targeted treatment against other MDR organisms`),
     ~ toupper(.x) %in% c("YES","TRUE","1")),
  adm_date = as.Date(num(`Date admission in hospital`), origin = "1899-12-30"),
  days_am_to_pps = num(`N days AM to PPS`))

# age (years; infants recorded in months/days)
rx <- rx %>% mutate(age = coalesce(age_y, age_m / 12, age_d / 365.25),
  age_grp = case_when(ward_type %in% c("Neonatal ward","Neonatal ICU") | (!is.na(age) & age < 28/365.25) ~ "Neonate (<28 days)",
                      age < 18 ~ "Child (28 days-17 y)", age < 65 ~ "Adult 18-64 y", age >= 65 ~ "Adult >=65 y",
                      TRUE ~ NA_character_),
  sex = na_if(sex, "U"))

# indication groups (Global-PPS codes)
rx <- rx %>% mutate(ind_grp = case_when(
  indication == "CAI" ~ "Community-acquired infection",
  grepl("^HAI", indication) ~ "Healthcare-associated infection",
  grepl("^SP", indication) ~ "Surgical prophylaxis",
  indication == "MP" ~ "Medical prophylaxis",
  TRUE ~ "Other/unknown"),
  sp_prolonged = ifelse(grepl("^SP", indication), indication == "SP3", NA))

# ---- Antibiotic scope, WHO AWaRe and WHO ATC/DDD crosswalk ---------------------------
# Antibiotic scope for AWaRe analyses (WHO AWaRe antibiotic list): ATC J01, A07AA (intestinal
# antibiotics), P01AB01 (oral/rectal metronidazole) and J04AB (rifamycins). Antimycobacterials
# other than rifamycins, antifungals and antivirals are excluded.
rx <- rx %>% mutate(
  is_j01 = atc2 == "J01",
  is_abx = is_j01 | atc5 %in% c("A07AA09","A07AA11","A07AA12","P01AB01") | grepl("^J04AB", atc5),
  # A07AA02 nystatin (antifungal) and the local codes A07AAX1/A07AAXX/A07AA51 (oral gentamicin,
  # tobramycin, neomycin combinations; n=3) are excluded from the AWaRe scope (audit trail item).
  # Co-trimoxazole: the J01EE02-J01EE07 sulphonamide-trimethoprim combinations are not marketed in Chile;
  # they are assumed to be mis-coded co-trimoxazole (J01EE01) and recoded (audit trail item).
  atc5_h = ifelse(atc5 %in% c("J01EE02","J01EE03","J01EE04","J01EE05","J01EE07"), "J01EE01", atc5))

# WHO AWaRe 2023 classification (verified to match the Global-PPS export for every agent present;
# J01XX01 fosfomycin is route-dependent: oral = Watch, parenteral = Reserve).
rx <- rx %>% mutate(aware = case_when(
  !is_abx ~ NA_character_,
  atc5_h == "J01EE01" ~ "Access",
  aware_export == "ACCESS" ~ "Access", aware_export == "WATCH" ~ "Watch", aware_export == "RESERVE" ~ "Reserve",
  aware_export == "NOT_RECOMMENDED" ~ "Not recommended",
  atc5 == "P01AB01" ~ "Access",           # rectal metronidazole exported as UNCLASSIFIED
  TRUE ~ "Unclassified"))

# WHO DDDs (ATC/DDD Index; values as exported by Global-PPS, which match the 2019+ revised DDDs).
# Gaps filled by the analysts:
#   J01EE01 co-trimoxazole: WHO DDD = 4 UD; operationalised as 1.92 g combined SMX+TMP
#           (1600 mg SMX + 320 mg TMP) if the recorded unit dose >= 400 mg, or 0.32 g TMP if < 400 mg
#           (dose recorded as trimethoprim component).
#   J01DI04 cefiderocol: 6 g (parenteral).
#   J01CR50 / J01RA01 / J01CA51 / J01DD51 / J01DD54 "combinations": no WHO DDD -> DDD not calculable.
rx <- rx %>% mutate(
  ddd_who = case_when(atc5_h == "J01DI04" ~ 6, atc5_h == "J01EE01" ~ NA_real_, TRUE ~ ddd_export),
  ddd_unit = case_when(atc5_h == "J01DI04" ~ "g", TRUE ~ ddd_unit_export),
  # convert recorded unit dose to the DDD unit
  dose_in_dddunit = case_when(
    atc5_h == "J01EE01" & unit == "mg" ~ dose / 1000, atc5_h == "J01EE01" & unit == "g" ~ dose,
    ddd_unit == "g"  & unit == "mg" ~ dose / 1000,
    ddd_unit == "g"  & unit == "g"  ~ dose,
    ddd_unit == "g"  & unit == "MU" & grepl("^J01CE", atc5_h) ~ dose * 0.6,      # 1 MU benzylpenicillin = 0.6 g
    ddd_unit == "g"  & unit == "IU" & grepl("^J01CE", atc5_h) ~ dose / 1e6 * 0.6,
    ddd_unit == "MU" & unit == "IU" ~ dose / 1e6, ddd_unit == "MU" & unit == "MU" ~ dose,
    TRUE ~ NA_real_),
  ddd_who = ifelse(atc5_h == "J01EE01", ifelse(dose_in_dddunit >= 0.4, 1.92, 0.32), ddd_who),
  ddd_unit = ifelse(atc5_h == "J01EE01", "g", ddd_unit),
  pdd = dose_in_dddunit * ndoses,                    # prescribed daily dose in DDD units
  ddd_day = pdd / ddd_who)                           # number of WHO DDDs administered per day

# plausibility of daily DDDs (likely unit/frequency entry errors, e.g. '2 mg' ceftriaxone):
# flag > 6 DDD/day at any age, or < 0.1 DDD/day in adults (weight-based paediatric/neonatal doses are
# legitimately small; WHO DDDs are defined for adults, so DDD metrics are reported for adults only).
rx <- rx %>% mutate(ddd_flag = !is.na(ddd_day) & (ddd_day > 6 | (ddd_day < 0.1 & !is.na(age) & age >= 18)))
L("Antibiotic prescriptions:", sum(rx$is_abx), "| J01:", sum(rx$is_j01))
L("Antibiotic Rx with calculable DDD/day:", sum(rx$is_abx & !is.na(rx$ddd_day)), "; implausible (flagged):", sum(rx$is_abx & rx$ddd_flag))
L("Antibiotic Rx with AWaRe Unclassified:", sum(rx$aware == "Unclassified", na.rm = TRUE))

xw <- rx %>% filter(is_abx) %>% group_by(atc5 = atc5_h, agent = name, route, aware, ddd_who = ifelse(atc5_h=="J01EE01", NA, ddd_who), ddd_unit) %>%
  summarise(n_rx = n(), n_2015 = sum(year==2015), n_2017 = sum(year==2017), n_2025 = sum(year==2025),
            n_ddd_calc = sum(!is.na(ddd_day)), median_ddd_day = round(median(ddd_day, na.rm=TRUE), 2), .groups="drop") %>%
  arrange(atc5, route)
write.csv(xw, "output/crosswalk_atc_ddd_aware.csv", row.names = FALSE)

# ---- Patient-level file (treated patients) ----------------------------------------
pt <- rx %>% group_by(hosp, year, pid) %>% summarise(
  ward_type = first(ward_type), dept_type = first(dept_type), new_only = first(new_only), activity = first(activity),
  age = first(age), age_grp = first(age_grp), sex = first(sex),
  n_am = n(), n_abx = sum(is_abx), n_j01 = sum(is_j01),
  any_j01 = n_j01 > 0, any_abx = n_abx > 0,
  any_access = any(aware == "Access", na.rm=TRUE), any_watch = any(aware == "Watch", na.rm=TRUE),
  any_reserve = any(aware == "Reserve", na.rm=TRUE),
  only_access = n_abx > 0 & all(aware[is_abx] == "Access"),
  ddd_day = ifelse(all(!is.na(ddd_day[is_abx]) & !ddd_flag[is_abx]), sum(ddd_day[is_abx]), NA_real_),
  # main indication of the patient: hierarchy HAI > CAI > SP > MP > other
  ind_grp = c("Healthcare-associated infection","Community-acquired infection","Surgical prophylaxis",
              "Medical prophylaxis","Other/unknown")[min(match(ind_grp[is_abx | !any(is_abx)], c("Healthcare-associated infection",
              "Community-acquired infection","Surgical prophylaxis","Medical prophylaxis","Other/unknown")))],
  targeted = any(treatment == "TARGETED", na.rm = TRUE),
  diag_site = names(sort(table(diag_site), decreasing = TRUE))[1],
  .groups = "drop") %>% mutate(n_abx_cat = cut(n_abx, c(-Inf,0,1,2,Inf), c("0","1","2",">=3")))

# ---- Ward-level aggregation: patients with >=1 J01 / >=1 antibiotic per hospital x wave x ward type
num_wt <- pt %>% group_by(hosp, year, ward_type) %>% summarise(n_j01 = sum(any_j01), n_abx = sum(any_abx), n_any = n(), .groups = "drop")
den_wt <- ward %>% group_by(hosp, year, ward_type) %>% summarise(new_only_pts = sum(patients[new_only]),   # computed before 'patients' is overwritten
           patients = sum(patients), beds = sum(beds, na.rm=TRUE), treated_any = sum(treated_any), .groups = "drop")
cell <- full_join(den_wt, num_wt, by = c("hosp","year","ward_type")) %>% mutate(across(c(n_j01, n_abx, n_any), ~ coalesce(.x, 0L)))
chk <- cell %>% filter(n_any != treated_any)
L("Hospital x ward-type cells where patient-sheet count != department 'treated patients':", nrow(chk))
if (nrow(chk)) L(capture.output(print(as.data.frame(chk))))
L("Cells with numerator > denominator:", sum(cell$n_j01 > cell$patients))

# ---- save ---------------------------------------------------------------------------
saveRDS(rx, "data/rx.rds"); saveRDS(pt, "data/pt.rds"); saveRDS(ward, "data/ward.rds")
saveRDS(cell, "data/cell.rds"); saveRDS(hosp, "data/hosp.rds")
write.csv(hosp %>% select(hcode, year, subtype, teaching, sector, region, all_wards, protocol, pattern),
          "output/hospital_participation_anonymised.csv", row.names = FALSE)

dict <- tribble(~variable, ~level, ~definition,
 "patients", "ward", "Inpatients on the ward at 08:00 on the survey day (Global-PPS denominator); day-case patients excluded",
 "any_j01", "patient", "Patient receiving >=1 antibacterial for systemic use (ATC J01) at 08:00 on the survey day",
 "is_abx", "prescription", "Antibiotic in WHO AWaRe scope: J01, A07AA09/11/12, P01AB01, J04AB",
 "aware", "prescription", "WHO AWaRe 2023 category (Access/Watch/Reserve/Not recommended/Unclassified)",
 "ddd_day", "prescription/patient", "Prescribed daily dose / WHO DDD (number of DDDs per day on the survey day)",
 "ward_type", "ward", "Harmonised ward type (9 categories; 2025 subspecialty wards mapped to the 2015/2017 categories)",
 "ind_grp", "prescription/patient", "Indication group: CAI, HAI (HAI1-6 incl. 2025 subcodes), surgical prophylaxis (SP1-3), medical prophylaxis, other/unknown",
 "sp_prolonged", "prescription", "Surgical prophylaxis for >1 day (SP3)",
 "guideline", "prescription", "Compliance with local guideline: YES/NO/NOT_ASSESSABLE/NO_INFORMATION",
 "stopreview", "prescription", "Stop or review date documented in the notes",
 "treatment", "prescription", "EMPIRICAL vs TARGETED (based on microbiology result)",
 "age_grp", "patient", "Neonate (<28 d or neonatal ward), child, adult 18-64, adult >=65",
 "sector", "hospital", "Public SNSS / private / other public (state university, armed forces, police) — analyst-derived",
 "hcode", "hospital", "Anonymised hospital code (H01-H36)")
write.csv(dict, "output/data_dictionary.csv", row.names = FALSE)
close(log)
