# =============================================================================
# 09_resistance.R — antibiotic treatment directed at resistant organisms, 2015-2025
# Harmonisation: 2015 and 2017 record, per prescription, yes/no flags for nine
# resistance phenotypes targeted by treatment; 2025 records up to three organisms
# per prescription with a resistance phenotype ("Resist type MO1-3"). Both are
# mapped to the same phenotype list. Scope: antibiotic prescriptions (is_abx).
# Denominators: antibiotic-treated patients; targeted antibiotic prescriptions.
# Uncertainty: hospital-cluster bootstrap (B = 2000), percentile intervals.
# Output: output/resistance_indicators.csv, output/resistance_types.csv,
#         output/resistance_organisms_2025.csv; figures/Figure3_resistance.(tiff|png)
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
setwd("/Users/kasimallelhenriquez/Dropbox/B_Projects/0_PUC/PPS_Chile/All years/analysis")
raw <- readRDS("data/patients_raw.rds"); rx <- readRDS("data/rx.rds"); pt <- readRDS("data/pt.rds")
stopifnot(nrow(raw) == nrow(rx), all(rx$pid == paste(raw$`Institution ID`, raw$`Year of survey`, raw$`Survey Number`, sep = "_")))
set.seed(20251124); B <- 2000; yrs <- c(2015, 2017, 2025)

ph <- c("MRSA", "MRCoNS", "VRE", "ESBL-E", "3GCR-E", "CRE", "ESBL-NF", "CR-NF", "Other")
ph_lab <- c(MRSA = "MRSA", MRCoNS = "MRCoNS", VRE = "VRE", `ESBL-E` = "ESBL Enterobacterales",
            `3GCR-E` = "3GC-resistant Enterobacterales\u2021", CRE = "Carbapenem-resistant Enterobacterales",
            `ESBL-NF` = "ESBL non-fermenters", `CR-NF` = "Carbapenem-resistant non-fermenters", Other = "Other MDR organisms")
flag_cols <- c(MRSA = "MRSA", MRCoNS = "MRCoNS", VRE = "VRE", `ESBL-E` = "ESBL-producing Enterobacteriaceae",
  `3GCR-E` = "3rd generation cephalosporin resistant Enterobacteriaceae non-ESBL producing or ESBL status unknown",
  CRE = "Carbapenem-resistant Enterobacteriaceae", `ESBL-NF` = "ESBL-producing non fermenter Gram-negative bacilli",
  `CR-NF` = "Carbapenem-resistant non fermenter Gram-negative bacilli", Other = "Targeted treatment against other MDR organisms")
map25 <- c(MRSA = "MRSA", MRCoNS = "MRCoNS", VRE = "VRE", ESBL = "ESBL-E", `3GCREB` = "3GCR-E", CRE = "CRE",
           `ESBL-NF` = "ESBL-NF", `CR-NF` = "CR-NF", `Other MDRO` = "Other", MLS = "Other", Azoles = "Other")

# prescription x phenotype indicator matrix
M <- sapply(ph, function(k) {
  old <- toupper(raw[[flag_cols[[k]]]]) %in% c("YES", "TRUE", "1")
  new <- Reduce(`|`, lapply(paste("Resist type MO", 1:3, sep = ""), function(v) unname(map25[raw[[v]]]) %in% k))
  ifelse(raw$`Year of survey` == 2025, new, old) })
r <- bind_cols(rx %>% select(hosp, year, pid, ward_type, ind_grp, treatment, aware, is_abx), as_tibble(M)) %>%
  mutate(any_res = rowSums(across(all_of(ph))) > 0) %>% filter(is_abx)
cat("Antibiotic prescriptions directed at a resistant organism, by wave:\n"); print(table(r$year, r$any_res))

# patient level (antibiotic-treated patients only)
p <- r %>% group_by(hosp, year, pid) %>% summarise(across(all_of(c(ph, "any_res")), any),
  icu = any(ward_type %in% c("Adult ICU", "Paediatric ICU", "Neonatal ICU")),
  hai = any(ind_grp == "Healthcare-associated infection"), cai = any(ind_grp == "Community-acquired infection"),
  .groups = "drop") %>%
  mutate(carb_res = CRE | `CR-NF`, gpos = MRSA | MRCoNS | VRE, esbl3 = `ESBL-E` | `3GCR-E` | `ESBL-NF`)
stopifnot(nrow(p) == sum(pt$any_abx))

ind <- function(r, p) {
  out <- c()
  for (y in yrs) {
    py <- p[p$year == y, ]; ry <- r[r$year == y & r$treatment %in% "TARGETED", ]
    v <- c(pt_res = mean(py$any_res), tg_res = mean(ry$any_res),
           pt_carb = mean(py$carb_res), pt_gpos = mean(py$gpos), pt_esbl3 = mean(py$esbl3),
           icu_res = mean(py$any_res[py$icu]), nonicu_res = mean(py$any_res[!py$icu]),
           hai_res = mean(py$any_res[py$hai]), cai_res = mean(py$any_res[py$cai]),
           setNames(colMeans(py[, ph]), paste0("type_", ph))) * 100
    names(v) <- paste0(names(v), "_", y); out <- c(out, v) }
  for (b in unique(sub("_\\d{4}$", "", names(out)))) out[paste0(b, "_diff_2015_2025")] <- out[paste0(b, "_2025")] - out[paste0(b, "_2015")]
  out }
est <- ind(r, p)
rs <- split(r, r$hosp); ps <- split(p, p$hosp); H <- names(ps)
bt <- t(replicate(B, { s <- sample(H, replace = TRUE); ind(bind_rows(rs[s]), bind_rows(ps[s])) }))
res <- tibble(indicator = names(est), est = est, lo = apply(bt, 2, quantile, 0.025, na.rm = TRUE),
              hi = apply(bt, 2, quantile, 0.975, na.rm = TRUE))
write.csv(res, "output/resistance_indicators.csv", row.names = FALSE)

# counts by phenotype and wave
cnt <- p %>% group_by(year) %>% summarise(n_pt = n(), across(all_of(ph), sum), any = sum(any_res)) %>%
  pivot_longer(-c(year, n_pt), names_to = "type", values_to = "n") %>% mutate(pct = 100 * n / n_pt)
write.csv(cnt, "output/resistance_types.csv", row.names = FALSE)

# AWaRe composition of prescriptions directed at resistant organisms
aw <- r %>% filter(any_res, aware %in% c("Access", "Watch", "Reserve")) %>% mutate(cat = aware) %>%
  count(year, cat) %>% group_by(year) %>% mutate(pct = 100 * n / sum(n), N = sum(n)) %>% ungroup()
write.csv(aw, "output/resistance_aware.csv", row.names = FALSE)

# 2025: resistance phenotype among identified bacterial organisms (unique patient x organism)
s25 <- raw %>% mutate(i = row_number()) %>% filter(`Year of survey` == 2025, rx$is_abx) %>%
  select(i, pid = `Survey Number`, hosp = `Institution ID`, MO_1, `Resist type MO1`, MO_2, `Resist type MO2`, MO_3, `Resist type MO3`)
org <- bind_rows(lapply(1:3, function(k) s25 %>% transmute(pid = paste(hosp, pid), org = .data[[paste0("MO_", k)]],
         rt = .data[[paste0("Resist type MO", k)]]))) %>% filter(!is.na(org), org != "") %>%
  mutate(rt = unname(map25[rt])) %>% group_by(pid, org) %>% summarise(rt = first(na.omit(rt)), .groups = "drop") %>%
  mutate(org = case_when(grepl("^Enterococcus", org) ~ "Enterococcus spp.",
                         org %in% c("Staphylococcus epidermidis", "Staphylococcus haemolyticus", "Other coagulase-negative staphylococci (CNS)") ~ "Coagulase-negative staphylococci",
                         TRUE ~ org))
top_org <- c("Escherichia coli", "Klebsiella pneumoniae", "Staphylococcus aureus", "Pseudomonas aeruginosa",
             "Enterococcus spp.", "Coagulase-negative staphylococci")
o25 <- org %>% filter(org %in% top_org) %>% mutate(rt = coalesce(rt, "Susceptible or not reported")) %>%
  count(org, rt) %>% group_by(org) %>% mutate(N = sum(n), pct = 100 * n / N) %>% ungroup()
write.csv(o25, "output/resistance_organisms_2025.csv", row.names = FALSE)
print(res %>% filter(!grepl("type_", indicator)) %>% mutate(across(est:hi, ~ round(.x, 1))), n = 60)
print(o25 %>% group_by(org) %>% summarise(N = first(N), res = sum(pct[rt != "Susceptible or not reported"])))
print(aw)

# ============================== Figure 3 ==============================
L <- c(navy = "#00468B", red = "#ED0000", green = "#42B540", teal = "#0099B4", purple = "#925E9F",
       peach = "#FDAF91", darkred = "#AD002A", grey = "#ADB6B6", black = "#1B1919")
FONT <- "Times New Roman"
AW <- c(Access = "#3F8F5F", Watch = "#C9A227", Reserve = "#AD002A", `Not recommended/unclassified` = L[["grey"]])
WV <- c(`2015` = L[["teal"]], `2017` = L[["purple"]], `2025` = L[["navy"]])
th <- theme_classic(base_size = 9.5, base_family = FONT) +
  theme(axis.line = element_line(linewidth = 0.35, colour = "grey25"), axis.ticks = element_line(linewidth = 0.3, colour = "grey25"),
        axis.text = element_text(colour = "grey15"), plot.title = element_text(face = "bold", size = 10, hjust = 0),
        plot.title.position = "plot", legend.key.size = unit(0.35, "cm"), legend.text = element_text(size = 8.5),
        legend.title = element_blank(), panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
        strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0))
g <- function(k) res %>% filter(indicator %in% paste0(k, "_", yrs)) %>% mutate(year = as.integer(sub(".*_", "", indicator)))

# A: overall
fa <- bind_rows(g("pt_res") %>% mutate(grp = "Antibiotic-treated patients"),
                g("tg_res") %>% mutate(grp = "Targeted antibiotic prescriptions"))
pA <- ggplot(fa, aes(year, est, colour = grp)) + geom_line(linewidth = 0.7, position = position_dodge(0.9)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.35, linewidth = 0.5, position = position_dodge(0.9)) +
  scale_colour_manual(values = c(L[["navy"]], L[["teal"]])) +
  scale_x_continuous(breaks = yrs, expand = expansion(add = 1.2)) + scale_y_continuous(limits = c(0, 50), expand = c(0, 0)) +
  labs(x = NULL, y = "Directed at a resistant organism (%)", title = "A  Treatment directed at resistant organisms") +
  th + theme(legend.position = c(0.02, 0.02), legend.justification = c(0, 0))

# B: phenotype by wave (% of antibiotic-treated patients)
fb <- cnt %>% filter(type != "any") %>% mutate(type = factor(ph_lab[type], rev(ph_lab)), year = factor(year))
pB <- ggplot(fb, aes(pct, type, fill = year)) +
  geom_col(position = position_dodge2(reverse = TRUE, padding = 0.1), width = 0.8, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = WV) + scale_x_continuous(limits = c(0, 6), expand = c(0, 0)) +
  labs(x = "Antibiotic-treated patients (%)", y = NULL, title = "B  Resistance phenotype targeted") +
  th + theme(legend.position = c(0.98, 0.02), legend.justification = c(1, 0),
             panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3))

# E: AWaRe of prescriptions directed at resistant organisms
nE <- aw %>% distinct(year, N)
pD_aw <- ggplot(aw %>% mutate(cat = factor(cat, rev(names(AW)))), aes(factor(year), pct, fill = cat)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(pct >= 6, sprintf("%.0f", pct), "")), position = position_stack(vjust = 0.5), colour = "white", size = 2.6, family = FONT) +
  geom_text(data = nE, aes(factor(year), 103, label = paste0("n=", N)), inherit.aes = FALSE, size = 2.5, family = FONT, colour = "grey30") +
  scale_fill_manual(values = AW[1:3], breaks = names(AW)[1:3]) +
  scale_y_continuous(limits = c(0, 106), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = NULL, y = "Prescriptions (%)", title = "D  AWaRe group of resistance-directed treatment") +
  guides(fill = guide_legend(nrow = 1)) + th + theme(legend.position = "bottom", legend.margin = margin(-4, 0, 0, 0))

# F: 2025 organisms
RT <- c(MRSA = L[["navy"]], MRCoNS = "#5B7DB1", VRE = L[["purple"]], `ESBL-E` = L[["teal"]], `3GCR-E` = "#7FC4D3",
        CRE = L[["darkred"]], `ESBL-NF` = "#5FA8A0", `CR-NF` = "#D46A6A", Other = "grey55", `Susceptible or not reported` = "grey88")
RT_lab <- c(ph_lab[names(RT)[1:9]], `Susceptible or not reported` = "No resistance reported")
fo <- o25 %>% mutate(rt = factor(rt, rev(names(RT))),
                     org = factor(org, rev(o25 %>% distinct(org, N) %>% arrange(desc(N)) %>% pull(org))))
nF <- fo %>% distinct(org, N)
used <- intersect(names(RT), unique(as.character(fo$rt)))
pF_res <- ggplot(fo, aes(pct, org, fill = rt)) + geom_col(width = 0.66, colour = "white", linewidth = 0.3) +
  scale_fill_manual(values = RT, breaks = used, labels = gsub("\\*", "", RT_lab[used])) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) + coord_cartesian(clip = "off") +
  scale_y_discrete(labels = function(x) paste0(ifelse(x %in% c("Enterococcus spp.", "Coagulase-negative staphylococci"), x, paste0("*", x, "*")), " (n=", nF$N[match(x, nF$org)], ")")) +
  labs(x = "Organisms identified (%)", y = NULL, title = "C  Resistance among organisms identified, 2025") +
  guides(fill = guide_legend(ncol = 2)) + th +
  theme(legend.position = "bottom", legend.margin = margin(-4, 0, 0, -60), axis.text.y = ggtext::element_markdown(), panel.grid.major.y = element_blank())

# E: quality indicators by wave (hospital-cluster bootstrap CIs from 02_descriptive.R)
qb <- read.csv("output/indicators_boot.csv")
qi <- c(reason = "Reason\nin notes", guide_c = "Guideline-\ncompliant*", targeted = "Targeted\ntreatment",
        stoprev = "Stop or\nreview date", sp_prol = "Surgical\nprophylaxis\n>1 day\u2020")
fe <- qb %>% filter(indicator %in% as.vector(outer(names(qi), yrs, paste, sep = "_"))) %>%
  mutate(k = sub("_\\d{4}$", "", indicator), year = factor(sub(".*_", "", indicator)), k = factor(qi[k], qi))
pE <- ggplot(fe, aes(k, est, colour = year)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(0.6), size = 0.3, linewidth = 0.5) +
  scale_colour_manual(values = WV) + scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  labs(x = NULL, y = "Prescriptions (%)", title = "E  Quality of antibiotic prescribing") +
  th + theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))

# F: stop or review documentation by AWaRe group and wave
ff <- rx %>% filter(is_abx, aware %in% c("Access", "Watch", "Reserve")) %>% group_by(aware, year) %>%
  summarise(n = n(), pct = 100 * mean(stopreview == "Yes"), .groups = "drop") %>%
  mutate(aware = factor(aware, c("Access", "Watch", "Reserve")), year = factor(year))
pF <- ggplot(ff, aes(aware, pct, fill = year)) + geom_col(position = position_dodge(0.8), width = 0.74, colour = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.0f", pct)), position = position_dodge(0.8), vjust = -0.4, size = 2.5, family = FONT) +
  scale_fill_manual(values = WV) + scale_y_continuous(limits = c(0, 60), expand = c(0, 0)) +
  labs(x = NULL, y = "Stop or review date documented (%)", title = "F  Stop or review documentation by AWaRe group") +
  th + theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))
write.csv(ff, "output/stopreview_by_aware.csv", row.names = FALSE)

fig <- (pA | pB) / (pF_res | pD_aw) / (pE | pF) + plot_layout(heights = c(1, 1.05, 1))
ggsave("figures/Figure3_resistance.tiff", fig, width = 9.2, height = 11, dpi = 500, device = "tiff", compression = "lzw", bg = "white")
ggsave("figures/Figure3_resistance.png", fig, width = 9.2, height = 11, dpi = 500, bg = "white")
cat("Figure 3 saved\n")
