# =============================================================================
# 06_figures.R — manuscript and appendix figures (Lancet palette, Times New Roman)
# Output: TIFF (500 dpi, LZW) for submission and PNG (500 dpi) for the Word documents.
# Figure 1 (6 panels) prevalence, ward groups, AWaRe, top agents, hospital Access, DDDs by syndrome
# Figure 2 antibiotic choice by infection syndrome x agent (cells split by wave)
# Figure 3 decomposition of change and between-hospital heterogeneity
# Figure 4 acquisition expenditure
# Appendix figure S1 prescribing quality
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
setwd("/Users/kasimallelhenriquez/Dropbox/B_Projects/0_PUC/PPS_Chile/All years/analysis")
dir.create("figures", showWarnings = FALSE); unlink(grep("Figure3_resistance", list.files("figures", full.names = TRUE), value = TRUE, invert = TRUE))
res <- readRDS("output/indicators_boot.rds"); econ <- readRDS("output/econ_results.rds")
rx <- readRDS("data/rx.rds"); cell <- readRDS("data/cell.rds"); hosp <- readRDS("data/hosp.rds")
sens <- read.csv("output/sensitivity_core.csv"); rs <- readRDS("output/risk_standardised_access.rds")

# Lancet palette (ggsci "lancet")
L <- c(navy = "#00468B", red = "#ED0000", green = "#42B540", teal = "#0099B4", purple = "#925E9F",
       peach = "#FDAF91", darkred = "#AD002A", grey = "#ADB6B6", black = "#1B1919")
FONT <- "Times New Roman"
# AWaRe: fixed muted Lancet-style colours (Access green, Watch gold, Reserve red) — use in every AWaRe figure
AW <- c(Access = "#3F8F5F", Watch = "#C9A227", Reserve = "#AD002A", `Not recommended/unclassified` = L[["grey"]])
WV <- c(`2015` = L[["teal"]], `2017` = L[["purple"]], `2025` = L[["navy"]])
th <- theme_classic(base_size = 9.5, base_family = FONT) +
  theme(axis.line = element_line(linewidth = 0.35, colour = "grey25"), axis.ticks = element_line(linewidth = 0.3, colour = "grey25"),
        axis.text = element_text(colour = "grey15"), plot.title = element_text(face = "bold", size = 10, hjust = 0),
        plot.title.position = "plot", legend.key.size = unit(0.35, "cm"), legend.text = element_text(size = 8.5),
        legend.title = element_blank(), panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
        strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0))
save_fig <- function(p, name, w, h) {
  ggsave(file.path("figures", paste0(name, ".tiff")), p, width = w, height = h, dpi = 500, device = "tiff", compression = "lzw", bg = "white")
  ggsave(file.path("figures", paste0(name, ".png")), p, width = w, height = h, dpi = 500, bg = "white") }
ind <- function(i) res %>% filter(indicator %in% paste0(i, "_", c(2015, 2017, 2025))) %>% mutate(year = as.integer(sub(".*_", "", indicator)))

syn <- c(GI = "Gastrointestinal", SSTBJ = "Skin, soft tissue, bone and joint", RESP = "Respiratory", NDS = "No defined site",
         UTI = "Urinary tract", GUOB = "Genital and obstetric", CNS = "Central nervous system", CVS = "Cardiovascular", ENT = "Ear, nose and throat")
treat <- c("Community-acquired infection", "Healthcare-associated infection")
adult_cells <- c("Adult medical","Adult surgical","Adult ICU","Haematology-oncology/transplant")

# ======================= Figure 1 (six panels) =======================
coh <- sens %>% filter(analysis == "S1 All-three-wave cohort (6 hospitals)", indicator == "prev", year %in% c("2015","2017","2025")) %>%
  transmute(year = as.integer(year), est, lo, hi, grp = "Six hospitals in all three waves")
f1a <- bind_rows(ind("prev_abx") %>% transmute(year, est, lo, hi, grp = "All participating hospitals"), coh)
pA <- ggplot(f1a, aes(year, est, colour = grp)) + geom_line(linewidth = 0.7, position = position_dodge(0.9)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.35, linewidth = 0.5, position = position_dodge(0.9)) +
  scale_colour_manual(values = c("All participating hospitals" = L[["navy"]], "Six hospitals in all three waves" = L[["teal"]])) +
  scale_x_continuous(breaks = c(2015, 2017, 2025), expand = expansion(add = 1.2)) + scale_y_continuous(limits = c(0, 60), expand = c(0, 0)) +
  labs(x = NULL, y = "Inpatients receiving antibiotics (%)", title = "A  Prevalence of antibiotic use") +
  th + theme(legend.position = c(0.02, 0.04), legend.justification = c(0, 0))
wg <- function(w) case_when(w %in% c("Adult medical","Adult surgical","Haematology-oncology/transplant") ~ "Adult wards",
  w == "Adult ICU" ~ "Adult ICU", w %in% c("Paediatric medical","Paediatric surgical","Paediatric ICU") ~ "Paediatric", TRUE ~ "Neonatal")
f1b <- cell %>% mutate(g = factor(wg(ward_type), c("Adult wards","Adult ICU","Paediatric","Neonatal"))) %>% group_by(g, year) %>%
  summarise(p = 100 * sum(n_abx) / sum(patients), .groups = "drop")
pB <- ggplot(f1b, aes(g, p, fill = factor(year))) + geom_col(position = position_dodge(0.8), width = 0.74, colour = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.0f", p)), position = position_dodge(0.8), vjust = -0.4, size = 2.5, family = FONT) +
  scale_fill_manual(values = WV) + scale_y_continuous(limits = c(0, 70), expand = c(0, 0)) +
  labs(x = NULL, y = "Inpatients receiving antibiotics (%)", title = "B  Prevalence by ward group") + th +
  theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))
f2a <- bind_rows(lapply(c(2015, 2017, 2025), function(y) tibble(year = factor(y), cat = names(AW),
  pct = sapply(c("acc_rx_","wat_rx_","res_rx_","nr_rx_"), function(k) res$est[res$indicator == paste0(k, y)])))) %>% mutate(cat = factor(cat, rev(names(AW))))
lab2a <- f2a %>% arrange(year, desc(cat)) %>% group_by(year) %>% mutate(top = cumsum(pct), y = top - pct / 2,
  y = ifelse(cat == "Watch", top - pct * 0.2, y)) %>% ungroup() %>% filter(pct >= 3)
pC <- ggplot(f2a, aes(year, pct, fill = cat)) + geom_col(width = 0.6, colour = "white", linewidth = 0.3) +
  geom_text(data = lab2a, aes(y = y, label = sprintf("%.1f", pct)), size = 2.7, family = FONT, colour = ifelse(lab2a$cat == "Watch", "black", "white")) +
  geom_hline(yintercept = c(60, 70), linetype = c("22", "11"), linewidth = 0.4) +
  annotate("text", x = 3.38, y = c(60, 70), label = c("60% target", "70% target"), hjust = 0, vjust = -0.35, size = 2.6, family = FONT) +
  scale_fill_manual(values = AW, breaks = names(AW)) + scale_y_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%")) +
  coord_cartesian(xlim = c(0.6, 3.6), clip = "off") + labs(x = NULL, y = "Antibiotic prescriptions", title = "D  WHO AWaRe distribution") +
  th + theme(legend.position = "bottom", plot.margin = margin(5, 40, 5, 5)) + guides(fill = guide_legend(nrow = 2))
ag <- readRDS("output/agents_by_year.rds"); top <- ag %>% filter(year == 2025) %>% slice_max(pct, n = 10)
f2b <- ag %>% filter(agent %in% top$agent) %>% mutate(agent = factor(agent, rev(top$agent)))
pD <- ggplot() + geom_col(data = f2b %>% filter(year == 2025), aes(pct, agent, fill = aware), width = 0.68) +
  geom_point(data = f2b %>% filter(year != 2025), aes(pct, agent, shape = factor(year)), size = 1.9, fill = "white", colour = L[["black"]], stroke = 0.5) +
  geom_text(data = f2b %>% group_by(agent) %>% summarise(xm = max(pct), lab = sprintf("%.1f", pct[year == 2025])), aes(xm, agent, label = lab),
            hjust = 0, size = 2.7, family = FONT, nudge_x = 0.9) +
  scale_fill_manual(values = AW, guide = "none") + scale_shape_manual(values = c(`2015` = 21, `2017` = 23)) +
  scale_x_continuous(limits = c(0, 25), expand = c(0, 0)) + labs(x = "Antibiotic prescriptions, 2025 (%)", y = NULL, title = "E  Ten most prescribed antibiotics, 2025") +
  th + theme(legend.position = c(0.98, 0.04), legend.justification = c(1, 0), panel.grid.major.y = element_blank())
r25 <- rs %>% filter(year == 2025) %>% arrange(rs) %>% mutate(hcode = factor(hcode, hcode))
pE <- ggplot(r25, aes(y = hcode)) + geom_vline(xintercept = c(60, 70), linetype = c("22", "11"), linewidth = 0.4) +
  geom_vline(xintercept = unique(r25$nat), colour = "grey55", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = rs_lo, xmax = pmin(rs_hi, 100), colour = "Case-mix-standardised share (95% CI)"), height = 0, linewidth = 0.6) +
  geom_point(aes(x = rs, colour = "Case-mix-standardised share (95% CI)"), size = 1.8) +
  geom_point(aes(x = obs, shape = "Crude share"), size = 1.5, colour = L[["black"]]) +
  scale_colour_manual(values = c("Case-mix-standardised share (95% CI)" = AW[["Access"]])) + scale_shape_manual(values = c("Crude share" = 4)) +
  scale_x_continuous(limits = c(15, 100), expand = c(0, 0)) +
  labs(x = "Access share of prescriptions, 2025 (%)", y = "Hospital", title = "F  Access share by hospital, 2025") + th +
  theme(axis.text.y = element_text(size = 6), panel.grid.major.y = element_blank(), legend.position = "bottom", legend.box = "vertical",
        legend.spacing.y = unit(0, "cm"), legend.margin = margin(0, 0, 0, 0))
dd <- rx %>% filter(is_abx, !ddd_flag, !is.na(ddd_day), !is.na(age), age >= 18, ward_type %in% adult_cells, ind_grp %in% treat, diag_site %in% names(syn)) %>%
  mutate(syndrome = unname(syn[diag_site])) %>% count(syndrome, year, wt = ddd_day, name = "ddd") %>%
  left_join(cell %>% filter(ward_type %in% adult_cells) %>% group_by(year) %>% summarise(N = sum(patients)), by = "year") %>% mutate(v = 100 * ddd / N)
ordF <- dd %>% group_by(syndrome) %>% summarise(t = sum(v)) %>% arrange(t) %>% pull(syndrome)
pF <- ggplot(dd %>% mutate(syndrome = factor(syndrome, ordF), yr = factor(year, c(2025, 2017, 2015))), aes(v, syndrome, fill = factor(year), group = yr)) +
  geom_col(position = position_dodge(0.8), width = 0.76, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = WV) + scale_x_continuous(expand = c(0, 0), limits = c(0, 17)) +
  labs(x = "DDDs per 100 adult inpatients (survey day)", y = NULL, title = "C  Treatment DDDs by infection syndrome") + th +
  theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
        legend.position = c(0.98, 0.04), legend.justification = c(1, 0))
p1 <- (pA | pB) / (pF | pC) / (pD | pE) + plot_layout(heights = c(1, 1.1, 1.2))
save_fig(p1, "Figure1_use_AWaRe", 8.6, 10.6)

# ======================= Figure 2: syndrome x agent heatmap =======================
nm <- function(a, n) case_when(a == "J01CR01" ~ "Ampicillin–sulbactam", a == "J01CR05" ~ "Piperacillin–tazobactam", a == "J01DH51" ~ "Imipenem–cilastatin",
  a == "J01EE01" ~ "Co-trimoxazole", a == "J01CR02" ~ "Amoxicillin–clavulanate", a == "J01DD52" ~ "Ceftazidime–avibactam",
  a %in% c("J01XD01","P01AB01") ~ "Metronidazole", a %in% c("J01XA01","A07AA09") ~ "Vancomycin", TRUE ~ n)
tx <- rx %>% filter(is_abx, ind_grp %in% treat, diag_site %in% names(syn)) %>% mutate(agent = nm(atc5_h, name), syndrome = unname(syn[diag_site]))
top15 <- tx %>% count(agent, sort = TRUE) %>% slice_head(n = 15) %>% pull(agent)
aw15 <- tx %>% filter(agent %in% top15) %>% count(agent, aware) %>% group_by(agent) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup()
h <- tx %>% count(syndrome, year, agent) %>% group_by(syndrome, year) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup() %>% filter(agent %in% top15) %>%
  complete(syndrome, year, agent = top15, fill = list(n = 0, pct = 0))
synN <- tx %>% count(syndrome, year) %>% pivot_wider(names_from = year, values_from = n)
syn_ord <- tx %>% count(syndrome, sort = TRUE) %>% pull(syndrome)
h <- h %>% mutate(xi = match(agent, top15), yi = match(syndrome, rev(syn_ord)), off = c(`2015` = -1/3, `2017` = 0, `2025` = 1/3)[as.character(year)])
yl <- tibble(yi = seq_along(syn_ord), lab = rev(syn_ord)) %>% left_join(synN, by = c("lab" = "syndrome")) %>%
  mutate(lab2 = sprintf("%s\nn = %s · %s · %s", lab, `2015`, `2017`, `2025`))
xcol <- unname(c(Access = "#2F7A4D", Watch = "#A8841B", Reserve = "#AD002A")[aw15$aware[match(top15, aw15$agent)]])
yr_lab <- tidyr::crossing(xi = seq_along(top15), tibble(off = c(-1/3, 0, 1/3), yr = c("'15", "'17", "'25")))
p2 <- ggplot(h) +
  geom_tile(aes(x = xi + off, y = yi, fill = pct), width = 1/3, height = 0.92, colour = "white", linewidth = 0.2) +
  geom_tile(data = distinct(h, xi, yi), aes(x = xi, y = yi), width = 0.985, height = 0.92, fill = NA, colour = L[["black"]], linewidth = 0.45) +
  geom_text(aes(x = xi + off, y = yi, label = ifelse(pct >= 1, sprintf("%.0f", pct), "")), size = 1.85, family = FONT,
            colour = ifelse(h$pct >= 22, "white", "grey10")) +
  geom_text(data = yr_lab, aes(x = xi + off, y = 0.35, label = yr), size = 1.6, family = FONT, colour = "grey30") +
  scale_fill_gradientn(colours = c("#FFFFFF", "#D6E0EC", "#8EA8C8", "#3D6496", "#00468B", "#002A55"), values = c(0, 0.04, 0.2, 0.45, 0.7, 1),
                       limits = c(0, 45), oob = scales::squish, name = "Share of the syndrome's treatment prescriptions (%)") +
  scale_x_continuous(breaks = seq_along(top15), labels = top15, expand = c(0, 0), position = "top") +
  scale_y_continuous(breaks = yl$yi, labels = yl$lab2, expand = expansion(add = c(0.3, 0.05))) +
  labs(x = NULL, y = "Infection syndrome") + coord_cartesian(clip = "off") + th +
  theme(axis.text.x.top = element_text(angle = 40, hjust = 0, vjust = 0, colour = xcol, face = "bold"),
        axis.text.y = element_text(lineheight = 0.9, size = 8.3), axis.title.y = element_text(face = "bold"),
        axis.line = element_blank(), axis.ticks = element_blank(), panel.grid.major.y = element_blank(),
        legend.position = "bottom", legend.title = element_text(size = 8.5), legend.key.width = unit(1.5, "cm"), legend.key.height = unit(0.25, "cm"),
        plot.margin = margin(5, 45, 5, 5)) + guides(fill = guide_colourbar(title.position = "top"))
# --- Figure 2 (final): four major syndromes. A = AWaRe composition by wave; B = change per antibiotic 2015 -> 2025 ---
syn4 <- c("Respiratory", "Skin, soft tissue, bone and joint", "Gastrointestinal", "Urinary tract")
t4 <- tx %>% filter(syndrome %in% syn4)
n4 <- t4 %>% count(syndrome, year) %>% pivot_wider(names_from = year, values_from = n) %>%
  mutate(lab = sprintf("**%s**<br>(n = %s, %s, %s)", sub("Skin, soft tissue, bone and joint", "Skin, soft tissue,<br>bone and joint", syndrome), `2015`, `2017`, `2025`))
slab <- setNames(n4$lab, n4$syndrome); slev <- unname(slab[syn4])
# A: AWaRe composition
aw4 <- t4 %>% mutate(cat = ifelse(aware %in% c("Access","Watch","Reserve"), aware, "Not recommended/unclassified")) %>% count(syndrome, year, cat) %>%
  group_by(syndrome, year) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup() %>%
  mutate(strip = factor(slab[syndrome], slev), cat = factor(cat, rev(names(AW))), yr = factor(year, c(2025, 2017, 2015)))
p2a <- ggplot(aw4, aes(pct, yr, fill = cat)) + geom_col(width = 0.72, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(pct >= 6, sprintf("%.0f", pct), "")), position = position_stack(vjust = 0.5), size = 2.6, family = FONT,
            colour = ifelse(aw4$cat == "Watch", "black", "white")) +
  facet_grid(strip ~ ., switch = "y") + scale_fill_manual(values = AW, breaks = names(AW)) +
  scale_x_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%")) +
  labs(x = "Treatment prescriptions (%)", y = NULL, title = "A  WHO AWaRe composition") + th +
  theme(strip.placement = "outside", strip.text.y.left = ggtext::element_markdown(angle = 0, hjust = 1, halign = 1, size = 8.5, lineheight = 1.1, family = FONT, face = "plain"),
        panel.grid.major.y = element_blank(), legend.position = "bottom", panel.spacing.y = unit(0.45, "cm")) + guides(fill = guide_legend(nrow = 2, order = 1))
# B: change per antibiotic (top 7 per syndrome by 2015 + 2025 share)
sh4 <- t4 %>% count(syndrome, year, agent) %>% group_by(syndrome, year) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup() %>% select(-n) %>%
  complete(syndrome, year, agent, fill = list(pct = 0))
sel <- sh4 %>% filter(year %in% c(2015, 2025)) %>% group_by(syndrome, agent) %>% summarise(m = max(pct), .groups = "drop") %>%
  group_by(syndrome) %>% slice_max(m, n = 7, with_ties = FALSE) %>% ungroup()
awa <- tx %>% count(agent, aware) %>% group_by(agent) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>% select(agent, aware)
w4 <- sh4 %>% semi_join(sel, by = c("syndrome","agent")) %>% pivot_wider(names_from = year, values_from = pct, names_prefix = "y") %>%
  left_join(awa, by = "agent") %>% mutate(strip = factor(slab[syndrome], slev), key = paste(agent, syndrome, sep = "___"))
w4 <- w4 %>% arrange(strip, y2025) %>% mutate(key = factor(key, unique(key)), dir = ifelse(y2025 >= y2015, "Increase", "Decrease"))
p2b <- ggplot(w4, aes(y = key)) + geom_blank(aes(x = y2025)) +
  geom_segment(aes(x = y2015, xend = y2025, yend = key, colour = aware), linewidth = 0.9, alpha = 0.55) +
  geom_point(aes(x = y2015, shape = "2015"), size = 1.9, fill = "white", colour = "grey25", stroke = 0.5) +
  geom_point(aes(x = y2025, colour = aware, shape = "2025"), size = 2.2) +
  scale_shape_manual(values = c(`2015` = 21, `2025` = 16), name = NULL) +
  geom_text(aes(x = y2025, label = sprintf("%.0f", y2025), hjust = ifelse(y2025 >= y2015, -0.7, 1.7)), size = 2.6, family = FONT) +
  facet_grid(strip ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = function(x) sub("___.*", "", x)) + scale_colour_manual(values = AW, guide = "none") +
  scale_x_continuous(limits = c(0, 46), expand = c(0, 0)) +
  labs(x = "Share of the syndrome's treatment prescriptions (%)", y = NULL, title = "B  Change by antibiotic, 2015 to 2025") + th +
  theme(strip.text.y = element_blank(), panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
        axis.text.y = element_text(size = 8), panel.spacing.y = unit(0.45, "cm"))
key2 <- ggplot() + annotate("point", x = 0, y = 0, shape = 21, size = 1.9, fill = "white", colour = "grey25") +
  annotate("text", x = 0.6, y = 0, label = "2015", hjust = 0, size = 2.7, family = FONT) +
  annotate("point", x = 3, y = 0, size = 1.9, colour = "grey30") + annotate("text", x = 3.6, y = 0, label = "2025 (labelled; colour = AWaRe)", hjust = 0, size = 2.7, family = FONT) +
  xlim(-0.5, 18) + theme_void()
p2 <- (p2a | p2b) + plot_layout(widths = c(1, 1.15), guides = "collect") & theme(legend.position = "bottom")
save_fig(p2, "Figure2_syndrome_antibiotic", 7.5, 8.4)

# ======================= Figure 3: decomposition and heterogeneity =======================
ob <- read.csv("output/oaxaca_composition.csv") %>% filter(contrast == "2015-2025") %>%
  mutate(component = factor(recode(component, total = "Total change", composition = "Case-mix composition", within = "Within comparable strata"),
                            c("Total change","Case-mix composition","Within comparable strata")),
         outcome = recode(outcome, `Patients receiving Reserve` = "Treated patients receiving Reserve"))
p3a <- ggplot(ob, aes(est, component, colour = component)) + geom_vline(xintercept = 0, linewidth = 0.35) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18, linewidth = 0.5) + geom_point(size = 2.2) +
  geom_text(aes(label = sprintf("%+.1f", est)), vjust = -0.9, size = 2.8, family = FONT, colour = "grey10") +
  facet_wrap(~ outcome, ncol = 1, scales = "free_x") + scale_colour_manual(values = unname(L[c("navy","purple","green")]), guide = "none") + scale_y_discrete(limits = rev) +
  labs(x = "Change 2015–2025 (percentage points)", y = NULL, title = "A  Decomposition of change") + th + theme(panel.grid.major.y = element_blank())
vc <- read.csv("output/variance_components.csv"); sr <- readRDS("output/stopreview_model.rds")$vc
mo <- tibble(outcome = c("Antibiotic prevalence","Access prescription","Reserve (patient)","≥2 antibiotics (patient)","Stop or review documented"),
  null = c(vc$mor_hosp[vc$model == "A0"], vc$mor_hosp[vc$model == "B0"], vc$mor_hosp[vc$model == "C0"], vc$mor_hosp[vc$model == "D0"], sr$mor[sr$model == "null"]),
  adj = c(vc$mor_hosp[vc$model == "A2"], vc$mor_hosp[vc$model == "B4"], vc$mor_hosp[vc$model == "C"], vc$mor_hosp[vc$model == "D"], sr$mor[sr$model == "adjusted"])) %>%
  mutate(outcome = factor(outcome, rev(outcome)))
p3b <- ggplot(mo, aes(y = outcome)) + geom_vline(xintercept = 1, linewidth = 0.35) +
  geom_segment(aes(x = null, xend = adj, yend = outcome), colour = "grey85", linewidth = 1.6) +
  geom_point(aes(x = null, colour = "Null model"), size = 2.3) + geom_point(aes(x = adj, colour = "Adjusted for case-mix"), size = 2.3) +
  geom_text(aes(x = pmax(null, adj), label = sprintf("%.2f", adj)), hjust = -0.6, size = 2.8, family = FONT) +
  scale_colour_manual(values = c("Null model" = L[["grey"]], "Adjusted for case-mix" = L[["navy"]])) + scale_x_continuous(limits = c(1, 2.6)) +
  labs(x = "Median odds ratio between hospitals", y = NULL, title = "B  Between-hospital heterogeneity") + th +
  theme(legend.position = "bottom", panel.grid.major.y = element_blank())
sh <- read.csv("output/shapley_decomposition.csv") %>% filter(outcome %in% c("Antibiotic prevalence (ward level)","Access prescription","Any Reserve (patient)",">=2 antibiotics (patient)","DDDs/day (adult patient)")) %>%
  mutate(comp = case_when(component == "Wave" ~ "Survey wave", component == "Patient" ~ "Age and sex", component == "Ward" ~ "Ward type",
                          component == "Indication" ~ "Indication and intent", component == "Hospital_characteristics" ~ "Hospital characteristics",
                          component %in% c("RE_hosp","RE_hosp:year") ~ "Hospital (incl. hospital × wave)", TRUE ~ "Unexplained"),
         outcome = recode(outcome, `Antibiotic prevalence (ward level)` = "Antibiotic prevalence", `Any Reserve (patient)` = "Reserve (patient)",
                          `>=2 antibiotics (patient)` = "≥2 antibiotics (patient)", `DDDs/day (adult patient)` = "DDDs per day (adult)")) %>%
  group_by(outcome, comp) %>% summarise(share = 100 * sum(share), .groups = "drop")
lv <- c("Survey wave","Age and sex","Ward type","Indication and intent","Hospital characteristics","Hospital (incl. hospital × wave)","Unexplained")
sh <- sh %>% mutate(comp = factor(comp, rev(lv)), outcome = factor(outcome, rev(c("Antibiotic prevalence","Access prescription","Reserve (patient)","≥2 antibiotics (patient)","DDDs per day (adult)"))))
p3c <- ggplot(sh, aes(share, outcome, fill = comp)) + geom_col(width = 0.62, colour = "white", linewidth = 0.25) +
  geom_text(aes(label = ifelse(share >= 6, sprintf("%.0f", share), "")), position = position_stack(vjust = 0.5), size = 2.6, family = FONT,
            colour = ifelse(sh$comp %in% c("Unexplained","Indication and intent"), "grey10", "white")) +
  scale_fill_manual(values = setNames(c(L[["navy"]], L[["teal"]], L[["green"]], L[["peach"]], L[["purple"]], L[["darkred"]], "#E3E6E8"), lv), breaks = lv) +
  scale_x_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%")) +
  labs(x = "Share of total latent-scale variance", y = NULL, title = "C  Variance decomposition (Shapley)") + th +
  theme(legend.position = "bottom", panel.grid.major.y = element_blank()) + guides(fill = guide_legend(nrow = 2))
p3 <- (p3a | p3b) / p3c + plot_layout(heights = c(1, 0.85))
save_fig(p3, "FigureS3_decomposition_variance", 7.5, 7.0)

# ======================= Figure 4: economics =======================
e <- econ$econ
f6 <- bind_rows(e %>% transmute(year, measure = "DDDs", Access = sh_ddd_A, Watch = sh_ddd_W, Reserve = sh_ddd_R),
                e %>% transmute(year, measure = "Expenditure", Access = sh_cost_A, Watch = sh_cost_W, Reserve = sh_cost_R)) %>%
  mutate(`Not recommended/unclassified` = pmax(0, 100 - Access - Watch - Reserve)) %>% pivot_longer(Access:`Not recommended/unclassified`, names_to = "cat", values_to = "pct") %>%
  mutate(cat = factor(cat, rev(names(AW))), measure = factor(measure, c("DDDs","Expenditure")), year = factor(year))
p4a <- ggplot(f6, aes(measure, pct, fill = cat)) + geom_col(width = 0.72, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(pct >= 5, sprintf("%.0f", pct), "")), position = position_stack(vjust = 0.5), size = 2.7, family = FONT,
            colour = ifelse(f6$cat == "Watch", "black", "white")) + facet_wrap(~ year, nrow = 1) +
  scale_fill_manual(values = AW, breaks = names(AW)) + scale_y_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%")) +
  labs(x = NULL, y = "Share among adult inpatients", title = "A  AWaRe share of DDDs and of acquisition expenditure") + th + theme(legend.position = "bottom")
d <- econ$dec["2015-2025", ]
wf <- tibble(step = c("2015", "Prevalence", "Intensity", "Agent mix", "Price per DDD", "2025"),
  val = c(d["E_start"], d["Prevalence"], d["Intensity (DDD/patient)"], d["Agent mix"], d["Price (cost/DDD)"], d["E_end"]) / econ$fx25) %>%
  mutate(id = row_number(), type = ifelse(step %in% c("2015","2025"), "Total", ifelse(val > 0, "Increase", "Decrease")))
cum <- wf$val[1]; wf$start <- 0; wf$end <- wf$val
for (i in 2:5) { wf$start[i] <- cum; cum <- cum + wf$val[i]; wf$end[i] <- cum }
p4b <- ggplot(wf) + geom_rect(aes(xmin = id - 0.32, xmax = id + 0.32, ymin = start, ymax = end, fill = type)) +
  geom_segment(data = wf[1:5, ], aes(x = id + 0.32, xend = id + 0.68, y = end, yend = end), linewidth = 0.3, linetype = "22") +
  geom_text(aes(x = id, y = pmax(start, end), label = ifelse(type == "Total", sprintf("%.0f", end), sprintf("%+.0f", val))), vjust = -0.5, size = 2.8, family = FONT) +
  scale_x_continuous(breaks = wf$id, labels = wf$step) + scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  scale_fill_manual(values = c(Total = L[["navy"]], Increase = L[["darkred"]], Decrease = L[["teal"]]), breaks = c("Increase","Decrease","Total")) +
  labs(x = NULL, y = "Daily cost per 100 adult inpatients\n(US$, 2025 prices)", title = "B  Decomposition of the change in expenditure, 2015–2025") +
  th + theme(legend.position = "bottom")
p4 <- p4a / p4b
save_fig(p4, "FigureS2_expenditure", 7.2, 6.8)


# ======================= Figure 3 (final): what explains change and hospital variation =======================
dt <- read.csv("output/oaxaca_detailed.csv") %>% mutate(component = factor(component, c("Total","Indication","Ward type","Age and sex","Treatment intent","Within strata")),
  type = case_when(component == "Total" ~ "Total change", component == "Within strata" ~ "Within comparable strata", TRUE ~ "Case-mix composition"))
p3a <- ggplot(dt, aes(est, component, colour = type)) + geom_vline(xintercept = 0, linewidth = 0.35) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, linewidth = 0.5) + geom_point(size = 2.3) +
  geom_text(aes(x = hi, label = sprintf("%+.1f", est)), hjust = -0.25, size = 2.7, family = FONT, colour = "grey10") +
  facet_wrap(~ outcome, ncol = 1, scales = "free_x") + scale_y_discrete(limits = rev) +
  scale_colour_manual(values = c("Total change" = L[["navy"]], "Case-mix composition" = L[["purple"]], "Within comparable strata" = L[["green"]])) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(x = "Contribution to change, 2015–2025 (percentage points)", y = NULL, title = "A  Factors explaining the change") + th +
  theme(panel.grid.major.y = element_blank(), legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))
lv3 <- c("Survey wave","Age and sex","Ward type","Indication and intent","Hospital characteristics","Unexplained")
vl <- read.csv("output/variance_levels_explained.csv") %>% mutate(share = pmax(share, 0),
  row = sprintf("%s\n(%.0f%% of total variance)", level, level_share),
  component = factor(component, rev(lv3)), outcome = factor(outcome, c("Access share of prescriptions","Treated patients receiving a Reserve agent")))
vl <- vl %>% group_by(outcome) %>% mutate(row = factor(row, rev(unique(row[order(level)])))) %>% ungroup()
p3b <- ggplot(vl, aes(share, row, fill = component)) + geom_col(width = 0.6, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(share >= 5, sprintf("%.0f", share), "")), position = position_stack(vjust = 0.5), size = 2.7, family = FONT,
            colour = ifelse(vl$component %in% c("Unexplained","Indication and intent"), "grey10", "white")) +
  facet_wrap(~ outcome, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c(`Survey wave` = L[["navy"]], `Age and sex` = L[["teal"]], `Ward type` = L[["green"]], `Indication and intent` = "#C9A227",
                               `Hospital characteristics` = L[["purple"]], Unexplained = "#DADDE0"), breaks = lv3) +
  scale_x_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%")) +
  labs(x = "Share of the variance at each level explained by each factor", y = NULL, title = "B  Variance between and within hospitals, and what explains it") + th +
  theme(panel.grid.major.y = element_blank(), legend.position = "bottom", axis.text.y = element_text(size = 8.3, lineheight = 0.9)) + guides(fill = guide_legend(nrow = 2))
p3n <- p3a / p3b + plot_layout(heights = c(1.4, 1.1))
save_fig(p3n, "FigureS4_explaining_change", 7.2, 9.0)

# ======================= Appendix figure S1: prescribing quality =======================
YB <- scale_x_continuous(breaks = c(2015, 2017, 2025), expand = expansion(add = c(1.2, 1.6)))
qi <- bind_rows(ind("guide_c") %>% mutate(m = "Guideline compliance"), ind("reason") %>% mutate(m = "Reason recorded"),
                ind("stoprev") %>% mutate(m = "Stop or review date documented"), ind("sp_prol") %>% mutate(m = "Surgical prophylaxis >1 day"))
q1 <- ggplot(qi, aes(year, est, colour = m)) + geom_line(linewidth = 0.7) + geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.3, linewidth = 0.45) +
  scale_colour_manual(values = c("Guideline compliance" = L[["green"]], "Reason recorded" = L[["teal"]], "Stop or review date documented" = L[["darkred"]], "Surgical prophylaxis >1 day" = L[["purple"]])) +
  YB + scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) + labs(x = NULL, y = "Prescriptions (%)", title = "A  Quality indicators") +
  th + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))
sr25 <- rx %>% filter(is_abx, year == 2025) %>% group_by(hosp) %>% summarise(p = 100 * mean(stopreview == "Yes")) %>%
  left_join(hosp %>% filter(year == 2025) %>% select(hosp, hcode), by = "hosp") %>% arrange(p) %>% mutate(hcode = factor(hcode, hcode))
nat <- 100 * mean(rx$stopreview[rx$is_abx & rx$year == 2025] == "Yes")
q2 <- ggplot(sr25, aes(p, hcode)) + geom_col(fill = L[["grey"]], width = 0.7) + geom_vline(xintercept = nat, colour = L[["darkred"]], linewidth = 0.6) +
  annotate("text", x = nat + 2, y = 1.2, label = sprintf("National %.1f%%", nat), hjust = 0, size = 2.7, family = FONT, colour = L[["darkred"]]) +
  scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) + labs(x = "Stop or review date documented, 2025 (%)", y = NULL, title = "B  Stop or review by hospital, 2025") +
  th + theme(axis.text.y = element_text(size = 6.5), panel.grid.major.y = element_blank())
dd2 <- rx %>% filter(is_abx, year == 2025, ind_grp %in% treat, diag_site %in% names(syn), !is.na(days_am_to_pps)) %>%
  mutate(syndrome = unname(syn[diag_site])) %>% filter(days_am_to_pps <= quantile(days_am_to_pps, 0.95))
dmed <- dd2 %>% group_by(syndrome) %>% summarise(md = median(days_am_to_pps), n = n()) %>% arrange(md)
dd2$syndrome <- factor(dd2$syndrome, dmed$syndrome); dmed$syndrome <- factor(dmed$syndrome, dmed$syndrome)
q3 <- ggplot(dd2, aes(days_am_to_pps, syndrome)) + geom_boxplot(fill = "#CFDCEA", colour = L[["navy"]], outlier.shape = NA, width = 0.6, linewidth = 0.35) +
  geom_text(data = dmed, aes(x = 26.5, y = syndrome, label = sprintf("%g d (n=%d)", md, n)), size = 2.6, family = FONT, hjust = 0) +
  scale_x_continuous(limits = c(0, 33), breaks = seq(0, 25, 5), expand = c(0, 0)) + coord_cartesian(clip = "off") +
  labs(x = "Days of treatment up to the survey date, 2025", y = NULL, title = "C  Treatment days already received, 2025") + th + theme(panel.grid.major.y = element_blank())
qS <- (q1 | q2) / q3 + plot_layout(heights = c(1.1, 1))
save_fig(qS, "FigureS1_quality", 7.5, 7.0)
cat("figures written\n")
