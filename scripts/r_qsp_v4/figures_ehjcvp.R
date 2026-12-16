# Figures 2 to 6 of the published article (European Heart Journal - Cardiovascular Pharmacotherapy format): 180 x 125 mm,
# TIFF (600 dpi; 1200 dpi for the black and white Figures 5 and 6) plus PNG and PDF, lower case panel labels.
# Reads saved outputs only; simulates nothing.
#   Figure 2  trajectories of systolic blood pressure, three populations, 95% uncertainty intervals (needs v90_uncert_trajectory.R)
#   Figure 3  dose strategies: fall in pressure and potassium above 5.5 mmol/L, three populations
#   Figure 4  response by third of renin, aldosterone to renin ratio and aldosterone, three populations
#   Figure 5  forest plot of the difference between the drugs by subgroup, combined population
#   Figure 6  size of a head to head non-inferiority trial
# Inputs: the pool and weights exactly as in scripts/r_qsp_v4/v90_analysis.R (same lines, same seed), the tables of its recorded run,
#         the uncertainty intervals of v90_global_uncert.R and of v90_uncert_trajectory.R.
# Output folder: reports/r_qsp_v4/figures_ehjcvp (or the folder named by the environment variable FIG_OUT).
#   Rscript --vanilla scripts/r_qsp_v4/figures_ehjcvp.R        (run from the repository root)
suppressPackageStartupMessages({ library(jsonlite); library(ggplot2); library(patchwork) })
L <- readLines("scripts/r_qsp_v4/v90_analysis.R"); i0 <- grep("^# ---- pool", L)[1]; i1 <- grep("^POP <- list\\(", L)[1]
eval(parse(text = paste(L[i0:i1], collapse = "\n")))
ptr <- function(n) fromJSON(sprintf("reports/r_qsp_v4/%s_pointer.json", n))$run
RA <- ptr("v90_analysis_full"); RG <- ptr("v90_global_uncert"); RT <- if (file.exists("reports/r_qsp_v4/v90_uncert_trajectory_pointer.json")) ptr("v90_uncert_trajectory") else NULL; OUT <- Sys.getenv("FIG_OUT", "reports/r_qsp_v4/figures_ehjcvp"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---- style ---------------------------------------------------------------------------------------------------------------
COL <- c(Spironolactone = "#1f6fc4", Baxdrostat = "#e0591f"); SHP <- c(Spironolactone = 16, Baxdrostat = 17); INK <- "black"
th <- theme_classic(base_size = 7) + theme(
  axis.line = element_line(linewidth = 0.35, colour = INK), axis.ticks = element_line(linewidth = 0.35, colour = INK), axis.ticks.length = unit(2, "pt"),
  axis.text = element_text(colour = INK, size = 6.5), axis.title = element_text(colour = INK, size = 7),
  strip.background = element_blank(), strip.text = element_text(face = "bold", size = 7, hjust = 0, margin = margin(1, 0, 2, 0)),
  panel.grid.major.y = element_line(colour = "grey91", linewidth = 0.3), panel.spacing.x = unit(10, "pt"), panel.spacing.y = unit(6, "pt"),
  legend.position = "top", legend.title = element_blank(), legend.text = element_text(size = 7), legend.key.width = unit(18, "pt"), legend.key.height = unit(8, "pt"), legend.margin = margin(0, 0, 0, 0),
  plot.title = element_text(face = "bold", size = 7.5, hjust = 0, margin = margin(0, 0, 2, 0)), plot.tag = element_text(face = "bold", size = 9),
  plot.margin = margin(3, 5, 2, 3))
sv <- function(p, n, w = 180, h = 125, dpi = 600) { ggsave(file.path(OUT, paste0(n, ".tif")), p, width = w, height = h, units = "mm", dpi = dpi, device = "tiff", compression = "lzw", bg = "white")
  ggsave(file.path(OUT, paste0(n, ".png")), p, width = w, height = h, units = "mm", dpi = 400, bg = "white")
  ggsave(file.path(OUT, paste0(n, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf, bg = "white"); cat("saved", n, "\n") }
PN <- c(`A PATHWAY-2-like` = "PATHWAY-2 like population", `B Bax24-like` = "Bax24 like population", `C combined` = "Combined population")
pf <- function(x) factor(PN[x], levels = PN)
mn <- function(x, d = 1) gsub("-", "−", sprintf(paste0("%.", d, "f"), x))
ml <- function(v) gsub("-", "\u2212", format(v))
dS <- function(a, wk = 12) g(a, sprintf("w%d.S24", wk)) - P$SBP0

# ---- Figure 2: trajectories ---------------------------------------------------------------------------------------------------
if (!is.null(RT)) {
ARMS <- data.frame(arm = c("sp25", "sp50", "bx1", "bx2"), drug = c("Spironolactone", "Spironolactone", "Baxdrostat", "Baxdrostat"), level = c("low", "high", "low", "high"))
TR <- do.call(rbind, lapply(names(POP), function(nm) { w <- POP[[nm]]; do.call(rbind, lapply(seq_len(4), function(i) { a <- ARMS$arm[i]
  data.frame(population = nm, arm = a, drug = ARMS$drug[i], level = ARMS$level[i], week = c(0, 4, 6, 8, 12), mean = c(0, sapply(c(4, 6, 8, 12), function(wk) wm(dS(a, wk), w)))) })) }))
UT <- read.csv(file.path(RT, "uncertainty_trajectory_intervals.csv")); UT <- UT[UT$quantity == "S" & UT$regimen %in% ARMS$arm, ]
TR <- merge(TR, data.frame(arm = UT$regimen, week = UT$week, dlo = UT$lo - UT$median, dhi = UT$hi - UT$median), all.x = TRUE)
TR$lo <- TR$mean + TR$dlo; TR$hi <- TR$mean + TR$dhi; TR$population <- pf(TR$population); TR$drug <- factor(TR$drug, levels = names(COL)); TR <- TR[order(TR$population, TR$arm, TR$week), ]
f2 <- function(lv, ttl, ylab = TRUE) { d <- TR[TR$level == lv, ]; pd <- position_dodge(width = 0.9)
  ggplot(d, aes(week, mean, colour = drug, shape = drug, group = drug)) + geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey45") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.55, position = pd, na.rm = TRUE) + geom_line(data = d[d$week >= 4, ], linewidth = 0.7, position = pd) + geom_line(data = d[d$week <= 4, ], linewidth = 0.5, linetype = "22", position = pd) + geom_point(size = 1.4, position = pd) +
    facet_wrap(~population, nrow = 1) + scale_colour_manual(values = COL) + scale_shape_manual(values = SHP) +
    scale_x_continuous(breaks = c(0, 4, 6, 8, 12), limits = c(-0.8, 12.8)) + scale_y_continuous(limits = c(-17, 1), breaks = seq(-16, 0, 4), labels = ml) +
    labs(title = ttl, x = "Week", y = "Change in systolic blood pressure, mmHg") + th }
p2 <- (f2("high", "Higher dose: spironolactone 50 mg and baxdrostat 2 mg") + theme(axis.title.x = element_blank())) /
      f2("low", "Lower dose: spironolactone 25 mg and baxdrostat 1 mg") + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") & theme(legend.position = "bottom")
sv(p2, "Figure2_trajectories")
} else cat("Figure 2 skipped: trajectory uncertainty run not found\n")

# ---- Figure 3: dose strategies -----------------------------------------------------------------------------------------------
T4 <- read.csv(file.path(RA, "4_5_titration_benefit_risk.csv")); T4$population <- pf(T4$population)
T4$drug <- factor(ifelse(grepl("^sp", T4$drug), "Spironolactone", "Baxdrostat"), levels = names(COL))
T4$strategy <- factor(c(low = "Lower\ndose", titrate = "Titrated", high = "Higher\ndose")[as.character(T4$strategy)], levels = c("Lower\ndose", "Titrated", "Higher\ndose"))
pd3 <- position_dodge(width = 0.45)
p3a <- ggplot(T4, aes(strategy, dSBP, colour = drug, shape = drug, group = drug)) + geom_errorbar(aes(ymin = dSBP - 1.96*se, ymax = dSBP + 1.96*se), width = 0, linewidth = 0.55, position = pd3) +
  geom_line(linewidth = 0.6, position = pd3) + geom_point(size = 1.5, position = pd3) + facet_wrap(~population, nrow = 1) + scale_colour_manual(values = COL) + scale_shape_manual(values = SHP) +
  scale_y_continuous(limits = c(-13, -7), breaks = seq(-13, -7, 2), labels = ml) + labs(title = "Change in systolic blood pressure at week 12", x = NULL, y = "Change, mmHg") + th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
p3b <- ggplot(T4, aes(strategy, gt55, colour = drug, shape = drug, group = drug)) + geom_errorbar(aes(ymin = gt55_lo, ymax = gt55_hi), width = 0, linewidth = 0.55, position = pd3) +
  geom_line(linewidth = 0.6, position = pd3) + geom_point(size = 1.5, position = pd3) + facet_wrap(~population, nrow = 1) + scale_colour_manual(values = COL) + scale_shape_manual(values = SHP) +
  scale_y_continuous(limits = c(0, 15), breaks = seq(0, 15, 5)) + labs(title = "Patients with a potassium reading above 5.5 mmol/L", x = NULL, y = "Patients, %") + th + theme(strip.text = element_blank())
p3 <- p3a / p3b + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") & theme(legend.position = "bottom")
sv(p3, "Figure3_dose_strategies")

# ---- Figure 4: response by third of the hormonal markers ---------------------------------------------------------------------------
T6 <- read.csv(file.path(RA, "6_subgroups.csv")); MKN <- c(renin = "Renin", `aldosterone-to-renin ratio` = "Aldosterone to renin ratio", aldosterone = "Aldosterone")
T6 <- T6[T6$marker %in% names(MKN) & T6$arm %in% c("sp50", "bx2"), ]; T6$marker <- factor(MKN[T6$marker], levels = MKN); T6$population <- pf(T6$population)
T6$drug <- factor(ifelse(T6$arm == "sp50", "Spironolactone", "Baxdrostat"), levels = names(COL)); T6$level <- factor(c(low = "Lowest", mid = "Middle", high = "Highest")[T6$level], levels = c("Lowest", "Middle", "Highest"))
pd4 <- position_dodge(width = 0.4)
p4 <- ggplot(T6, aes(level, dSBP, colour = drug, shape = drug, group = drug)) + geom_errorbar(aes(ymin = dSBP - 1.96*se, ymax = dSBP + 1.96*se), width = 0, linewidth = 0.55, position = pd4) +
  geom_line(linewidth = 0.6, position = pd4) + geom_point(size = 1.3, position = pd4) + facet_grid(population ~ marker) + scale_colour_manual(values = COL) + scale_shape_manual(values = SHP) +
  scale_y_continuous(limits = c(-21, -3), breaks = seq(-20, -4, 4), labels = ml) + labs(x = "Third of the baseline marker", y = "Change in systolic blood pressure at week 12, mmHg") + th +
  theme(strip.text.y = element_text(face = "bold", size = 6.5, angle = 270, hjust = 0.5), panel.border = element_rect(fill = NA, colour = "grey70", linewidth = 0.3), axis.line = element_blank())
sv(p4, "Figure4_subgroups")

# ---- Figure 5: forest plot, combined population ------------------------------------------------------------------------------------
w <- POP[["C combined"]]; d50 <- dS("sp50"); d2 <- dS("bx2"); dd <- d2 - d50
row1 <- function(lab, j, head = FALSE) data.frame(label = lab, head = head, sp = wm(d50[j], w[j]), bx = wm(d2[j], w[j]), diff = wm(dd[j], w[j]), se = wse(dd[j], w[j]))
MK <- list(Renin = P$renin_m, `Aldosterone to renin ratio` = P$arr_m, Aldosterone = P$aldo_m, `Serum potassium` = P$K_scr, `Estimated glomerular filtration rate` = P$eGFR0,
           `Potassium intake` = P$kin, `Sodium intake` = P$na)
FR <- list(row1("All patients", w > 0))
for (mk in names(MK)) { x <- MK[[mk]]; q <- wq(x[w > 0], w[w > 0], c(1/3, 2/3)); lv <- cut(x, c(-Inf, q, Inf), labels = c("Lowest third", "Middle third", "Highest third"))
  FR[[length(FR) + 1]] <- data.frame(label = mk, head = TRUE, sp = NA, bx = NA, diff = NA, se = NA); for (l in levels(lv)) FR[[length(FR) + 1]] <- row1(paste0("   ", l), lv == l & w > 0) }
FR[[length(FR) + 1]] <- data.frame(label = "Beta blocker", head = TRUE, sp = NA, bx = NA, diff = NA, se = NA)
FR[[length(FR) + 1]] <- row1("   No", P$bb == 0 & w > 0); FR[[length(FR) + 1]] <- row1("   Yes", P$bb == 1 & w > 0)
FR <- do.call(rbind, FR); FR$lo <- FR$diff - 1.96*FR$se; FR$hi <- FR$diff + 1.96*FR$se
gap <- cumsum(ifelse(FR$head | FR$label == "All patients", 0.55, 0)); FR$y <- -(seq_len(nrow(FR)) + gap); ytop <- max(FR$y) + 1.6; ylim <- c(min(FR$y) - 0.8, ytop + 1.3)
cat("forest check, renin thirds (expected -0.72, +0.28, +0.53):", sprintf("%+.2f", FR$diff[3:5]), "\n")
UI <- read.csv(file.path(RG, "uncertainty_intervals.csv")); ui <- UI[grepl("baxdrostat 2 mg minus spironolactone 50 mg, systolic", UI$output), ]
FR$txt <- ifelse(is.na(FR$diff), "", sprintf("%s (%s to %s)", mn(FR$diff, 2), mn(FR$lo, 2), mn(FR$hi, 2)))
tx <- function(x, lab, hj, face = "plain", data = FR) geom_text(data = data, aes(x = x, y = y, label = .data[[lab]]), hjust = hj, size = 2.1, fontface = face, colour = INK)
FR$spt <- ifelse(is.na(FR$sp), "", mn(FR$sp)); FR$bxt <- ifelse(is.na(FR$bx), "", mn(FR$bx))
HD <- data.frame(y = ytop, a = "Subgroup", b = "Spironolactone\n50 mg", c = "Baxdrostat\n2 mg", d = "Difference (95%\nsimulation interval)")
pl <- ggplot() + tx(0, "label", 0, data = FR[!FR$head & FR$label != "All patients", ]) + tx(0, "label", 0, "bold", data = FR[FR$head | FR$label == "All patients", ]) +
  tx(0.72, "spt", 1) + tx(0.97, "bxt", 1) + tx(1.47, "txt", 1) +
  geom_text(data = HD, aes(0, y, label = a), hjust = 0, size = 2.25, fontface = "bold", lineheight = 0.9) + geom_text(data = HD, aes(0.72, y, label = b), hjust = 1, size = 2.25, fontface = "bold", lineheight = 0.9) +
  geom_text(data = HD, aes(0.97, y, label = c), hjust = 1, size = 2.25, fontface = "bold", lineheight = 0.9) + geom_text(data = HD, aes(1.47, y, label = d), hjust = 1, size = 2.25, fontface = "bold", lineheight = 0.9) +
  annotate("segment", x = 0, xend = 1.47, y = ytop - 0.95, yend = ytop - 0.95, linewidth = 0.35) +
  scale_x_continuous(limits = c(0, 1.49), expand = c(0, 0)) + scale_y_continuous(limits = ylim, expand = c(0, 0)) + theme_void() + theme(plot.margin = margin(3, 1, 2, 3))
pr <- ggplot(FR[!is.na(FR$diff), ], aes(diff, y)) + annotate("rect", xmin = ui$lo, xmax = ui$hi, ymin = min(FR$y) - 0.6, ymax = ytop - 0.95, fill = "grey93") +
  annotate("segment", x = 0, xend = 0, y = min(FR$y) - 0.8, yend = ytop - 0.95, linewidth = 0.35) + geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.5, orientation = "y") + geom_point(shape = 15, size = 1.4) +
  annotate("text", x = (ui$lo + ui$hi)/2, y = ytop + 0.05, label = "95% uncertainty interval\nof the overall difference", size = 2.0, colour = "grey30", lineheight = 0.9) +
  scale_x_continuous(limits = c(-4.5, 4.5), breaks = seq(-4, 4, 2), labels = function(v) gsub("-", "−", format(v))) + scale_y_continuous(limits = ylim, expand = c(0, 0)) +
  labs(x = "Difference in systolic blood pressure change, mmHg\nFavours baxdrostat      |      Favours spironolactone", y = NULL) + th +
  theme(axis.line.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank(), axis.title.x = element_text(size = 6.5, lineheight = 1.1), plot.margin = margin(3, 5, 2, 1))
p5 <- pl + pr + plot_layout(widths = c(1.7, 1))
sv(p5, "Figure5_forest", dpi = 1200)   # black and white: journal asks 1200 ppi

# ---- Figure 6: trial design -----------------------------------------------------------------------------------------------------
nn <- function(d, s, a = 0.025, pw = 0.9, M = 4.4) 2*(qnorm(1 - a) + qnorm(pw))^2*s^2/(M - d)^2
CV <- do.call(rbind, lapply(c(9, 11, 13), function(s) data.frame(d = seq(-3, 4.2, by = 0.02), sd = sprintf("SD %d mmHg", s), n = nn(seq(-3, 4.2, by = 0.02), s))))
T7 <- read.csv(file.path(RA, "7_sample_size.csv")); PT <- T7[T7$population == "C combined" & T7$comparison == "bx2 vs sp50" & T7$sd == 11, ]
PT$lab <- sprintf("%s: %d", c(all = "All patients", `lower-renin half` = "Renin below median", `higher-renin half` = "Renin above median")[PT$enrichment], PT$n_90_a025)
PT$lx <- PT$d + c(all = 0, `lower-renin half` = -0.25, `higher-renin half` = 0.25)[PT$enrichment]; PT$ly <- c(all = 900, `lower-renin half` = 450, `higher-renin half` = 2200)[PT$enrichment]
p6a <- ggplot(CV, aes(d, n)) + annotate("rect", xmin = max(-3, ui$lo), xmax = min(4.2, ui$hi), ymin = 25, ymax = 1e5, fill = "grey93") +
  annotate("text", x = 4.0, y = 33, label = "Shaded: 95% uncertainty interval of the predicted difference", hjust = 1, size = 2.0, colour = "grey30") +
  geom_line(aes(linetype = sd), linewidth = 0.6) + geom_segment(data = PT, aes(x = d, xend = lx, y = n_90_a025, yend = ly*0.78), linewidth = 0.3, colour = "grey35") +
  geom_point(data = PT, aes(d, n_90_a025), shape = 21, fill = "white", size = 1.7, stroke = 0.6) + geom_text(data = PT, aes(lx, ly, label = lab), size = 2.1, hjust = c(0.5, 1, 0)[match(PT$enrichment, c("all", "lower-renin half", "higher-renin half"))]) +
  scale_linetype_manual(values = c("SD 9 mmHg" = "dotted", "SD 11 mmHg" = "solid", "SD 13 mmHg" = "dashed"), breaks = c("SD 9 mmHg", "SD 11 mmHg", "SD 13 mmHg")) +
  scale_x_continuous(breaks = -3:4, labels = function(v) gsub("-", "−", format(v)), expand = c(0, 0)) + scale_y_log10(limits = c(25, 1e5), breaks = c(30, 100, 300, 1000, 3000, 10000, 30000, 1e5), labels = function(v) ifelse(v >= 10000, format(v, big.mark = " ", scientific = FALSE, trim = TRUE), format(v, scientific = FALSE, trim = TRUE)), expand = c(0, 0)) +
  labs(title = "Patients per arm against the true difference between baxdrostat 2 mg and spironolactone 50 mg", x = "True difference in systolic blood pressure change, mmHg (positive: baxdrostat lowers less)", y = "Patients per arm") + th +
  theme(legend.position = c(0.12, 0.78), legend.background = element_blank(), plot.margin = margin(3, 10, 3, 3))
B6 <- T7[T7$sd == 11, ]; B6$population <- pf(B6$population); B6$subset <- factor(c(all = "All\npatients", `lower-renin half` = "Renin below\nmedian", `higher-renin half` = "Renin above\nmedian")[B6$enrichment], levels = c("Renin below\nmedian", "All\npatients", "Renin above\nmedian"))
B6$cmp <- factor(ifelse(B6$comparison == "bx2 vs sp50", "Baxdrostat 2 mg against spironolactone 50 mg", "Baxdrostat 1 mg against spironolactone 25 mg"), levels = c("Baxdrostat 2 mg against spironolactone 50 mg", "Baxdrostat 1 mg against spironolactone 25 mg"))
p6b <- ggplot(B6, aes(subset, n_90_a025, group = cmp, shape = cmp, linetype = cmp)) + geom_line(linewidth = 0.55) + geom_point(size = 1.6, fill = "white") + geom_text(aes(label = n_90_a025), vjust = -0.9, size = 2.0) +
  facet_wrap(~population, nrow = 1) + scale_shape_manual(values = c(16, 21)) + scale_linetype_manual(values = c("solid", "dashed")) + scale_y_continuous(limits = c(0, 210), breaks = seq(0, 200, 50)) +
  labs(title = "Patients per arm with and without enrichment by renin (SD 11 mmHg)", x = NULL, y = "Patients per arm") + th + theme(legend.position = "bottom", legend.direction = "horizontal", legend.margin = margin(-2, 0, 0, 0))
p6 <- p6a / p6b + plot_layout(heights = c(1.05, 1)) + plot_annotation(tag_levels = "a")
sv(p6, "Figure6_trial_design", dpi = 1200)
cat("figures written to", OUT, "\n")
