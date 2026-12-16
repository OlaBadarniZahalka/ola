# =============================================================================
#  aperiodic_main_analysis.R   -  preferred models, one self-contained script
#
#  Input : ROI_NAME     (one row per child x condition x ROI), e.g. APERIODIC_ALL_DATA_ROI_1.csv
#          CH_NAME      (one row per child x condition x electrode), e.g. APERIODIC_ALL_DATA_CHANNEL_2.csv
#  Put both files in DATA_DIR, open this script in RStudio and press "Source"
#  (Ctrl+Shift+S). Always run from the top: later sections use the data
#  loaded at the start. If you run one section alone, run "SETTINGS",
#  "PACKAGES" and "DATA" first.
#
#  Data  : new FOOOF (0.1-45 Hz files, MADE + ADJUST eye + ICLabel, manual
#          implant-IC review for CI; fit 1-40 Hz per channel; channel QC incl.
#          within-recording exponent outliers). Files made by build_analysis_files.py.
#  Sample (main): all children except CI_9, all usable recordings (the LMM handles
#          a missing condition), age (centred) as covariate. Outlier values beyond
#          2.5 SD of the group mean (within Group x Condition x ROI) removed a priori,
#          as in Dakwar-Kawar et al. (2024).
#  Sensitivity: change EXCLUDE, BOTH_CONDITIONS or REMOVE_OUTLIERS and run again
#          (the output file name records the settings).
#
#  1. GROUP   Exponent ~ Group * Condition * ROI + Age + (1 | child)      [main]
#             Offset   ~ same                                            [secondary]
#             FDR (Benjamini-Hochberg) across exponent + offset.
#  2. SENSITIVITY (electrode level)
#             Exponent ~ Group * Condition + Age + (1 | child) + (1 | child:condition)
#                        + (1 | electrode) + (1 | child:electrode)
#  3. BEHAVIOUR (eyes closed)
#             Exponent ~ Group * Score_z + ROI + Age + (1 | child)
#             Score_z = score z-scored within each group.
#             Speech in noise and working memory; FDR across the 2 outcomes.
#  4. SSQ-12 total (CI only, eyes closed)
#             Exponent ~ SSQ_z + ROI + Age + (1 | child)
#  6. PERIODIC (theta, alpha, beta peaks from FOOOF, i.e. above the 1/f)
#             Peak ~ Group * Condition * ROI + Age + (1 | child)
#             power, centre frequency, bandwidth per band; FDR across the 9.
#             + check: exponent group effect with alpha and beta power as covariates
#  7. SENSITIVITY: muscle activity (EMG)
#             7a. eyes closed only (ROI level and electrode level)
#             7b. temporal ROI, electrode level: fit error as covariate; R2 >= .95;
#                 without NH eyes-open recordings with heavy EMG
#             7c. direct EMG index per channel (EMG_index_per_channel.csv from
#                 emg_index.py): as covariate, and without heavy-EMG channels
#
#  8. ROBUSTNESS: permutation test (group labels shuffled between children) and
#             bootstrap (children resampled with replacement within group) of the
#             CI - NH estimates of models 1 and 2 (overall, per condition, per ROI).
#
#  "B"    = unstandardized estimate (in exponent units, as printed by R).
#  "beta" = standardized B = B / SD of the outcome (and, for behaviour, per 1 SD
#           of the score), printed after each main result.
# =============================================================================

# ---- SETTINGS ---------------------------------------------------------------
DATA_DIR        <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_ADJeye_ICL"
ROI_NAME        <- "APERIODIC_ALL_DATA_ROI_1.csv"        # file names inside DATA_DIR
CH_NAME         <- "APERIODIC_ALL_DATA_CHANNEL_2.csv"
# NH eyes-open recordings with heavy residual EMG in temporal channels (section 7b)
EMG_NH_OPEN     <- c("NH_15", "NH_16", "NH_19", "NH_21", "NH_22", "NH_29", "NH_32")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) DATA_DIR <- args[1]
EXCLUDE         <- c("CI_9") # children excluded from all analyses
# Single recordings excluded ("child:condition"), e.g. c("NH_15:open", "NH_16:open")
EXCLUDE_RECORDINGS <- c()
BOTH_CONDITIONS <- FALSE     # TRUE = keep only children with both conditions (sensitivity)
RUN_LEAVE_ONE_OUT <- FALSE   # TRUE = robustness check (takes ~1 min)
# Section 8: permutation + bootstrap of the group effects (as in Dakwar-Kawar et al. 2025,
# NeuroImage: Clinical: 10,000 permutations, 2,000 bootstrap resamples).
RUN_RESAMPLING <- TRUE       # ROI model: ~6 min
N_PERM <- 10000; N_BOOT <- 2000
RESAMPLE_ELECTRODE <- TRUE   # electrode model as well (slower model: fewer resamples, ~7 min)
N_PERM_EL <- 1000; N_BOOT_EL <- 1000
# Outlier values, defined a priori as in Dakwar-Kawar et al. (2024, Cereb Cortex
# 34:bhae236): values beyond 2.5 SD of the group mean are removed before testing.
# Screened within Group x Condition x ROI, separately for each measure; only the
# flagged value is removed (set to NA), not the child.
# Options: "SD2.5" (main), "SD3" (Dakwar-Kawar et al. 2025), "SD2", "MAD2.5" (Leys et al. 2013),
#          "IQR1.5" (Tukey: below Q1 - 1.5 IQR or above Q3 + 1.5 IQR), "none".
REMOVE_OUTLIERS <- "SD2.5"
if (length(args) >= 2) REMOVE_OUTLIERS <- args[2]

# ---- PACKAGES ---------------------------------------------------------------
pkgs <- c("lme4", "lmerTest", "emmeans", "dplyr", "readr")
new  <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(new)) install.packages(new)
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(emmeans); library(dplyr); library(readr)
})
options(contrasts = c("contr.sum", "contr.poly"))
emm_options(lmer.df = "satterthwaite", lmerTest.limit = 1e5)

# Outlier score: |score| > 1 means outlier, for every rule
outlier_score <- function(x, rule) {
  switch(rule,
    SD2.5  = (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE) / 2.5,
    SD3    = (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE) / 3,
    SD2    = (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE) / 2,
    MAD2.5 = (x - median(x, na.rm = TRUE)) / mad(x, na.rm = TRUE) / 2.5,
    IQR1.5 = {
      q <- quantile(x, c(.25, .75), na.rm = TRUE); w <- 1.5 * (q[[2]] - q[[1]])
      ifelse(x < q[[1]], (x - q[[1]]) / w, ifelse(x > q[[2]], (x - q[[2]]) / w, 0)) },
    stop("unknown REMOVE_OUTLIERS rule: ", rule))
}

# ---- OUTPUT FILE ------------------------------------------------------------
OUT_TXT <- file.path(DATA_DIR, paste0("main_analysis_output",
                     if (length(EXCLUDE)) paste0("_without_", paste(EXCLUDE, collapse = "_")) else "",
                     if (length(EXCLUDE_RECORDINGS)) paste0("_without_", paste(sub(":", "-", EXCLUDE_RECORDINGS), collapse = "_")) else "",
                     if (BOTH_CONDITIONS) "_bothConditions" else "",
                     if (REMOVE_OUTLIERS != "none") paste0("_no_outliers_", REMOVE_OUTLIERS) else "",
                     ".txt"))

# ---- DATA -------------------------------------------------------------------
# Newest file in dir whose name starts with stem (e.g. "APERIODIC_ALL_DATA_ROI (1).csv")
find_file <- function(dir, stem) {
  f <- list.files(dir, pattern = paste0("^", stem, ".*\\.csv$"), full.names = TRUE)
  if (length(f) == 0) NA_character_ else f[which.max(file.mtime(f))]
}
roi_file <- file.path(DATA_DIR, ROI_NAME)
if (!file.exists(roi_file)) roi_file <- find_file(DATA_DIR, "APERIODIC_ALL_DATA_ROI")
if (is.na(roi_file)) {
  message(ROI_NAME, " not found in ", DATA_DIR,
          "\n-> a window opens: select the ROI file (NOT the CHANNEL file)")
  roi_file <- file.choose()
  DATA_DIR <- dirname(roi_file)            # the channel file is looked for in the same folder
  message("Using folder: ", DATA_DIR)
}
prep <- function(d) {
  d <- d %>% filter(!Subject_ID %in% EXCLUDE,
                    !paste(Subject_ID, Condition, sep = ":") %in% EXCLUDE_RECORDINGS)
  if (BOTH_CONDITIONS) d <- d %>% filter(Both_conditions)
  d %>% mutate(Group      = factor(Group, levels = c("NH", "CI")),
               Condition  = factor(Condition, levels = c("closed", "open")),
               Subject_ID = factor(Subject_ID),
               Age_c      = Age_years - mean(Age_years[!duplicated(Subject_ID)], na.rm = TRUE))
}
sink(OUT_TXT, split = TRUE)          # everything printed is also saved to OUT_TXT
on.exit(sink(), add = TRUE)
if ("Channel" %in% names(read_csv(roi_file, n_max = 0, show_col_types = FALSE)))
  stop("You selected the CHANNEL file. Select the ROI file: ", roi_file)
roi <- read_csv(roi_file, show_col_types = FALSE) %>%
  prep() %>%
  mutate(ROI = factor(ROI, levels = c("Frontal", "FrontoCentral", "Temporal",
                                      "CentroParietal", "Occipital")))

# ---- OUTLIER VALUES (optional) ----------------------------------------------
DVS_ALL <- intersect(c("Exponent", "Offset", "Theta_PW", "Theta_CF", "Theta_BW", "Alpha_PW", "Alpha_CF", "Alpha_BW",
                       "Beta_PW", "Beta_CF", "Beta_BW"), names(roi))
if (REMOVE_OUTLIERS != "none") {
  rep <- data.frame()
  for (v in DVS_ALL) {
    z <- roi %>% group_by(Group, Condition, ROI) %>%
      mutate(z = outlier_score(.data[[v]], REMOVE_OUTLIERS)) %>%
      ungroup() %>% pull(z)
    out <- !is.na(z) & abs(z) > 1
    ok  <- !is.na(roi[[v]])
    rep <- rbind(rep, data.frame(measure = v, n = sum(ok), removed = sum(out),
                                 pct = round(100 * mean(out[ok]), 1),
                                 pct_NH = round(100 * mean(out[ok & roi$Group == "NH"]), 1),
                                 pct_CI = round(100 * mean(out[ok & roi$Group == "CI"]), 1)))
    roi[[v]][out] <- NA
  }
  cat("Outlier values removed (", REMOVE_OUTLIERS, ", within Group x Condition x ROI):\n", sep = "")
  print(rep, row.names = FALSE)
}
roi_all <- roi                                  # all rows (offset and periodic sections)
roi     <- roi %>% filter(!is.na(Exponent))     # exponent sections

cat("ROI file:", basename(roi_file), "\n")
cat("Children: CI =", n_distinct(roi$Subject_ID[roi$Group == "CI"]),
    " NH =", n_distinct(roi$Subject_ID[roi$Group == "NH"]), "\n")
cat("Excluded:", paste(c(EXCLUDE, EXCLUDE_RECORDINGS), collapse = ", "),
    if (BOTH_CONDITIONS) "+ children without both conditions" else "", "\n")

# =============================================================================
# 1. GROUP MODEL
# =============================================================================
m_exp <- lmer(Exponent ~ Group * Condition * ROI + Age_c + (1 | Subject_ID), data = roi)
m_off <- lmer(Offset   ~ Group * Condition * ROI + Age_c + (1 | Subject_ID),
              data = roi_all %>% filter(!is.na(Offset)))

cat("\n================ 1. EXPONENT (main) ================\n")
print(anova(m_exp, type = 3, ddf = "Satterthwaite"))
cat("\nCI - NH, averaged over condition and ROI (estimate = B):\n")
g_exp <- summary(pairs(emmeans(m_exp, ~ Group), reverse = TRUE), infer = TRUE)
print(g_exp)
SD_EXP <- sd(roi$Exponent)
cat(sprintf("Standardized beta = B / SD(exponent) = %.3f / %.3f = %.2f\n",
            g_exp$estimate, SD_EXP, g_exp$estimate / SD_EXP))
cat(sprintf("Age: B = %.3f per year, standardized beta = %.2f\n",
            fixef(m_exp)["Age_c"], fixef(m_exp)["Age_c"] * sd(roi$Age_years) / SD_EXP))
cat("\nCI - NH per condition (Holm):\n")
print(summary(pairs(emmeans(m_exp, ~ Group | Condition), reverse = TRUE),
              by = NULL, adjust = "holm", infer = TRUE))
cat("\nCI - NH per ROI (Holm):\n")
print(summary(pairs(emmeans(m_exp, ~ Group | ROI), reverse = TRUE),
              by = NULL, adjust = "holm"))
cat("\nOpen - closed per group (Holm):\n")
print(summary(pairs(emmeans(m_exp, ~ Condition | Group), reverse = TRUE),
              by = NULL, adjust = "holm"))

cat("\n================ 1b. OFFSET (secondary) ================\n")
print(anova(m_off, type = 3, ddf = "Satterthwaite"))
print(summary(pairs(emmeans(m_off, ~ Group), reverse = TRUE), infer = TRUE))

p_group <- c(Exponent = anova(m_exp, type = 3)["Group", "Pr(>F)"],
             Offset   = anova(m_off, type = 3)["Group", "Pr(>F)"])
cat("\nGroup effect, FDR across exponent + offset:\n")
print(data.frame(p = signif(p_group, 3), p_FDR = signif(p.adjust(p_group, "BH"), 3)))

# model checks
par(mfrow = c(1, 2))
plot(fitted(m_exp), resid(m_exp), main = "Residuals vs fitted", xlab = "Fitted", ylab = "Residual")
abline(h = 0, lty = 2)
qqnorm(resid(m_exp)); qqline(resid(m_exp))
par(mfrow = c(1, 1))

# =============================================================================
# 2. ELECTRODE LEVEL: no averaging within ROI (18 ROI electrodes)
#    Same fixed effects; electrode (nested in ROI) is a random effect:
#    Exponent ~ Group * Condition * ROI + Age_c + (1 | child) + (1 | child:condition)
#               + (1 | electrode) + (1 | child:electrode)
#    Outlier values: same rule as above, within Group x Condition x electrode.
# =============================================================================
ch_file <- file.path(DATA_DIR, CH_NAME)
if (!file.exists(ch_file)) ch_file <- find_file(DATA_DIR, "APERIODIC_ALL_DATA_CHANNEL")
if (is.na(ch_file)) ch_file <- file.path(DATA_DIR, CH_NAME)
cat("\nChannel file:", basename(ch_file), if (!file.exists(ch_file)) "(NOT FOUND - sections 2 and 7 skipped)", "\n")
if (file.exists(ch_file)) {
  ch <- read_csv(ch_file, show_col_types = FALSE) %>% filter(!is.na(ROI), !is.na(Exponent)) %>%
    prep() %>%
    mutate(Channel = factor(Channel),
           ROI = factor(ROI, levels = levels(roi$ROI)))
  cat("\n================ 2. ELECTRODE LEVEL (electrode random, no ROI averaging) ================\n")
  if (REMOVE_OUTLIERS != "none") {
    z <- ch %>% group_by(Group, Condition, Channel) %>%
      mutate(z = outlier_score(Exponent, REMOVE_OUTLIERS)) %>% ungroup() %>% pull(z)
    out <- !is.na(z) & abs(z) > 1
    cat(sprintf("Outlier values removed (%s, within Group x Condition x electrode): %d of %d (NH %.1f%%, CI %.1f%%)\n",
                REMOVE_OUTLIERS, sum(out), nrow(ch),
                100 * mean(out[ch$Group == "NH"]), 100 * mean(out[ch$Group == "CI"])))
    ch <- ch[!out, ]
  }
  cat("Electrodes:", nlevels(droplevels(ch$Channel)), " rows:", nrow(ch), "\n")
  m_el <- lmer(Exponent ~ Group * Condition * ROI + Age_c + (1 | Subject_ID) +
                 (1 | Subject_ID:Condition) + (1 | Channel) + (1 | Subject_ID:Channel), data = ch)
  print(anova(m_el, type = 3, ddf = "Satterthwaite"))
  cat("\nRandom effects (SD):\n"); print(VarCorr(m_el))
  cat("\nCI - NH overall:\n")
  print(summary(pairs(emmeans(m_el, ~ Group), reverse = TRUE), infer = TRUE))
  cat("\nCI - NH per condition (Holm):\n")
  print(summary(pairs(emmeans(m_el, ~ Group | Condition), reverse = TRUE),
                by = NULL, adjust = "holm", infer = TRUE))
  cat("\nCI - NH per ROI (Holm):\n")
  print(summary(pairs(emmeans(m_el, ~ Group | ROI), reverse = TRUE), by = NULL, adjust = "holm"))
  cat("\nCI - NH per ROI and condition (Holm, 10 tests):\n")
  print(summary(pairs(emmeans(m_el, ~ Group | ROI * Condition), reverse = TRUE),
                by = NULL, adjust = "holm"))
}

# =============================================================================
# 3. BEHAVIOUR: speech in noise and working memory (eyes closed)
# =============================================================================
closed <- roi %>% filter(Condition == "closed")
beh_model <- function(score) {
  d <- closed %>% filter(!is.na(.data[[score]])) %>% group_by(Group) %>%
    mutate(Score_z = (.data[[score]] - mean(.data[[score]][!duplicated(Subject_ID)])) /
                      sd(.data[[score]][!duplicated(Subject_ID)])) %>% ungroup()
  lmer(Exponent ~ Group * Score_z + ROI + Age_c + (1 | Subject_ID), data = d)
}
p_int <- c(); p_ci <- c()
for (score in c("SpeechInNoise_MELE", "DigitSpan")) {
  m <- beh_model(score)
  cat("\n================ 3.", score, "(eyes closed) ================\n")
  a <- anova(m, type = 3, ddf = "Satterthwaite"); print(a)
  s <- summary(emtrends(m, ~ Group, var = "Score_z"), infer = TRUE)
  cat("\nSlope (B) = change in exponent per 1 SD higher score:\n"); print(s)
  cat("Standardized beta (slope / SD of exponent, eyes closed):",
      paste(s$Group, round(s$Score_z.trend / sd(closed$Exponent), 2), collapse = "  "), "\n")
  p_int[score] <- a["Group:Score_z", "Pr(>F)"]
  p_ci[score]  <- s$p.value[s$Group == "CI"]
}
cat("\nFDR across the 2 outcomes:\n")
print(data.frame(Interaction_p = signif(p_int, 3), Interaction_FDR = signif(p.adjust(p_int, "BH"), 3),
                 CI_slope_p = signif(p_ci, 3), CI_slope_FDR = signif(p.adjust(p_ci, "BH"), 3)))

# =============================================================================
# 4. SSQ-12 total (CI only, eyes closed)
# =============================================================================
closed <- roi %>% filter(Condition == "closed")      # (also made here, so section 4 runs alone)
ssq <- closed %>% filter(Group == "CI", !is.na(SSQ_total))
ssq_child <- ssq %>% group_by(Subject_ID) %>%
  summarise(Exponent = mean(Exponent), SSQ_total = first(SSQ_total), Age = first(Age_years))
ssq <- ssq %>% mutate(SSQ_z = (SSQ_total - mean(ssq_child$SSQ_total)) / sd(ssq_child$SSQ_total))
m_ssq <- lmer(Exponent ~ SSQ_z + ROI + Age_c + (1 | Subject_ID), data = ssq)
cat("\n================ 4. SSQ-12 total (CI, eyes closed) ================\n")
cat("n =", nrow(ssq_child), "\n")
print(summary(m_ssq)$coefficients["SSQ_z", , drop = FALSE])
print(cor.test(ssq_child$Exponent, ssq_child$SSQ_total))

# =============================================================================
# 6. PERIODIC: theta, alpha and beta peaks (FOOOF peak above the 1/f, ROI mean)
#    Power = height above the aperiodic fit (log10 units). A ROI value is
#    missing when no electrode in it had a peak in the band
#    (theta 4-8, alpha 8-13, beta 13-30 Hz; peaks on narrow equipment lines
#     are not used as band peaks).
# =============================================================================
if (all(c("Alpha_PW", "Alpha_CF", "Alpha_BW", "Beta_PW", "Beta_CF", "Beta_BW") %in% names(roi))) {
  cat("\n================ 6. PERIODIC: theta, alpha and beta ================\n")
  cat("% child x condition x ROI with a peak:\n")
  print(roi_all %>% group_by(Group, Condition) %>%
          summarise(theta = round(100 * mean(!is.na(Theta_PW))),
                    alpha = round(100 * mean(!is.na(Alpha_PW))),
                    beta  = round(100 * mean(!is.na(Beta_PW))), .groups = "drop"))
  per <- c(Theta_power = "Theta_PW", Theta_frequency = "Theta_CF", Theta_bandwidth = "Theta_BW",
           Alpha_power = "Alpha_PW", Alpha_frequency = "Alpha_CF", Alpha_bandwidth = "Alpha_BW",
           Beta_power  = "Beta_PW",  Beta_frequency  = "Beta_CF",  Beta_bandwidth  = "Beta_BW")
  p_per <- c()
  for (nm in names(per)) {
    v <- per[[nm]]
    d <- roi_all %>% filter(!is.na(.data[[v]]))
    m <- lmer(as.formula(paste(v, "~ Group * Condition * ROI + Age_c + (1 | Subject_ID)")), data = d)
    a <- anova(m, type = 3, ddf = "Satterthwaite")
    cat("\n----", nm, "----\n"); print(a)
    g <- summary(pairs(emmeans(m, ~ Group), reverse = TRUE), infer = TRUE)
    print(g)
    cat(sprintf("Standardized beta = %.2f\n", g$estimate / sd(d[[v]])))
    print(summary(pairs(emmeans(m, ~ Group | Condition), reverse = TRUE),
                  by = NULL, adjust = "holm", infer = TRUE))
    p_per[nm] <- a["Group", "Pr(>F)"]
  }
  cat("\nGroup effect, FDR across the", length(p_per), "periodic measures:\n")
  print(data.frame(p = signif(p_per, 3), p_FDR = signif(p.adjust(p_per, "BH"), 3)))

  # Does the exponent group effect hold when alpha and beta power are controlled?
  # (rows without an alpha or beta peak are dropped here)
  d <- roi %>% filter(!is.na(Alpha_PW), !is.na(Beta_PW)) %>%
    mutate(Alpha_c = Alpha_PW - mean(Alpha_PW), Beta_c = Beta_PW - mean(Beta_PW))
  m <- lmer(Exponent ~ Group * Condition * ROI + Age_c + Alpha_c + Beta_c + (1 | Subject_ID), data = d)
  cat("\n---- Exponent with alpha + beta power as covariates (n rows =", nrow(d), ") ----\n")
  print(anova(m, type = 3, ddf = "Satterthwaite")[c("Group", "Age_c", "Alpha_c", "Beta_c"), ])
  print(summary(pairs(emmeans(m, ~ Group), reverse = TRUE), infer = TRUE))
} else {
  cat("\n[6. PERIODIC skipped: the ROI file has no Alpha_PW / Beta_PW columns -",
      "use the new APERIODIC_ALL_DATA_ROI.csv]\n")
}

# =============================================================================
# 7. SENSITIVITY: muscle activity (EMG)
#    EMG flattens the spectrum (lower exponent) and lowers the FOOOF fit quality.
#    In this sample the temporal fit is poorer in NH (eyes open), so these checks
#    test whether the temporal group difference survives when EMG is minimised.
# =============================================================================
cat("\n================ 7. SENSITIVITY: muscle activity (EMG) ================\n")
cat("\n---- 7a. Eyes closed only, ROI level: Exponent ~ Group * ROI + Age + (1 | child) ----\n")
m_ec <- lmer(Exponent ~ Group * ROI + Age_c + (1 | Subject_ID), data = roi %>% filter(Condition == "closed"))
print(anova(m_ec, type = 3, ddf = "Satterthwaite"))
print(summary(pairs(emmeans(m_ec, ~ Group), reverse = TRUE), infer = TRUE))
print(summary(pairs(emmeans(m_ec, ~ Group | ROI), reverse = TRUE), by = NULL, adjust = "holm"))

if (exists("ch")) {
  cat("\n---- 7a. Eyes closed only, electrode level: Exponent ~ Group * ROI + Age + (1 | child) + (1 | electrode) ----\n")
  m_ec_el <- lmer(Exponent ~ Group * ROI + Age_c + (1 | Subject_ID) + (1 | Channel),
                  data = ch %>% filter(Condition == "closed"))
  print(anova(m_ec_el, type = 3, ddf = "Satterthwaite"))
  print(summary(pairs(emmeans(m_ec_el, ~ Group), reverse = TRUE), infer = TRUE))
  print(summary(pairs(emmeans(m_ec_el, ~ Group | ROI), reverse = TRUE), by = NULL, adjust = "holm"))

  cat("\n---- 7b. Temporal ROI, electrode level (FT7, T7, FT8, T8) ----\n")
  tmp <- ch %>% filter(ROI == "Temporal")
  cat("Fit quality in temporal electrodes (mean):\n")
  print(tmp %>% group_by(Group, Condition) %>%
          summarise(R2 = round(mean(R_squared), 3), Fit_error = round(mean(Fit_error), 3),
                    Exponent = round(mean(Exponent), 3), .groups = "drop") %>% as.data.frame(),
        row.names = FALSE)
  emg_check <- function(d, label, covar = "", conds = TRUE) {
    fx <- if (conds) "Exponent ~ Group * Condition + Age_c" else "Exponent ~ Group + Age_c"
    rn <- if (conds) " + (1 | Subject_ID) + (1 | Subject_ID:Condition) + (1 | Channel)"
          else " + (1 | Subject_ID) + (1 | Channel)"
    m <- suppressMessages(lmer(as.formula(paste0(fx, covar, rn)), data = droplevels(d)))
    e <- summary(pairs(emmeans(m, ~ Group), reverse = TRUE), infer = TRUE)
    data.frame(check = label, CI_minus_NH = round(e$estimate, 3),
               lower = round(e$lower.CL, 3), upper = round(e$upper.CL, 3), p = signif(e$p.value, 2),
               n_NH = n_distinct(d$Subject_ID[d$Group == "NH"]),
               n_CI = n_distinct(d$Subject_ID[d$Group == "CI"]))
  }
  no_emg <- tmp %>% filter(!(Subject_ID %in% EMG_NH_OPEN & Condition == "open"))
  tcl    <- tmp %>% filter(Condition == "closed")
  emg_tab <- rbind(
    emg_check(tmp, "Both conditions, all values"),
    emg_check(tmp, "+ fit error as covariate", " + Fit_error"),
    emg_check(tmp %>% filter(R_squared >= .95), "Only electrodes with R2 >= .95"),
    emg_check(no_emg, "Without NH eyes-open heavy-EMG recordings"),
    emg_check(no_emg %>% filter(R_squared >= .95), "Without heavy EMG + R2 >= .95"),
    emg_check(no_emg %>% filter(R_squared >= .95), "Without heavy EMG + R2 >= .95 + fit error", " + Fit_error"),
    emg_check(tcl, "Eyes closed only", conds = FALSE),
    emg_check(tcl, "Eyes closed + fit error as covariate", " + Fit_error", conds = FALSE),
    emg_check(tcl %>% filter(R_squared >= .95), "Eyes closed + R2 >= .95", conds = FALSE))
  print(emg_tab, row.names = FALSE)

  # ---- 7c. Direct muscle (EMG) index per channel (file from emg_index.py) ----
  # EMG_HF        log10 power 30-40 Hz
  # EMG_HF_excess EMG_HF minus the same recording's midline (Cz, CPz, Pz)
  # EMG_burst     log10(95th percentile / median) of per-epoch 30-40 Hz power
  # Channels with heavy EMG: index above median + 3 MAD of all temporal channels
  # (both groups pooled, so the rule does not depend on group).
  emg_file <- find_file(DATA_DIR, "EMG_index_per_channel")
  if (is.na(emg_file)) {
    cat("\n7c. EMG index file not found (run emg_index.py) - skipped\n")
  } else {
    cat("\n---- 7c. Direct EMG index (", basename(emg_file), ") ----\n", sep = "")
    emg <- read_csv(emg_file, show_col_types = FALSE) %>%
      select(Subject_ID, Condition, Channel, EMG_HF, EMG_HF_excess, EMG_burst)
    te <- tmp %>% mutate(Subject_ID = as.character(Subject_ID), Condition = as.character(Condition),
                         Channel = as.character(Channel)) %>%
      inner_join(emg, by = c("Subject_ID", "Condition", "Channel")) %>%
      mutate(Subject_ID = factor(Subject_ID), Channel = factor(Channel),
             Group = factor(Group, levels = c("NH", "CI")),
             Condition = factor(Condition, levels = c("closed", "open")))
    cat("Temporal channels matched:", nrow(te), "of", nrow(tmp), "\n")
    cat("\nEMG indices in temporal channels, median per group x condition:\n")
    print(te %>% group_by(Condition, Group) %>%
            summarise(across(c(EMG_HF, EMG_HF_excess, EMG_burst), ~ round(median(.x), 3)),
                      n = n(), .groups = "drop"), row.names = FALSE)
    cat("\nGroup difference in each EMG index (temporal, LMM):\n")
    for (v in c("EMG_HF", "EMG_HF_excess", "EMG_burst")) {
      m <- suppressMessages(lmer(as.formula(paste(v, "~ Group * Condition + (1 | Subject_ID) + (1 | Channel)")), data = te))
      e <- summary(pairs(emmeans(m, ~ Group | Condition), reverse = TRUE))
      cat(sprintf("  %-14s CI - NH: closed %.3f (p = %.3f), open %.3f (p = %.3f)\n", v,
                  e$estimate[1], e$p.value[1], e$estimate[2], e$p.value[2]))
    }
    cat("Correlation of exponent with each index (temporal channels):\n")
    print(round(cor(te$Exponent, te[, c("EMG_HF", "EMG_HF_excess", "EMG_burst")]), 2))
    heavy <- function(x) x > median(x) + 3 * mad(x)
    te <- te %>% mutate(heavy = heavy(EMG_HF_excess) | heavy(EMG_burst))
    cat(sprintf("Channels with heavy EMG (> median + 3 MAD): NH %d of %d, CI %d of %d\n",
                sum(te$heavy & te$Group == "NH"), sum(te$Group == "NH"),
                sum(te$heavy & te$Group == "CI"), sum(te$Group == "CI")))
    tec <- te %>% filter(Condition == "closed")
    emg_tab2 <- rbind(
      emg_check(te, "Both conditions (matched channels)"),
      emg_check(te, "+ EMG_HF_excess", " + EMG_HF_excess"),
      emg_check(te, "+ EMG_burst", " + EMG_burst"),
      emg_check(te, "+ EMG_HF_excess + EMG_burst", " + EMG_HF_excess + EMG_burst"),
      emg_check(te %>% filter(!heavy), "Without heavy-EMG channels"),
      emg_check(tec, "Eyes closed", conds = FALSE),
      emg_check(tec, "Eyes closed + EMG_HF_excess + EMG_burst", " + EMG_HF_excess + EMG_burst", conds = FALSE),
      emg_check(tec %>% filter(!heavy), "Eyes closed, without heavy-EMG channels", conds = FALSE))
    print(emg_tab2, row.names = FALSE)
    cat("Note: EMG_HF and EMG_HF_excess partly reflect the aperiodic slope itself, so as\n",
        "covariates they can also remove true neural differences (conservative check).\n",
        "EMG_burst is the index least tied to the exponent.\n")
  }
}

# =============================================================================
# 8. ROBUSTNESS: permutation test and bootstrap of the group effects
#    Permutation: group labels shuffled between children (each child keeps all
#    its rows and its age); p = (1 + #|perm| >= |observed|) / (1 + N_PERM).
#    Bootstrap: children resampled with replacement within each group (a child
#    drawn twice gets two IDs); 95% percentile CI of CI - NH.
#    Outlier values were removed beforehand (same data as models 1 and 2).
# =============================================================================
resample_group <- function(model, d, n_perm, n_boot, label) {
  f   <- formula(model)
  ctl <- lmerControl(calc.derivs = FALSE)
  L <- suppressMessages(rbind(pairs(emmeans(model, ~ Group), reverse = TRUE)@linfct,
             pairs(emmeans(model, ~ Group | Condition), reverse = TRUE)@linfct,
             pairs(emmeans(model, ~ Group | ROI), reverse = TRUE)@linfct))
  rownames(L) <- c("Overall", paste("Condition", levels(d$Condition)), paste("ROI", levels(d$ROI)))
  est <- function(dd) {
    b <- tryCatch(fixef(lme4::lmer(f, data = dd, control = ctl)), error = function(e) NULL)
    if (is.null(b) || length(b) != ncol(L)) return(rep(NA_real_, nrow(L)))
    drop(L %*% b[colnames(L)])
  }
  obs <- drop(L %*% fixef(model)[colnames(L)])
  kids <- d %>% distinct(Subject_ID, Group)
  message(label, ": ", n_perm, " permutations ...")
  pb <- txtProgressBar(max = n_perm, style = 3, file = stderr())
  perm <- sapply(seq_len(n_perm), function(i) {
    setTxtProgressBar(pb, i)
    g <- setNames(sample(as.character(kids$Group)), kids$Subject_ID)
    est(d %>% mutate(Group = factor(g[as.character(Subject_ID)], levels = levels(d$Group))))
  }); close(pb)
  message(label, ": ", n_boot, " bootstrap resamples ...")
  by_grp <- split(as.character(kids$Subject_ID), kids$Group)
  rows   <- split(seq_len(nrow(d)), as.character(d$Subject_ID))
  pb <- txtProgressBar(max = n_boot, style = 3, file = stderr())
  boot <- sapply(seq_len(n_boot), function(i) {
    setTxtProgressBar(pb, i)
    ids <- unlist(lapply(by_grp, function(x) sample(x, length(x), replace = TRUE)))
    dd  <- do.call(rbind, lapply(seq_along(ids), function(k)
      d[rows[[ids[k]]], ] %>% mutate(Subject_ID = paste0(ids[k], "_b", k))))
    est(dd %>% mutate(Subject_ID = factor(Subject_ID)))
  }); close(pb)
  p_perm <- (1 + rowSums(abs(perm) >= abs(obs), na.rm = TRUE)) / (1 + rowSums(!is.na(perm)))
  fam    <- sub(" .*", "", rownames(L))            # Holm within condition and within ROI tests
  p_holm <- ave(p_perm, fam, FUN = function(p) p.adjust(p, "holm"))
  data.frame(
    contrast   = rownames(L),
    estimate   = round(obs, 3),
    p_perm     = signif(p_perm, 3),
    p_perm_Holm = signif(p_holm, 3),
    boot_low   = round(apply(boot, 1, quantile, .025, na.rm = TRUE), 3),
    boot_high  = round(apply(boot, 1, quantile, .975, na.rm = TRUE), 3),
    boot_same_sign_pct = round(100 * rowMeans(sign(boot) == sign(obs), na.rm = TRUE), 1),
    row.names = NULL)
}
if (RUN_RESAMPLING) {
  set.seed(2025)
  cat("\n================ 8. ROBUSTNESS: permutation + bootstrap (CI - NH) ================\n")
  cat(sprintf("8a. ROI model (%d permutations, %d bootstrap resamples):\n", N_PERM, N_BOOT))
  print(resample_group(m_exp, roi, N_PERM, N_BOOT, "ROI model"), row.names = FALSE)
  if (RESAMPLE_ELECTRODE && exists("m_el")) {
    cat(sprintf("\n8b. Electrode model (%d permutations, %d bootstrap resamples):\n", N_PERM_EL, N_BOOT_EL))
    print(resample_group(m_el, ch, N_PERM_EL, N_BOOT_EL, "Electrode model"), row.names = FALSE)
  }
  cat("p_perm: two-sided permutation p (Holm within the condition and within the ROI tests); boot_low/high: 95% bootstrap CI;",
      "boot_same_sign_pct: % of resamples with the same sign as the estimate.\n")
}

# =============================================================================
# 5. OPTIONAL: leave-one-child-out
# =============================================================================
if (RUN_LEAVE_ONE_OUT) {
  ids <- levels(roi$Subject_ID)
  loo <- t(sapply(ids, function(i) {
    d <- droplevels(roi %>% filter(Subject_ID != i))
    pg <- anova(lmer(Exponent ~ Group * Condition * ROI + Age_c + (1 | Subject_ID), data = d),
                type = 3)["Group", "Pr(>F)"]
    dc <- d %>% filter(Condition == "closed") %>% group_by(Group) %>%
      mutate(Score_z = (SpeechInNoise_MELE - mean(SpeechInNoise_MELE)) / sd(SpeechInNoise_MELE)) %>% ungroup()
    s <- summary(emtrends(lmer(Exponent ~ Group * Score_z + ROI + Age_c + (1 | Subject_ID), data = dc),
                          ~ Group, var = "Score_z"), infer = TRUE)
    c(p_group = pg, p_speech_CI = s$p.value[s$Group == "CI"])
  }))
  cat("\n================ 5. LEAVE-ONE-OUT ================\n")
  cat(sprintf("Group p: %.3f - %.3f (significant in %d/%d)\n", min(loo[, 1]), max(loo[, 1]),
              sum(loo[, 1] < .05), nrow(loo)))
  cat(sprintf("Speech-in-noise CI slope p: %.3f - %.3f (significant in %d/%d)\n",
              min(loo[, 2]), max(loo[, 2]), sum(loo[, 2] < .05), nrow(loo)))
}
cat("\n[DONE] output saved to", OUT_TXT, "\n")
sink()
