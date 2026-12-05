# =============================================================================
#  aperiodic_LMM.R
#  Linear mixed models on FOOOF aperiodic parameters (exponent, offset)
#  CI (bilateral) vs NH children, eyes closed vs open, hearing-related ROIs.
#
#  Input : ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv
#          (made by extract_aperiodic_EEG.py, one row per subject x condition x channel)
#  Output: folder LMM_results\ next to the input file
#
#  Main model (per ROI-averaged data, random intercept per child):
#      DV ~ Group * Condition * ROI + (1 | Subject)
#
#  Run in RStudio: open this file -> "Source"  (or Ctrl+Shift+S)
# =============================================================================

# ---- 0. PACKAGES (installed automatically the first time) ------------------
pkgs <- c("lme4", "lmerTest", "emmeans", "dplyr", "tidyr", "ggplot2", "readr")
new  <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(new)) install.packages(new, repos = "https://cloud.r-project.org")
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(emmeans)
  library(dplyr); library(tidyr); library(ggplot2); library(readr)
})

# ---- 1. PATHS ---------------------------------------------------------------
BASE_DIR <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis"      # forward slashes in R
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) BASE_DIR <- args[1]                # optional override

# Children to exclude completely, e.g. c("CI_9") or c("CI_9", "NH_15").
# Leave empty  c()  for the main analysis on all children.
EXCLUDE_SUBJECTS <- c()

# TRUE = keep only children who have BOTH eyes-closed and eyes-open data
COMPLETE_CASES_ONLY <- FALSE

IN_FILE <- file.path(BASE_DIR, "ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv")
OUT_DIR <- file.path(BASE_DIR, "LMM_results")
if (length(EXCLUDE_SUBJECTS) > 0)          # separate folder, main results stay untouched
  OUT_DIR <- paste0(OUT_DIR, "_without_", paste(EXCLUDE_SUBJECTS, collapse = "_"))
if (COMPLETE_CASES_ONLY) OUT_DIR <- paste0(OUT_DIR, "_bothConditions")
dir.create(OUT_DIR, showWarnings = FALSE)

# ---- 2. HEARING-RELATED ROIs -------------------------------------------------
ROIS <- list(
  Frontal          = c("F3", "Fz", "F4"),               # listening effort / executive
  FrontoCentral    = c("FC3", "FCz", "FC4", "Cz"),      # auditory (P1/N1) scalp sites
  Temporal         = c("FT7", "T7", "FT8", "T8"),       # auditory cortex (L+R merged)
  CentroParietal   = c("CP3", "CPz", "CP4", "Pz"),      # HL exponent effect (NeuroImage 2025)
  Occipital        = c("O1", "Oz", "O2")                # visual / cross-modal plasticity
)
roi_map <- bind_rows(lapply(names(ROIS), function(r)
  data.frame(ROI = r, Channel_up = toupper(ROIS[[r]]))))

# ---- 3. LOAD + CLEAN ---------------------------------------------------------
d <- read_csv(IN_FILE, show_col_types = FALSE) %>%
  mutate(
    QC_ok      = toupper(as.character(QC_ok)) == "TRUE",
    Group      = factor(Group, levels = c("NH", "CI")),
    Condition  = factor(Condition, levels = c("closed", "open")),
    # CI 1 and NH 2 etc. are different children -> make IDs unique per group
    Subject_ID = factor(paste(Group, Subject, sep = "_")),
    Channel_up = toupper(Channel)
  )

if (length(EXCLUDE_SUBJECTS) > 0) {
  cat("Excluding children:", paste(EXCLUDE_SUBJECTS, collapse = ", "), "\n")
  d <- d %>% filter(!(as.character(Subject_ID) %in% EXCLUDE_SUBJECTS)) %>% droplevels()
}

if (COMPLETE_CASES_ONLY) {
  both <- d %>% distinct(Subject_ID, Condition) %>% count(Subject_ID) %>%
    filter(n == 2) %>% pull(Subject_ID)
  dropped <- setdiff(levels(droplevels(d$Subject_ID)), as.character(both))
  cat("Complete cases only - dropped (only one condition):",
      if (length(dropped)) paste(dropped, collapse = ", ") else "none", "\n")
  d <- d %>% filter(Subject_ID %in% both) %>% droplevels()
}

cat(sprintf("Loaded %d channel fits; %d passed QC (%.1f%%)\n",
            nrow(d), sum(d$QC_ok), 100 * mean(d$QC_ok)))

d_good <- d %>% filter(QC_ok)

# Channel-level data inside the ROIs
d_ch <- d_good %>%
  inner_join(roi_map, by = "Channel_up") %>%
  mutate(ROI = factor(ROI, levels = names(ROIS)),
         Channel = factor(Channel))

# ROI means per child x condition
d_roi <- d_ch %>%
  group_by(Group, Subject_ID, Condition, ROI) %>%
  summarise(Exponent = mean(Exponent), Offset = mean(Offset),
            n_channels = n(), .groups = "drop")

write_csv(d_roi, file.path(OUT_DIR, "ROI_means_per_subject.csv"))

# Sample overview
n_tab <- d_roi %>% distinct(Group, Condition, Subject_ID) %>%
  count(Group, Condition, name = "n_children")
cat("\nChildren per group x condition:\n"); print(as.data.frame(n_tab))

# Descriptives
desc <- d_roi %>%
  group_by(Group, Condition, ROI) %>%
  summarise(n = n(),
            Exponent_mean = mean(Exponent), Exponent_sd = sd(Exponent),
            Offset_mean   = mean(Offset),   Offset_sd   = sd(Offset),
            .groups = "drop")
write_csv(desc, file.path(OUT_DIR, "descriptives_ROI.csv"))

# ---- 4. MODEL SETTINGS -------------------------------------------------------
options(contrasts = c("contr.sum", "contr.poly"))   # needed for Type III tests
emm_options(lmer.df = "satterthwaite", lmerTest.limit = 1e5)

report_file <- file.path(OUT_DIR, "LMM_report.txt")
sink(report_file, split = TRUE)
cat("APERIODIC LMM REPORT  -", format(Sys.time()), "\n")
cat("Input:", IN_FILE, "\n")
cat("Excluded children:", if (length(EXCLUDE_SUBJECTS)) paste(EXCLUDE_SUBJECTS, collapse = ", ") else "none", "\n")
cat("Complete cases only (both conditions):", COMPLETE_CASES_ONLY, "\n\nChildren per group x condition:\n")
print(as.data.frame(n_tab))

run_lmm <- function(dv) {
  cat("\n\n================================================================\n")
  cat(" DV =", dv, "\n")
  cat("================================================================\n")

  # ---- 4a. MAIN MODEL: ROI means, random intercept per child --------------
  f  <- as.formula(paste(dv, "~ Group * Condition * ROI + (1 | Subject_ID)"))
  m  <- lmer(f, data = d_roi, REML = TRUE)
  cat("\nMAIN MODEL:", deparse(f), "\n")
  if (isSingular(m)) cat("  [note] singular fit\n")
  a <- anova(m, type = 3, ddf = "Satterthwaite")
  cat("\nType III ANOVA (Satterthwaite df):\n"); print(a)
  write.csv(as.data.frame(a), file.path(OUT_DIR, paste0(dv, "_ANOVA_main.csv")))

  vc <- as.data.frame(VarCorr(m))
  cat("\nRandom effects:\n"); print(vc[, c("grp", "vcov", "sdcor")])

  # ---- 4b. FOLLOW-UP CONTRASTS (Holm-corrected across each family) --------
  # Group (CI - NH) overall
  g_all <- summary(pairs(emmeans(m, ~ Group), reverse = TRUE), infer = TRUE)
  # CI - NH within each condition (averaged over ROIs) -> 2 tests, Holm
  g_cond <- summary(pairs(emmeans(m, ~ Group | Condition), reverse = TRUE),
                    by = NULL, adjust = "holm", infer = TRUE)
  # CI - NH in each ROI (averaged over condition)  -> 5 tests, Holm
  g_roi <- summary(pairs(emmeans(m, ~ Group | ROI), reverse = TRUE),
                   by = NULL, adjust = "holm", infer = TRUE)
  # CI - NH in each ROI x condition                -> 10 tests, Holm
  g_rc  <- summary(pairs(emmeans(m, ~ Group | ROI * Condition), reverse = TRUE),
                   by = NULL, adjust = "holm", infer = TRUE)
  # open - closed within each group                -> 2 tests, Holm
  c_grp <- summary(pairs(emmeans(m, ~ Condition | Group), reverse = TRUE),
                   by = NULL, adjust = "holm", infer = TRUE)

  cat("\nCI - NH overall:\n");                    print(g_all)
  cat("\nCI - NH per ROI (Holm):\n");             print(g_roi)
  cat("\nCI - NH per ROI x Condition (Holm):\n"); print(g_rc)
  cat("\nOpen - Closed per Group (Holm):\n");     print(c_grp)
  cat("\nCI - NH per Condition, averaged over ROIs (Holm):\n"); print(g_cond)

  write.csv(as.data.frame(g_roi), file.path(OUT_DIR, paste0(dv, "_CIvsNH_perROI.csv")), row.names = FALSE)
  write.csv(as.data.frame(g_rc),  file.path(OUT_DIR, paste0(dv, "_CIvsNH_perROIxCond.csv")), row.names = FALSE)
  write.csv(as.data.frame(g_cond), file.path(OUT_DIR, paste0(dv, "_CIvsNH_perCondition.csv")), row.names = FALSE)
  write.csv(as.data.frame(c_grp), file.path(OUT_DIR, paste0(dv, "_OpenVsClosed_perGroup.csv")), row.names = FALSE)

  # ---- 4c. SENSITIVITY 1: also allow child-specific condition effect ------
  f2 <- as.formula(paste(dv, "~ Group * Condition * ROI + (1 | Subject_ID) + (1 | Subject_ID:Condition)"))
  m2 <- lmer(f2, data = d_roi, REML = TRUE)
  cat("\nSENSITIVITY 1:", deparse(f2), "\n")
  if (isSingular(m2)) cat("  [note] singular fit\n")
  print(anova(m2, type = 3, ddf = "Satterthwaite"))

  # ---- 4d. SENSITIVITY 2: channel-level data, electrode as random effect --
  f3 <- as.formula(paste(dv, "~ Group * Condition * ROI + (1 | Subject_ID) + (1 | Channel)"))
  m3 <- lmer(f3, data = d_ch, REML = TRUE)
  cat("\nSENSITIVITY 2 (channel level):", deparse(f3), "\n")
  if (isSingular(m3)) cat("  [note] singular fit\n")
  print(anova(m3, type = 3, ddf = "Satterthwaite"))

  # ---- 4e. Residual check -------------------------------------------------
  png(file.path(OUT_DIR, paste0(dv, "_residuals.png")), width = 900, height = 450)
  par(mfrow = c(1, 2))
  plot(fitted(m), resid(m), xlab = "Fitted", ylab = "Residual", main = paste(dv, "- residuals vs fitted"))
  abline(h = 0, lty = 2)
  qqnorm(resid(m), main = paste(dv, "- QQ plot")); qqline(resid(m))
  dev.off()

  # ---- 4f. Figure ---------------------------------------------------------
  p <- ggplot(d_roi, aes(x = ROI, y = .data[[dv]], colour = Group)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6),
               alpha = 0.35, size = 1.3) +
    stat_summary(fun.data = mean_se, position = position_dodge(0.6),
                 size = 0.6, linewidth = 0.9) +
    facet_wrap(~ Condition, labeller = labeller(Condition = c(closed = "Eyes closed", open = "Eyes open"))) +
    scale_colour_manual(values = c(NH = "#2b6cb0", CI = "#c05621")) +
    labs(x = NULL, y = paste("Aperiodic", tolower(dv)), colour = NULL,
         title = paste("Aperiodic", tolower(dv), "by ROI (mean +/- SE)")) +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top")
  ggsave(file.path(OUT_DIR, paste0(dv, "_by_ROI.png")), p, width = 9, height = 5, dpi = 200)

  invisible(m)
}

m_exp <- run_lmm("Exponent")
m_off <- run_lmm("Offset")

# ---- 5. CI ARTIFACT CHECK: fit quality per ROI, CI vs NH ---------------------
# If the implant coils (near T7/T8/FT7/FT8) added artifact, CI fits there
# would show lower R2 / higher error than NH, specifically in Temporal.
cat("\n\n================================================================\n")
cat(" CI ARTIFACT CHECK: fit quality per ROI (child-level means)\n")
cat("================================================================\n")
fitq <- d %>%                                   # all fits, incl. flagged ones
  inner_join(roi_map, by = "Channel_up") %>%
  filter(!is.na(R_squared)) %>%
  group_by(Group, Subject_ID, ROI) %>%
  summarise(R2 = mean(R_squared), Error = mean(Fit_error),
            pct_flagged = 100 * mean(!QC_ok), .groups = "drop")
fit_tests <- fitq %>%
  group_by(ROI) %>%
  summarise(
    R2_NH = median(R2[Group == "NH"]),       R2_CI = median(R2[Group == "CI"]),
    p_R2  = wilcox.test(R2 ~ Group)$p.value,
    Err_NH = median(Error[Group == "NH"]),   Err_CI = median(Error[Group == "CI"]),
    p_Err = wilcox.test(Error ~ Group)$p.value,
    flagged_NH = mean(pct_flagged[Group == "NH"]),
    flagged_CI = mean(pct_flagged[Group == "CI"]),
    .groups = "drop")
print(as.data.frame(fit_tests), digits = 3)
write_csv(fit_tests, file.path(OUT_DIR, "fit_quality_CI_vs_NH.csv"))

sink()
cat("\n[DONE] All results saved in:", OUT_DIR, "\n")
