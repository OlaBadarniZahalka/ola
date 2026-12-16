# =============================================================================
#  07_range_check_1-30Hz.R  -  EMG sensitivity: FOOOF fit 1-30 Hz vs 1-40 Hz
#
#  Muscle activity is strongest above ~30 Hz. If the temporal group difference
#  in the exponent is neural, it should also be present when the fit stops at
#  30 Hz. Main analysis and periodic measures stay at 1-40 Hz.
#
#  Before: run the FOOOF extraction with the 1-30 Hz range (once, ~same time as
#  the original run):   python extract_aperiodic_EEG.py --freq-range 1 30
#  -> folder ...\eeganalysis\FOOOF_ADJeye_ICL_1-30Hz
#
#  Both fits are read from the raw FOOOF output (ALL_PATIENTS_APERIODIC_DATA_
#  PAPER_ALIGNED.csv, channels with QC_ok = TRUE) and analysed identically:
#    ROI level      : Exponent ~ Group * Condition * ROI + Age + (1 | child)
#    electrode level: + (1 | child:condition) + (1 | electrode) + (1 | child:electrode)
#    eyes closed, temporal electrodes: Exponent ~ Group + Age + (1 | child) + (1 | electrode)
#  Same exclusions (CI_9) and outlier rule (2.5 SD) as the main analysis.
#  Output: range_check_output.txt in DATA_DIR. Press "Source" in RStudio.
# =============================================================================
DATA_DIR  <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_ADJeye_ICL"
RANGE_DIR <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_ADJeye_ICL_1-30Hz"
EXCLUDE   <- c("CI_9")
DROP      <- c("CI_16:open")     # duplicate recording, dropped as in build_analysis_files.py
OUTLIER_SD <- 2.5
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) DATA_DIR  <- args[1]
if (length(args) >= 2) RANGE_DIR <- args[2]

pkgs <- c("lme4", "lmerTest", "emmeans", "dplyr", "readr")
new  <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(new)) install.packages(new)
suppressPackageStartupMessages({
  library(lmerTest); library(emmeans); library(dplyr); library(readr)
})
options(contrasts = c("contr.sum", "contr.poly"))
emm_options(lmer.df = "satterthwaite", lmerTest.limit = 1e5)

RAW <- "ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv"
for (f in c(file.path(DATA_DIR, RAW), file.path(RANGE_DIR, RAW)))
  if (!file.exists(f)) stop("Not found: ", f,
                            "\nRun first: python extract_aperiodic_EEG.py --freq-range 1 30")

# Age per child, from the analysis ROI file
find_file <- function(dir, stem) {
  f <- list.files(dir, pattern = paste0("^", stem, ".*\\.csv$"), full.names = TRUE)
  if (length(f) == 0) NA_character_ else f[which.max(file.mtime(f))]
}
roi_file <- find_file(DATA_DIR, "APERIODIC_ALL_DATA_ROI")
if (is.na(roi_file)) stop("APERIODIC_ALL_DATA_ROI*.csv not found in ", DATA_DIR)
age <- read_csv(roi_file, show_col_types = FALSE) %>% distinct(Subject_ID, Age_years)

ROIS <- c("Frontal", "FrontoCentral", "Temporal", "CentroParietal", "Occipital")
load_fit <- function(dir) {
  d <- read_csv(file.path(dir, RAW), show_col_types = FALSE) %>%
    mutate(QC_ok = toupper(as.character(QC_ok)) == "TRUE",
           Subject_ID = paste0(Group, "_", Subject)) %>%
    filter(QC_ok, !is.na(ROI), ROI %in% ROIS, !Subject_ID %in% EXCLUDE,
           !paste(Subject_ID, Condition, sep = ":") %in% DROP) %>%
    inner_join(age, by = "Subject_ID")
  # outlier values within Group x Condition x electrode (as section 2 of the main script)
  d <- d %>% group_by(Group, Condition, Channel) %>%
    mutate(z = (Exponent - mean(Exponent)) / sd(Exponent)) %>% ungroup() %>%
    filter(abs(z) <= OUTLIER_SD)
  d %>% mutate(Group = factor(Group, levels = c("NH", "CI")),
               Condition = factor(Condition, levels = c("closed", "open")),
               ROI = factor(ROI, levels = ROIS),
               Subject_ID = factor(Subject_ID), Channel = factor(Channel),
               Age_c = Age_years - mean(Age_years[!duplicated(Subject_ID)]))
}

analyse <- function(d, label) {
  roi <- d %>% group_by(Subject_ID, Group, Condition, ROI, Age_c) %>%
    summarise(Exponent = mean(Exponent), .groups = "drop")
  m_roi <- lmer(Exponent ~ Group * Condition * ROI + Age_c + (1 | Subject_ID), data = roi)
  m_el  <- lmer(Exponent ~ Group * Condition * ROI + Age_c + (1 | Subject_ID) +
                  (1 | Subject_ID:Condition) + (1 | Channel) + (1 | Subject_ID:Channel), data = d)
  tcl <- droplevels(d %>% filter(ROI == "Temporal", Condition == "closed"))
  m_tc <- lmer(Exponent ~ Group + Age_c + (1 | Subject_ID) + (1 | Channel), data = tcl)
  a <- anova(m_roi, type = 3)
  g    <- summary(pairs(emmeans(m_roi, ~ Group), reverse = TRUE))
  t_r  <- summary(pairs(emmeans(m_roi, ~ Group | ROI), reverse = TRUE), by = NULL, adjust = "holm")
  t_e  <- summary(pairs(emmeans(m_el,  ~ Group | ROI), reverse = TRUE), by = NULL, adjust = "holm")
  t_c  <- summary(pairs(emmeans(m_tc,  ~ Group), reverse = TRUE))
  tr <- t_r$ROI == "Temporal"; te <- t_e$ROI == "Temporal"
  cat("\n================", label, "================\n")
  cat("Children: NH =", n_distinct(d$Subject_ID[d$Group == "NH"]),
      " CI =", n_distinct(d$Subject_ID[d$Group == "CI"]), " electrode rows:", nrow(d), "\n")
  print(a)
  cat("\nCI - NH per ROI (ROI level, Holm):\n"); print(t_r)
  data.frame(fit = label,
             overall = sprintf("%.3f (p = %.3f)", g$estimate, g$p.value),
             group_x_ROI_p = signif(a["Group:ROI", "Pr(>F)"], 2),
             temporal_ROI = sprintf("%.3f (p = %.4f)", t_r$estimate[tr], t_r$p.value[tr]),
             temporal_electrode = sprintf("%.3f (p = %.4f)", t_e$estimate[te], t_e$p.value[te]),
             temporal_eyes_closed = sprintf("%.3f (p = %.3f)", t_c$estimate, t_c$p.value),
             centroparietal_ROI = sprintf("%.3f (p = %.3f)", t_r$estimate[t_r$ROI == "CentroParietal"],
                                          t_r$p.value[t_r$ROI == "CentroParietal"]))
}

OUT_TXT <- file.path(DATA_DIR, "range_check_output.txt")
sink(OUT_TXT, split = TRUE)
cat("EMG sensitivity: FOOOF fit range | ", format(Sys.time()), "\n")
cat("1-40 Hz:", file.path(DATA_DIR, RAW), "\n1-30 Hz:", file.path(RANGE_DIR, RAW), "\n")
d40 <- load_fit(DATA_DIR)
d30 <- load_fit(RANGE_DIR)
res <- rbind(analyse(d40, "Fit 1-40 Hz (main)"), analyse(d30, "Fit 1-30 Hz (EMG check)"))

# same electrodes in both fits: how closely do the exponents agree?
both <- inner_join(d40 %>% select(Subject_ID, Condition, Channel, Group, ROI, E40 = Exponent),
                   d30 %>% select(Subject_ID, Condition, Channel, E30 = Exponent),
                   by = c("Subject_ID", "Condition", "Channel"))
cat("\n================ SUMMARY (CI - NH exponent) ================\n")
print(res, row.names = FALSE)
cat(sprintf("\nCorrelation of the exponent between the two fits (same electrodes): r = %.2f\n",
            cor(both$E40, both$E30)))
cat("Temporal electrodes, mean exponent 1-30 minus 1-40 Hz (positive = steeper without 30-40 Hz):\n")
print(both %>% filter(ROI == "Temporal") %>% group_by(Group, Condition) %>%
        summarise(change = round(mean(E30 - E40), 3), n = n(), .groups = "drop"), row.names = FALSE)
cat("\nIf EMG drove the effect, NH temporal exponents should rise more than CI ones",
    "in the 1-30 Hz fit, and the temporal group difference should shrink.\n")
cat("\n[DONE] saved to", OUT_TXT, "\n")
sink()
