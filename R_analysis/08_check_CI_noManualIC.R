# =============================================================================
#  08_check_CI_noManualIC.R  -  Implant-IC check: CI with vs without manual IC removal
#
#  Implant ICs were removed by hand in CI recordings only (_ADJeye_ICL_MAN).
#  A reviewer may ask whether this removal itself made CI temporal spectra
#  steeper. Here the CI recordings are fitted WITHOUT the manual removal
#  (_ADJeye_ICL = exactly the same automatic cleaning as NH).
#  Residual implant artifact is broadband / high-frequency, so it FLATTENS the
#  spectrum (lower exponent) -> it works AGAINST the finding (CI steeper).
#  If the CI > NH temporal difference remains without manual removal, the
#  removal did not create it. If it shrinks, that is expected (artifact) and
#  is not by itself evidence against the finding.
#
#  Before: run the FOOOF extraction once with the CI auto files:
#       python extract_aperiodic_EEG_CI_noManualIC.py
#  -> folder ...\eeganalysis\FOOOF_CI_noManualIC (NH files are the same)
#
#  Also: dose-response within CI (number of manual implant ICs vs exponent,
#  and vs the change auto -> MAN), and CI recordings with 0 manual ICs vs NH.
#  Output: CI_noManualIC_check_output.txt in DATA_DIR. Press "Source" in RStudio.
# =============================================================================
DATA_DIR  <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_ADJeye_ICL"
AUTO_DIR  <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_CI_noManualIC"
EXCLUDE   <- c("CI_9")
DROP      <- c("CI_16:open")     # duplicate recording, dropped as in build_analysis_files.py
OUTLIER_SD <- 2.5
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) DATA_DIR  <- args[1]
if (length(args) >= 2) AUTO_DIR <- args[2]

pkgs <- c("lme4", "lmerTest", "emmeans", "dplyr", "readr")
new  <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(new)) install.packages(new)
suppressPackageStartupMessages({
  library(lmerTest); library(emmeans); library(dplyr); library(readr)
})
options(contrasts = c("contr.sum", "contr.poly"))
emm_options(lmer.df = "satterthwaite", lmerTest.limit = 1e5)

RAW <- "ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv"
for (f in c(file.path(DATA_DIR, RAW), file.path(AUTO_DIR, RAW)))
  if (!file.exists(f)) stop("Not found: ", f,
                            "\nRun first: python extract_aperiodic_EEG_CI_noManualIC.py")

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

# number of manually removed implant ICs per CI recording
ic_file <- c("IC_removal_per_recording.csv",
             file.path(dirname(DATA_DIR), "MatlabCodes", "R_analysis", "IC_removal_per_recording.csv"),
             file.path(DATA_DIR, "IC_removal_per_recording.csv"))
ic_file <- ic_file[file.exists(ic_file)][1]

OUT_TXT <- file.path(DATA_DIR, "CI_noManualIC_check_output.txt")
sink(OUT_TXT, split = TRUE)
cat("Implant-IC check: CI with (MAN) vs without (auto) manual IC removal | ", format(Sys.time()), "\n")
cat("MAN :", file.path(DATA_DIR, RAW), "\nauto:", file.path(AUTO_DIR, RAW), "\n")
dman  <- load_fit(DATA_DIR)
dauto <- load_fit(AUTO_DIR)
res <- rbind(analyse(dman,  "CI with manual implant-IC removal (main)"),
             analyse(dauto, "CI WITHOUT manual removal (auto, as NH)"))
cat("\n================ SUMMARY (CI - NH exponent) ================\n")
print(res, row.names = FALSE)

# CI electrodes present in both fits: change auto -> MAN
both <- inner_join(dman  %>% filter(Group == "CI") %>% select(Subject_ID, Condition, Channel, ROI, E_man = Exponent),
                   dauto %>% filter(Group == "CI") %>% select(Subject_ID, Condition, Channel, E_auto = Exponent),
                   by = c("Subject_ID", "Condition", "Channel"))
cat(sprintf("\nCI: correlation of the exponent with vs without manual removal: r = %.2f\n",
            cor(both$E_man, both$E_auto)))
cat("CI mean exponent change MAN - auto per ROI (positive = manual removal steepened):\n")
print(both %>% group_by(ROI, Condition) %>%
        summarise(change = round(mean(E_man - E_auto), 3), n = n(), .groups = "drop") %>% as.data.frame(), row.names = FALSE)

if (!is.na(ic_file)) {
  ic <- read_csv(ic_file, show_col_types = FALSE) %>% filter(Group == "CI") %>%
    mutate(Subject_ID = paste0("CI_", Subject),
           Condition = ifelse(Condition == "EC", "closed", "open")) %>%
    select(Subject_ID, Condition, n_manual)
  tmp <- both %>% filter(ROI == "Temporal") %>% group_by(Subject_ID, Condition) %>%
    summarise(E_man = mean(E_man), E_auto = mean(E_auto), .groups = "drop") %>%
    inner_join(ic, by = c("Subject_ID", "Condition")) %>% mutate(change = E_man - E_auto)
  cat("\nDose-response, CI temporal ROI (one row per recording):\n")
  safe_slope <- function(f) tryCatch({
    m <- lmer(f, data = tmp); cf <- summary(m)$coefficients
    sprintf("%.3f (p = %.3f)", cf["n_manual", 1], cf["n_manual", 5])
  }, error = function(e) "not estimable (no variation)")
  cat("  change MAN-auto per manual IC:", safe_slope(change ~ n_manual + (1 | Subject_ID)), "\n")
  cat("  exponent (MAN) per manual IC :", safe_slope(E_man ~ n_manual + Condition + (1 | Subject_ID)), "\n")
  # CI recordings with no manual IC removed vs NH (temporal ROI, MAN data)
  t0 <- dman %>% filter(ROI == "Temporal") %>%
    group_by(Subject_ID, Group, Condition, Age_c) %>% summarise(Exponent = mean(Exponent), .groups = "drop") %>%
    left_join(ic, by = c("Subject_ID", "Condition")) %>%
    mutate(sub = factor(ifelse(Group == "NH", "NH", ifelse(n_manual == 0, "CI_0_manual", "CI_1plus_manual")),
                        levels = c("NH", "CI_0_manual", "CI_1plus_manual"))) %>% filter(!is.na(sub))
  cat("\nTemporal exponent: CI recordings with 0 vs >=1 manual implant ICs, vs NH:\n")
  print(t0 %>% group_by(sub, Condition) %>% summarise(n = n(), mean = round(mean(Exponent), 3), .groups = "drop") %>% as.data.frame(),
        row.names = FALSE)
  m3 <- lmer(Exponent ~ sub + Condition + Age_c + (1 | Subject_ID), data = t0,
             contrasts = list(sub = "contr.treatment"))
  cat("Difference from NH (age and condition controlled):\n")
  print(round(summary(m3)$coefficients[2:3, c(1, 2, 5)], 4))
} else cat("\nIC_removal_per_recording.csv not found - dose-response skipped.\n")

cat("\nReading: residual implant artifact flattens CI spectra, so the auto fit is a",
    "conservative test. A remaining CI > NH temporal difference means the manual",
    "removal did not create it.\n")
cat("\n[DONE] saved to", OUT_TXT, "\n")
sink()
