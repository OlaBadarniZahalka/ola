# =============================================================================
#  09_QC_outliers_interpolation.R
#  Do the cleaning steps differ between the groups, and do they drive the
#  temporal exponent effect?
#   1. Interpolated channels (MADE / FASTER, script2): number per recording,
#      temporal channels, % epochs kept -> NH vs CI (Wilcoxon / Fisher).
#   2. Within-recording channel outliers (robust z > 3, Python) and fits with
#      R2 < .80 -> NH vs CI.
#   3. Main ROI model (Exponent ~ Group*Condition*ROI + Age_c + (1|Subject_ID))
#      with each combination of the two outlier steps (robust z / SD2.5), and
#      without the interpolated channels.
#  Needs: ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv and the ROI file (age)
#         in DATA_DIR, MADE_report_0145.csv in CODE_DIR.
#  Output: QC_outliers_interpolation_output.txt in DATA_DIR
# =============================================================================
suppressMessages({library(dplyr); library(lme4); library(lmerTest); library(emmeans)})

DATA_DIR <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_ADJeye_ICL"
CODE_DIR <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis/MatlabCodes"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) DATA_DIR <- args[1]
if (length(args) >= 2) CODE_DIR <- args[2]
DROP_SUBJECTS   <- "CI_9"
DROP_RECORDINGS <- "CI_16:open"            # EO file identical to EC
TEMPORAL <- c("FT7", "T7", "FT8", "T8")

newest <- function(dir, stem) {
  f <- list.files(dir, pattern = paste0("^", stem, ".*\\.csv$"), full.names = TRUE)
  if (!length(f)) stop(stem, "*.csv not found in ", dir)
  f[which.max(file.mtime(f))]
}
sink(file.path(DATA_DIR, "QC_outliers_interpolation_output.txt"), split = TRUE)

# ---- data ---------------------------------------------------------------------
f <- read.csv(newest(DATA_DIR, "ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED"), stringsAsFactors = FALSE)
for (v in c("Excluded", "QC_fit_ok")) f[[v]] <- as.character(f[[v]]) %in% c("True", "TRUE")
f$Note[is.na(f$Note)] <- ""
f$ROI[is.na(f$ROI)] <- ""
f$Subject_ID <- paste0(f$Group, "_", f$Subject)
f <- f %>% filter(!Excluded, !Subject_ID %in% DROP_SUBJECTS,
                  !paste0(Subject_ID, ":", Condition) %in% DROP_RECORDINGS)
age <- read.csv(newest(DATA_DIR, "APERIODIC_ALL_DATA_ROI")) %>% distinct(Subject_ID, Age_years)
f <- left_join(f, age, by = "Subject_ID")
f$robust_out <- grepl("outlier within recording", f$Note)

made <- read.csv(file.path(CODE_DIR, "MADE_report_0145.csv"), stringsAsFactors = FALSE) %>%
  filter(status == "OK") %>%
  mutate(Group = ifelse(grepl("_CI$", folder), "CI", "NH"),
         Condition = ifelse(grepl("open", folder), "open", "closed"),
         Subject_ID = paste0(Group, "_", subject),
         faster_bad = ifelse(is.na(faster_bad), "", faster_bad)) %>%
  filter(!Subject_ID %in% DROP_SUBJECTS, !paste0(Subject_ID, ":", Condition) %in% DROP_RECORDINGS)
bad <- strsplit(made$faster_bad, " ")
made$n_interp    <- lengths(bad)
made$any_temporal <- sapply(bad, function(x) any(toupper(x) %in% TEMPORAL))
bad_keys <- unlist(mapply(function(s, c, b) if (length(b)) paste(s, c, toupper(b)), made$Subject_ID, made$Condition, bad))
f$interp <- paste(f$Subject_ID, f$Condition, toupper(f$Channel)) %in% bad_keys

# ---- 1. interpolation ---------------------------------------------------------
cat("=== 1. Interpolated channels (FASTER |z| > 3, whole recording) ===\n")
print(made %>% group_by(Condition, Group) %>%
        summarise(n = n(), mean_interp = round(mean(n_interp), 2), sd = round(sd(n_interp), 2),
                  pct_with_temporal = round(100 * mean(any_temporal), 1),
                  mean_pct_epochs_kept = round(mean(pct_kept), 1), .groups = "drop") %>% as.data.frame())
for (cc in c("closed", "open")) {
  d <- made[made$Condition == cc, ]
  cat(sprintf("%s: n interpolated p = %.3f (Wilcoxon); temporal interpolated p = %.3f (Fisher); epochs kept p = %.3f\n",
              cc, wilcox.test(n_interp ~ Group, d, exact = FALSE)$p.value,
              fisher.test(table(d$Group, d$any_temporal))$p.value,
              wilcox.test(pct_kept ~ Group, d, exact = FALSE)$p.value))
}
cat("\nTemporal-ROI exponent, interpolated vs other channels:\n")
print(f %>% filter(QC_fit_ok, !robust_out, ROI == "Temporal") %>% group_by(Group, interp) %>%
        summarise(n = n(), mean_exponent = round(mean(Exponent), 3), .groups = "drop") %>% as.data.frame())

# ---- 2. channel-level exclusions ----------------------------------------------
cat("\n=== 2. Channels excluded before averaging ===\n")
print(f %>% group_by(Group, Condition) %>%
        summarise(recordings = n_distinct(Subject_ID), channels = n(), R2_below_.80 = sum(!QC_fit_ok),
                  robust_z_outliers = sum(robust_out & QC_fit_ok),
                  pct = round(100 * robust_z_outliers / channels, 2),
                  of_them_temporal = sum(robust_out & QC_fit_ok & ROI == "Temporal"), .groups = "drop") %>% as.data.frame())
pr <- f %>% filter(QC_fit_ok) %>% group_by(Group, Condition, Subject_ID) %>% summarise(n = sum(robust_out), .groups = "drop")
cat(sprintf("Robust-z outliers per recording, NH vs CI: p = %.3f (Wilcoxon)\n", wilcox.test(n ~ Group, pr, exact = FALSE)$p.value))

# ---- 3. main model under each cleaning choice ---------------------------------
fit <- function(use_robust, use_sd, drop_interp, label) {
  d <- f %>% filter(QC_fit_ok, ROI != "")
  if (use_robust)  d <- d %>% filter(!robust_out)
  if (drop_interp) d <- d %>% filter(!interp)
  r <- d %>% group_by(Group, Condition, Subject_ID, ROI, Age_years) %>%
    summarise(Exponent = mean(Exponent), .groups = "drop")
  n_sd <- c(CI = 0, NH = 0)
  if (use_sd) {
    r <- r %>% group_by(Group, Condition, ROI) %>%
      mutate(z = (Exponent - mean(Exponent)) / sd(Exponent)) %>% ungroup()
    n_sd[] <- table(factor(r$Group[abs(r$z) > 2.5], levels = c("CI", "NH")))
    r <- r %>% filter(abs(z) <= 2.5)
  }
  r$Age_c <- r$Age_years - mean(r$Age_years, na.rm = TRUE)
  m <- suppressMessages(lmer(Exponent ~ Group * Condition * ROI + Age_c + (1 | Subject_ID), r,
            contrasts = list(Group = "contr.sum", Condition = "contr.sum", ROI = "contr.sum")))
  a <- anova(m)
  e <- as.data.frame(summary(contrast(suppressMessages(emmeans(m, ~ Group | ROI)), "pairwise"), adjust = "none"))
  e$holm <- p.adjust(e$p.value, "holm")
  t <- e[e$ROI == "Temporal", ]
  cat(sprintf("%-34s N=%d SD2.5 removed CI=%d NH=%d | Group p=%.3f | GxROI p=%.5f | Temporal CI-NH=%.3f p=%.5f Holm=%.4f\n",
              label, nrow(r), n_sd["CI"], n_sd["NH"], a["Group", "Pr(>F)"], a["Group:ROI", "Pr(>F)"],
              t$estimate, t$p.value, t$holm))
}
cat("\n=== 3. Main ROI model under each cleaning choice ===\n")
fit(TRUE,  TRUE,  FALSE, "robust z + SD2.5 (main)")
fit(TRUE,  FALSE, FALSE, "robust z only")
fit(FALSE, TRUE,  FALSE, "SD2.5 only")
fit(FALSE, FALSE, FALSE, "no outlier removal")
fit(TRUE,  TRUE,  TRUE,  "main, without interpolated channels")
sink()
