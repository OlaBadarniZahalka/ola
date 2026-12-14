# =============================================================================
#  aperiodic_outlier_check.R  -  outlier sensitivity for aperiodic_main_analysis.R
#
#  Input : APERIODIC_ALL_DATA_ROI.csv  (made by build_analysis_files.py)
#  Output: outlier_check_output[_without_X].txt  in the same folder
#
#  Same model as the main analysis, for every measure:
#     DV ~ Group * Condition * ROI + Age_c + (1 | Subject_ID)
#  Outliers are flagged within each Group x Condition x ROI cell:
#     SD2    : |x - mean|   > 2   SD
#     MAD2.5 : |x - median| > 2.5 MAD   (Leys et al., 2013)
#  Only the flagged value (one child x condition x ROI) is removed, not the child.
#  The model is re-run and compared with the full data.
#
#  Run in RStudio: open this file -> "Source"
# =============================================================================

DATA_DIR <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_ADJeye_ICL"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) DATA_DIR <- args[1]
EXCLUDE <- c("CI_9")          # same as in aperiodic_main_analysis.R
SD_CUT  <- 2
MAD_CUT <- 2.5

pkgs <- c("lme4", "lmerTest", "emmeans", "dplyr", "readr")
new  <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(new)) install.packages(new)
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(emmeans); library(dplyr); library(readr)
})
options(contrasts = c("contr.sum", "contr.poly"))
emm_options(lmer.df = "satterthwaite", lmerTest.limit = 1e5)

roi_file <- file.path(DATA_DIR, "APERIODIC_ALL_DATA_ROI.csv")
if (!file.exists(roi_file)) { roi_file <- file.choose(); DATA_DIR <- dirname(roi_file) }
OUT_TXT <- file.path(DATA_DIR, paste0("outlier_check_output",
                     if (length(EXCLUDE)) paste0("_without_", paste(EXCLUDE, collapse = "_")) else "",
                     ".txt"))
sink(OUT_TXT, split = TRUE); on.exit(sink(), add = TRUE)

roi <- read_csv(roi_file, show_col_types = FALSE) %>%
  filter(!Subject_ID %in% EXCLUDE) %>%
  mutate(Group      = factor(Group, levels = c("NH", "CI")),
         Condition  = factor(Condition, levels = c("closed", "open")),
         ROI        = factor(ROI, levels = c("Frontal", "FrontoCentral", "Temporal",
                                             "CentroParietal", "Occipital")),
         Subject_ID = factor(Subject_ID),
         Age_c      = Age_years - mean(Age_years[!duplicated(Subject_ID)], na.rm = TRUE))

cat("Children: CI =", n_distinct(roi$Subject_ID[roi$Group == "CI"]),
    " NH =", n_distinct(roi$Subject_ID[roi$Group == "NH"]),
    "  Excluded:", paste(EXCLUDE, collapse = ", "), "\n")
cat(sprintf("Rules: SD2 = |x - mean| > %.1f SD ; MAD2.5 = |x - median| > %.1f MAD,",
            SD_CUT, MAD_CUT), "within Group x Condition x ROI\n")
cat("Model: DV ~ Group * Condition * ROI + Age_c + (1 | Subject_ID)\n")

DVS <- c(Exponent = "Exponent", Offset = "Offset",
         Alpha_power = "Alpha_PW", Alpha_frequency = "Alpha_CF", Alpha_bandwidth = "Alpha_BW",
         Beta_power  = "Beta_PW",  Beta_frequency  = "Beta_CF",  Beta_bandwidth  = "Beta_BW")

fit <- function(d, v) {
  m <- lmer(as.formula(paste(v, "~ Group * Condition * ROI + Age_c + (1 | Subject_ID)")), data = d)
  a <- anova(m, type = 3, ddf = "Satterthwaite")
  g <- summary(pairs(emmeans(m, ~ Group), reverse = TRUE))
  r <- summary(pairs(emmeans(m, ~ Group | ROI), reverse = TRUE), by = NULL, adjust = "holm")
  data.frame(n_values = nrow(d), CI_minus_NH = g$estimate, p_Group = g$p.value,
             p_GroupxROI = a["Group:ROI", "Pr(>F)"], p_GroupxCond = a["Group:Condition", "Pr(>F)"],
             p_Age = a["Age_c", "Pr(>F)"],
             Temporal_diff = r$estimate[r$ROI == "Temporal"],
             Temporal_holm = r$p.value[r$ROI == "Temporal"])
}

summ <- list()
for (nm in names(DVS)) {
  v <- DVS[[nm]]
  d <- roi %>% filter(!is.na(.data[[v]])) %>%
    group_by(Group, Condition, ROI) %>%
    mutate(z_sd  = (.data[[v]] - mean(.data[[v]])) / sd(.data[[v]]),
           z_mad = (.data[[v]] - median(.data[[v]])) / mad(.data[[v]])) %>% ungroup()
  res <- bind_rows(
    cbind(Rule = "All data", fit(d, v)),
    cbind(Rule = "No SD2",    fit(filter(d, abs(z_sd)  <= SD_CUT), v)),
    cbind(Rule = "No MAD2.5", fit(filter(d, abs(z_mad) <= MAD_CUT | is.na(z_mad)), v)))
  cat("\n================", nm, "================\n")
  fl <- d %>% filter(abs(z_sd) > SD_CUT | abs(z_mad) > MAD_CUT) %>%
    transmute(Subject_ID, Condition, ROI, value = round(.data[[v]], 2),
              z_sd = round(z_sd, 2), z_mad = round(z_mad, 2)) %>% arrange(Subject_ID)
  cat("Flagged values:", nrow(fl), "\n"); print(as.data.frame(fl), row.names = FALSE)
  res[, -(1:2)] <- signif(res[, -(1:2)], 3)
  print(res, row.names = FALSE)
  summ[[nm]] <- cbind(Measure = nm, res)
}

cat("\n================ SUMMARY: Group effect (CI - NH) ================\n")
s <- bind_rows(summ)
print(s[, c("Measure", "Rule", "n_values", "CI_minus_NH", "p_Group", "p_GroupxROI")], row.names = FALSE)
cat("\nPeriodic Group p, FDR across the 6 periodic measures, per rule:\n")
per <- s %>% filter(!Measure %in% c("Exponent", "Offset")) %>% group_by(Rule) %>%
  mutate(FDR = signif(p.adjust(p_Group, "fdr"), 3)) %>% ungroup()
print(as.data.frame(per[, c("Measure", "Rule", "p_Group", "FDR")]), row.names = FALSE)
cat("\nOutput saved to:", OUT_TXT, "\n")
