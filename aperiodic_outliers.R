# =============================================================================
#  aperiodic_outliers.R
#  Outlier sensitivity analysis for the aperiodic mixed models.
#
#  Input : LMM_results/ROI_means_per_subject.csv   (made by aperiodic_LMM.R)
#  Output: LMM_results/outliers/
#
#  Outliers are flagged per DV (Exponent, Offset) within each
#  Group x Condition x ROI cell, with two rules:
#     SD2    : |value - mean|   > 2   * SD
#     MAD2.5 : |value - median| > 2.5 * MAD   (Leys et al., 2013)
#  The same model as the main analysis is re-run without the flagged values:
#     DV ~ Group * Condition * ROI + (1 | Subject_ID)
#  and the results are compared with the full data.
#
#  Run in RStudio: open this file -> "Source"
# =============================================================================

pkgs <- c("lme4", "lmerTest", "emmeans", "dplyr", "tidyr", "readr")
new  <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(new)) install.packages(new, repos = "https://cloud.r-project.org")
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(emmeans)
  library(dplyr); library(tidyr); library(readr)
})

# ---- PATHS ------------------------------------------------------------------
BASE_DIR <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) BASE_DIR <- args[1]

# Children to exclude completely (same as in aperiodic_LMM.R), e.g. c("CI_9")
EXCLUDE_SUBJECTS <- c()

# TRUE = keep only children who have BOTH eyes-closed and eyes-open data
COMPLETE_CASES_ONLY <- FALSE

IN_FILE <- file.path(BASE_DIR, "LMM_results", "ROI_means_per_subject.csv")
OUT_DIR <- file.path(BASE_DIR, "LMM_results", "outliers")
if (length(EXCLUDE_SUBJECTS) > 0)
  OUT_DIR <- paste0(OUT_DIR, "_without_", paste(EXCLUDE_SUBJECTS, collapse = "_"))
if (COMPLETE_CASES_ONLY) OUT_DIR <- paste0(OUT_DIR, "_bothConditions")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- SETTINGS ---------------------------------------------------------------
SD_CUT  <- 2      # your rule (1.5 is NOT recommended: removes ~13% of normal data)
MAD_CUT <- 2.5    # Leys et al. 2013 recommendation, for comparison

# ---- LOAD -------------------------------------------------------------------
d <- read_csv(IN_FILE, show_col_types = FALSE) %>%
  mutate(Group     = factor(Group, levels = c("NH", "CI")),
         Condition = factor(Condition, levels = c("closed", "open")),
         ROI       = factor(ROI, levels = c("Frontal", "FrontoCentral", "Temporal",
                                            "CentroParietal", "Occipital")),
         Subject_ID = factor(Subject_ID)) %>%
  filter(!(as.character(Subject_ID) %in% EXCLUDE_SUBJECTS)) %>%
  droplevels()
if (length(EXCLUDE_SUBJECTS) > 0)
  cat("Excluding children:", paste(EXCLUDE_SUBJECTS, collapse = ", "), "\n")
if (COMPLETE_CASES_ONLY) {
  both <- d %>% distinct(Subject_ID, Condition) %>% count(Subject_ID) %>%
    filter(n == 2) %>% pull(Subject_ID)
  d <- d %>% filter(Subject_ID %in% both) %>% droplevels()
  cat("Complete cases only: children with both conditions kept\n")
}

options(contrasts = c("contr.sum", "contr.poly"))
emm_options(lmer.df = "satterthwaite", lmerTest.limit = 1e5)

# ---- FLAG OUTLIERS ----------------------------------------------------------
flag_outliers <- function(dv) {
  d %>%
    group_by(Group, Condition, ROI) %>%
    mutate(value   = .data[[dv]],
           cell_mean = mean(value), cell_sd = sd(value),
           cell_med  = median(value), cell_mad = mad(value),   # mad() is scaled (x1.4826)
           z_sd  = (value - cell_mean) / cell_sd,
           z_mad = (value - cell_med)  / cell_mad,
           out_SD2    = abs(z_sd)  > SD_CUT,
           out_MAD2.5 = abs(z_mad) > MAD_CUT) %>%
    ungroup() %>%
    mutate(DV = dv)
}

flags <- bind_rows(flag_outliers("Exponent"), flag_outliers("Offset"))

out_list <- flags %>%
  filter(out_SD2 | out_MAD2.5) %>%
  select(DV, Group, Subject_ID, Condition, ROI, value,
         cell_mean, cell_sd, z_sd, z_mad, out_SD2, out_MAD2.5) %>%
  arrange(DV, Group, Subject_ID, Condition, ROI)
write_csv(out_list, file.path(OUT_DIR, "outlier_values.csv"))

# Children that are flagged repeatedly (possible data-quality problem)
per_child <- out_list %>%
  group_by(DV, Group, Subject_ID) %>%
  summarise(n_flag_SD2 = sum(out_SD2), n_flag_MAD2.5 = sum(out_MAD2.5),
            .groups = "drop") %>%
  arrange(desc(n_flag_SD2))
write_csv(per_child, file.path(OUT_DIR, "outliers_per_child.csv"))

# ---- RE-RUN MODELS ----------------------------------------------------------
fit_one <- function(dv, rule) {
  dd <- flags %>% filter(DV == dv)
  n_total <- nrow(dd)
  if (rule == "SD2")    dd <- dd %>% filter(!out_SD2)
  if (rule == "MAD2.5") dd <- dd %>% filter(!out_MAD2.5)
  m <- lmer(value ~ Group * Condition * ROI + (1 | Subject_ID), data = dd)
  a <- as.data.frame(anova(m, type = 3, ddf = "Satterthwaite"))
  g <- summary(pairs(emmeans(m, ~ Group), reverse = TRUE))
  cg <- summary(pairs(emmeans(m, ~ Condition | Group), reverse = TRUE),
                by = NULL, adjust = "holm")
  list(
    anova = data.frame(DV = dv, Data = rule, Effect = rownames(a),
                       F = round(a$`F value`, 2), p = signif(a$`Pr(>F)`, 3)),
    extra = data.frame(DV = dv, Data = rule,
                       n_removed = n_total - nrow(dd),
                       pct_removed = round(100 * (n_total - nrow(dd)) / n_total, 1),
                       CI_minus_NH = round(g$estimate, 3), p_CI_NH = signif(g$p.value, 3),
                       OpenClosed_NH = round(cg$estimate[cg$Group == "NH"], 3),
                       p_OC_NH = signif(cg$p.value[cg$Group == "NH"], 3),
                       OpenClosed_CI = round(cg$estimate[cg$Group == "CI"], 3),
                       p_OC_CI = signif(cg$p.value[cg$Group == "CI"], 3))
  )
}

res <- list()
for (dv in c("Exponent", "Offset"))
  for (rule in c("All data", "SD2", "MAD2.5"))
    res[[paste(dv, rule)]] <- fit_one(dv, rule)

anova_all <- bind_rows(lapply(res, `[[`, "anova"))
extra_all <- bind_rows(lapply(res, `[[`, "extra"))

# Side-by-side p-values: one row per DV x effect, one column per data set
p_wide <- anova_all %>%
  select(DV, Effect, Data, p) %>%
  pivot_wider(names_from = Data, values_from = p, names_prefix = "p_")

write_csv(anova_all, file.path(OUT_DIR, "ANOVA_by_outlier_rule.csv"))
write_csv(p_wide,    file.path(OUT_DIR, "ANOVA_p_comparison.csv"))
write_csv(extra_all, file.path(OUT_DIR, "contrasts_by_outlier_rule.csv"))

# ---- REPORT -----------------------------------------------------------------
sink(file.path(OUT_DIR, "outlier_report.txt"), split = TRUE)
cat("OUTLIER SENSITIVITY  -", format(Sys.time()), "\n")
cat(sprintf("Rules: SD2 = |x - mean| > %.1f SD ; MAD2.5 = |x - median| > %.1f MAD\n",
            SD_CUT, MAD_CUT))
cat("Excluded children:", if (length(EXCLUDE_SUBJECTS)) paste(EXCLUDE_SUBJECTS, collapse = ", ") else "none", "\n")
cat("Flagged within each Group x Condition x ROI cell, separately per DV.\n\n")

cat("Values removed:\n")
print(as.data.frame(extra_all[, c("DV", "Data", "n_removed", "pct_removed")]))

cat("\nChildren flagged most often (top 10 per DV, SD2 rule):\n")
print(as.data.frame(per_child %>% group_by(DV) %>% slice_head(n = 10)))

cat("\nType III ANOVA p-values: all data vs without outliers\n")
print(as.data.frame(p_wide), row.names = FALSE)

cat("\nKey contrasts (CI - NH overall; open - closed per group, Holm):\n")
print(as.data.frame(extra_all[, c("DV", "Data", "CI_minus_NH", "p_CI_NH",
                                  "OpenClosed_NH", "p_OC_NH",
                                  "OpenClosed_CI", "p_OC_CI")]), row.names = FALSE)
sink()

cat("\n[DONE] Results saved in:", OUT_DIR, "\n")
