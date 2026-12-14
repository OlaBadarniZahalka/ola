# =========================================================================
#  aperiodic_midline_analysis.R
#  Aperiodic exponent at the four midline electrodes only (Fz, Cz, Pz, Oz),
#  electrode as a random effect, exact age at testing (years, decimals) as covariate.
#
#  Model:
#    Exponent ~ Group * Condition + Age_c
#               + (1|Subject_ID) + (1|Subject_ID:Condition)
#               + (1|Channel) + (1|Subject_ID:Channel)
#  Secondary: Group x Condition x Channel with Channel fixed (per-electrode contrasts).
#  Outliers: 2.5 SD within Group x Condition x Channel (only the value is removed).
#
#  Input : APERIODIC_ALL_DATA_CHANNEL file in DATA_DIR.   Use: RStudio -> Source
#  Output: midline_analysis_output[_with_CI_9].txt in DATA_DIR
# =========================================================================

suppressPackageStartupMessages({
  for (p in c("dplyr", "readr", "lme4", "lmerTest", "emmeans"))
    if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(dplyr); library(readr); library(lmerTest); library(emmeans)
})

# ---- settings -----------------------------------------------------------
DATA_DIR   <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_ADJeye_ICL"
CH_NAME    <- "APERIODIC_ALL_DATA_CHANNEL_2.csv"
EXCLUDE    <- c("CI_9")          # set to c() to keep CI_9
OUTLIER_SD <- 2.5
MIDLINE    <- c("Fz", "Cz", "Pz", "Oz")
AGE_COL    <- "Age_years"        # exact age at testing, in years with decimals
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) DATA_DIR <- args[1]

# Newest file in dir whose name starts with stem (e.g. "APERIODIC_ALL_DATA_ROI (1).csv")
find_file <- function(dir, stem) {
  f <- list.files(dir, pattern = paste0("^", stem, ".*\\.csv$"), full.names = TRUE)
  if (length(f) == 0) NA_character_ else f[which.max(file.mtime(f))]
}
ch_file <- file.path(DATA_DIR, CH_NAME)
if (!file.exists(ch_file)) { f2 <- find_file(DATA_DIR, "APERIODIC_ALL_DATA_CHANNEL"); if (!is.na(f2)) ch_file <- f2 }
if (!file.exists(ch_file)) {
  message(CH_NAME, " not found -> select the CHANNEL file")
  ch_file <- file.choose(); DATA_DIR <- dirname(ch_file)
}
OUT_TXT <- file.path(DATA_DIR, paste0("midline_analysis_output",
                     if (length(EXCLUDE) == 0) "_with_CI_9" else "", ".txt"))
sink(OUT_TXT, split = TRUE)
cat("Midline analysis |", format(Sys.time()), "| file:", basename(ch_file),
    "| excluded:", if (length(EXCLUDE)) paste(EXCLUDE, collapse = ", ") else "none",
    "| outliers >", OUTLIER_SD, "SD\n")

d <- read_csv(ch_file, show_col_types = FALSE) %>%
  filter(Channel %in% MIDLINE, !Subject_ID %in% EXCLUDE, !is.na(Exponent)) %>%
  mutate(Age = .data[[AGE_COL]])

n_before <- nrow(d)
d <- d %>% group_by(Group, Condition, Channel) %>%
  mutate(z = (Exponent - mean(Exponent)) / sd(Exponent)) %>% ungroup()
cat("\nOutliers removed:", sum(abs(d$z) > OUTLIER_SD), "of", n_before, "values\n")
print(d %>% filter(abs(z) > OUTLIER_SD) %>%
        select(Subject_ID, Condition, Channel, Exponent) %>% as.data.frame(), row.names = FALSE)
d <- d %>% filter(abs(z) <= OUTLIER_SD) %>% select(-z) %>%
  mutate(Group = factor(Group, levels = c("NH", "CI")),
         Condition = factor(Condition, levels = c("closed", "open")),
         Channel = factor(Channel, levels = MIDLINE),
         Age_c = Age - mean(Age))

cat("\nChildren per group x condition:\n")
print(with(distinct(d, Group, Condition, Subject_ID), table(Group, Condition)))
cat("\nAge at testing (years): mean", round(mean(distinct(d, Subject_ID, Age)$Age), 2),
    "| range", paste(round(range(d$Age), 2), collapse = "-"), "\n")
cat("\nDescriptives (mean exponent, SD):\n")
print(d %>% group_by(Group, Condition, Channel) %>%
        summarise(n = n(), mean = round(mean(Exponent), 3), sd = round(sd(Exponent), 3),
                  .groups = "drop") %>% as.data.frame(), row.names = FALSE)

options(contrasts = c("contr.sum", "contr.poly"))

# ---- 1. Main model: electrode random -------------------------------------
m1 <- lmer(Exponent ~ Group * Condition + Age_c +
             (1 | Subject_ID) + (1 | Subject_ID:Condition) +
             (1 | Channel) + (1 | Subject_ID:Channel),
           data = d, REML = TRUE)
cat("\n=== 1. Exponent ~ Group*Condition + Age + (1|child) + (1|child:cond) + (1|electrode) + (1|child:electrode) ===\n")
print(anova(m1, type = 3, ddf = "Satterthwaite"))
cat("\nRandom effects:\n"); print(VarCorr(m1))
cat("\nAge slope (per year):\n"); print(round(summary(m1)$coefficients["Age_c", ], 4))
cat("\nCI - NH overall:\n")
print(summary(pairs(emmeans(m1, ~ Group), reverse = TRUE), infer = TRUE))
cat("\nCI - NH per condition (Holm):\n")
print(summary(pairs(emmeans(m1, ~ Group | Condition), reverse = TRUE),
              infer = TRUE, adjust = "holm", by = NULL))

# ---- 2. Per electrode (Channel fixed) -------------------------------------
m2 <- lmer(Exponent ~ Group * Condition * Channel + Age_c +
             (1 | Subject_ID) + (1 | Subject_ID:Condition) + (1 | Subject_ID:Channel),
           data = d, REML = TRUE)
cat("\n=== 2. Exponent ~ Group*Condition*Electrode + Age + (1|child) + (1|child:cond) + (1|child:electrode) ===\n")
print(anova(m2, type = 3, ddf = "Satterthwaite"))
cat("\nCI - NH per electrode (Holm, 4 tests):\n")
print(summary(pairs(emmeans(m2, ~ Group | Channel), reverse = TRUE),
              infer = TRUE, adjust = "holm", by = NULL))
cat("\nCI - NH per electrode x condition (Holm, 8 tests):\n")
print(summary(pairs(emmeans(m2, ~ Group | Channel * Condition), reverse = TRUE),
              infer = TRUE, adjust = "holm", by = NULL))

sink()
cat("\nSaved:", OUT_TXT, "\n")
