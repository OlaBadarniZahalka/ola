# =============================================================================
#  LMM_models.R  -  only the linear mixed models of the paper, short version.
#  The full script with all checks is 01_main_analysis.R (same models, same data rules).
#
#  Data rules: CI_9 excluded; values beyond 2.5 SD of the mean within
#  Group x Condition x ROI (electrode level: x electrode) set to NA; age centred.
#  Tests: Type III F tests with Satterthwaite df (lmerTest); CI - NH contrasts
#  with emmeans, Holm within each family; FDR (BH) across the 9 periodic measures.
# =============================================================================
DATA_DIR <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_ADJeye_ICL"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) DATA_DIR <- args[1]

for (p in c("lme4", "lmerTest", "emmeans", "dplyr", "readr"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(lme4); library(lmerTest); library(emmeans)
                                 library(dplyr); library(readr) })
emm_options(lmerTest.limit = 20000, pbkrtest.limit = 20000)

find_file <- function(dir, stem) {
  f <- list.files(dir, pattern = paste0("^", stem, ".*\\.csv$"), full.names = TRUE)
  if (!length(f)) stop("no ", stem, "*.csv in ", dir)
  f[which.max(file.mtime(f))]
}
prep <- function(d) d %>% filter(Subject_ID != "CI_9") %>%
  mutate(Group = factor(Group, levels = c("NH", "CI")),
         Condition = factor(Condition, levels = c("closed", "open")),
         Subject_ID = factor(Subject_ID),
         Age_c = Age_years - mean(Age_years[!duplicated(Subject_ID)], na.rm = TRUE))
drop_sd25 <- function(x) { z <- (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE); x[abs(z) > 2.5] <- NA; x }

roi <- read_csv(find_file(DATA_DIR, "APERIODIC_ALL_DATA_ROI"), show_col_types = FALSE) %>% prep() %>%
  mutate(ROI = factor(ROI, levels = c("Frontal", "FrontoCentral", "Temporal", "CentroParietal", "Occipital")))
ch  <- read_csv(find_file(DATA_DIR, "APERIODIC_ALL_DATA_CHANNEL"), show_col_types = FALSE) %>%
  filter(!is.na(ROI), !is.na(Exponent)) %>% prep() %>%
  mutate(Channel = factor(Channel), ROI = factor(ROI, levels = levels(roi$ROI)))
DVS <- c("Exponent", "Offset", "Theta_PW", "Theta_CF", "Theta_BW", "Alpha_PW", "Alpha_CF",
         "Alpha_BW", "Beta_PW", "Beta_CF", "Beta_BW")
roi <- roi %>% group_by(Group, Condition, ROI) %>% mutate(across(all_of(DVS), drop_sd25)) %>% ungroup()
ch  <- ch %>% group_by(Group, Condition, Channel) %>% mutate(Exponent = drop_sd25(Exponent)) %>%
  ungroup() %>% filter(!is.na(Exponent))

OUT <- file.path(DATA_DIR, "LMM_models_output.txt")
sink(OUT, split = TRUE)
contrasts_ci_nh <- function(m) {
  cat("\nCI - NH overall:\n");        print(summary(pairs(emmeans(m, ~ Group), reverse = TRUE), infer = TRUE))
  cat("CI - NH per condition (Holm):\n")
  print(summary(pairs(emmeans(m, ~ Group | Condition), reverse = TRUE), by = NULL, adjust = "holm", infer = TRUE))
  cat("CI - NH per ROI (Holm):\n")
  print(summary(pairs(emmeans(m, ~ Group | ROI), reverse = TRUE), by = NULL, adjust = "holm", infer = TRUE))
}

# ---- 1. MAIN MODEL: exponent, ROI level ----
cat("==== 1. Exponent ~ Group * Condition * ROI + Age_c + (1 | child) ====\n")
m_exp <- lmer(Exponent ~ Group * Condition * ROI + Age_c + (1 | Subject_ID), data = roi)
print(anova(m_exp, type = 3, ddf = "Satterthwaite")); contrasts_ci_nh(m_exp)

# ---- 2. OFFSET (secondary) ----
cat("\n==== 2. Offset ~ Group * Condition * ROI + Age_c + (1 | child) ====\n")
m_off <- lmer(Offset ~ Group * Condition * ROI + Age_c + (1 | Subject_ID), data = filter(roi, !is.na(Offset)))
print(anova(m_off, type = 3, ddf = "Satterthwaite")); contrasts_ci_nh(m_off)

# ---- 3. ELECTRODE LEVEL (no averaging within ROI) ----
cat("\n==== 3. Exponent, electrode level ====\n")
m_el <- lmer(Exponent ~ Group * Condition * ROI + Age_c + (1 | Subject_ID) +
               (1 | Subject_ID:Condition) + (1 | Channel) + (1 | Subject_ID:Channel), data = ch)
print(anova(m_el, type = 3, ddf = "Satterthwaite")); contrasts_ci_nh(m_el)

# ---- 4. PERIODIC: 9 measures, same model, FDR across the 9 ----
cat("\n==== 4. Periodic measures ====\n")
per <- c(Theta_power = "Theta_PW", Theta_frequency = "Theta_CF", Theta_bandwidth = "Theta_BW",
         Alpha_power = "Alpha_PW", Alpha_frequency = "Alpha_CF", Alpha_bandwidth = "Alpha_BW",
         Beta_power  = "Beta_PW",  Beta_frequency  = "Beta_CF",  Beta_bandwidth  = "Beta_BW")
p_per <- c()
for (nm in names(per)) {
  m <- lmer(as.formula(paste(per[[nm]], "~ Group * Condition * ROI + Age_c + (1 | Subject_ID)")),
            data = filter(roi, !is.na(.data[[per[[nm]]]])))
  a <- anova(m, type = 3, ddf = "Satterthwaite"); p_per[nm] <- a["Group", "Pr(>F)"]
  cat("\n----", nm, "----\n"); print(a)
  print(summary(pairs(emmeans(m, ~ Group), reverse = TRUE), infer = TRUE))
}
print(data.frame(p = signif(p_per, 3), p_FDR = signif(p.adjust(p_per, "BH"), 3)))

# ---- 5. BEHAVIOUR (eyes closed): score z-scored within group ----
cat("\n==== 5. Exponent ~ Group * Score_z + ROI + Age_c + (1 | child), eyes closed ====\n")
for (score in c("SpeechInNoise_MELE", "DigitSpan")) {
  d <- roi %>% filter(Condition == "closed", !is.na(Exponent), !is.na(.data[[score]])) %>% group_by(Group) %>%
    mutate(Score_z = (.data[[score]] - mean(.data[[score]][!duplicated(Subject_ID)])) /
                      sd(.data[[score]][!duplicated(Subject_ID)])) %>% ungroup()
  m <- lmer(Exponent ~ Group * Score_z + ROI + Age_c + (1 | Subject_ID), data = d)
  cat("\n----", score, "----\n"); print(anova(m, type = 3, ddf = "Satterthwaite"))
  print(summary(emtrends(m, ~ Group, var = "Score_z"), infer = TRUE))
}
sink()
cat("\nSaved:", OUT, "\n")
