# =============================================================================
#  aperiodic_questionnaires.R
#  CI children only: does the aperiodic exponent relate to SSQ (parent-reported
#  hearing in daily life) and SIFTER (teacher-reported classroom functioning)?
#
#  Inputs (in BASE_DIR):
#    LMM_results/ROI_means_per_subject.csv   (made by aperiodic_LMM.R)
#    out_come_mesures_apperiodec.xlsx        (columns SSQ1..SSQ12, SIFachev,
#                                             SIFattention, SIFcommu,
#                                             SIFpartcipent, SIFbehavoural)
#    ages_per_subject.csv                    (optional; adds age as covariate)
#  Output: BASE_DIR/questionnaire_results/
#
#  Scores (higher = better in both questionnaires):
#    SSQ_mean     = mean of the SSQ items (needs >= 10 of 12 items answered)
#    SIFTER_total = sum of the 5 SIFTER subscales (needs all 5)
#    + the 5 SIFTER subscales separately (exploratory)
#
#  Models (CI only, random intercept per child, score z-scored):
#    Eyes closed     : Exponent ~ Score_z + ROI (+ Age) + (1 | Subject)
#    Both conditions : Exponent ~ Score_z * Condition + ROI (+ Age) + (1 | Subject)
#  FDR: across the 2 main scores (SSQ_mean, SIFTER_total), and separately
#  across the 5 SIFTER subscales.
#  Each analysis is run for all CI children and without CI_9.
#  Re-run whenever more questionnaire data is added.
# =============================================================================

pkgs <- c("lme4", "lmerTest", "emmeans", "dplyr", "tidyr", "ggplot2", "readr", "readxl")
new  <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(new)) install.packages(new, repos = "https://cloud.r-project.org")
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(emmeans)
  library(dplyr); library(tidyr); library(ggplot2); library(readr); library(readxl)
})

# ---- PATHS ------------------------------------------------------------------
BASE_DIR <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) BASE_DIR <- args[1]

ROI_FILE <- file.path(BASE_DIR, "LMM_results", "ROI_means_per_subject.csv")
BEH_FILE <- file.path(BASE_DIR, "out_come_mesures_apperiodec.xlsx")
AGE_FILE <- file.path(BASE_DIR, "ages_per_subject.csv")
OUT_DIR  <- file.path(BASE_DIR, "questionnaire_results")
dir.create(OUT_DIR, showWarnings = FALSE)

MIN_SSQ_ITEMS <- 10
SIF_COLS <- c(SIFTER_Academics = "SIFachev", SIFTER_Attention = "SIFattention",
              SIFTER_Communication = "SIFcommu", SIFTER_Participation = "SIFpartcipent",
              SIFTER_Behaviour = "SIFbehavoural")
MAIN <- c("SSQ_mean", "SIFTER_total")

# ---- LOAD -------------------------------------------------------------------
beh <- read_excel(BEH_FILE)
names(beh) <- trimws(names(beh))
grp_col  <- names(beh)[3]
ssq_cols <- paste0("SSQ", 1:12)

beh <- beh %>%
  mutate(Group = trimws(.data[[grp_col]]),
         Subject_ID = paste(Group, num, sep = "_")) %>%
  filter(Group == "CI") %>%
  mutate(across(all_of(c(ssq_cols, unname(SIF_COLS))), as.numeric))
n_ssq <- rowSums(!is.na(beh[ssq_cols]))
beh$SSQ_mean <- ifelse(n_ssq >= MIN_SSQ_ITEMS, rowMeans(beh[ssq_cols], na.rm = TRUE), NA)
for (nm in names(SIF_COLS)) beh[[nm]] <- beh[[SIF_COLS[nm]]]
beh$SIFTER_total <- rowSums(beh[names(SIF_COLS)])          # NA unless all 5 present
beh <- beh %>% select(Subject_ID, all_of(MAIN), all_of(names(SIF_COLS)))

roi <- read_csv(ROI_FILE, show_col_types = FALSE) %>%
  filter(Group == "CI") %>%
  select(Subject_ID, Condition, ROI, Exponent)

dat_all <- roi %>% inner_join(beh, by = "Subject_ID")
HAS_AGE <- file.exists(AGE_FILE)
if (HAS_AGE)
  dat_all <- dat_all %>%
    left_join(read_csv(AGE_FILE, show_col_types = FALSE) %>% select(Subject_ID, Age_years),
              by = "Subject_ID")
dat_all <- dat_all %>%
  mutate(Condition = factor(Condition, levels = c("closed", "open")),
         ROI = factor(ROI), Subject_ID = factor(Subject_ID))

options(contrasts = c("contr.sum", "contr.poly"))
emm_options(lmer.df = "satterthwaite", lmerTest.limit = 1e5)

# ---- ONE SCORE --------------------------------------------------------------
fit_score <- function(dat, sc, use_age) {
  d <- dat %>% filter(!is.na(.data[[sc]]))
  if (use_age) d <- d %>% filter(!is.na(Age_years))
  ch <- d %>% distinct(Subject_ID, .keep_all = TRUE)
  mu <- mean(ch[[sc]]); s <- sd(ch[[sc]])                # z-score at child level
  d <- d %>% mutate(Score_z = (.data[[sc]] - mu) / s)
  if (use_age) d <- d %>% mutate(Age_c = Age_years - mean(ch$Age_years))
  cv <- if (use_age) " + Age_c" else ""

  dc <- d %>% filter(Condition == "closed")
  mc <- lmer(as.formula(paste0("Exponent ~ Score_z + ROI", cv, " + (1 | Subject_ID)")), data = dc)
  cc <- summary(mc)$coefficients["Score_z", ]

  mb <- lmer(as.formula(paste0("Exponent ~ Score_z * Condition + ROI", cv, " + (1 | Subject_ID)")), data = d)
  ab <- anova(mb, type = 3, ddf = "Satterthwaite")
  tb <- summary(emtrends(mb, ~ 1, var = "Score_z"), infer = TRUE)

  # child-level Spearman (eyes closed, mean over ROIs) for a simple description
  cl <- dc %>% group_by(Subject_ID) %>%
    summarise(Exponent = mean(Exponent), Score = first(.data[[sc]]), .groups = "drop")
  rho <- suppressWarnings(cor.test(cl$Exponent, cl$Score, method = "spearman", exact = FALSE))

  data.frame(Score = sc,
             n_closed = n_distinct(dc$Subject_ID), n_total = n_distinct(d$Subject_ID),
             Closed_slope = round(cc["Estimate"], 3), Closed_p = signif(cc["Pr(>|t|)"], 3),
             Both_slope = round(tb$Score_z.trend, 3), Both_p = signif(tb$p.value, 3),
             ScoreXCondition_p = signif(ab["Score_z:Condition", "Pr(>F)"], 3),
             Spearman_rho_closed = round(unname(rho$estimate), 2),
             Spearman_p_closed = signif(rho$p.value, 3), row.names = NULL)
}

run_set <- function(dat, label, use_age) {
  lab <- paste0(label, if (use_age) " + age" else " (no age)")
  res <- bind_rows(lapply(c(MAIN, names(SIF_COLS)), function(sc) fit_score(dat, sc, use_age)))
  res$Closed_p_FDR <- NA; res$Both_p_FDR <- NA
  im <- res$Score %in% MAIN; is <- res$Score %in% names(SIF_COLS)
  res$Closed_p_FDR[im] <- signif(p.adjust(res$Closed_p[im], "BH"), 3)
  res$Both_p_FDR[im]   <- signif(p.adjust(res$Both_p[im], "BH"), 3)
  res$Closed_p_FDR[is] <- signif(p.adjust(res$Closed_p[is], "BH"), 3)
  res$Both_p_FDR[is]   <- signif(p.adjust(res$Both_p[is], "BH"), 3)
  cat("\n=====", lab, "=====\n")
  cat("Slope = change in exponent per 1 SD higher (better) score\n")
  print(res, row.names = FALSE)
  write_csv(res %>% mutate(Data = lab), file.path(OUT_DIR, paste0("results_", gsub("[^A-Za-z0-9]", "", lab), ".csv")))
  invisible(res)
}

# ---- RUN --------------------------------------------------------------------
sink(file.path(OUT_DIR, "questionnaire_report.txt"), split = TRUE)
cat("EXPONENT ~ SSQ / SIFTER (CI only) -", format(Sys.time()), "\n")
cat("CI children with SSQ_mean:", sum(!is.na(beh$SSQ_mean)),
    "  with SIFTER_total:", sum(!is.na(beh$SIFTER_total)), "\n")
cat("FDR: across SSQ_mean + SIFTER_total, and separately across the 5 SIFTER subscales\n")

sets <- list("All CI" = dat_all,
             "CI without CI_9" = dat_all %>% filter(Subject_ID != "CI_9") %>% droplevels())
for (nm in names(sets)) {
  run_set(sets[[nm]], nm, FALSE)
  if (HAS_AGE) run_set(sets[[nm]], nm, TRUE)
}

# scatter plots, eyes closed, child-level mean exponent
pl <- dat_all %>% filter(Condition == "closed") %>%
  group_by(Subject_ID) %>%
  summarise(Exponent = mean(Exponent), across(all_of(MAIN), first), .groups = "drop") %>%
  pivot_longer(all_of(MAIN), names_to = "Score", values_to = "Value") %>%
  filter(!is.na(Value))
p <- ggplot(pl, aes(Value, Exponent)) +
  geom_point(colour = "#c05621", size = 2) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "#c05621") +
  geom_text(data = pl %>% filter(Subject_ID == "CI_9"), aes(label = Subject_ID),
            vjust = -0.8, size = 3) +
  facet_wrap(~ Score, scales = "free_x") +
  labs(x = "Score (higher = better)", y = "Aperiodic exponent, eyes closed (mean of ROIs)",
       title = "CI children: exponent vs SSQ and SIFTER") +
  theme_bw(base_size = 12)
ggsave(file.path(OUT_DIR, "scatter_SSQ_SIFTER_closed.png"), p, width = 9, height = 4.5, dpi = 200)
sink()
cat("\n[DONE] Results saved in:", OUT_DIR, "\n")
