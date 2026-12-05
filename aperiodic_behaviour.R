# =============================================================================
#  aperiodic_behaviour.R
#  Does the aperiodic exponent relate to speech-in-noise and working memory,
#  and is that relation different in CI vs NH children?
#
#  Inputs (in BASE_DIR):
#    LMM_results/ROI_means_per_subject.csv     (made by aperiodic_LMM.R)
#    out_come_mesures_apperiodec.xlsx          (behaviour; column "num" = EEG subject number)
#  Output: BASE_DIR/behaviour_results/
#
#  Model per outcome (ROI-level data, random intercept per child):
#    Exponent ~ Group * Outcome_z * Condition + ROI + (1 | Subject)
#  Outcome_z = outcome z-scored WITHIN each group, so the slopes compare how
#  the exponent relates to the outcome inside each group (not the group gap
#  in the outcome itself).
#  Outcomes: Speech in noise (MELE SNR -5), Working memory (Digit span total).
#  FDR (Benjamini-Hochberg) across the 2 outcomes.
#  Every analysis is run three times: all children, without CI_9, and
#  without CI_9 + only children with both conditions.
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
OUT_DIR  <- file.path(BASE_DIR, "behaviour_results")
dir.create(OUT_DIR, showWarnings = FALSE)

OUTCOMES <- c(SpeechInNoise = "MELE SNR -5", WorkingMemory = "Digit span")

# ---- LOAD + MERGE -----------------------------------------------------------
roi <- read_csv(ROI_FILE, show_col_types = FALSE)

beh <- read_excel(BEH_FILE)
names(beh) <- trimws(names(beh))
grp_col <- names(beh)[3]                         # the CI / NH column
beh <- beh %>%
  transmute(Group      = trimws(.data[[grp_col]]),
            Subject_ID = paste(Group, num, sep = "_"),
            SpeechInNoise = as.numeric(.data[[OUTCOMES["SpeechInNoise"]]]),
            WorkingMemory = as.numeric(.data[[OUTCOMES["WorkingMemory"]]]))

dat_all <- roi %>%
  select(Subject_ID, Condition, ROI, Exponent) %>%
  inner_join(beh, by = "Subject_ID") %>%
  mutate(Group     = factor(Group, levels = c("NH", "CI")),
         Condition = factor(Condition, levels = c("closed", "open")),
         ROI       = factor(ROI),
         Subject_ID = factor(Subject_ID))

options(contrasts = c("contr.sum", "contr.poly"))
emm_options(lmer.df = "satterthwaite", lmerTest.limit = 1e5)

sink(file.path(OUT_DIR, "behaviour_report.txt"), split = TRUE)
cat("EXPONENT ~ BEHAVIOUR  -", format(Sys.time()), "\n")
cat("Children merged: CI =", n_distinct(dat_all$Subject_ID[dat_all$Group == "CI"]),
    " NH =", n_distinct(dat_all$Subject_ID[dat_all$Group == "NH"]), "\n")

run_set <- function(dat, label) {
  cat("\n\n#################################################################\n")
  cat("  DATA:", label, "\n")
  cat("#################################################################\n")
  pvals <- c(); slopes_all <- list()

  for (oc in names(OUTCOMES)) {
    d <- dat %>% filter(!is.na(.data[[oc]])) %>%
      group_by(Group) %>%
      mutate(Outcome_z = (.data[[oc]] - mean(.data[[oc]])) / sd(.data[[oc]])) %>%
      ungroup()

    m <- lmer(Exponent ~ Group * Outcome_z * Condition + ROI + (1 | Subject_ID), data = d)
    a <- anova(m, type = 3, ddf = "Satterthwaite")
    cat("\n=====", oc, "(", OUTCOMES[oc], ") =====\n")
    cat("Model: Exponent ~ Group * Outcome_z * Condition + ROI + (1 | Subject)\n")
    print(a)
    pvals[oc] <- a["Group:Outcome_z", "Pr(>F)"]

    # slope of exponent per 1 SD of the outcome, per group x condition
    sl <- summary(emtrends(m, ~ Group | Condition, var = "Outcome_z"), infer = TRUE)
    cat("\nSlopes (exponent change per 1 SD of", oc, "):\n"); print(sl)
    # same, averaged over condition
    sl2 <- summary(emtrends(m, ~ Group, var = "Outcome_z"), infer = TRUE)
    cat("\nSlopes averaged over condition:\n"); print(sl2)
    slopes_all[[oc]] <- as.data.frame(sl) %>% mutate(Outcome = oc)

    # scatter plot: child-level mean exponent (over ROIs) vs outcome
    pd <- d %>% group_by(Group, Subject_ID, Condition) %>%
      summarise(Exponent = mean(Exponent), Score = first(.data[[oc]]), .groups = "drop")
    p <- ggplot(pd, aes(Score, Exponent, colour = Group)) +
      geom_point(size = 2, alpha = 0.8) +
      geom_smooth(method = "lm", se = TRUE, formula = y ~ x) +
      facet_wrap(~ Condition, labeller = labeller(Condition = c(closed = "Eyes closed", open = "Eyes open"))) +
      scale_colour_manual(values = c(NH = "#2b6cb0", CI = "#c05621")) +
      labs(x = OUTCOMES[oc], y = "Aperiodic exponent (mean of ROIs)", colour = NULL,
           title = paste("Exponent vs", OUTCOMES[oc], "-", label)) +
      theme_bw(base_size = 12) + theme(legend.position = "top")
    ggsave(file.path(OUT_DIR, paste0("scatter_", oc, "_", gsub("[^A-Za-z0-9]", "", label), ".png")),
           p, width = 9, height = 4.8, dpi = 200)
  }

  fdr <- p.adjust(pvals, method = "BH")
  cat("\n--- Group x Outcome interaction, FDR across the 2 outcomes ---\n")
  print(data.frame(Outcome = names(pvals), p = signif(pvals, 3), p_FDR = signif(fdr, 3)), row.names = FALSE)
  write_csv(bind_rows(slopes_all), file.path(OUT_DIR, paste0("slopes_", gsub("[^A-Za-z0-9]", "", label), ".csv")))
}

run_set(dat_all, "All children")
run_set(dat_all %>% filter(Subject_ID != "CI_9") %>% droplevels(), "Without CI_9")

# Without CI_9 AND only children who have both eyes-closed and eyes-open data
both <- dat_all %>% distinct(Subject_ID, Condition) %>% count(Subject_ID) %>%
  filter(n == 2) %>% pull(Subject_ID)
run_set(dat_all %>% filter(Subject_ID != "CI_9", Subject_ID %in% both) %>% droplevels(),
        "Without CI_9 both conditions")

sink()
cat("\n[DONE] Results saved in:", OUT_DIR, "\n")
