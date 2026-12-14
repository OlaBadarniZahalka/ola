# =========================================================================
#  aperiodic_behaviour_analysis.R
#  Associations between the aperiodic exponent and behavioural measures,
#  at two levels:
#    A. ROI level      : mean exponent per child (all ROIs / temporal),
#                        partial correlation controlling for age, per group
#    B. Electrode level: Exponent ~ score + age (+ ROI) + (1|child) + (1|electrode)
#                        per group, plus Group x score interaction
#  Both: eyes closed and eyes open; outliers 2.5 SD (as in the main script);
#  FDR (BH) across all tests of each level.
#
#  Input : APERIODIC_ALL_DATA_ROI.csv and APERIODIC_ALL_DATA_CHANNEL.csv in DATA_DIR
#  Use   : open in RStudio and press "Source"
#  Output: behaviour_analysis_output[_with_CI_9].txt in DATA_DIR
# =========================================================================

suppressPackageStartupMessages({
  for (p in c("dplyr", "readr", "lme4", "lmerTest"))
    if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(dplyr); library(readr); library(lmerTest)
})

# ---- settings -----------------------------------------------------------
DATA_DIR     <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_ADJeye_ICL"
EXCLUDE      <- c("CI_9")      # set to c() to keep CI_9
OUTLIER_SD   <- 2.5            # a priori, as in Dakwar-Kawar et al. (2024)
ROI_NAME     <- "APERIODIC_ALL_DATA_ROI_1.csv"       # file names inside DATA_DIR
CH_NAME      <- "APERIODIC_ALL_DATA_CHANNEL_2.csv"
MEASURES <- c("SpeechInNoise_MELE", "DigitSpan", "DigitForward", "DigitBackward",
              "Vocabulary", "BlockDesign", "EstimatedIQ", "SSQ_total", "SIFTER_total")

# Finds the newest file whose name starts with the given name, so that
# browser copies such as "APERIODIC_ALL_DATA_ROI (2).csv" are found as well.
find_file <- function(dir, stem) {
  f <- list.files(dir, pattern = paste0("^", stem, ".*\\.csv$"), full.names = TRUE)
  if (length(f) == 0) return(NA_character_)
  f[which.max(file.mtime(f))]
}
roi_file <- file.path(DATA_DIR, ROI_NAME)
if (!file.exists(roi_file)) roi_file <- find_file(DATA_DIR, "APERIODIC_ALL_DATA_ROI")
if (is.na(roi_file)) {
  message("APERIODIC_ALL_DATA_ROI.csv not found -> select the ROI file (not the CHANNEL file)")
  roi_file <- file.choose(); DATA_DIR <- dirname(roi_file)
}
ch_file <- file.path(DATA_DIR, CH_NAME)
if (!file.exists(ch_file)) ch_file <- find_file(DATA_DIR, "APERIODIC_ALL_DATA_CHANNEL")
if (is.na(ch_file)) ch_file <- file.path(DATA_DIR, CH_NAME)

# Guard against picking the wrong file
hdr <- names(read_csv(roi_file, n_max = 0, show_col_types = FALSE))
if ("Channel" %in% hdr || !"n_channels" %in% hdr)
  stop("The ROI file you selected is not the ROI file (it has a 'Channel' column):\n  ", roi_file,
       "\nSelect APERIODIC_ALL_DATA_ROI.csv instead.")
message("ROI file    : ", roi_file)
message("Channel file: ", ch_file)
OUT_TXT <- file.path(DATA_DIR, paste0("behaviour_analysis_output",
                     if (length(EXCLUDE) == 0) "_with_CI_9" else "", ".txt"))
sink(OUT_TXT, split = TRUE)
cat("Behaviour analysis |", format(Sys.time()), "| excluded:",
    if (length(EXCLUDE)) paste(EXCLUDE, collapse = ", ") else "none",
    "| outliers >", OUTLIER_SD, "SD\n")
cat("ROI file:", basename(roi_file), "| channel file:", basename(ch_file), "\n")

drop_outliers <- function(d, ...) d %>% group_by(...) %>%
  mutate(z = (Exponent - mean(Exponent, na.rm = TRUE)) / sd(Exponent, na.rm = TRUE)) %>%
  ungroup() %>% filter(!is.na(Exponent), abs(z) <= OUTLIER_SD) %>% select(-z)

clean_score <- function(d, s) {
  d <- d %>% filter(!is.na(.data[[s]]))
  if (s == "SSQ_total") d <- d %>% filter(SSQ_total > 0)   # 0 = not filled in
  d
}

# ---- A. ROI level -------------------------------------------------------
roi <- read_csv(roi_file, show_col_types = FALSE) %>%
  filter(!Subject_ID %in% EXCLUDE) %>%
  drop_outliers(Group, Condition, ROI)

resA <- data.frame()
for (cond in c("closed", "open")) for (reg in c("All ROIs", "Temporal")) {
  dd <- roi %>% filter(Condition == cond, reg == "All ROIs" | ROI == "Temporal") %>%
    group_by(Group, Subject_ID) %>%
    summarise(Exp = mean(Exponent), across(all_of(c(MEASURES, "Age_years")), first),
              .groups = "drop")
  for (s in MEASURES) for (g in c("CI", "NH")) {
    x <- clean_score(dd %>% filter(Group == g), s)
    if (nrow(x) < 8) next
    r <- cor.test(resid(lm(Exp ~ Age_years, x)), resid(lm(x[[s]] ~ Age_years, x)))
    resA <- rbind(resA, data.frame(Condition = cond, Region = reg, Measure = s, Group = g,
                  n = nrow(x), partial_r = round(unname(r$estimate), 2),
                  p = signif(r$p.value, 2)))
  }
}
resA$FDR <- signif(p.adjust(resA$p, "BH"), 2)
cat("\n=== A. ROI level: partial r (exponent ~ score | age) ===\n")
print(resA %>% arrange(p), row.names = FALSE)

# ---- B. Electrode level -------------------------------------------------
if (file.exists(ch_file)) {
  ch <- read_csv(ch_file, show_col_types = FALSE) %>%
    filter(!Subject_ID %in% EXCLUDE, !is.na(ROI), ROI != "") %>%
    drop_outliers(Group, Condition, Channel) %>%
    mutate(Age_c = Age_years - mean(Age_years, na.rm = TRUE))

  resB <- data.frame()
  for (cond in c("closed", "open")) for (reg in c("All ROIs", "Temporal")) for (s in MEASURES) {
    dd <- clean_score(ch %>% filter(Condition == cond, reg == "All ROIs" | ROI == "Temporal"), s)
    if (nrow(dd) == 0) next
    dd$S <- as.numeric(scale(dd[[s]]))
    fx  <- if (reg == "All ROIs") "Exponent ~ S + Age_c + ROI" else "Exponent ~ S + Age_c"
    rnd <- " + (1|Subject_ID) + (1|Channel)"
    for (g in c("CI", "NH")) {
      x <- dd %>% filter(Group == g)
      if (n_distinct(x$Subject_ID) < 8) next
      co <- summary(suppressMessages(lmer(as.formula(paste0(fx, rnd)), data = x)))$coefficients["S", ]
      resB <- rbind(resB, data.frame(Condition = cond, Region = reg, Measure = s, Test = g,
                    n = n_distinct(x$Subject_ID), B_per_SD = round(co[["Estimate"]], 3),
                    p = signif(co[["Pr(>|t|)"]], 2)))
    }
    if (n_distinct(dd$Group) == 2 && all(table(distinct(dd, Group, Subject_ID)$Group) >= 8)) {
      fi <- sub("S \\+", "Group * S +", fx)
      co <- summary(suppressMessages(lmer(as.formula(paste0(fi, rnd)), data = dd)))$coefficients["GroupNH:S", ]
      resB <- rbind(resB, data.frame(Condition = cond, Region = reg, Measure = s, Test = "Group x score",
                    n = n_distinct(dd$Subject_ID), B_per_SD = round(co[["Estimate"]], 3),
                    p = signif(co[["Pr(>|t|)"]], 2)))
    }
  }
  resB$FDR <- signif(p.adjust(resB$p, "BH"), 2)
  cat("\n=== B. Electrode level: Exponent ~ score + age (+ROI) + (1|child) + (1|electrode) ===\n")
  cat("B_per_SD = change in exponent per 1 SD of the score\n")
  print(resB %>% arrange(p), row.names = FALSE)
} else cat("\nAPERIODIC_ALL_DATA_CHANNEL.csv not found in", DATA_DIR, "- electrode level skipped\n")

sink()
cat("\nSaved:", OUT_TXT, "\n")
