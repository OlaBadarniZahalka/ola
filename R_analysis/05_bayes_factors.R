# =============================================================================
#  05_bayes_factors.R
#  Bayes factors (BayesFactor::lmBF, default priors) on child-level means,
#  controlling for age. CI_9 excluded; 2.5 SD outlier rule as in the main analysis.
#  BF10 > 3 = evidence for a difference / relation; BF01 > 3 = evidence for none.
#  Output: bayes_factors_output.txt in DATA_DIR.
# =============================================================================
DATA_DIR <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_ADJeye_ICL"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) DATA_DIR <- args[1]

for (p in c("dplyr", "readr", "BayesFactor")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(BayesFactor) })
set.seed(1)
find_file <- function(dir, stem) {
  f <- list.files(dir, pattern = paste0("^", stem, ".*\\.csv$"), full.names = TRUE)
  if (!length(f)) stop("no ", stem, "*.csv in ", dir)
  f[which.max(file.mtime(f))]
}
r <- read_csv(find_file(DATA_DIR, "APERIODIC_ALL_DATA_ROI"), show_col_types = FALSE) %>%
  filter(Subject_ID != "CI_9")
dvs <- c("Exponent", "Offset", "Theta_PW", "Theta_CF", "Theta_BW", "Alpha_PW", "Alpha_CF",
         "Alpha_BW", "Beta_PW", "Beta_CF", "Beta_BW")
for (v in dvs) {
  z <- r %>% group_by(Group, Condition, ROI) %>%
    mutate(z = (.data[[v]] - mean(.data[[v]], na.rm = TRUE)) / sd(.data[[v]], na.rm = TRUE)) %>% pull(z)
  r[[v]][!is.na(z) & abs(z) > 2.5] <- NA
}
OUT <- file.path(DATA_DIR, "bayes_factors_output.txt")
sink(OUT, split = TRUE)

# ---- 1. group difference: y ~ Group + Age vs y ~ Age ----
bfg <- function(d, v) {
  x <- d %>% group_by(Subject_ID, Group) %>%
    summarise(y = mean(.data[[v]], na.rm = TRUE), A = first(Age_years), .groups = "drop") %>%
    filter(is.finite(y)) %>% as.data.frame()
  x$Group <- factor(x$Group); x$y <- as.numeric(scale(x$y))
  extractBF(lmBF(y ~ Group + A, data = x) / lmBF(y ~ A, data = x))$bf
}
out <- data.frame()
for (v in dvs) out <- rbind(out, data.frame(measure = v, where = "all ROIs, both cond.", BF10 = bfg(r, v)))
add <- function(where, d) data.frame(measure = "Exponent", where = where, BF10 = bfg(d, "Exponent"))
out <- rbind(out,
  add("Temporal, both cond.",  filter(r, ROI == "Temporal")),
  add("Temporal, closed",      filter(r, ROI == "Temporal", Condition == "closed")),
  add("Temporal, open",        filter(r, ROI == "Temporal", Condition == "open")),
  add("CentroParietal, both",  filter(r, ROI == "CentroParietal")))
out$BF01 <- signif(1 / out$BF10, 3); out$BF10 <- signif(out$BF10, 3)
cat("1. GROUP DIFFERENCE (CI vs NH), child means, controlling for age\n")
print(out, row.names = FALSE)

# ---- 2. behaviour within group: S ~ exponent + age vs S ~ age (temporal ROI) ----
cat("\n2. BEHAVIOUR WITHIN GROUP (temporal exponent)\n")
for (g in c("CI", "NH")) for (cn in c("closed", "open")) for (sc in c("SpeechInNoise_MELE", "DigitSpan")) {
  x <- r %>% filter(Group == g, Condition == cn, ROI == "Temporal") %>% group_by(Subject_ID) %>%
    summarise(E = mean(Exponent, na.rm = TRUE), S = first(.data[[sc]]), A = first(Age_years)) %>%
    filter(is.finite(E), !is.na(S)) %>% as.data.frame()
  x$S <- as.numeric(scale(x$S)); x$E <- as.numeric(scale(x$E))
  b <- extractBF(lmBF(S ~ E + A, data = x) / lmBF(S ~ A, data = x))$bf
  cat(sprintf("  %s %-6s %-20s n=%d BF10=%.2f BF01=%.2f\n", g, cn, sc, nrow(x), b, 1 / b))
}

# ---- 3. behaviour, both groups pooled: age only, and age + group ----
cat("\n3. BEHAVIOUR, WHOLE SAMPLE (age only | age + group)\n")
for (cn in c("closed", "open")) for (roi in c("Temporal", "ALL")) for (sc in c("SpeechInNoise_MELE", "DigitSpan")) {
  x <- filter(r, Condition == cn); if (roi != "ALL") x <- filter(x, ROI == roi)
  x <- x %>% group_by(Subject_ID, Group) %>%
    summarise(E = mean(Exponent, na.rm = TRUE), S = first(.data[[sc]]), A = first(Age_years), .groups = "drop") %>%
    filter(is.finite(E), !is.na(S)) %>% as.data.frame()
  x$Group <- factor(x$Group); x$S <- as.numeric(scale(x$S)); x$E <- as.numeric(scale(x$E))
  b1 <- extractBF(lmBF(S ~ E + A, data = x) / lmBF(S ~ A, data = x))$bf
  b2 <- extractBF(lmBF(S ~ E + A + Group, data = x) / lmBF(S ~ A + Group, data = x))$bf
  cat(sprintf("  %-6s %-8s %-18s n=%d  age only: BF10=%6.2f | age+group: BF10=%.2f (BF01=%.1f)\n",
              cn, roi, sc, nrow(x), b1, b2, 1 / b2))
}
sink()
cat("\nSaved:", OUT, "\n")
