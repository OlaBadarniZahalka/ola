# =============================================================================
#  06_IC_removal_comparison.R
#  How many ICA components were removed per recording, and does it differ
#  between groups? Also: is the CI - NH exponent difference explained by the
#  number of removed ICs or by the amount of clean data?
#
#  Input : IC_removal_per_recording.csv (in this folder; taken from
#          IC_removal_summary_ADJeye_ICL.xlsx, made by IC_removal_summary.m)
#          ROI file (APERIODIC_ALL_DATA_ROI*.csv) in DATA_DIR
#  Analysis set = same recordings as the main analysis (CI_9, CI_6 EC,
#          CI_22 EC and CI_16 EO excluded).
# =============================================================================
DATA_DIR <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_ADJeye_ICL"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) DATA_DIR <- args[1]
HERE <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) getwd())
if (length(args) >= 2) HERE <- args[2]

for (p in c("lme4", "lmerTest", "emmeans")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(lme4); library(lmerTest); library(emmeans) })

ic <- read.csv(file.path(HERE, "IC_removal_per_recording.csv"), stringsAsFactors = FALSE)
ic$excluded[is.na(ic$excluded)] <- ""
ic$Subject_ID <- paste0(ic$Group, "_", ic$Subject)
ic$pct_removed <- 100 * ic$n_removed / ic$n_ICs
ic$Group <- factor(ic$Group, levels = c("NH", "CI"))
an <- subset(ic, excluded == "")

out <- file.path(DATA_DIR, "IC_removal_comparison_output.txt")
sink(out, split = TRUE)
cat("IC removal per group (analysis set:", nrow(an), "recordings)\n\n")

msd <- function(x) sprintf("%.1f (%.1f) [%g-%g]", mean(x), sd(x), min(x), max(x))
for (v in c("n_auto", "n_manual", "n_removed", "pct_removed", "seconds")) {
  cat("----", v, "----\n")
  for (cn in c("EC", "EO")) {
    nh <- an[[v]][an$Group == "NH" & an$Condition == cn]
    ci <- an[[v]][an$Group == "CI" & an$Condition == cn]
    w  <- suppressWarnings(wilcox.test(ci, nh, exact = FALSE))
    cat(sprintf("  %s  NH (n=%d) %s | CI (n=%d) %s | Mann-Whitney W=%.0f p=%.4f\n",
                cn, length(nh), msd(nh), length(ci), msd(ci), w$statistic, w$p.value))
  }
  m <- lmer(as.formula(paste(v, "~ Group * Condition + (1|Subject_ID)")), data = an)
  print(anova(m)); cat("\n")
}
cat("Automatic ICs only (identical procedure in both groups) is the fair comparison;\n",
    "manual implant ICs exist only in CI by design.\n\n")

# ---- does IC removal / data length explain the exponent group effect? ----
find_file <- function(dir, stem) {
  f <- list.files(dir, pattern = paste0("^", stem, ".*\\.csv$"), full.names = TRUE)
  if (!length(f)) stop("no ", stem, "*.csv in ", dir)
  f[which.max(file.mtime(f))]
}
d <- read.csv(find_file(DATA_DIR, "APERIODIC_ALL_DATA_ROI"), stringsAsFactors = FALSE)
d <- subset(d, Subject_ID != "CI_9")
d$Condition_code <- ifelse(d$Condition == "closed", "EC", "EO")
d <- merge(d, an[, c("Subject_ID", "Condition", "n_auto", "n_removed", "seconds")],
           by.x = c("Subject_ID", "Condition_code"), by.y = c("Subject_ID", "Condition"))
# 2.5 SD rule, as in the main analysis
d$Exponent <- ave(d$Exponent, d$Group, d$Condition, d$ROI, FUN = function(x) {
  z <- (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE); x[abs(z) > 2.5] <- NA; x })
d$Group <- factor(d$Group, levels = c("NH", "CI"))
d$Age_c <- d$Age_years - mean(d$Age_years, na.rm = TRUE)
d$n_removed_c <- d$n_removed - mean(d$n_removed)
d$n_auto_c    <- d$n_auto - mean(d$n_auto)
d$seconds_c   <- (d$seconds - mean(d$seconds)) / 60

fits <- list(
  "main (no IC covariate)"   = Exponent ~ Group*Condition*ROI + Age_c + (1|Subject_ID),
  "+ total ICs removed"      = Exponent ~ Group*Condition*ROI + Age_c + n_removed_c + (1|Subject_ID),
  "+ automatic ICs removed"  = Exponent ~ Group*Condition*ROI + Age_c + n_auto_c + (1|Subject_ID),
  "+ minutes of clean data"  = Exponent ~ Group*Condition*ROI + Age_c + seconds_c + (1|Subject_ID),
  "+ ICs removed + minutes"  = Exponent ~ Group*Condition*ROI + Age_c + n_removed_c + seconds_c + (1|Subject_ID))
cat("Exponent CI - NH with IC-removal covariates\n")
for (nm in names(fits)) {
  m  <- lmer(fits[[nm]], data = d)
  ov <- suppressMessages(summary(pairs(emmeans(m, ~ Group), reverse = TRUE)))
  tp <- suppressMessages(summary(pairs(emmeans(m, ~ Group | ROI), reverse = TRUE)))
  tp <- tp[tp$ROI == "Temporal", ]
  cat(sprintf("  %-26s overall %.3f p=%.4f | temporal %.3f p=%.5f\n",
              nm, ov$estimate, ov$p.value, tp$estimate, tp$p.value))
}
sink()
cat("\nSaved:", out, "\n")
