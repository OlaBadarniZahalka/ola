# =============================================================================
#  aperiodic_scatter_plot.R
#  Temporal exponent vs speech in noise (MELE), whole sample, per condition.
#  Points: one per child (mean of the 4 temporal electrodes).
#  Dashed black line: whole sample (both groups together).
#  Coloured lines: within each group.
#  r values: partial correlations controlling for age (as in the analysis).
#  Output: scatter_exponent_MELE.png in DATA_DIR.
# =============================================================================
DATA_DIR <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_ADJeye_ICL"
ROI_NAME <- "APERIODIC_ALL_DATA_ROI_1.csv"
EXCLUDE  <- c("CI_9")
SCORE    <- "SpeechInNoise_MELE"; SCORE_LABEL <- "Speech in noise (MELE)"
WITHIN_GROUP_LINES <- FALSE   # TRUE = also draw a regression line per group
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) DATA_DIR <- args[1]

for (p in c("ggplot2", "dplyr", "readr"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(readr) })

# Find the ROI file: exact name, else the newest APERIODIC_ALL_DATA_ROI*.csv, else ask
roi_file <- file.path(DATA_DIR, ROI_NAME)
if (!file.exists(roi_file)) {
  f <- list.files(DATA_DIR, pattern = "^APERIODIC_ALL_DATA_ROI.*\\.csv$", full.names = TRUE)
  roi_file <- if (length(f)) f[which.max(file.mtime(f))] else NA_character_
}
if (is.na(roi_file)) {
  message(ROI_NAME, " not found in ", DATA_DIR, " -> select the ROI file (NOT the CHANNEL file)")
  roi_file <- file.choose(); DATA_DIR <- dirname(roi_file)
}
cat("ROI file:", roi_file, "\n")
raw <- read_csv(roi_file, show_col_types = FALSE)
if ("Channel" %in% names(raw)) stop("This is the CHANNEL file. Select the ROI file.")
miss <- setdiff(c("Subject_ID", "Group", "Condition", "ROI", "Exponent", "Age_years", SCORE), names(raw))
if (length(miss)) stop("Missing columns in the ROI file: ", paste(miss, collapse = ", "))

d <- raw %>%
  filter(!Subject_ID %in% EXCLUDE, ROI == "Temporal") %>%
  group_by(Subject_ID, Group, Condition) %>%
  summarise(Exponent = mean(Exponent, na.rm = TRUE), S = first(.data[[SCORE]]),
            Age = first(Age_years), .groups = "drop") %>%
  filter(!is.na(Exponent), !is.na(S), !is.na(Age)) %>%
  mutate(Group = factor(Group, levels = c("NH", "CI")),
         Condition = factor(Condition, levels = c("closed", "open"),
                            labels = c("Eyes closed", "Eyes open")))

pcor <- function(x, y, z, g = NULL) {
  f <- if (is.null(g)) ~ z else ~ z + g
  ct <- cor.test(resid(lm(update(f, x ~ .))), resid(lm(update(f, y ~ .))))
  sprintf("r = %.2f, p = %.3f", ct$estimate, ct$p.value)
}
lab <- d %>% group_by(Condition) %>% summarise(txt = paste0(
  "Whole sample: ", pcor(Exponent, S, Age), "\n",
  "Whole sample, controlling group: ", pcor(Exponent, S, Age, Group), "\n",
  "NH: ", pcor(Exponent[Group == "NH"], S[Group == "NH"], Age[Group == "NH"]), "\n",
  "CI: ", pcor(Exponent[Group == "CI"], S[Group == "CI"], Age[Group == "CI"])), .groups = "drop")

COL <- c(NH = "#257de0", CI = "#f47230")
g <- ggplot(d, aes(Exponent, S)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black",
              linetype = if (WITHIN_GROUP_LINES) "dashed" else "solid", linewidth = 0.8) +
  { if (WITHIN_GROUP_LINES) geom_smooth(aes(colour = Group), method = "lm", formula = y ~ x,
                                        se = FALSE, linewidth = 0.9, show.legend = FALSE) } +
  geom_point(aes(fill = Group, shape = Group), size = 2.8, colour = "white", stroke = 0.6) +
  geom_text(data = lab, aes(x = min(d$Exponent), y = min(d$S) - 22, label = txt), hjust = 0, vjust = 0,
            size = 3, colour = "grey25", lineheight = 1.05) +
  facet_wrap(~ Condition) +
  scale_y_continuous(limits = c(min(d$S) - 23, NA), breaks = seq(50, 100, 10)) +
  scale_colour_manual(values = COL, name = NULL) +
  scale_fill_manual(values = COL, name = NULL) +
  scale_shape_manual(values = c(NH = 21, CI = 24), name = NULL) +
  labs(x = "Aperiodic exponent, temporal ROI (FT7 T7 FT8 T8)", y = SCORE_LABEL,
       caption = paste0(if (WITHIN_GROUP_LINES) "Dashed line: whole sample. Coloured lines: within group. "
                        else "Black line: regression across the whole sample (both groups). ",
                        "r = partial correlation controlling for age.")) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey92"),
        legend.position = "top", strip.text = element_text(face = "bold", size = 12),
        plot.caption = element_text(colour = "grey40", size = 9, hjust = 0))

out <- file.path(DATA_DIR, "scatter_exponent_MELE.png")
ggsave(out, g, width = 10, height = 5.2, dpi = 200, bg = "white")
cat("Saved:", out, "\n")
