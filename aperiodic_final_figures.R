# =============================================================================
#  aperiodic_final_figures.R
#  Final (preliminary) analysis version + figures:
#    * without CI_9
#    * only children with BOTH eyes-closed and eyes-open data
#    * OUTLIER_RULE: "none" (main analysis), "SD2", "MAD2.5" or "IQR1.5"
#      (EEG values only, within Group x Condition x ROI; sensitivity analyses)
#    * age (centred) as covariate
#
#  Inputs (in BASE_DIR):
#    LMM_results/ROI_means_per_subject.csv, ages_per_subject.csv,
#    out_come_mesures_apperiodec.xlsx
#  Output: BASE_DIR/final_results_<rule>/  (summary.txt + Fig1..Fig4 .png)
# =============================================================================

pkgs <- c("lme4", "lmerTest", "emmeans", "dplyr", "tidyr", "ggplot2", "readr", "readxl")
new  <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(new)) install.packages(new, repos = "https://cloud.r-project.org")
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(emmeans)
  library(dplyr); library(tidyr); library(ggplot2); library(readr); library(readxl)
})

BASE_DIR <- "C:/Users/A/Dropbox/OlaEEG/eeganalysis"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) BASE_DIR <- args[1]

EXCLUDE <- c("CI_9")
OUTLIER_RULE <- "none"   # "none" | "SD2" | "MAD2.5" | "IQR1.5"
if (length(args) >= 2) OUTLIER_RULE <- args[2]
COL <- c(NH = "#257de0", CI = "#f47230")
ROI_ORDER <- c("Frontal", "FrontoCentral", "Temporal", "CentroParietal", "Occipital")
COND_LAB <- c(closed = "Eyes closed", open = "Eyes open")

options(contrasts = c("contr.sum", "contr.poly"))
emm_options(lmer.df = "satterthwaite", lmerTest.limit = 1e5)

# ---- DATA -------------------------------------------------------------------
roi <- read_csv(file.path(BASE_DIR, "LMM_results", "ROI_means_per_subject.csv"), show_col_types = FALSE) %>%
  filter(!Subject_ID %in% EXCLUDE)
both <- roi %>% distinct(Subject_ID, Condition) %>% count(Subject_ID) %>% filter(n == 2) %>% pull(Subject_ID)
roi <- roi %>% filter(Subject_ID %in% both)

ages <- read_csv(file.path(BASE_DIR, "ages_per_subject.csv"), show_col_types = FALSE) %>%
  select(Subject_ID, Age_years)

beh <- read_excel(file.path(BASE_DIR, "out_come_mesures_apperiodec.xlsx"))
names(beh) <- trimws(names(beh))
grp_col <- names(beh)[3]
ssq <- paste0("SSQ", 1:12)
beh <- beh %>%
  mutate(Subject_ID = paste(trimws(.data[[grp_col]]), num, sep = "_"),
         across(all_of(ssq), as.numeric)) %>%
  mutate(SpeechInNoise = as.numeric(`MELE SNR -5`),
         WorkingMemory = as.numeric(`Digit span`))
beh$SSQ_total <- rowSums(beh[ssq])                       # NA unless all 12 items
beh <- beh %>% select(Subject_ID, SpeechInNoise, WorkingMemory, SSQ_total)

d0 <- roi %>% left_join(ages, by = "Subject_ID") %>% left_join(beh, by = "Subject_ID") %>%
  mutate(Group = factor(Group, levels = c("NH", "CI")),
         Condition = factor(Condition, levels = c("closed", "open")),
         ROI = factor(ROI, levels = ROI_ORDER),
         Subject_ID = factor(Subject_ID),
         Age_c = Age_years - mean(Age_years[!duplicated(Subject_ID)]))

OUT_DIR <- file.path(BASE_DIR, paste0("final_results_", OUTLIER_RULE))
dir.create(OUT_DIR, showWarnings = FALSE)

# outlier flags per DV, within Group x Condition x ROI
flag <- function(x) switch(OUTLIER_RULE,
  none     = rep(FALSE, length(x)),
  SD2      = abs(x - mean(x)) > 2 * sd(x),
  MAD2.5   = abs(x - median(x)) > 2.5 * mad(x),
  IQR1.5   = { q <- quantile(x, c(.25, .75)); i <- q[2] - q[1]; x < q[1] - 1.5 * i | x > q[2] + 1.5 * i },
  stop("unknown OUTLIER_RULE"))
d0 <- d0 %>% group_by(Group, Condition, ROI) %>%
  mutate(out_Exp = flag(Exponent), out_Off = flag(Offset)) %>% ungroup()
dE <- d0 %>% filter(!out_Exp)
dO <- d0 %>% filter(!out_Off)

sink(file.path(OUT_DIR, "summary.txt"), split = TRUE)
cat("FINAL VERSION:", format(Sys.time()), "\n")
cat("Without", paste(EXCLUDE, collapse = ", "), "| both conditions only | outlier rule:", OUTLIER_RULE, "| + age\n")
cat("Children: CI =", n_distinct(d0$Subject_ID[d0$Group == "CI"]),
    " NH =", n_distinct(d0$Subject_ID[d0$Group == "NH"]), "\n")
cat("Values removed: exponent", sum(d0$out_Exp), "of", nrow(d0),
    "| offset", sum(d0$out_Off), "of", nrow(d0), "\n")

# ---- 1. GROUP MODEL ---------------------------------------------------------
mE <- lmer(Exponent ~ Group * Condition * ROI + Age_c + (1 | Subject_ID), data = dE)
mO <- lmer(Offset   ~ Group * Condition * ROI + Age_c + (1 | Subject_ID), data = dO)
aE <- anova(mE, type = 3, ddf = "Satterthwaite"); aO <- anova(mO, type = 3, ddf = "Satterthwaite")
gE <- summary(pairs(emmeans(mE, ~ Group), reverse = TRUE))
gO <- summary(pairs(emmeans(mO, ~ Group), reverse = TRUE))
pG <- c(Exponent = aE["Group", "Pr(>F)"], Offset = aO["Group", "Pr(>F)"])
cat("\n=== 1. GROUP: Exponent ~ Group*Condition*ROI + Age + (1|child) ===\n"); print(aE)
cat("\nCI - NH exponent:\n"); print(gE)
cat("\nPer condition (Holm):\n")
print(summary(pairs(emmeans(mE, ~ Group | Condition), reverse = TRUE), by = NULL, adjust = "holm"))
cat(sprintf("\nGroup effect  exponent p = %.4f | offset p = %.4f (CI-NH %+.3f)\n", pG[1], pG[2], gO$estimate))
cat(sprintf("FDR across exponent + offset: exponent %.4f | offset %.4f\n",
            p.adjust(pG, "BH")[1], p.adjust(pG, "BH")[2]))

# ---- 2. SPEECH IN NOISE / WORKING MEMORY (eyes closed) ----------------------
cat("\n=== 2. BEHAVIOUR, eyes closed: Exponent ~ Group*Score_z + ROI + Age + (1|child) ===\n")
dC <- dE %>% filter(Condition == "closed")
bres <- list()
for (oc in c("SpeechInNoise", "WorkingMemory")) {
  dd <- dC %>% filter(!is.na(.data[[oc]])) %>% group_by(Group) %>%
    mutate(Score_z = (.data[[oc]] - mean(.data[[oc]][!duplicated(Subject_ID)])) /
                      sd(.data[[oc]][!duplicated(Subject_ID)])) %>% ungroup()
  m <- lmer(Exponent ~ Group * Score_z + ROI + Age_c + (1 | Subject_ID), data = dd)
  a <- anova(m, type = 3, ddf = "Satterthwaite")
  s <- summary(emtrends(m, ~ Group, var = "Score_z"), infer = TRUE)
  bres[[oc]] <- c(int = a["Group:Score_z", "Pr(>F)"], ci = s$p.value[s$Group == "CI"],
                  ci_b = s$Score_z.trend[s$Group == "CI"], nh = s$p.value[s$Group == "NH"],
                  nh_b = s$Score_z.trend[s$Group == "NH"])
  cat(sprintf("%-13s Group x score p = %.4f | CI slope %+.3f p = %.4f | NH slope %+.3f p = %.4f\n",
              oc, bres[[oc]]["int"], bres[[oc]]["ci_b"], bres[[oc]]["ci"], bres[[oc]]["nh_b"], bres[[oc]]["nh"]))
}
pi <- sapply(bres, `[`, "int"); pc <- sapply(bres, `[`, "ci")
cat(sprintf("FDR across the 2 outcomes: interaction speech %.4f / WM %.4f | CI slope speech %.4f / WM %.4f\n",
            p.adjust(pi, "BH")[1], p.adjust(pi, "BH")[2], p.adjust(pc, "BH")[1], p.adjust(pc, "BH")[2]))

# ---- 3. SSQ total (CI, eyes closed) -----------------------------------------
cat("\n=== 3. SSQ-12 total, CI only, eyes closed ===\n")
dS <- dC %>% filter(Group == "CI", !is.na(SSQ_total))
chS <- dS %>% group_by(Subject_ID) %>%
  summarise(Exponent = mean(Exponent), SSQ_total = first(SSQ_total), Age = first(Age_years), .groups = "drop")
dS <- dS %>% mutate(Score_z = (SSQ_total - mean(chS$SSQ_total)) / sd(chS$SSQ_total))
mS <- lmer(Exponent ~ Score_z + ROI + Age_c + (1 | Subject_ID), data = dS)
cS <- summary(mS)$coefficients["Score_z", ]
pr <- cor.test(chS$Exponent, chS$SSQ_total)
pc_age <- {r1 <- resid(lm(Exponent ~ Age, chS)); r2 <- resid(lm(SSQ_total ~ Age, chS)); cor.test(r1, r2)}
cat(sprintf("n = %d | Pearson r = %.2f p = %.4f | partial r (age) = %.2f p = %.4f | LMM slope %+.3f p = %.4f\n",
            nrow(chS), pr$estimate, pr$p.value, pc_age$estimate, pc_age$p.value, cS[1], cS[5]))
sink()

# ---- FIGURES ----------------------------------------------------------------
th <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey90"),
        strip.text = element_text(face = "bold", size = 12),
        legend.position = "top", legend.title = element_blank(),
        plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = "grey35"))

# Fig 1: exponent per group x condition: children + model estimate (95% CI)
ch1 <- dE %>% group_by(Group, Subject_ID, Condition) %>% summarise(Exponent = mean(Exponent), .groups = "drop")
em1 <- as.data.frame(summary(emmeans(mE, ~ Group | Condition), infer = TRUE))
f1 <- ggplot(ch1, aes(Group, Exponent, colour = Group)) +
  geom_point(position = position_jitter(width = 0.12, seed = 1), size = 2.2, alpha = 0.55) +
  geom_errorbar(data = em1, aes(y = emmean, ymin = lower.CL, ymax = upper.CL), width = 0.12,
                linewidth = 1, colour = "grey15", position = position_nudge(x = 0.3)) +
  geom_point(data = em1, aes(y = emmean, fill = Group), shape = 21, size = 4, colour = "white",
             stroke = 1.2, position = position_nudge(x = 0.3)) +
  facet_wrap(~ Condition, labeller = as_labeller(COND_LAB)) +
  scale_colour_manual(values = COL) + scale_fill_manual(values = COL) +
  labs(x = NULL, y = "Aperiodic exponent (mean of ROIs)",
       title = "CI children show steeper aperiodic exponents",
       subtitle = sprintf("Dots = children; large dot = model estimate (age-adjusted) with 95%% CI\nGroup effect p = %.3f (FDR %.3f) | Group x Condition p = %.2f",
                          pG[1], p.adjust(pG, "BH")[1], aE["Group:Condition", "Pr(>F)"])) +
  th + theme(legend.position = "none")
ggsave(file.path(OUT_DIR, "Fig1_exponent_group_condition.png"), f1, width = 7.5, height = 5.2, dpi = 300, bg = "white")

# Fig 2: exponent per ROI (model estimates)
em2 <- as.data.frame(summary(emmeans(mE, ~ Group | Condition * ROI), infer = TRUE))
f2 <- ggplot(em2, aes(ROI, emmean, colour = Group)) +
  geom_errorbar(aes(ymin = emmean - SE, ymax = emmean + SE), width = 0.2, linewidth = 0.8,
                position = position_dodge(width = 0.45)) +
  geom_point(size = 3, position = position_dodge(width = 0.45)) +
  facet_wrap(~ Condition, labeller = as_labeller(COND_LAB)) +
  scale_colour_manual(values = COL) +
  labs(x = NULL, y = "Aperiodic exponent (model estimate +/- SE)",
       title = "Exponent by region",
       subtitle = sprintf("Same direction in every region | Group x ROI p = %.2f", aE["Group:ROI", "Pr(>F)"])) +
  th + theme(axis.text.x = element_text(angle = 25, hjust = 1))
ggsave(file.path(OUT_DIR, "Fig2_exponent_by_ROI.png"), f2, width = 9, height = 5, dpi = 300, bg = "white")

# Fig 3: speech in noise vs exponent (eyes closed)
ch3 <- dC %>% filter(!is.na(SpeechInNoise)) %>% group_by(Group, Subject_ID) %>%
  summarise(Exponent = mean(Exponent), Score = first(SpeechInNoise), .groups = "drop")
lab3 <- ch3 %>% group_by(Group) %>% summarise(x = max(Score), y = predict(lm(Exponent ~ Score), data.frame(Score = max(Score))))
f3 <- ggplot(ch3, aes(Score, Exponent, colour = Group)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(fill = Group), alpha = 0.12, linewidth = 1) +
  geom_point(size = 2.6, alpha = 0.85) +
  geom_text(data = lab3, aes(x = x, y = y, label = Group), hjust = -0.4, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = COL) + scale_fill_manual(values = COL) +
  scale_x_continuous(expand = expansion(mult = c(0.03, 0.08))) +
  labs(x = "Speech in noise (MELE, SNR -5, % correct)", y = "Aperiodic exponent, eyes closed",
       title = "Exponent vs speech in noise, eyes closed",
       subtitle = sprintf("CI slope p = %.3f (FDR %.3f) | NH slope p = %.2f | Group x score p = %.3f (FDR %.3f)",
                          bres$SpeechInNoise["ci"], p.adjust(pc, "BH")[1], bres$SpeechInNoise["nh"],
                          bres$SpeechInNoise["int"], p.adjust(pi, "BH")[1])) +
  th
ggsave(file.path(OUT_DIR, "Fig3_speech_in_noise.png"), f3, width = 8, height = 5.2, dpi = 300, bg = "white")

# Fig 4: SSQ total vs exponent (CI, eyes closed)
f4 <- ggplot(chS, aes(SSQ_total, Exponent)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = COL[["CI"]], fill = COL[["CI"]], alpha = 0.12, linewidth = 1) +
  geom_point(colour = COL[["CI"]], size = 2.8, alpha = 0.9) +
  labs(x = "SSQ-12 total (parent report, higher = better)", y = "Aperiodic exponent, eyes closed",
       title = "CI children: exponent vs SSQ-12 total, eyes closed",
       subtitle = sprintf("n = %d | r = %.2f, p = %.3f | age-adjusted LMM p = %.3f",
                          nrow(chS), pr$estimate, pr$p.value, cS[5])) +
  th
ggsave(file.path(OUT_DIR, "Fig4_SSQ.png"), f4, width = 7, height = 5, dpi = 300, bg = "white")

cat("\n[DONE] Results and figures in:", OUT_DIR, "\n")
