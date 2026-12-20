# =============================================================================
#  run_all.R  -  runs the whole R analysis in order.
#  Open in RStudio and press "Source". Each script reads its input from DATA_DIR
#  (set at the top of each script) and writes its output (.txt / .png) there.
#  Each step is run on its own: if one fails, the others still run.
# =============================================================================
HERE <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) getwd())
steps <- c("01_main_analysis.R",          # group models, electrode level, periodic, EMG, permutation/bootstrap (~15 min)
           "02_behaviour_analysis.R",     # exponent - behaviour correlations
           "03_midline_analysis.R",       # Fz/Cz/Pz/Oz model
           "04_scatter_plot_MELE.R",      # figure: temporal exponent vs speech in noise
           "05_bayes_factors.R",          # Bayes factors
           "06_IC_removal_comparison.R",  # removed ICs per group + covariate check
           "07_range_check_1-30Hz.R",     # FOOOF 1-30 Hz vs 1-40 Hz (needs FOOOF_ADJeye_ICL_1-30Hz)
           "08_check_CI_noManualIC.R",    # CI without manual implant-IC removal (needs FOOOF_CI_noManualIC)
           "09_QC_outliers_interpolation.R")  # interpolation + outlier steps by group, effect under each choice
for (s in steps) {
  cat("\n\n######## ", s, " ########\n")
  t0 <- Sys.time()
  ok <- tryCatch({ source(file.path(HERE, s), local = new.env()); TRUE },
                 error = function(e) { message("FAILED: ", s, ": ", conditionMessage(e)); FALSE })
  while (sink.number() > 0) sink()
  cat(sprintf("%s %s (%.1f min)\n", if (ok) "done:" else "FAILED:", s,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
