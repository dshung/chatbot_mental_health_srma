#!/usr/bin/env Rscript

args <- commandArgs(FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) > 0) {
  script_path <- sub("^--file=", "", file_arg[1])
  analysis_dir <- dirname(normalizePath(script_path))
} else {
  analysis_dir <- getwd()
}

input_path <- file.path(analysis_dir, "primary_effects.csv")
audit_path <- file.path(analysis_dir, "effect_audit.csv")
out_path <- file.path(analysis_dir, "meta_results.txt")

dat <- read.csv(input_path, stringsAsFactors = FALSE)
audit <- read.csv(audit_path, stringsAsFactors = FALSE)
dat$risk_of_bias <- audit$risk_of_bias_overall[match(dat$study_id, audit$study_id)]

## Sample-size and sign-convention coupling with derive_effects.py
##
## `analysis_n` ships from primary_effects.csv (single source of truth).
## The Python dispatcher computes it from a closed `design_type` enum:
## crossover -> n_intervention only; otherwise n_intervention + n_comparator.
## DO NOT recompute here; doing so would re-introduce the regex coupling
## the supplement was refactored to remove.
##
## `yi` ships in TARGET_CONVENTION = "neg_favors_intervention" already
## (negative g favors the intervention arm = lower loneliness). The forest
## plot below performs a *display* sign flip (plot_dat$yi <- -plot_dat$yi)
## so the x-axis points toward "Less lonely" for the reader; that flip is
## intentional and must not be re-applied at derivation time in Python.

if (!requireNamespace("metafor", quietly = TRUE)) {
  local_lib <- file.path(analysis_dir, ".Rlibs")
  dir.create(local_lib, showWarnings = FALSE, recursive = TRUE)
  .libPaths(c(local_lib, .libPaths()))
  if (!requireNamespace("metafor", quietly = TRUE)) {
    install.packages("metafor", repos = "https://cloud.r-project.org", lib = local_lib)
  }
}

library(metafor)

fit_reml <- rma(yi = yi, vi = vi, data = dat, method = "REML")
fit_fe <- rma(yi = yi, vi = vi, data = dat, method = "FE")
dat$random_effects_weight <- as.numeric(weights(fit_reml))

parallel_only <- subset(dat, design_type != "counterbalanced_within_subject_crossover")
fit_no_crossover <- rma(yi = yi, vi = vi, data = parallel_only, method = "REML")

no_post_only <- subset(dat, study_id != "freitas_2012_s6")
fit_no_post_only <- rma(yi = yi, vi = vi, data = no_post_only, method = "REML")

sink(out_path)
cat("RCT Loneliness Meta-Analysis\n")
cat("============================\n\n")
cat("Effect direction: negative Hedges' g favors chatbot / AI companion (lower loneliness).\n")
cat("Primary model uses one controlled between-condition effect per independent experiment/study.\n\n")

cat("Primary effects\n")
cat("---------------\n")
print(dat[, c("study_id", "label", "yi", "vi", "se", "n_intervention", "n_comparator")], row.names = FALSE)

cat("\nPrimary effects with random-effects weights\n")
cat("-------------------------------------------\n")
print(
  dat[, c("study_id", "label", "analysis_n", "risk_of_bias", "random_effects_weight", "yi", "se")],
  row.names = FALSE
)

cat("\nPrimary random-effects model (REML)\n")
cat("-----------------------------------\n")
print(fit_reml)

cat("\nFixed-effect model (for small-k comparison only)\n")
cat("------------------------------------------------\n")
print(fit_fe)

cat("\nSensitivity: exclude crossover study (Ho)\n")
cat("-----------------------------------------\n")
print(parallel_only[, c("study_id", "label", "yi", "vi")], row.names = FALSE)
print(fit_no_crossover)

cat("\nSensitivity: exclude post-test-only study (Freitas Study 6)\n")
cat("-----------------------------------------------------------\n")
print(no_post_only[, c("study_id", "label", "yi", "vi")], row.names = FALSE)
print(fit_no_post_only)

cat("\nLeave-one-out diagnostics\n")
cat("-------------------------\n")
print(leave1out(fit_reml))

cat("\nNotes\n")
cat("-----\n")
cat("- k is too small for funnel asymmetry or Egger's regression.\n")
cat("- Prediction intervals are not reported because k is small and tau^2 is unstable.\n")
cat("- Freitas Study 4 is represented by the reported Day 5 controlled comparison requested for this analysis.\n")
cat("- Lu 2025 is excluded because the reference metadata marks it as a retracted article.\n")
cat("- The forest plot reverses the sign for display so positive values point toward less loneliness.\n")
sink()

png(file.path(analysis_dir, "forest_primary.png"), width = 1500, height = 900, res = 150)
plot_dat <- dat
## Display flip ONLY. derive_effects.py already delivers yi in
## TARGET_CONVENTION = "neg_favors_intervention". This flip is purely so the
## forest-plot x-axis points toward "Less lonely" for the reader. Do not move
## this flip back into the derivation step; doing so would double-flip.
plot_dat$yi <- -plot_dat$yi
fit_plot <- rma(yi = yi, vi = vi, data = plot_dat, method = "REML")
plot_labels <- sub("Freitas 2024 Study ", "Freitas S", dat$label)
plot_labels <- sub("Freitas S4 Day 5", "Freitas S4 D5", plot_labels)
ilab <- cbind(
  dat$analysis_n,
  dat$risk_of_bias,
  sprintf("%.1f%%", dat$random_effects_weight),
  sprintf("%.2f", -dat$yi),
  sprintf("[%.2f, %.2f]", -dat$yi - 1.96 * dat$se, -dat$yi + 1.96 * dat$se)
)
forest(
  fit_plot,
  slab = plot_labels,
  xlab = "Hedges' g",
  header = "Study",
  xlim = c(-3.1, 3.0),
  alim = c(-1.2, 1.2),
  at = seq(-1, 1, by = 0.5),
  ilab = ilab,
  ilab.xpos = c(-2.05, -1.35, 1.30, 1.70, 2.35),
  cex = 0.75,
  mlab = "RE model",
  annotate = FALSE
)
text(c(-2.05, -1.35, 1.30, 1.70, 2.35), nrow(dat) + 2.0,
     c("Sample size", "Risk of bias", "Weight", "g", "95% CI"),
     font = 2, cex = 0.75)
text(1.30, -1, "100%", font = 2, cex = 0.75)
text(1.70, -1, sprintf("%.2f", as.numeric(fit_plot$b)), font = 2, cex = 0.75)
text(2.35, -1, sprintf("[%.2f, %.2f]", fit_plot$ci.lb, fit_plot$ci.ub), font = 2, cex = 0.75)
text(-0.75, -1.2, "< More lonely", cex = 0.75)
text(0.75, -1.2, "Less lonely >", cex = 0.75)
dev.off()

cat("Wrote results to ", out_path, "\n", sep = "")
