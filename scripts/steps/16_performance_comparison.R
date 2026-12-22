# =============================================================================
# Step 16 of 19: Performance Comparison
# =============================================================================
# Why this step
#   Each model has two estimates of how well it predicts new samples: the
#   benchmark (mean over the outer folds, step 14) and the internal test score
#   (step 15, on samples set aside before feature selection, tuning or the
#   outer folds saw them). Side by side they show whether the benchmark holds
#   on untouched samples. A clearly worse test score points to an optimistic
#   benchmark (evaluation.nested false: the samples each outer fold scores had
#   already shaped feature selection and tuning) or to test samples unlike the
#   training ones (with dataset.group the test set is whole groups).
#
# Takes in
#   - bench_df (step 14 Benchmark): each metric's mean over the outer folds,
#     one row per method
#   - bench_spread (step 14): each metric's mean and SD across the outer folds
#   - pred_df (step 15 Prediction): internal test scores in bench_df's columns;
#     NULL without an internal test set (evaluation.test_split = 0, the default)
#   - pred_ci (step 15): bootstrap 95 % interval per method and metric (from
#     1000 resamples of the test samples)
# What it does
#   1. No internal test set (pred_df NULL): prints a note, draws nothing.
#   2. Otherwise draws each benchmark score next to its test score as a
#      "dumbbell" (two dots joined by a line), in two figures.
# Produces
#   - dumbbells (the two figures): no later step uses them; step 18 draws the
#     same two figures for the external test set
#   - Files: none (step 17 Save Metrics writes the numbers)
#   - In the report: the note, or the two figures
# Run by hand: run steps 01 to 15 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs all 19.
# Former notebook chunk: "performance comparison" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# No internal test set (pred_df NULL): nothing to compare. The note tells the
# reader why this report section has no figures.
if (is.null(pred_df)) {
  report_note("No internal test metrics: skipping the benchmark-vs-test comparison plots.")
} else {
  # plot_dumbbell() (R/tabflux_prediction_helpers.R) pairs bench_df and pred_df
  # by method and metric (every metric both have): a green benchmark dot with a
  # bar of +/- 1 SD across the outer folds (bench_spread), a magenta test dot
  # with its bootstrap interval (pred_ci), and a grey line between them. A short
  # line means the two estimates agree, not that the model is good. The x axis
  # ends at 1: a logloss above 1 loses its dot and line, and a bar reaching past
  # 1 (e.g. AUC 0.97 +/- 0.05 SD) is dropped, with no note in the report.
  dumbbells <- plot_dumbbell(bench_df, bench_spread, pred_df, pred_ci, test_label = "Internal test")
  # Two layouts of the same pairs: "Benchmark vs internal test by method" (a
  # panel per method), then "... by metric" (a panel per metric).
  print(dumbbells$by_method)
  print(dumbbells$by_metric)
}
# ---- End of step code ----
