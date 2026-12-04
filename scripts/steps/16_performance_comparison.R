# =============================================================================
# Step 16 of 19: Performance Comparison
# =============================================================================
# Report section "Performance Comparison". This code was the chunk "performance
# comparison" of the former notebook analysis/tabflux.qmd; it is copied below
# unchanged.
#
# What it is for
#   Puts the two estimates of each model side by side: its benchmark score (mean
#   over the outer folds, step 14) and its internal test score (step 15). Close
#   values mean the model did on the reserved samples what resampling promised; a
#   test score clearly worse than the benchmark points to optimism, or to a
#   difference between the two sets of samples. Display only, and skipped when
#   there is no internal test set (evaluation.test_split = 0).
#
# Takes in
#   - bench_df (made by step 14 Benchmark): mean of every metric over the outer
#     folds, one row per method
#   - bench_spread (step 14): mean and SD of every metric across the folds
#   - pred_df (step 15 Prediction): internal test scores in bench_df's columns,
#     or NULL when there is no internal test set
#   - pred_ci (step 15): bootstrap 95 % interval per method x metric
#   - files: none
#
# What it does
#   1. pred_df is NULL: prints a note and draws nothing.
#   2. Otherwise plot_dumbbell() (R/tabflux_prediction_helpers.R) joins the four
#      tables by method and metric and draws "dumbbells": for each metric and
#      method a benchmark dot (bar: +/- 1 SD across folds) and a test dot (bar:
#      bootstrap interval), linked by a line. Two figures are printed, one with
#      a panel per method and one with a panel per metric.
#
# Produces
#   - dumbbells (the two figures): no later step uses them; step 18 External Test
#     draws its own for the external test set
#   - files in the run folder: none (step 17 Save Metrics writes the numbers)
#   - in the report: the note, or the two dumbbell figures
#
# Random numbers
#   None.
#
# To run it by hand: run steps 01 to 15 first in the same R session; normally
# scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md).
# =============================================================================

# ---- Step code (moved from the notebook chunk "performance comparison") ----
# Dumbbells: benchmark (outer-fold mean +/- SD) vs internal test (bootstrap
# interval), per metric and method. Input: bench_df and bench_spread
# (Benchmark chunk), pred_df and pred_ci (Prediction chunk). Output: two
# figures for the report; the numbers are exported by the Save Metrics chunk.
# Skipped when there is no internal test set (pred_df NULL).
if (is.null(pred_df)) {
  report_note("No internal test metrics: skipping the benchmark-vs-test comparison plots.")
} else {
  dumbbells <- plot_dumbbell(bench_df, bench_spread, pred_df, pred_ci, test_label = "Internal test")
  print(dumbbells$by_method)
  print(dumbbells$by_metric)
}
# ---- End of step code ----
