# =============================================================================
# Step 17 of 19: Save Metrics
# =============================================================================
# Report section "Save Metrics". This code was the chunk "save metrics" of the
# former notebook analysis/tabflux.qmd; it is copied below unchanged, apart from
# the column stand_in_folds of benchmark_metrics.csv and of the .rds bundle
# (point 4 below): in how many outer folds the majority-class stand-in
# answered for each method (preprocessing.learner_fallback); and the note
# naming the metrics folder, with a comment above it: it names the folder
# relative to the run folder ("metrics/ in the run folder"), no longer by its
# full path.
#
# What it is for
#   Writes this taxonomic level's performance numbers to the metrics/ folder of
#   the run. The combined (wide and long) tables still make sense outside the
#   run: every row carries the level, the name of the target column and the
#   number of samples and of taxa. The long table is the one
#   scripts/run_multi_tax_levels.R collects from every level to compare levels;
#   the other files are for reading and re-use by hand.
#
# Takes in
#   - bench_df and bench_spread (made by step 14 Benchmark): the benchmark scores
#     (mean over the outer folds, one row per method) and their SD across folds
#   - fold_metrics (step 14): only its columns learner_id and stand_in (did the
#     majority-class stand-in answer for that outer fold?)
#   - pred_df and pred_ci (step 15 Prediction): internal test scores and their
#     bootstrap intervals; both NULL when evaluation.test_split = 0
#   - task_train, task_test (step 09 Define Task, cut to the selected taxa by step
#     11 if selecting; task_test is NULL without an internal test set): their
#     numbers of samples and of taxa
#   - feature_level (step 05 Import Data): the level's display label ("ASV",
#     "SGB" or the rank, e.g. "genus")
#   - settings from step 03: tax_level_slug (the level's file-safe name), target
#     (the name of the metadata column being predicted, not a class), metrics_dir
#   - files: none
#
# What it does
#   1. Makes sure metrics/ exists (step 03 already made it). Labels the benchmark
#      rows "train_benchmark" and, with an internal test set, the test rows
#      "test_prediction"; picks the metric columns (those both tables share, or
#      all of bench_df's without a test set).
#   2. Stacks them into one wide table (one row per method x split) and adds
#      tax_level, tax_level_key, target, n_samples and n_features (counted on the
#      training or the test task, depending on the row).
#   3. Turns it into a long table (one row per method x split x metric) and adds
#      the uncertainty: sd across folds on benchmark rows, ci_low / ci_high
#      (bootstrap 95 % interval) on test rows; the other cells stay empty (NA).
#   4. Writes the files below, then prints a note and the wide table.
#      benchmark_metrics.csv, and benchmark_metrics in the .rds bundle, is
#      bench_df plus the column stand_in_folds (bench_export), counted from
#      fold_metrics (NA when a fold has no record).
#
# Produces
#   - files in metrics/ of the run folder:
#       performance_metrics_long.csv -> scripts/run_multi_tax_levels.R checks it
#         exists, then stacks it with the other levels' copies into
#         performance_metrics_all_tax_levels.csv
#       benchmark_metrics.csv (bench_df plus stand_in_folds), test_metrics.csv
#         (pred_df, only with an internal test set), performance_metrics_wide.csv,
#         performance_metrics.rds (all six tables as one R object; its
#         benchmark_metrics with stand_in_folds too) -> the user
#   - train_metrics_wide, test_metrics_wide, metric_cols, performance_metrics_wide,
#     performance_metrics_long, stand_in_folds, bench_export: no later step uses
#     them
#   - in the report: the note naming the metrics folder ("metrics/ in the run
#     folder"), and the wide table
#
# Random numbers
#   None.
#
# To run it by hand: run steps 01 to 16 first in the same R session; normally
# scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md).
# =============================================================================

# ---- Step code (moved from the notebook chunk "save metrics") ----
# Export the performance tables of this run to metrics_dir
# (<save_dir>/metrics, set in the Set Parameters chunk).
# Input: bench_df + bench_spread (Benchmark chunk, outer-fold scores and
# their SD) and pred_df + pred_ci (Prediction chunk, internal test scores and
# bootstrap intervals; NULL when evaluation.test_split = 0).
# Output: benchmark_metrics.csv, test_metrics.csv, performance_metrics_wide/
# long.csv and one .rds bundle. performance_metrics_long.csv is the file
# scripts/run_multi_tax_levels.R reads from every taxonomic-level run to build
# the cross-level comparison; the other files are for manual inspection.
dir.create(metrics_dir, recursive = TRUE, showWarnings = FALSE)

# Tag each frame with a data_split label before stacking. pred_df is NULL when
# no internal test set was reserved; the export then carries the outer-fold
# scores only.
train_metrics_wide <- bench_df %>%
  mutate(data_split = "train_benchmark")   # cross-validated training scores

if (!is.null(pred_df)) {
  # Identify metric columns that exist in both the benchmark and prediction
  # frames (excludes identifiers like "method" and "learner_id").
  metric_cols <- setdiff(intersect(names(bench_df), names(pred_df)), c("method", "learner_id"))
  test_metrics_wide <- pred_df %>%
    mutate(data_split = "test_prediction")   # held-out test scores
} else {
  metric_cols <- setdiff(names(bench_df), c("method", "learner_id"))
  test_metrics_wide <- NULL
}

# Combine train and test rows, then attach run metadata (tax level, target,
# sample/feature counts) so the exported file is self-contained. tax_level
# (feature_level, the display label built in the Import Data chunk) and
# tax_level_key (tax_level_slug, the file-safe version from the Set Parameters
# chunk) are what tell the levels apart once run_multi_tax_levels.R stacks
# the files.
performance_metrics_wide <- bind_rows(train_metrics_wide, test_metrics_wide) %>%
  mutate(
    tax_level     = feature_level,
    tax_level_key = tax_level_slug,
    # target = the NAME of the metadata column being predicted (config
    # dataset.target), not a class label; it lets
    # run_multi_tax_levels.R tell apart runs on different targets. The table
    # has no column called target, so dplyr picks up the global variable.
    target        = target,
    # Use the appropriate task's row/feature count for each split
    n_samples = if_else(
      data_split == "train_benchmark",
      as.integer(task_train$nrow),
      as.integer(if (!is.null(task_test)) task_test$nrow else NA_integer_)
    ),
    n_features = if_else(
      data_split == "train_benchmark",
      as.integer(length(task_train$feature_names)),
      as.integer(if (!is.null(task_test)) length(task_test$feature_names) else NA_integer_)
    )
  ) %>%
  relocate(tax_level, tax_level_key, data_split, target, n_samples, n_features, method, learner_id)

# Long format: one row per (method × split × metric) — easier to filter/plot in
# downstream scripts. Uncertainty travels with it: sd = SD across the outer
# folds (benchmark rows only), ci_low / ci_high = bootstrap 95 % interval
# (test rows only); the other cells are NA.
performance_metrics_long <- performance_metrics_wide %>%
  pivot_longer(all_of(metric_cols), names_to = "metric", values_to = "value") %>%
  left_join(bench_spread %>% mutate(data_split = "train_benchmark") %>% select(method, metric, data_split, sd),
            by = c("method", "metric", "data_split"))
if (!is.null(pred_ci)) {
  performance_metrics_long <- performance_metrics_long %>%
    left_join(pred_ci %>% mutate(data_split = "test_prediction") %>% select(method, metric, data_split, ci_low, ci_high),
              by = c("method", "metric", "data_split"))
} else {
  performance_metrics_long$ci_low <- NA_real_
  performance_metrics_long$ci_high <- NA_real_
}

# Export everything: two summary CSVs, combined wide + long CSVs, and an RDS bundle
# so the whole thing can be loaded in one readRDS() call later.
# benchmark_metrics.csv gets one more column, stand_in_folds: in how many outer
# folds the majority-class stand-in answered for the method
# (preprocessing.learner_fallback; column stand_in of fold_metrics, step 14).
# Above 0, the method's scores are partly the stand-in's. NA when a fold has
# no record ("not recorded": saved before these records existed). Added to the
# exported table only (bench_export: the CSV and the .rds bundle below):
# bench_df itself keeps scores only, because the code above takes every column
# of bench_df but the method names as a metric.
stand_in_folds <- fold_metrics %>%
  group_by(learner_id) %>%
  summarise(
    stand_in_folds = if (any(stand_in == "not recorded")) NA_integer_ else sum(stand_in != "none"),
    .groups = "drop"
  )
bench_export <- bench_df %>% left_join(stand_in_folds, by = "learner_id")
readr::write_csv(bench_export, file.path(metrics_dir, "benchmark_metrics.csv"))
if (!is.null(pred_df)) {
  readr::write_csv(pred_df, file.path(metrics_dir, "test_metrics.csv"))
}
readr::write_csv(performance_metrics_wide, file.path(metrics_dir, "performance_metrics_wide.csv"))
readr::write_csv(performance_metrics_long, file.path(metrics_dir, "performance_metrics_long.csv"))
saveRDS(
  list(
    benchmark_metrics        = bench_export,
    benchmark_spread         = bench_spread,
    test_metrics             = pred_df,   # NULL when no internal test set exists
    test_metrics_ci          = pred_ci,
    performance_metrics_wide = performance_metrics_wide,
    performance_metrics_long = performance_metrics_long
  ),
  file.path(metrics_dir, "performance_metrics.rds")
)

# The folder relative to the run folder ("metrics/"), which step 03 names in
# the report; the full path would only show where the run folder sits on this
# machine.
report_note("Saved metric exports to: ", basename(metrics_dir), "/ in the run folder")
print(performance_metrics_wide)
# ---- End of step code ----
