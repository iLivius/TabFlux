# =============================================================================
# Step 17 of 19: Save Metrics
# =============================================================================
# Why this step
#   Saves the scores of steps 14 (benchmark, mean over the outer folds) and
#   15 (internal test set) in metrics/ of the run folder. The wide and long
#   tables stand on their own: every row names the taxonomic level and the
#   target column and gives the numbers of samples and taxa. The long table
#   adds the scores' uncertainty; the wrapper (scripts/run_multi_tax_levels.R)
#   stacks it across levels to compare them. No new scores are computed here.
#
# Takes in
#   - step 03: target, tax_level_slug, metrics_dir
#   - step 05: feature_level
#   - step 09, or step 11 if it selects taxa: task_train, task_test
#   - step 14: bench_df, bench_spread, fold_metrics
#   - step 15: pred_df, pred_ci (both NULL without an internal test set)
#   - files read: none
# What it does
#   1. Stacks the benchmark and test rows into one wide table (one row per
#      method x split) and adds the level, target and count columns.
#   2. Reshapes it into a long table (one row per method x split x metric)
#      and adds the uncertainty: SD across folds, or bootstrap interval.
#   3. Writes the files below (the benchmark table with one more column,
#      stand_in_folds), then prints a note and the wide table.
# Produces
#   - metrics/performance_metrics_long.csv -> the wrapper, which stops if it
#     is missing and stacks every level's copy into
#     performance_metrics_all_tax_levels.csv
#   - metrics/benchmark_metrics.csv, test_metrics.csv (only with a test set),
#     performance_metrics_wide.csv, performance_metrics.rds (every table
#     above plus bench_spread and pred_ci, as one R list) -> the user
#   - performance_metrics_wide, performance_metrics_long, bench_export (and
#     the objects made on the way): no later step uses them
#   - In the report: a note naming the metrics folder, and the wide table
# Run by hand: run steps 01 to 16 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs all 19.
# Former notebook chunk: "save metrics" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# metrics/ normally exists already (step 03 makes it); this only makes sure.
dir.create(metrics_dir, recursive = TRUE, showWarnings = FALSE)

# Tag each table's rows with where their scores come from (column data_split),
# so both kinds can share one table. bench_df (step 14): each metric's mean
# over the outer folds, one row per method. pred_df (step 15): the scores on
# the internal test set; NULL without a test set (evaluation.test_split = 0,
# the default), and then only the benchmark rows are exported.
train_metrics_wide <- bench_df %>%
  mutate(data_split = "train_benchmark")   # mean over outer folds (step 14)

if (!is.null(pred_df)) {
  # Metric columns: those both tables have, without the method names
  # (method, learner_id).
  metric_cols <- setdiff(intersect(names(bench_df), names(pred_df)), c("method", "learner_id"))
  test_metrics_wide <- pred_df %>%
    mutate(data_split = "test_prediction")   # internal test set (step 15)
} else {
  # No test set: every bench_df column but method and learner_id.
  metric_cols <- setdiff(names(bench_df), c("method", "learner_id"))
  test_metrics_wide <- NULL
}

# One wide table, one row per method x split, with the columns that say what
# the scores belong to. tax_level (feature_level, step 05: the level's label,
# "ASV", "SGB", "genus", ...) and tax_level_key (tax_level_slug, step 03: its
# file-safe form, "asv", "sgb", "genus", ...) keep the levels apart once the
# wrapper stacks them.
performance_metrics_wide <- bind_rows(train_metrics_wide, test_metrics_wide) %>%
  mutate(
    tax_level     = feature_level,
    tax_level_key = tax_level_slug,
    # target = the NAME of the metadata column being predicted (config
    # dataset.target), not a class label. Inside mutate() a name without
    # quotes means a column if the table has one; it has no column called
    # target, so this is the R variable target from step 03.
    target        = target,
    # Samples and taxa behind each row, the only use of the tasks here
    # (step 09; step 11 cuts them to the selected taxa if it selects):
    # task_train for benchmark rows (the samples the outer folds split; with
    # feature selection, the taxa step 11 kept for the final models, while
    # nested folds select their own) and task_test for test rows (NULL
    # without an internal test set).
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

# Long table, one row per method x split x metric: the shape the wrapper
# stacks, and easy to filter or plot. Uncertainty: sd = SD across the outer
# folds (benchmark rows, from bench_spread, step 14); ci_low / ci_high =
# bootstrap 95 % interval (test rows, from pred_ci, step 15). Cells that do
# not apply stay empty (NA), as do sd and ci_low / ci_high of the fairness
# gaps (a score's highest minus lowest value across the dataset.pta groups;
# binary target only): bench_spread and pred_ci leave the gaps out.
performance_metrics_long <- performance_metrics_wide %>%
  pivot_longer(all_of(metric_cols), names_to = "metric", values_to = "value") %>%
  left_join(bench_spread %>% mutate(data_split = "train_benchmark") %>% select(method, metric, data_split, sd),
            by = c("method", "metric", "data_split"))
if (!is.null(pred_ci)) {
  performance_metrics_long <- performance_metrics_long %>%
    left_join(pred_ci %>% mutate(data_split = "test_prediction") %>% select(method, metric, data_split, ci_low, ci_high),
              by = c("method", "metric", "data_split"))
} else {
  # No test set: empty interval columns, so the long table has the same
  # columns with or without one.
  performance_metrics_long$ci_low <- NA_real_
  performance_metrics_long$ci_high <- NA_real_
}

# stand_in_folds: per method, in how many outer folds the majority-class
# stand-in (a model that ignores the taxa; preprocessing.learner_fallback)
# answered instead of the learner, for some or all test samples. Read from
# fold_metrics (step 14: one row per method x outer fold), of which only
# learner_id and stand_in are used. Above 0, the method's benchmark scores
# are partly the stand-in's. NA when one of its folds is "not
# recorded" (a resumed fold whose saved predictions have no stand-in record).
# Only the exported copy, bench_export, gets the column: bench_df keeps
# scores only, as the code above takes every bench_df column but method and
# learner_id as a metric.
stand_in_folds <- fold_metrics %>%
  group_by(learner_id) %>%
  summarise(
    stand_in_folds = if (any(stand_in == "not recorded")) NA_integer_ else sum(stand_in != "none"),
    .groups = "drop"
  )
bench_export <- bench_df %>% left_join(stand_in_folds, by = "learner_id")

# Write the tables to metrics/; test_metrics.csv only with an internal test
# set. The .rds bundle loads them all in one readRDS() call (its test entries
# are NULL without a test set).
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

# The note gives the folder relative to the run folder (step 03's note named
# the run folder): a full path would only show where the run folder sits on
# this machine. Then the wide table, for the report.
report_note("Saved metric exports to: ", basename(metrics_dir), "/ in the run folder")
# Printed as a plain data.frame: a tibble is cut to the console width and
# would show only the first columns (level, split, target, counts), none of
# the scores; a data.frame wraps every column onto further lines.
print(as.data.frame(performance_metrics_wide), row.names = FALSE)
# ---- End of step code ----
