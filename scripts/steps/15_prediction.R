# =============================================================================
# Step 15 of 19: Prediction
# =============================================================================
# Report section "Prediction". This code was the chunk "prediction" of the former
# notebook analysis/tabflux.qmd; it is copied below unchanged, apart from the
# records of the majority-class stand-in (preprocessing.learner_fallback, see
# "The majority-class stand-in" in R/tabflux_training_helpers.R): each method's
# prediction is checked for answers of the stand-in, which are warned about and
# recorded, and a model read back from its .rds file gets the stand-in of this
# run before its refit.
#
# What it is for
#   Scores every final model once on the internal test set (samples step 09 set
#   aside before feature selection, tuning or the outer folds saw anything): a
#   second estimate next to the benchmark of step 14. A test set has no folds, so
#   a bootstrap (scoring many random resamples of the test samples) gives the
#   uncertainty. With evaluation.test_split = 0 there is no internal test set and
#   the step only prints a note.
#
# Takes in
#   - task_test (made by step 09 Define Task, cut to the selected taxa by step 11
#     if selecting): the reserved samples, or NULL when there are none
#   - learners_best (step 14 Benchmark): the final fitted models, one per method
#   - task_train (step 09, cut like task_test): its class frequencies set the
#     prior correction, and a model missing from learners_best is refit on it
#   - bench_df (step 14): only its column names and their order
#   - bmr_measures, positive_class, fairness_active (step 06); sample_lookup,
#     group_lookup, pta_lookup (step 09); seed, save_dir, metrics_dir,
#     eval_prior_correction, learner_fallback (step 03); methods (step 02)
#   - files: <method>_tuned_learner.rds in the run folder (step 13), read only for
#     a method missing from learners_best; stand_in.csv in the run folder and
#     its outer_fold_NN/ folders (steps 13 and 14), gathered into
#     metrics/stand_in_log.csv
#
# What it does
#   1. No internal test set: prints a note; pred_df and pred_ci stay NULL.
#   2. Otherwise, per method: predicts the reserved samples with its model from
#      learners_best (or reloads the .rds and refits it on task_train with step
#      14's refit seed). With evaluation.prior_correction each label is decided
#      again: every class probability is divided by that class's frequency in
#      task_train and the largest wins. The model's log is checked for answers
#      of the majority-class stand-in (learner_fallback), which are warned about
#      and recorded ("test set").
#   3. summarise_prediction_set() (R/tabflux_prediction_helpers.R) builds the
#      metric table, bootstrap 95 % intervals (1000 resamples) and per-sample,
#      per-group and per-class tables, shaped like step 14's out-of-fold tables.
#      pred_df keeps only the columns bench_df has, in bench_df's order. The
#      tables are printed; the per-sample, per-group and per-class ones are also
#      written (the metric table is written by step 17), and a
#      right/wrong-per-class figure is drawn.
#
# Produces
#   - pred_df (test scores, one row per method) and pred_ci (bootstrap interval
#     per method x metric), both NULL without an internal test set -> step 16
#     Performance Comparison and step 17 Save Metrics (writes test_metrics.csv)
#   - files in the run folder, only with an internal test set:
#     metrics/test_predictions.csv, metrics/test_metrics_by_group.csv (with a
#     group column), metrics/per_class_recall_test.csv,
#     figures/internal_test_by_class.png (and .svg with svglite) -> the user;
#     the rows "test set" of stand_in.csv in the run folder, and
#     metrics/stand_in_log.csv written again -> steps 18 and 19, the user
#   - test_summary, predictions, n_boot: no later step uses them
#   - in the report: the note, or the tables (metrics, intervals for balanced
#     accuracy and AUC, right/wrong counts, per group, per class), any stand-in
#     warnings and one figure
#
# Random numbers
#   Only with an internal test set:
#   - bootstrap: set.seed(seed) before each method's resamples
#     (bootstrap_prediction_metrics(), R/tabflux_prediction_helpers.R), so all
#     methods get the same resamples. It names no generator kind, so it uses the
#     one active at that moment (normally R's default).
#   - fallback refit: set_learner_seed(seed + 200, method, "refit"), as in step 14.
#   - predicting sets no seed: ranger takes one random number per prediction and
#     mlr3 breaks ties between equal class probabilities at random, both from
#     the random state the earlier steps left. Probabilities do not depend on
#     these draws; with evaluation.prior_correction labels are decided again,
#     ties to the first class.
#
# To run it by hand: run steps 01 to 14 first in the same R session; normally
# scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md).
# =============================================================================

# ---- Step code (moved from the notebook chunk "prediction") ----
# Internal test set: score every tuned model on task_test.
# Input: task_test (reserved in the Define Task chunk; NULL when
# evaluation.test_split = 0) and the fitted learners from the Benchmark chunk
# (learners_best), trained on task_train only, so every test sample is new.
# Output: pred_df, one row per method with bench_df's metric columns, read by
# the Performance Comparison plots and the Save Metrics export; pred_ci, the
# bootstrap interval per method x metric; and in metrics_dir
# test_predictions.csv (per sample) and test_metrics_by_group.csv (per group,
# when there is one). All from summarise_prediction_set()
# (R/tabflux_prediction_helpers.R), which also summarises the out-of-fold and
# external sets, so the three tables line up column by column.
pred_df <- NULL
pred_ci <- NULL
test_summary <- NULL
n_boot <- 1000L   # bootstrap resamples for the test-set intervals (enough for a 95 % interval)

if (is.null(task_test)) {
  report_note(
    "No internal test set (evaluation.test_split = 0): skipping held-out prediction. ",
    "See the outer-fold metrics and, if configured, the external test set."
  )
} else {
# Everything from here to the closing brace at the end of the chunk runs only
# when an internal test set exists (task_test is not NULL). The code inside
# is deliberately not indented, so it reads like the rest of the notebook.

# One mlr3 prediction per method. For each: take the fitted learner from
# learners_best (rebuilt by the Benchmark chunk from memory or from the .rds
# files); if it is missing there, load the tuned learner the Train models
# chunk saved and refit it on task_train (a saved TabPFN carries no live
# model). Then predict the reserved samples.
predictions <- list()
for (method in names(methods)) {
  best_model <- learners_best[[method]]
  if (is.null(best_model)) {
    path <- file.path(save_dir, paste0(method, "_tuned_learner.rds"))
    if (!file.exists(path)) {
      cat("SKIP:", method, "- no tuned learner found in memory or disk\n")
      next
    }
    best_model <- readRDS(path)
    if ("unmarshal" %in% names(best_model)) try(best_model$unmarshal(), silent = TRUE)
    set_stand_in(best_model, method, learner_fallback)   # this run's stand-in, as in the Benchmark chunk
    set_learner_seed(seed + 200L, method, "refit")   # same model as the Benchmark chunk's refit
    best_model$train(task_train)
  }
  # Did the majority-class stand-in answer for some or all test samples
  # (learner_fallback)? Warned about and recorded as "test set"; otherwise an
  # older record of it is cleared (report_stand_in_answer(),
  # R/tabflux_training_helpers.R).
  rows_before <- log_rows(best_model)
  predictions[[method]] <- best_model$predict(task_test)
  report_stand_in_answer(best_model, rows_before, method, "test set", task_test$nrow, save_dir)
  if (eval_prior_correction) predictions[[method]] <- apply_prior_correction(predictions[[method]], task_train$truth())
}

# Every answer of the stand-in so far, test set included, in one table
# (metrics/stand_in_log.csv).
gather_stand_in_log(save_dir, metrics_dir, names(methods))

# Summarise the prediction set: metrics + bootstrap interval, per-sample
# table, per-group table. group_lookup / pta_lookup are keyed by task row id,
# which the reserved samples kept, so groups and PTA groups resolve directly.
test_summary <- summarise_prediction_set(
  predictions, measures = bmr_measures, sample_lookup = sample_lookup, group_lookup = group_lookup,
  n_boot = n_boot, seed = seed, task = task_test, positive_class = positive_class,
  fairness_active = fairness_active, pta_lookup = pta_lookup
)
# pred_df keeps exactly bench_df's columns (same order) so the comparison and
# export chunks can put the two side by side; the sample count is printed.
pred_df <- test_summary$metrics[, intersect(names(bench_df), names(test_summary$metrics))]
pred_ci <- test_summary$ci
cat(sprintf("\nInternal test set: %d samples\n", task_test$nrow))
print(pred_df %>% select(-learner_id))
cat("\nBootstrap 95 % intervals (balanced accuracy, AUC):\n")
print(pred_ci %>% filter(metric %in% c("balanced accuracy", "auc")) %>%
        select(method, metric, estimate, ci_low, ci_high))

# Right / wrong tally per method, then the per-sample export.
print(test_summary$samples %>% count(method, match) %>%
        group_by(method) %>% mutate(ratio = round(n / sum(n), 2)) %>% ungroup())
readr::write_csv(test_summary$samples, file.path(metrics_dir, "test_predictions.csv"))

# Per-group table (whole groups were reserved under LODO): the internal
# counterpart of the LODO table and of the external per-group table.
if (!is.null(test_summary$by_group)) {
  cat("\nInternal test metrics per group:\n")
  print(test_summary$by_group %>% select(method, group, n, `balanced accuracy`, any_of("auc")))
  readr::write_csv(test_summary$by_group, file.path(metrics_dir, "test_metrics_by_group.csv"))
}

# Per-class recall on the reserved samples, in the same shape as the
# out-of-fold table above, so the two can be read side by side.
if (!is.null(test_summary$by_class)) {
  cat("\nPer-class recall, internal test set:\n")
  print(test_summary$by_class, row.names = FALSE)
  readr::write_csv(test_summary$by_class, file.path(metrics_dir, "per_class_recall_test.csv"))
}

show_and_save_figure(
  plot_prediction_by_class(test_summary$samples, class_levels = task_test$class_names,
                           title = "Internal test predictions by class and method"),
  "internal_test_by_class", save_dir)

}  # end of the if-block skipped when there is no internal test set (task_test NULL)
# ---- End of step code ----
