# =============================================================================
# Step 15 of 19: Prediction
# =============================================================================
# Why this step
#   Step 14 scores the models on outer folds of the training samples. The
#   internal test set is a second, separate estimate: samples that step 09 set
#   aside before feature selection, tuning or any fold saw them, predicted
#   once by each final model (step 16 compares the two estimates). A single
#   test set has no folds, so a bootstrap gives each metric a 95 % interval
#   (not the fairness gaps). With evaluation.test_split = 0 (the default) the
#   step only prints a note.
#
# Takes in
#   - step 02: methods
#   - step 03: seed, save_dir, metrics_dir, learner_fallback, eval_prior_correction
#   - step 06: bmr_measures, fairness_active, positive_class
#   - step 09: task_train, task_test, sample_lookup, group_lookup, pta_lookup
#   - step 11 (when selecting): task_train, task_test cut to the selected taxa
#   - step 14: learners_best, bench_df
#   - files: <method>_tuned_learner.rds (step 13), stand_in.csv (steps 13, 14)
# What it does
#   1. Per method: predicts task_test with its final model, checks whether the
#      majority-class stand-in (learner_fallback) answered, and with
#      evaluation.prior_correction decides each label again.
#   2. summarise_prediction_set() scores the predictions: metrics, bootstrap
#      intervals, per-sample, per-group and per-class tables, shaped like
#      step 14's out-of-fold tables. Prints the tables and draws one figure.
# Produces
#   - pred_df (test scores in bench_df's columns, one row per method) and
#     pred_ci (bootstrap interval per method x metric), NULL without a test set
#     -> step 16 (figures) and step 17 (test_metrics.csv, other exports)
#   - files, only with a test set: metrics/test_predictions.csv,
#     metrics/test_metrics_by_group.csv (with dataset.group),
#     metrics/per_class_recall_test.csv, metrics/stand_in_log.csv,
#     figures/internal_test_by_class.png (and .svg with svglite) -> the user;
#     rows "test set" in stand_in.csv -> steps 18 and 19, which rewrite the log
#   - test_summary, predictions, n_boot -> no later step
#   - In the report: the note, or the tables, stand-in warnings and the figure
# Random numbers (only with an internal test set): the bootstrap calls
#   set.seed(seed) before each method; a model refit from its .rds gets step
#   14's refit seed; the predictions set no seed. Details at each block.
# Run by hand: run steps 01 to 14 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs all 19.
# Former notebook chunk: "prediction" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# The results start as NULL and stay so without an internal test set; steps
# 16 and 17 then skip their test-set parts.
pred_df <- NULL
pred_ci <- NULL
test_summary <- NULL
n_boot <- 1000L   # bootstrap resamples for the test-set intervals (enough for a 95 % interval)

# task_test (step 09) holds the reserved samples. It is NULL with
# evaluation.test_split = 0 (the default): no internal test set, one note in
# the report.
if (is.null(task_test)) {
  report_note(
    "No internal test set (evaluation.test_split = 0): skipping held-out prediction. ",
    "See the outer-fold metrics and, if configured, the external test set."
  )
} else {
# Everything from here to the closing brace at the end of the step runs only
# with an internal test set (task_test not NULL). The block is not indented;
# its closing brace is the last line of code.

# One mlr3 prediction per method: true class, predicted class and class
# probabilities of every reserved sample. The final models of step 14
# (learners_best, one per method) were fitted on task_train, the training
# samples, only, so every test sample is new to them.
predictions <- list()
for (method in names(methods)) {
  best_model <- learners_best[[method]]
  # Only for a method missing from learners_best (step 14 normally fits every
  # method or stops the run): read the model step 13 saved (no file: the
  # method is skipped), unpack it (MLP models are saved packed), set this
  # run's stand-in and refit it on task_train (a saved TabPFN carries no live
  # model) with step 14's refit seed, so it is the model step 14 would fit.
  if (is.null(best_model)) {
    path <- file.path(save_dir, paste0(method, "_tuned_learner.rds"))
    if (!file.exists(path)) {
      cat("SKIP:", method, "- no tuned learner found in memory or disk\n")
      next
    }
    best_model <- readRDS(path)
    if ("unmarshal" %in% names(best_model)) try(best_model$unmarshal(), silent = TRUE)
    set_stand_in(best_model, learner_fallback)   # this run's learner_fallback, not the saved one
    set_learner_seed(seed + 200L, method, "refit")   # step 14's refit seed
    best_model$train(task_train)
  }
  # Check for answers of the majority-class stand-in (with
  # preprocessing.learner_fallback, a model that ignores the taxa answers when
  # a learner's fit or prediction fails). log_rows() notes the length of the
  # model's log just before the prediction, so only the rows it adds are read.
  # An answer is warned about and recorded as "test set" in the run folder's
  # stand_in.csv; with none, an older such row is removed
  # (report_stand_in_answer(), R/tabflux_training_helpers.R).
  rows_before <- log_rows(best_model)
  # No seed here: ranger draws one random number per prediction, and mlr3
  # breaks ties between equal class probabilities at random, from the state
  # earlier steps left. The probabilities never depend on these draws.
  predictions[[method]] <- best_model$predict(task_test)
  report_stand_in_answer(best_model, rows_before, method, "test set", task_test$nrow, save_dir)
  # Class-prior correction (evaluation.prior_correction, on by default): each
  # class probability is divided by that class's share of task_train and the
  # largest wins. Without it the most common class wins most close calls; with
  # it the labels favour balanced accuracy, the headline metric. Probabilities
  # are unchanged; a tie goes to the first class (apply_prior_correction(),
  # R/tabflux_training_helpers.R).
  if (eval_prior_correction) predictions[[method]] <- apply_prior_correction(predictions[[method]], task_train$truth())
}

# Every answer of the stand-in in this run so far, test set included, in one
# table: metrics/stand_in_log.csv, gathered from stand_in.csv in the run
# folder and in its outer_fold_NN/ folders (gather_stand_in_log()). Steps 18
# and 19 gather it again after their own checks.
gather_stand_in_log(save_dir, metrics_dir, names(methods))

# Score each method with the benchmark's measures (bmr_measures, step 06) and
# build the per-sample, per-group and per-class tables:
# summarise_prediction_set() (R/tabflux_prediction_helpers.R), which step 14
# also uses for its out-of-fold predictions, so the tables line up column by
# column. Sample names, groups and protected-attribute groups are looked up by
# task row id (sample_lookup, group_lookup, pta_lookup from step 09), which
# the reserved samples kept.
# Fairness gaps (metric differences between dataset.pta groups) are scored
# only when fairness_active (step 06: two-class target with dataset.pta).
# They treat positive_class as the positive class: dataset.positive_class
# (read in step 03), or the minority class step 06 picks when that is empty.
# A PTA group counts in a gap only with at least fairness_min_class_n (5)
# distinct test samples of the class involved (R/tabflux_scoring_helpers.R),
# so on a small test set the gaps are often NA.
# Bootstrap (bootstrap_prediction_metrics(), same file): the test samples are
# redrawn with replacement and rescored n_boot times. It calls set.seed(seed)
# before each method, so all methods get the same redraws, and names no
# random-number generator type, so R's active one is used (normally the
# default). The intervals cover the base metrics, not the fairness gaps.
test_summary <- summarise_prediction_set(
  predictions, measures = bmr_measures, sample_lookup = sample_lookup, group_lookup = group_lookup,
  n_boot = n_boot, seed = seed, task = task_test, positive_class = positive_class,
  fairness_active = fairness_active, pta_lookup = pta_lookup
)
# pred_df keeps the columns it shares with bench_df (step 14's benchmark
# table, read here only for its column names and their order), in bench_df's
# order, so steps 16 and 17 can set test and benchmark scores side by side.
# Printed with the number of test samples, then the intervals of balanced
# accuracy and, on two-class targets, AUC.
pred_df <- test_summary$metrics[, intersect(names(bench_df), names(test_summary$metrics))]
pred_ci <- test_summary$ci
cat(sprintf("\nInternal test set: %d samples\n", task_test$nrow))
print(pred_df %>% select(-learner_id))
cat("\nBootstrap 95 % intervals (balanced accuracy, AUC):\n")
print(pred_ci %>% filter(metric %in% c("balanced accuracy", "auc")) %>%
        select(method, metric, estimate, ci_low, ci_high))

# Right / wrong counts per method and their share (ratio), then the per-sample
# table -> metrics/test_predictions.csv (sample, group, true and predicted
# class, class probabilities, right or wrong).
print(test_summary$samples %>% count(method, match) %>%
        group_by(method) %>% mutate(ratio = round(n / sum(n), 2)) %>% ungroup())
readr::write_csv(test_summary$samples, file.path(metrics_dir, "test_predictions.csv"))

# Per-group scores, only with dataset.group (a group with fewer than two test
# samples is left out). The split reserved whole groups (step 09), so each row
# scores a group the models never saw: the internal counterpart of step 14's
# metrics/lodo_metrics.csv and of step 18's external per-group table.
if (!is.null(test_summary$by_group)) {
  cat("\nInternal test metrics per group:\n")
  print(test_summary$by_group %>% select(method, group, n, `balanced accuracy`, any_of("auc")))
  readr::write_csv(test_summary$by_group, file.path(metrics_dir, "test_metrics_by_group.csv"))
}

# Per-class recall: for each true class, the share of its samples each method
# put in it, and up to two classes the best method here mistook it for.
# Balanced accuracy is the mean of these recalls, so this shows which classes
# a model gets right. Same shape as step 14's metrics/per_class_recall_oof.csv.
if (!is.null(test_summary$by_class)) {
  cat("\nPer-class recall, internal test set:\n")
  print(test_summary$by_class, row.names = FALSE)
  readr::write_csv(test_summary$by_class, file.path(metrics_dir, "per_class_recall_test.csv"))
}

# Figure: right and wrong predictions as a share of each true class, one panel
# row per method -> figures/internal_test_by_class.png (and .svg with svglite).
show_and_save_figure(
  plot_prediction_by_class(test_summary$samples, class_levels = task_test$class_names,
                           title = "Internal test predictions by class and method"),
  "internal_test_by_class", save_dir)

}  # end of the if-block skipped when there is no internal test set (task_test NULL)
# ---- End of step code ----
