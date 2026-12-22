# =============================================================================
# Prediction-set and feature-importance helpers (R/tabflux_prediction_helpers.R)
# =============================================================================
# Why: a model is judged on samples it never learned from. TabFlux has three
#   such "prediction sets" (one mlr3 prediction per method each), summarised
#   with the same functions so their tables and plots line up with the
#   benchmark table:
#     out-of-fold - step 14's outer folds pooled: every training sample
#                   predicted by a model that did not see it (repeated
#                   designs: once per repeat that tested it);
#     internal    - the reserved test split (evaluation.test_split > 0),
#                   predicted by the final models in step 15;
#     external    - the independent test set (input.test_*), predicted by the
#                   final models in step 18, which builds its own per-sample
#                   and metric tables and calls bootstrap_prediction_metrics(),
#                   per_class_recall_table() and plot_dumbbell() directly.
#   A test set is scored once, so its uncertainty comes from a bootstrap; the
#   out-of-fold set has the fold-to-fold spread instead. Scores come from
#   R/tabflux_scoring_helpers.R, so a number means the same in every table.
#   The second half serves step 19's feature importance (iml's SHAP and
#   permutation importance): the prediction function iml calls, the worker
#   processes that share out the work, and the reuse of saved SHAP values.
#   The functions sent to worker processes are built here and carry their own
#   objects, so they give the same values in any R process.
# Used by: steps 14, 15, 16, 18 and 19 (scripts/steps/); loaded by step 02;
#   tested by tests/test_prediction_helpers.R (the stand-in reports also by
#   tests/test_training_helpers.R).
# Main functions (calling steps in brackets):
#   pool_outer_predictions()       outer folds -> one prediction (14)
#   majority_fold_label()          one label per sample from its folds (14)
#   summarise_prediction_set()     every table of one prediction set (14, 15)
#   bootstrap_prediction_metrics() 95 % interval of one test set (15, 18)
#   per_class_recall_table()       recall per class, confusions (14, 15, 18)
#   pooled_balanced_accuracy_note() pooled vs per-fold balanced accuracy (14)
#   fold_metric_spread()           mean and SD per metric over the folds (14)
#   fold_mean_problems()           folds whose fold means mislead: warning/note (14)
#   roc_curves_by_fold(), calibration_curve_points()  curve points (14)
#   plot_prediction_by_class(), plot_dumbbell()  the plots (14, 15, 16, 18)
#   build_predict_probabilities()  the prediction function iml calls (19)
#   cache_reference_predictions()  one stored prediction for iml's repeats (19)
#   build_explain_sample()         SHAP values of one sample, any R process (19)
#   with_importance_workers()      starts and always stops the workers (19)
#   saved_shap_matches()           may saved SHAP values be reused? (19)
#   also for step 19: collect_stand_in_rows(), stored_reference_prediction(),
#   importance_worker_count(), shap_fits_in_workers(), shap_model_identity()
# Terms: worker process = a background R process the future package starts to
#   run part of the work in parallel; it gets only what is sent to it.
#   Stand-in = the majority-class stand-in (preprocessing.learner_fallback):
#   it answers when a learner's fit or prediction fails, and for samples the
#   learner returns without probabilities.
#   R learners = every learner except mlp and tabpfn, whose fitted models
#   live outside R; step 19 uses worker processes for the R learners only.
# =============================================================================


# ── Pooling the outer folds ───────────────────────────────────────────────────

# Pool one method's outer-fold predictions into a single prediction: the
# out-of-fold set of step 14 (roc_curves_by_fold() below also calls it).
# Input:  outer_results – run_outer_evaluation()'s table (step 14; one row per
#                         learner x fold, `prediction` holding that fold's mlr3
#                         prediction of its test part);
#         learner_id    – the method to pool ("ranger", "tabpfn", ...).
# Output: one PredictionClassif over all folds' test parts. Under cv / lodo /
#         loo each sample appears once, under repeated_cv / subsampling once
#         per repeat that tested it. Duplicates are kept: they are different
#         predictions from different models.
pool_outer_predictions <- function(outer_results, learner_id) {
  # This method's folds; a single fold needs no joining.
  rows <- which(outer_results$learner_id == learner_id)
  if (!length(rows)) stop("No outer-fold predictions for learner '", learner_id, "'.")
  preds <- outer_results$prediction[rows]
  if (length(preds) == 1) return(preds[[1]])
  # mlr3's c() joins the folds' predictions into one.
  do.call(c, c(preds, list(keep_duplicates = TRUE)))
}

# One label per sample from the labels its outer folds gave it: the label of
# predictions.csv and of the prediction overview in step 14 (with
# evaluation.prior_correction on, the default).
# Under cv, lodo and loo each sample is tested once, so it has one label and
# that label is returned. Under repeated_cv and subsampling a sample can be
# tested several times, and the label most of its folds gave wins. When two
# or more classes share the top count (e.g. one fold said "Healthy", one
# "Diseased"), the averaged probability decides, with the same rule each fold
# used for its own label: the tied class with the largest mean probability
# divided by its class weight. A plain table() + which.max() would send every
# tie to the class whose name comes first in the alphabet, whatever the
# probabilities said.
# Input:  fold_labels  - the labels the sample got, one per fold that tested
#                        it (character);
#         mean_prob    - the sample's probability of each class, averaged over
#                        those folds, named by class (no "prob." prefix);
#         class_weight - one number per class, named by class: the class's
#                        share of the training samples under the class-prior
#                        correction (class_prior_threshold(),
#                        R/tabflux_training_helpers.R), or 1 for every class
#                        without it. For two classes the rule then comes down
#                        to P(positive) >= its training share (or 0.5).
# Output: one class name (character).
majority_fold_label <- function(fold_labels, mean_prob, class_weight) {
  # Count the folds per label; keep every label with the top count.
  votes <- table(as.character(fold_labels))
  top_classes <- names(votes)[votes == max(votes)]
  if (length(top_classes) == 1) {
    return(top_classes)
  }
  # A tie: score each tied class by its mean probability over its weight. A
  # missing probability counts as the lowest score, so it never wins; if
  # every score is missing, or two scores are exactly equal, which.max()
  # takes the first of them in sorted order.
  tie_score <- mean_prob[top_classes] / class_weight[top_classes]
  tie_score[is.na(tie_score)] <- -Inf
  top_classes[which.max(tie_score)]
}


# ── Per-sample table ──────────────────────────────────────────────────────────

# Flatten one prediction into a plain table, one row per predicted sample.
# Called by summarise_prediction_set() below, once per method.
# Input:  pred          – an mlr3 PredictionClassif;
#         method        – the method key, written into every row;
#         sample_lookup – data.frame(row_id, Sample) from step 09, to restore
#                         sample names (NULL = leave NA);
#         group_lookup  – named vector task row id -> group (dataset.group:
#                         study, site, batch), from step 09 (NULL = no group).
# Output: data.frame with method, row_id, Sample, group, truth, response, one
#         prob.<class> column per class, and match (TRUE = right). Stacked
#         over the methods, steps 14 and 15 write it to
#         metrics/oof_predictions.csv and metrics/test_predictions.csv;
#         plot_prediction_by_class() draws it.
prediction_sample_table <- function(pred, method, sample_lookup = NULL, group_lookup = NULL) {
  # mlr3's prediction as a table: row_ids, truth, response, prob.<class>.
  dt <- as.data.frame(data.table::as.data.table(pred), check.names = FALSE)
  out <- data.frame(
    method = method,
    row_id = dt$row_ids,
    Sample = if (is.null(sample_lookup)) NA_character_ else
      sample_lookup$Sample[match(dt$row_ids, sample_lookup$row_id)],
    group = if (is.null(group_lookup)) NA_character_ else
      unname(group_lookup[as.character(dt$row_ids)]),
    truth = dt$truth,
    response = dt$response,
    stringsAsFactors = FALSE
  )
  # Each class's probability column as it is, then right or wrong.
  prob_cols <- grep("^prob\\.", names(dt), value = TRUE)
  for (col in prob_cols) out[[col]] <- dt[[col]]
  out$match <- out$truth == out$response
  out
}


# ── Bootstrap interval for a single test set ──────────────────────────────────

# Bootstrap percentile interval for one test set. A test set is scored once, so
# it has no fold-to-fold spread: resample its samples with replacement,
# rescore, take the 2.5 / 97.5 percentiles. This is uncertainty about the
# ESTIMATE on this test set, not about how the model would do on another group.
# Input:  pred     – an mlr3 PredictionClassif (any prediction set);
#         measures – bmr_measures (step 06; ids or Measure objects);
#         n_boot   – resamples (1000 is plenty for a 95 % interval);
#         seed     – set before the resampling (steps 15 and 18 pass the run
#                    seed, execution.seed), so a rerun gives the same interval.
# Output: data.frame(metric, estimate, ci_low, ci_high, n_boot_valid): the
#         estimate on the full set and its interval. n_boot_valid counts the
#         resamples where the metric was defined – one that drew a single
#         class has no AUC and is skipped.
# Used by summarise_prediction_set() (step 15) and by step 18 directly.
bootstrap_prediction_metrics <- function(pred, measures, n_boot = 1000L, seed = 42L) {
  # The estimate: every metric on the full set.
  measures <- normalize_mlr_measures(measures)
  point <- score_base_metrics(pred, measures)
  # The prediction as plain columns and a probability matrix (one column per
  # class), the parts each resample is rebuilt from.
  dt <- data.table::as.data.table(pred)
  n <- nrow(dt)
  prob_cols <- grep("^prob\\.", names(dt), value = TRUE)
  prob_mat <- as.matrix(dt[, prob_cols, with = FALSE])
  colnames(prob_mat) <- sub("^prob\\.", "", prob_cols)

  # One row per resample, one column per metric; a skipped resample stays NA.
  # Each resample draws n samples with replacement and is scored as a new
  # mlr3 prediction.
  set.seed(as.integer(seed))
  boot <- matrix(NA_real_, nrow = n_boot, ncol = length(point),
                 dimnames = list(NULL, names(point)))
  for (b in seq_len(n_boot)) {
    idx <- sample.int(n, n, replace = TRUE)
    if (length(unique(dt$truth[idx])) < 2) next   # one class only: AUC & co undefined
    pred_b <- mlr3::PredictionClassif$new(
      row_ids = seq_len(n),
      truth = dt$truth[idx],
      response = dt$response[idx],
      prob = prob_mat[idx, , drop = FALSE]
    )
    boot[b, ] <- score_base_metrics(pred_b, measures)
  }
  # The 2.5 and 97.5 percentiles of each metric over the valid resamples.
  ci <- apply(boot, 2, stats::quantile, probs = c(0.025, 0.975), na.rm = TRUE)
  data.frame(
    metric = names(point),
    estimate = unname(point),
    ci_low = unname(ci[1, ]),
    ci_high = unname(ci[2, ]),
    n_boot_valid = unname(colSums(!is.na(boot))),
    stringsAsFactors = FALSE
  )
}


# ── One summary for any prediction set ────────────────────────────────────────

# Everything the report shows about one prediction set, for every method:
# step 14 (out-of-fold set; n_boot = 0, the fold spread gives the uncertainty)
# and step 15 (internal test set).
# Input:  preds          – named list, method key -> PredictionClassif;
#         measures       – bmr_measures (step 06);
#         sample_lookup, group_lookup – as in prediction_sample_table();
#         n_boot, seed   – bootstrap settings (n_boot = 0 skips the interval);
#         task, positive_class, fairness_active, pta_lookup – passed to
#                          score_prediction_metrics() for the fairness gaps
#                          between the groups of the protected attribute
#                          (PTA: dataset.pta, binary targets only); NA unless
#                          the rows fall into at least two such groups.
# Output: list(
#   metrics  – one row per method: method, learner_id, n, then metrics under
#              readable names ("balanced accuracy", ...), in the benchmark
#              table's shape;
#   ci       – long: method, learner_id, metric, estimate, ci_low, ci_high
#              (NULL when n_boot = 0);
#   samples  – the per-sample tables of all methods stacked;
#   by_group – one row per method x group with n (NULL without groups); the
#              counterpart of step 14's per-group (LODO) table; step 15
#              writes it to metrics/test_metrics_by_group.csv;
#   by_class – one row per true class with each method's recall and the
#              classes it is confused with, from per_class_recall_table()
#              on the stacked per-sample tables).
summarise_prediction_set <- function(preds, measures, sample_lookup = NULL, group_lookup = NULL,
                                     n_boot = 1000L, seed = 42L, task = NULL,
                                     positive_class = "", fairness_active = FALSE,
                                     pta_lookup = NULL) {
  # One list per output table, filled method by method.
  measures <- normalize_mlr_measures(measures)
  metric_rows <- list(); ci_rows <- list(); sample_rows <- list(); group_rows <- list()

  for (method in names(preds)) {
    pred <- preds[[method]]
    n_pred <- length(pred$row_ids)

    # The metrics, in the benchmark table's columns, with the sample count.
    scores <- score_prediction_metrics(
      pred, measures = measures, task = task, positive_class = positive_class,
      fairness_active = fairness_active, pta_lookup = pta_lookup
    )
    metric_rows[[method]] <- cbind(data.frame(learner_id = method, n = n_pred), scores)

    # Bootstrap interval of every metric (not for the out-of-fold set).
    if (n_boot > 0) {
      ci <- bootstrap_prediction_metrics(pred, measures, n_boot = n_boot, seed = seed)
      ci$learner_id <- method
      ci_rows[[method]] <- ci
    }

    # One row per predicted sample: name, group, truth, answer, right or wrong.
    samples <- prediction_sample_table(pred, method, sample_lookup, group_lookup)
    sample_rows[[method]] <- samples

    # Per-group scores: fewer than two samples cannot support a metric. A group
    # with one class only gets accuracy, balanced accuracy and logloss, but NaN
    # for AUC, PR-AUC and the rates that need the other class (specificity, or
    # recall and F1). Each group's samples become a new mlr3 prediction; their
    # prob.<class> columns become a probability matrix with the class names as
    # column names.
    if (!is.null(group_lookup)) {
      groups <- samples$group
      for (g in sort(unique(stats::na.omit(groups)))) {
        in_g <- which(groups == g)
        if (length(in_g) < 2) next
        pred_g <- mlr3::PredictionClassif$new(
          row_ids = seq_along(in_g),
          truth = samples$truth[in_g],
          response = samples$response[in_g],
          prob = as.matrix(samples[in_g, grep("^prob\\.", names(samples)), drop = FALSE]) |>
            (\(m) { colnames(m) <- sub("^prob\\.", "", colnames(m)); m })()
        )
        group_rows[[paste(method, g)]] <- cbind(
          data.frame(learner_id = method, group = g, n = length(in_g)),
          as.data.frame(as.list(score_base_metrics(pred_g, measures)))
        )
      }
    }
  }

  # Stack one table's per-method rows into the benchmark table's shape:
  # display label in `method`, readable metric names, numbers rounded to 4
  # decimals; NULL when there are no rows.
  tidy <- function(df) {
    if (!length(df)) return(NULL)
    df <- dplyr::bind_rows(df)
    df$method <- recode_method_labels(df$learner_id)
    df <- dplyr::rename_with(df, label_measure_name)
    df <- dplyr::mutate(df, dplyr::across(dplyr::where(is.numeric), ~ round(.x, 4)))
    dplyr::relocate(df, method, learner_id)
  }

  # The interval table gets the same method labels and metric names.
  ci_df <- if (length(ci_rows)) dplyr::bind_rows(ci_rows) else NULL
  if (!is.null(ci_df)) {
    ci_df$method <- recode_method_labels(ci_df$learner_id)
    ci_df$metric <- label_measure_name(ci_df$metric)
    ci_df <- dplyr::relocate(ci_df, method, learner_id, metric)
  }

  all_samples <- dplyr::bind_rows(sample_rows)
  list(
    metrics = tidy(metric_rows),
    ci = ci_df,
    samples = all_samples,
    by_group = tidy(group_rows),
    by_class = per_class_recall_table(all_samples)
  )
}


# ── Per-class recall ──────────────────────────────────────────────────────────

# Per-class recall, one column per method, plus what each class is mistaken for.
# Why: balanced accuracy is the mean of the per-class recalls, so the single
# number hides which classes a model gets. On unbalanced data a model can score
# well on plain accuracy by answering with the majority class and never get the
# smallest class right; this table shows it. The confusion column says where
# the misses went, often the biologically interesting part (a fermented food
# called by its unfermented neighbour, say).
# Input:  samples          - per-sample predictions with columns method, truth
#                            and response: summarise_prediction_set()$samples
#                            (steps 14, 15) or step 18's external predictions.
#                            Rows without a truth label or answer are dropped.
#         reference_method - the method the `confused_with` column describes.
#                            Default: the highest mean recall, i.e. the best on
#                            this set by balanced accuracy.
#         n_confusions     - how many wrong classes to name per row.
# Output: data.frame(class, n, one recall column per method (display label),
#         confused_with), the classes the reference method fails on last, then
#         a row "mean (pooled balanced accuracy)"; NULL when there is nothing
#         to count. That mean is the balanced accuracy of the POOLED
#         predictions of the set. On a test set (steps 15, 18) that is the
#         set's balanced accuracy. On the out-of-fold set (step 14) the
#         benchmark table instead averages the per-fold balanced accuracies,
#         and the two differ when the folds differ in size or in class
#         make-up: each fold counts the same whatever its size, and a fold
#         scores only the classes present in its test part, each with the same
#         weight however few samples it has there (common with grouped folds
#         on multi-class targets). They agree only when every class has the
#         same number of samples in every fold's test part. Steps 14, 15 and
#         18 write it to metrics/per_class_recall_oof.csv, _test.csv and
#         _external.csv.
per_class_recall_table <- function(samples, reference_method = NULL, n_confusions = 2L) {
  # Nothing to count without rows or without the three columns.
  needed <- c("method", "truth", "response")
  if (is.null(samples) || !nrow(samples) || !all(needed %in% names(samples))) return(NULL)

  # Prediction-only samples (no label) cannot contribute to a recall.
  keep <- !is.na(samples$truth) & !is.na(samples$response)
  samples <- samples[keep, , drop = FALSE]
  if (!nrow(samples)) return(NULL)

  truth <- as.character(samples$truth)
  response <- as.character(samples$response)
  method <- as.character(samples$method)
  methods <- unique(method)
  classes <- sort(unique(truth))

  # Recall = of the samples that truly belong to this class, the fraction the
  # method put in it. One row per class, one column per method.
  recall <- matrix(NA_real_, nrow = length(classes), ncol = length(methods),
                   dimnames = list(classes, methods))
  for (m in methods) {
    for (cl in classes) {
      rows <- method == m & truth == cl
      if (any(rows)) recall[cl, m] <- mean(response[rows] == cl)
    }
  }

  # Class sizes are a property of the data, so take them from one method.
  n_class <- vapply(classes, function(cl) sum(method == methods[1] & truth == cl), integer(1))

  # The confusion column needs one method to describe; default to the strongest,
  # since "where does the best model still go wrong" is the useful question.
  if (is.null(reference_method) || !reference_method %in% methods) {
    reference_method <- methods[which.max(colMeans(recall, na.rm = TRUE))]
  }

  # Per class: the reference method's wrong answers, the most frequent first
  # ("-" when it never misses the class).
  confused <- vapply(classes, function(cl) {
    rows <- method == reference_method & truth == cl & response != cl
    if (!any(rows)) return("-")
    wrong <- sort(table(response[rows]), decreasing = TRUE)
    paste(names(wrong)[seq_len(min(n_confusions, length(wrong)))], collapse = ", ")
  }, character(1))

  # The table: class, its size, one recall column per method (display
  # label, 3 decimals), the confusions.
  out <- data.frame(class = classes, n = as.integer(n_class),
                    stringsAsFactors = FALSE, check.names = FALSE)
  for (m in methods) out[[recode_method_labels(m)]] <- round(recall[classes, m], 3)
  out$confused_with <- unname(confused)

  # Best-handled classes first, so the ones the model loses are at the bottom.
  out <- out[order(-recall[classes, reference_method]), , drop = FALSE]
  rownames(out) <- NULL

  # Last row: each method's mean recall over the classes, i.e. its balanced
  # accuracy on the pooled predictions of this set (not the benchmark's mean
  # over folds, see Output above); n is the total number of samples.
  mean_row <- out[1, , drop = FALSE]
  mean_row$class <- "mean (pooled balanced accuracy)"
  mean_row$n <- sum(out$n)
  for (m in methods) mean_row[[recode_method_labels(m)]] <- round(mean(recall[, m], na.rm = TRUE), 3)
  mean_row$confused_with <- paste("confusions shown for", recode_method_labels(reference_method))
  out <- rbind(out, mean_row)
  rownames(out) <- NULL
  out
}


# A note for step 14 when the best model's pooled balanced accuracy (the mean
# row of the per-class recall table) differs from its benchmark value (the
# mean of the per-fold values, which picks the best model).
# Why: the report then shows two numbers called balanced accuracy, side by
# side, and without a word a reader cannot tell which to quote or why they
# differ (reasons: per_class_recall_table() above).
# Input:  pooled_metrics  - summarise_prediction_set()$metrics of the pooled
#                           out-of-fold predictions (step 14's oof_summary):
#                           one row per method, columns learner_id and
#                           "balanced accuracy"; NULL is allowed;
#         best_learner_id - the best model's key (best_model_id, step 14);
#         best_label      - its display name (best_method);
#         fold_mean       - its balanced accuracy in the benchmark table
#                           (best_row, step 14);
#         tolerance       - differences up to this size get no note.
# Output: the text of the note, or NULL when the two values agree within the
#         tolerance or one of them is missing. Step 14 prints it with
#         report_note() right after the per-class recall table, unless
#         fold_mean_problems() (below) has already given its note on folds
#         that lack some classes, which explains the same gap.
pooled_balanced_accuracy_note <- function(pooled_metrics, best_learner_id, best_label, fold_mean,
                                          tolerance = 0.01) {
  # The pooled value of the best model; nothing to say without it.
  if (is.null(pooled_metrics) || !"balanced accuracy" %in% names(pooled_metrics)) return(NULL)
  best_rows <- pooled_metrics[pooled_metrics$learner_id == best_learner_id, , drop = FALSE]
  if (nrow(best_rows) != 1L) return(NULL)
  pooled_value <- best_rows$`balanced accuracy`
  if (!is.finite(pooled_value) || !is.finite(fold_mean)) return(NULL)

  # Close enough: the two numbers tell the same story.
  if (abs(pooled_value - fold_mean) <= tolerance) return(NULL)

  sprintf(paste(
    "%s: balanced accuracy %.3f on the pooled out-of-fold predictions (the mean row above),",
    "%.3f as the mean of the per-fold values (the benchmark table, which picks the best model).",
    "They differ because each fold counts the same whatever its size, and a fold scores only the",
    "classes present in its test part, each with the same weight however few samples it has there."
  ), best_label, pooled_value, fold_mean)
}


# ── Spread across the outer folds ─────────────────────────────────────────────

# Mean and SD of every metric across the outer folds, per method: the spread
# behind the benchmark table. The SD is fold-to-fold spread (group to group
# under LODO), reported as such and not as a standard error – folds share
# training data, so cross-validation has no unbiased variance estimate
# (Bengio & Grandvalet 2004).
# Input:  fold_metrics – step 14's labelled per-fold table (method, iteration,
#                        metric columns with readable names, plus bookkeeping
#                        columns; metrics/fold_metrics.csv).
# Output: long data.frame(method, metric, mean, sd, n_folds). Step 14 keeps it
#         as bench_spread (metrics/benchmark_metrics_spread.csv);
#         plot_dumbbell() draws its SD as error bars (steps 16, 18).
fold_metric_spread <- function(fold_metrics) {
  # The metrics are the numeric columns that are not bookkeeping (fold
  # number, sample counts, ...); text columns are left out by is.numeric.
  bookkeeping <- c("method", "learner_id", "task_id", "resampling_id", "iteration",
                   "n_test", "class_counts", "heldout_group", "heldout_dataset")
  metric_cols <- setdiff(names(fold_metrics)[vapply(fold_metrics, is.numeric, logical(1))], bookkeeping)
  # One row per method x metric x fold, then per method and metric: mean, SD
  # and the number of folds with a value.
  long <- tidyr::pivot_longer(fold_metrics[, c("method", metric_cols)], -method,
                              names_to = "metric", values_to = "value")
  dplyr::summarise(
    dplyr::group_by(long, method, metric),
    mean = mean(value, na.rm = TRUE),
    sd = stats::sd(value, na.rm = TRUE),
    n_folds = sum(!is.na(value)),
    .groups = "drop"
  )
}


# ── Outer folds whose fold means mislead ──────────────────────────────────────

# The warning and the note step 14 gives when some outer folds cannot measure
# every metric, so that the benchmark table's fold means are not the scores
# of the model's predictions taken together.
# Why: mlr3 scores each fold on its own test part. In a fold whose test part
#   holds one class, balanced accuracy is the recall of that class only (it
#   averages the classes present), and AUC, PR AUC and the rates of the
#   missing class cannot be computed; in a fold of one sample (outer loo
#   without dataset.group) balanced accuracy is 0 or 1. A metric that cannot
#   be computed in a fold is left out of its mean (aggregate_benchmark_scores(),
#   R/tabflux_scoring_helpers.R). A multi-class fold that lacks some classes
#   averages the recall of the classes it has. The pooled out-of-fold metrics
#   (step 14's oof_metrics.csv) score every prediction together and have none
#   of these problems, so the messages point to them.
# Input:  fold_metrics - step 14's labelled per-fold table (method, iteration,
#                        n_test, class_counts such as "a=3; b=0", metrics);
#         fold_spread  - fold_metric_spread() of it (bench_spread: n_folds =
#                        the folds in which each metric has a value);
#         oof_metrics  - the pooled out-of-fold metrics (method, "balanced
#                        accuracy", ...), for the note; NULL leaves them out.
# Output: list(warning, note), each one string or NULL:
#   warning - some folds test a single sample or a single class, or some
#             metric has no value in some folds;
#   note    - multi-class target: some folds test only some of the classes
#             (given with or without the warning).
fold_mean_problems <- function(fold_metrics, fold_spread, oof_metrics = NULL) {
  out <- list(warning = NULL, note = NULL)
  if (is.null(fold_metrics) || !nrow(fold_metrics)) return(out)

  # One row per outer fold: every method is scored on the same folds, so the
  # first method's row of each fold describes its test part.
  folds <- fold_metrics[!duplicated(fold_metrics$iteration), c("iteration", "n_test", "class_counts")]
  n_folds_total <- nrow(folds)

  # The class counts of each fold's test part, e.g. "a=3; b=0" -> 3, 0. Every
  # class of the target is listed, with 0 where the fold has none.
  class_count_values <- lapply(strsplit(folds$class_counts, "; ", fixed = TRUE), function(parts) {
    as.integer(sub("^.*=", "", parts))
  })
  n_classes_present <- vapply(class_count_values, function(v) sum(v > 0), integer(1))
  n_classes_total <- vapply(class_count_values, length, integer(1))

  # The three kinds of fold.
  one_sample <- folds$n_test == 1
  one_class <- !one_sample & n_classes_present == 1
  some_classes <- !one_sample & !one_class & n_classes_present < n_classes_total & n_classes_total > 2

  # Metrics with no value in some folds, per method: n_folds of the spread
  # table below the method's number of folds.
  folds_per_method <- table(fold_metrics$method)
  method_folds <- as.integer(folds_per_method[fold_spread$method])
  undefined <- fold_spread[fold_spread$n_folds < method_folds, , drop = FALSE]
  undefined_folds <- method_folds[fold_spread$n_folds < method_folds]

  # "folds 1, 4, 7" (at most ten numbers, then how many in all).
  fold_list <- function(iterations) {
    shown <- utils::head(sort(iterations), 10)
    text <- paste("folds", paste(shown, collapse = ", "))
    if (length(iterations) > 10) text <- paste0(text, ", ... (", length(iterations), " in all)")
    text
  }

  # The warning: what was found, what it does to the fold means, where to
  # read instead, and where such folds come from.
  found <- character()
  if (any(one_sample)) {
    found <- c(found, sprintf("%d of %d outer folds test a single sample", sum(one_sample), n_folds_total))
  }
  if (any(one_class)) {
    found <- c(found, sprintf("%d of %d outer folds test a single class (%s)", sum(one_class), n_folds_total,
                              fold_list(folds$iteration[one_class])))
  }
  if (nrow(undefined) > 0) {
    undefined_text <- paste(sprintf("%s %s (%d of %d folds)", undefined$method, undefined$metric,
                                    undefined$n_folds, undefined_folds), collapse = ", ")
    found <- c(found, paste("some metrics have no value in some folds:", undefined_text))
  }
  if (length(found) > 0) {
    # The sentences on one-class and one-sample folds are added only when such
    # folds were found; a run whose only problem is a metric missing in some
    # folds (e.g. no sample called positive in one fold) gets neither.
    single_text <- ""
    cause_text <- ""
    if (any(one_sample) || any(one_class)) {
      single_text <- " In a fold with one class, balanced accuracy is the recall of that class only"
      # The 0-or-1 remark only applies when some fold tests a single sample.
      if (any(one_sample)) {
        single_text <- paste0(single_text, " (on a single sample it is 0 or 1)")
      }
      # AUC and PR AUC are scored for two-class targets only, so name them
      # (and the rates of the missing class) only there.
      if (max(n_classes_total) == 2) {
        single_text <- paste0(single_text, ", and AUC, PR AUC and the rates of the missing class cannot be computed")
      }
      single_text <- paste0(single_text, ".")
      # Where such folds come from, and what to change in the config.
      if (any(one_sample)) {
        cause_text <- paste0(cause_text, " Single-sample folds come from evaluation.outer: loo without dataset.group; set dataset.group, or use evaluation.outer: cv, to test more than one sample per fold.")
      }
      if (any(one_class)) {
        cause_text <- paste0(cause_text, " Single-class folds come from groups of dataset.group that hold one class only.")
      }
    }
    out$warning <- paste0(
      "The benchmark table averages each metric over the outer folds, and ", paste(found, collapse = "; "), ".",
      single_text,
      " A metric that cannot be computed in a fold is left out of that metric's mean, so these fold means are not the scores of the predictions taken together: read them next to the pooled out-of-fold metrics (metrics/oof_metrics.csv).",
      cause_text
    )
  }

  # The note: multi-class folds that lack some classes. Text only; with the
  # pooled balanced accuracy of each method to compare.
  if (any(some_classes)) {
    pooled_text <- ""
    if (!is.null(oof_metrics) && all(c("method", "balanced accuracy") %in% names(oof_metrics))) {
      pooled_text <- paste0(" Pooled out-of-fold balanced accuracy (every class, all folds together; metrics/oof_metrics.csv): ",
                            paste(sprintf("%s %.3f", oof_metrics$method, oof_metrics$`balanced accuracy`), collapse = ", "), ".")
    }
    out$note <- paste0(
      sprintf("%d of %d outer folds test only some of the %d classes (shown as <class>=0 in the class_counts column of metrics/fold_metrics.csv). ",
              sum(some_classes), n_folds_total, max(n_classes_total)),
      "Balanced accuracy in such a fold averages the recall of the classes it holds, so the benchmark table's fold mean is not a balanced accuracy over all classes.",
      pooled_text
    )
  }
  out
}


# ── Curves ────────────────────────────────────────────────────────────────────

# ROC curve points of one prediction (binary tasks), for roc_curves_by_fold().
# Input:  pred, positive_class. Output: data.frame(fpr, tpr) from (0,0) to
# (1,1), samples ranked by P(positive). Tied probabilities keep their row
# order, so a block of ties is drawn as a staircase, not the diagonal chord.
# A prediction holding only one class gives the diagonal (it has no real
# curve); roc_curves_by_fold() below leaves such folds out.
roc_curve_points <- function(pred, positive_class) {
  # Rank the samples by their probability of the positive class, highest first.
  dt <- data.table::as.data.table(pred)
  p <- dt[[paste0("prob.", positive_class)]]
  y <- dt$truth == positive_class
  ord <- order(p, decreasing = TRUE)
  y <- y[ord]
  n_pos <- sum(y); n_neg <- sum(!y)
  if (n_pos == 0 || n_neg == 0) return(data.frame(fpr = c(0, 1), tpr = c(0, 1)))
  # Down the ranking, each positive moves the curve up (true positive rate),
  # each negative to the right (false positive rate).
  data.frame(fpr = c(0, cumsum(!y) / n_neg), tpr = c(0, cumsum(y) / n_pos))
}

# ROC points per outer fold plus the pooled folds, for one method.
# Input:  outer_results (run_outer_evaluation(), step 14), learner_id,
#         positive_class.
# Output: data.frame(fold, fpr, tpr) with fold = "pooled" for the pooled set;
# step 14 draws the folds in grey behind the pooled curve (binary tasks).
# A fold whose test part holds only one class has no ROC curve and is left
# out (under LODO, a group with one class): drawn, it would be a diagonal
# that looks like a fold scored at chance.
roc_curves_by_fold <- function(outer_results, learner_id, positive_class) {
  # One curve per outer fold of this method, named by its fold number.
  rows <- which(outer_results$learner_id == learner_id)
  per_fold <- lapply(rows, function(i) {
    fold_prediction <- outer_results$prediction[[i]]
    # One class in the test part: no curve, so no rows (NULL is dropped by
    # bind_rows() below). Checked before the fold column is added, which
    # would otherwise turn NULL into a row without points.
    classes_in_fold <- unique(as.character(fold_prediction$truth))
    if (length(classes_in_fold) < 2L) return(NULL)
    pts <- roc_curve_points(fold_prediction, positive_class)
    pts$fold <- as.character(outer_results$iteration[[i]])
    pts
  })
  # And one for all folds pooled (pool_outer_predictions()).
  pooled <- roc_curve_points(pool_outer_predictions(outer_results, learner_id), positive_class)
  pooled$fold <- "pooled"
  out <- dplyr::bind_rows(c(per_fold, list(pooled)))
  out[, c("fold", "fpr", "tpr")]
}

# Calibration (reliability) curve points: predicted probability binned, and
# the observed fraction of positives in each bin. A well-calibrated model
# lies on the diagonal; the Platt correction of step 14
# (preprocessing.calibration: platt) is a fit to exactly this relationship.
# Input:  pred (step 14: the best model's out-of-fold prediction),
#         positive_class, bins (equal-width on [0, 1]; step 14 uses 10).
# Output: data.frame(bin, p_mean, obs_frac, n) for the non-empty bins.
calibration_curve_points <- function(pred, positive_class, bins = 10L) {
  # Each sample's P(positive), whether it is positive (1/0), and its bin
  # (1 to bins; P = 1 goes in the last bin).
  dt <- data.table::as.data.table(pred)
  p <- dt[[paste0("prob.", positive_class)]]
  y <- as.numeric(dt$truth == positive_class)
  edges <- seq(0, 1, length.out = bins + 1)
  bin <- pmin(pmax(findInterval(p, edges, rightmost.closed = TRUE), 1L), bins)
  # Per bin: mean predicted probability, observed fraction of positives,
  # number of samples.
  out <- dplyr::summarise(
    dplyr::group_by(data.frame(bin = bin, p = p, y = y), bin),
    p_mean = mean(p), obs_frac = mean(y), n = dplyr::n(), .groups = "drop"
  )
  as.data.frame(out)
}


# ── Plots ─────────────────────────────────────────────────────────────────────

# Right / wrong per true class, one facet row per method. Works for any
# prediction set; steps 14 (out-of-fold) and 15 (internal test) show and save
# it as the figures out_of_fold_by_class and internal_test_by_class.
# Input:  samples – the stacked per-sample table (summarise_prediction_set()$samples,
#                   columns method, truth, match); class_levels – class order;
#         title.
# Output: a ggplot; bars are percent of each true class's samples.
plot_prediction_by_class <- function(samples, class_levels, title) {
  # One row per sample: method label, true class (in class order), right or
  # wrong.
  method_label <- recode_method_labels(samples$method)
  plot_df <- data.frame(
    method = method_label,
    truth = factor(as.character(samples$truth), levels = class_levels),
    match = factor(ifelse(samples$match, "TRUE", "FALSE"), levels = c("TRUE", "FALSE"))
  )
  # Right and wrong counts per method and class, as percent of the class.
  plot_df <- dplyr::count(plot_df, method, truth, match, name = "n")
  plot_df <- dplyr::mutate(dplyr::group_by(plot_df, method, truth),
                           pct = 100 * n / sum(n), label = paste0(round(pct, 1), "%"))
  plot_df <- dplyr::ungroup(plot_df)

  # Stacked bars (blue = right, red = wrong) with the percentages written in.
  ggplot2::ggplot(plot_df, ggplot2::aes(x = truth, y = pct, fill = match)) +
    ggplot2::geom_col(width = 0.9) +
    ggplot2::geom_text(ggplot2::aes(label = label), position = ggplot2::position_stack(vjust = 0.5),
                       color = "white", size = 3) +
    ggplot2::facet_grid(method ~ ., scales = "free_x", space = "free_x") +
    ggplot2::scale_fill_manual(values = c("TRUE" = "dodgerblue3", "FALSE" = "red3"), name = "Correct") +
    ggplot2::scale_y_continuous(labels = function(x) paste0(x, "%"),
                                expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(x = "Class", y = "Percent of predictions", title = title) +
    ggplot2::theme_bw() +
    ggplot2::theme(strip.text.y = ggplot2::element_text(angle = 0),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   panel.grid.major.x = ggplot2::element_blank())
}

# Train-vs-test dumbbells with error bars.
# Two dots per metric and method: the benchmark mean over the outer folds (bar:
# +/- 1 SD across folds) and the test-set value (bar: bootstrap 95 % interval).
# A short segment means the test value agrees with the resampling estimate, not
# that either is good; a long one with the test dot on the worse side (left;
# right for logloss and the fairness gaps, where lower is better) is optimism,
# or a shift between the training and the test population.
# Input:  bench_df    – benchmark table (step 14: method, learner_id, metrics);
#         fold_spread – fold_metric_spread() output (bench_spread, step 14);
#         test_df     – a test-set metric table of the same shape (step 15's
#                       pred_df, or step 18's external test metrics);
#         test_ci     – its ci table (method, metric, ci_low, ci_high), or NULL;
#         test_label  – "Internal test", "External test", ...
# Output: list(by_method, by_metric): two ggplots, one panel per method and
#         one panel per metric; steps 16 and 18 print both. Nothing is left
#         out: the x axis covers 0 to 1 and widens to fit any value or bar
#         beyond (in the figure by method a large log-loss widens the shared
#         axis; the figure by metric gives log-loss its own).
plot_dumbbell <- function(bench_df, fold_spread, test_df, test_ci = NULL, test_label = "Test") {
  # The metrics both tables have, in long form: one row per method x metric,
  # benchmark value in `train`, test value in `test`.
  id_cols <- c("method", "learner_id", "n")
  metric_cols <- setdiff(intersect(names(bench_df), names(test_df)), id_cols)

  bench_long <- tidyr::pivot_longer(bench_df[, c("method", metric_cols)], -method,
                                    names_to = "metric", values_to = "train")
  test_long <- tidyr::pivot_longer(test_df[, c("method", metric_cols)], -method,
                                   names_to = "metric", values_to = "test")
  df <- dplyr::inner_join(bench_long, test_long, by = c("method", "metric"))
  # The error bars: the SD across folds for the benchmark value and, when
  # given, the bootstrap interval for the test value.
  df <- dplyr::left_join(df, fold_spread[, c("method", "metric", "sd")], by = c("method", "metric"))
  if (!is.null(test_ci)) {
    df <- dplyr::left_join(df, test_ci[, c("method", "metric", "ci_low", "ci_high")],
                           by = c("method", "metric"))
  } else {
    df$ci_low <- NA_real_; df$ci_high <- NA_real_
  }
  # Metric rows in alphabetical order from the top (ggplot draws the first
  # level at the bottom, hence rev()).
  df$metric <- factor(df$metric, levels = rev(sort(unique(df$metric))))

  # The layers both figures share: green bar (+/- 1 SD), magenta bar
  # (interval), grey line joining the two dots, the two dots.
  base <- function(p, y_var) {
    p +
      ggplot2::geom_segment(ggplot2::aes(x = train - sd, xend = train + sd, yend = .data[[y_var]]),
                            colour = "green3", alpha = 0.35, linewidth = 2.5, na.rm = TRUE) +
      ggplot2::geom_segment(ggplot2::aes(x = ci_low, xend = ci_high, yend = .data[[y_var]]),
                            colour = "magenta3", alpha = 0.35, linewidth = 2.5, na.rm = TRUE) +
      ggplot2::geom_segment(ggplot2::aes(x = train, xend = test, yend = .data[[y_var]]),
                            colour = "gray50", linewidth = 1, alpha = 0.8) +
      ggplot2::geom_point(ggplot2::aes(x = train, colour = "Benchmark (outer folds)"), size = 3) +
      ggplot2::geom_point(ggplot2::aes(x = test, colour = test_label), size = 3) +
      ggplot2::scale_colour_manual(values = stats::setNames(c("green3", "magenta3"),
                                                            c("Benchmark (outer folds)", test_label))) +
      # The x axis always shows 0 to 1 and widens to fit every dot and bar
      # beyond that (a log-loss above 1, a mean + SD past 1, a bar below 0).
      # Fixed limits would make ggplot2 drop whatever lies outside them,
      # without a word for the bars. In the figure by metric each panel
      # gets its own axis, so only the panels that need it widen.
      ggplot2::expand_limits(x = c(0, 1)) +
      ggplot2::labs(x = "Score (bars: +/- 1 SD across folds; bootstrap 95 % interval)",
                    colour = "Prediction set") +
      ggplot2::theme_minimal(base_size = 14) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
                     legend.position = "bottom")
  }
  # One panel per method (metrics as rows), then one per metric (methods as
  # rows).
  by_method <- base(ggplot2::ggplot(df, ggplot2::aes(y = metric)), "metric") +
    ggplot2::facet_wrap(~method, ncol = 1) +
    ggplot2::labs(title = paste("Benchmark vs", tolower(test_label), "by method"), y = "Metric")
  by_metric <- base(ggplot2::ggplot(df, ggplot2::aes(y = method)), "method") +
    ggplot2::facet_wrap(~metric, scales = "free_x") +
    ggplot2::labs(title = paste("Benchmark vs", tolower(test_label), "by metric"), y = "Method") +
    ggplot2::theme(panel.border = ggplot2::element_rect(colour = "grey70", fill = NA, linewidth = 0.6))
  list(by_method = by_method, by_metric = by_metric)
}


# ── The prediction function handed to iml (SHAP, permutation importance) ─────

# Build the function through which iml asks the model for class probabilities
# (step 19, for SHAP and permutation importance).
# iml treats the model as a black box: it passes a plain data frame (samples x
# taxa) and wants class probabilities back, one row per sample, in the same
# order. The built function wraps iml's data in an mlr3 task, predicts, and
# reports any answer of the stand-in (see the function body).
# Why a function that builds the function: permutation importance and SHAP can
# run in worker processes, which receive the prediction function, the model and
# the data, but none of step 19's other objects (a function written in R's
# global environment, where the steps run, travels without that
# environment's objects). A function made here carries the arguments of this
# call with it; force() takes their values now, not at first use (in the
# worker, where they could not be found).
# Input:  feature_cols  - the taxon columns of the training task, in its order
#                         (task_train$feature_names in step 19);
#         task_template - a one-row data frame with the target and the taxon
#                         columns of the training task (task_train$data()[1, ]),
#                         the target as a factor with the training classes
#                         (step 19 builds it);
#         class_levels  - the classes of the target, in their order;
#         task_roles    - the training task's column roles
#                         (task_train$col_roles);
#         stand_in_messages - the beginnings of the two log messages that
#                         mark an answer of the stand-in
#                         (stand_in_log_messages, R/tabflux_training_helpers.R);
#                         an argument, because a worker process has none of
#                         TabFlux's objects;
#         log_threshold - which messages mlr3's logger prints; default: the
#                         level of this R session (step 03 set it from
#                         execution.log_threshold), taken when the function
#                         is made and handed on to the workers.
# Output: function(model, newdata) returning a data frame of class
#         probabilities, one row per row of newdata, in the same order. Step
#         19 wraps it in cache_reference_predictions() below and hands it to
#         iml::Predictor.
build_predict_probabilities <- function(feature_cols, task_template, class_levels, task_roles,
                                        stand_in_messages,
                                        log_threshold = lgr::get_logger("mlr3")$threshold) {
  force(feature_cols)
  force(task_template)
  force(class_levels)
  force(task_roles)
  force(stand_in_messages)
  force(log_threshold)

  function(model, newdata) {
    # iml's data, cut to the taxon columns in the training order.
    newdata <- as.data.frame(newdata)[, feature_cols, drop = FALSE]
    # Copy the template row for every new sample so column types and factor
    # levels stay exactly as in training
    pred_data <- task_template[rep(1, nrow(newdata)), , drop = FALSE]
    pred_data[, feature_cols] <- newdata
    if ("target" %in% names(pred_data)) {
      # Fill target with a dummy level; the actual value is not used during prediction
      pred_data$target <- factor(rep(class_levels[1], nrow(pred_data)), levels = class_levels)
    }
    pred_task <- mlr3::as_task_classif(pred_data, target = "target")
    # Copy the training task's other column roles (group, stratum, ...) for
    # the columns the template holds. The template holds only the target and
    # the taxa (task_train$data() leaves the other columns out), so in practice
    # there are none to copy; a prediction does not need them.
    for (role_name in setdiff(names(task_roles), c("feature", "target"))) {
      role_cols <- setdiff(intersect(task_roles[[role_name]], names(pred_data)), "target")
      if (length(role_cols)) {
        pred_task$set_col_roles(role_cols, role_name)
      }
    }
    # A worker process starts with lgr's default threshold ("info"), not with
    # the one of this R session (execution.log_threshold): there, mlr3 would
    # print an ERROR block of several lines for every prediction that fails
    # and the stand-in answers, and future would pass them all on into the
    # report. mlr3 hands the threshold to its own worker processes; iml does
    # not, so the function does it. In this R session it changes nothing.
    lgr::get_logger("mlr3")$set_threshold(log_threshold)
    # Where the model's log stands before this prediction (0 rows before its
    # first message), for the stand-in check after it.
    log_rows_before <- if (is.null(model$state$log)) 0L else nrow(model$state$log)
    prediction <- model$predict(pred_task)

    # Did the stand-in answer this prediction? mlr3 writes each of its answers
    # as a row in the model's log, but in a worker process that log belongs to
    # the worker's copy of the model and never comes back. So the rows this
    # prediction added are read here (as stand_in_calls() in
    # R/tabflux_training_helpers.R reads them; written out because a worker
    # has none of TabFlux's functions) and, if the stand-in answered, sent on
    # as a signal: an R condition of class "tabflux_stand_in_rows" carrying
    # the rows. future passes the signals of its workers on to the main R
    # process, where collect_stand_in_rows() below gathers them. A signal
    # nobody listens for does nothing.
    log_now <- model$state$log
    if (!is.null(log_now) && nrow(log_now) > log_rows_before) {
      new_rows <- log_now[seq.int(log_rows_before + 1L, nrow(log_now)), ]
      new_messages <- vapply(new_rows$condition,
                             function(condition) paste(conditionMessage(condition), collapse = "\n"),
                             character(1))
      stand_in_answered <- startsWith(new_messages, stand_in_messages[["all"]]) |
        startsWith(new_messages, stand_in_messages[["missing"]])
      if (any(stand_in_answered)) {
        # withRestarts() offers a way to silence the signal where it is raised
        # (a "muffle" restart, as R's warnings offer). future takes it: it
        # keeps the signal and passes it on to the main R process when it
        # collects the work. Without it, a signal raised while future runs in
        # the main R process itself would reach collect_stand_in_rows() twice.
        withRestarts(
          signalCondition(structure(
            class = c("tabflux_stand_in_rows", "condition"),
            list(message = "the majority-class stand-in answered a prediction", call = NULL,
                 rows = new_rows)
          )),
          muffleStandInRows = function() NULL
        )
      }
    }

    # iml expects one row of probabilities per row of newdata, in the same
    # order. mlr3 numbers the rows of pred_task 1, 2, ... (its row ids) and
    # usually returns them in that order, but not when the stand-in answered
    # for the samples the learner returned without probabilities: mlr3 then
    # puts the stand-in's rows last. Matching by row id puts every row back in
    # its place, so the importance pairs each sample with its own prediction.
    sample_order <- match(pred_task$row_ids, prediction$row_ids)
    as.data.frame(prediction$prob[sample_order, , drop = FALSE])
  }
}


# Run a piece of step 19's work and gather, while it runs, the stand-in
# answers that the prediction function of build_predict_probabilities() above
# signals, from the worker processes and from this R process alike. The work
# is iml's permutation importance (FeatureImp$new(...)), SHAP's stored
# prediction, or the explained samples.
# How: withCallingHandlers() runs `expr` with a listener for conditions of
# class "tabflux_stand_in_rows"; the listener keeps the log rows each one
# carries and lets the prediction go on. R evaluates an argument only when it
# is first used, so `expr` runs inside withCallingHandlers(), with the
# listener on for every prediction it makes.
# Input:  expr - the call to run, e.g. FeatureImp$new(predictor, ...), or
#                future.apply::future_lapply() or lapply() over the SHAP
#                samples.
# Output: a list: value - what expr returned (the FeatureImp object, the
#         list of the samples' results); log - the gathered rows, one table
#         shaped like a learner's log (columns stage, class, condition), with
#         no rows when the stand-in did not answer. Step 19 hands log to
#         report_importance_stand_in() (R/tabflux_training_helpers.R).
collect_stand_in_rows <- function(expr) {
  # The rows go into an environment, which the listener can add to (a list
  # changed inside the listener would be a copy, lost when it returns).
  gathered <- new.env(parent = emptyenv())
  gathered$rows <- list()
  value <- withCallingHandlers(
    expr,
    tabflux_stand_in_rows = function(signal) {
      gathered$rows[[length(gathered$rows) + 1L]] <- signal$rows
    }
  )
  list(value = value, log = data.table::rbindlist(gathered$rows))
}


# ── Reusing predictions on the explained rows (SHAP, permutation importance) ──

# Wrap the prediction function handed to iml so that the predictions on the
# table iml explains are made once and then reused.
# Why: for every explained sample, iml's Shapley$new() asks the model for two
# predictions it uses only to label its printout, never to compute the
# Shapley values: that one sample, and the whole background table (all
# training rows). Only the third request, on made-up rows where some taxa are
# swapped in from other samples, feeds the values. With TabPFN every call
# starts a fresh R process (the learner runs encapsulated, see
# prepare_method_learner()) and is slow, so two of the three calls per
# sample would go to the printout. The background table never changes and
# each explained sample is one of its rows, so one prediction of the table
# answers them all. Any other data (the made-up rows, permutation
# importance's shuffled copies) still goes to the model, so the Shapley values
# and the importance scores do not change.
# Input:  predict_fun – function(model, newdata) returning a data frame of class
#                       probabilities, one row per row of newdata (made by
#                       build_predict_probabilities() in step 19);
#         reference   – data frame of the rows iml explains and samples from
#                       (temp_tab in step 19: the training rows, taxa only).
# Output: a function(model, newdata) returning the same probabilities as a
#         number matrix (one column per class, named exactly as the class).
#         It predicts the reference once, the first time it is needed, and
#         then answers
#           * newdata equal to the whole reference -> the stored table;
#           * one row equal to a reference row     -> that row of the table;
#           * anything else                         -> predict_fun(model, newdata).
#         "Equal" means the same numbers in the same feature columns; a row
#         that differs in anything goes to the model.
#         Why a matrix and not a data frame: iml passes every answer of the
#         prediction function through its own clean-up, which turns a data
#         frame's column names into R names ("root rot" becomes "root.rot")
#         but puts a matrix's column names back unchanged. With a data frame,
#         a class whose label has a space, a hyphen or a leading digit would
#         get another name in the SHAP tables and figures than in every
#         other table, and permutation importance would stop, because its
#         predicted classes would no longer match the true ones.
#         attr(., "counter") is an environment with model_calls and
#         reused_calls, which step 19 prints so the saving is visible. A worker process counts in its own copy of
#         it, so each explained sample reports what it cost
#         (build_explain_sample() below) and step 19 adds that up.
#         attr(., "reference_predictions") is the function that makes (once)
#         and returns the stored table (kept as a data frame); read it through
#         stored_reference_prediction() below. Made before the samples are
#         sent to worker processes, the stored table goes with them.
cache_reference_predictions <- function(predict_fun, reference) {
  # Take the function now: until its first use R would keep only a note to
  # look up predict_probabilities in step 19's workspace, which iml's worker
  # processes do not have (see build_predict_probabilities() above).
  force(predict_fun)
  # The reference as a plain number matrix, for fast comparison with iml's data.
  reference <- as.data.frame(reference)
  feature_cols <- names(reference)
  reference_matrix <- unname(as.matrix(reference))

  # Counts and the stored table live in an environment, so that every call
  # of the returned function updates the same copy.
  counter <- new.env(parent = emptyenv())
  counter$model_calls <- 0L
  counter$reused_calls <- 0L
  counter$reference_prob <- NULL

  # The reference table's predictions, made on the first request only.
  reference_predictions <- function(model) {
    if (is.null(counter$reference_prob)) {
      counter$reference_prob <- as.data.frame(predict_fun(model, reference))
      counter$model_calls <- counter$model_calls + 1L
    }
    counter$reference_prob
  }

  function_with_cache <- function(model, newdata) {
    # iml's data in the reference's column order, as a plain number matrix.
    newdata <- as.data.frame(newdata)[, feature_cols, drop = FALSE]
    new_matrix <- unname(as.matrix(newdata))

    # The whole background table, as iml passes it for every explained sample.
    if (nrow(new_matrix) == nrow(reference_matrix) &&
        isTRUE(all(new_matrix == reference_matrix))) {
      counter$reused_calls <- counter$reused_calls + 1L
      # Handed to iml as a matrix, so the class names stay as they are (see
      # "Why a matrix" above).
      return(as.matrix(reference_predictions(model)))
    }

    # One sample that is a row of the reference (the sample being explained).
    # t(reference_matrix) has one column per reference row; comparing it with
    # the new row checks every feature of every reference row at once, and a
    # column whose comparisons are all TRUE is the matching row.
    if (nrow(new_matrix) == 1L) {
      same_values <- t(reference_matrix) == as.vector(new_matrix)
      match_row <- which(colSums(same_values) == ncol(reference_matrix))
      if (length(match_row) >= 1L) {
        counter$reused_calls <- counter$reused_calls + 1L
        stored_row <- reference_predictions(model)[match_row[1], , drop = FALSE]
        return(as.matrix(stored_row))
      }
    }

    # Anything else is new data for the model; again a matrix for iml.
    counter$model_calls <- counter$model_calls + 1L
    new_prob <- as.data.frame(predict_fun(model, newdata))
    as.matrix(new_prob)
  }

  # The counter and the store, for step 19 and stored_reference_prediction().
  attr(function_with_cache, "counter") <- counter
  attr(function_with_cache, "reference_predictions") <- reference_predictions
  function_with_cache
}

# The model's stored predictions on the reference table, made now if they are
# not there yet.
# Why step 19 calls this before it explains the first sample: (1) the stored
# table is otherwise made inside the first explained sample's Shapley call
# (with worker processes, inside the first call of each worker), between
# that sample's seed and its random draws, so the first sample would draw
# differently depending on whether the table already existed; (2) the
# table helps identify the model, which is how saved SHAP values are matched
# to the model they explain (saved_shap_matches() below).
# Input:  predict_with_cache – a function made by cache_reference_predictions();
#         model              – the fitted model it predicts with.
# Output: the data frame of class probabilities, one row per reference row.
#         Counted as one model call, not as a reused one.
stored_reference_prediction <- function(predict_with_cache, model) {
  attr(predict_with_cache, "reference_predictions")(model)
}


# ── SHAP, one explained sample at a time, in any R process ──────────────────

# Build the function that computes the Shapley values of one explained sample.
# Step 19 explains the samples one after another in its own R session, or,
# for the R learners, shares them out to worker processes
# (future.apply::future_lapply()) when more than one worker is possible
# (importance_worker_count()) and the workers can receive the function made
# here under execution.future_globals_max_gb (shap_fits_in_workers()). Both
# ways call that same function, so a sample's values do not depend on where
# it is explained (tests/test_prediction_helpers.R checks this).
# Why a function that builds the function: as for build_predict_probabilities()
# above, a worker gets none of step 19's objects (the predictor, the table,
# the seed). Made here, the function keeps the arguments of this call with
# it; force() makes R take their values now.
# Input:  predictor          - step 19's iml Predictor (temp_pred), whose
#                              prediction function is predict_with_cache;
#         explained_data     - the table the samples come from, one row per
#                              training sample, taxa only (temp_tab);
#         task_row_ids       - the training task's row ids, in the order of
#                              the rows of explained_data (task_train$row_ids);
#         sample_size        - draws per Shapley value (importance.shap_sample_size,
#                              for TabPFN importance.tabpfn_shap_sample_size);
#         seed               - the run seed (execution.seed);
#         predict_with_cache - the function made by cache_reference_predictions(),
#                              the one inside predictor, for its counter.
# Output: function(i), i = a row position in explained_data (one of step 19's
#         shap_row_ids), returning list(results, model_calls, reused_calls):
#         results is iml's table of the sample's Shapley values (feature,
#         class, phi, phi.var, feature.value) with the column sample_id = i;
#         model_calls and reused_calls are counts. Step 19 stacks the results
#         of all samples into shap_all and adds up the counts for its
#         printout. In a worker process, the predictions inside report the
#         stand-in's answers (build_predict_probabilities() above).
build_explain_sample <- function(predictor, explained_data, task_row_ids, sample_size, seed,
                                 predict_with_cache) {
  force(predictor)
  force(explained_data)
  force(task_row_ids)
  force(sample_size)
  force(seed)
  force(predict_with_cache)

  function(i) {
    # Where the model-call counter of predict_with_cache stands before this
    # sample (for the counts returned at the end).
    counter <- attr(predict_with_cache, "counter")
    model_calls_before <- counter$model_calls
    reused_calls_before <- counter$reused_calls

    # The sample's own seed: the run seed + 400 + its task row id, with the
    # generator kind named. Whatever generator the R process had before
    # (future gives each sample in a worker a random stream of its own), the
    # sample then draws the same numbers.
    set.seed(seed + 400L + task_row_ids[i],
             kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    # iml draws which samples to mix in and the order of the taxa, and asks
    # the model for the made-up rows (one model call). Its two other requests
    # (this sample, the whole table) come from the stored prediction, which
    # step 19 makes before the first sample (stored_reference_prediction()):
    # made in here, it would fall between the seed and the draws, and ranger,
    # for one, draws a random number at every prediction.
    shapley <- iml::Shapley$new(
      predictor,
      x.interest = explained_data[i, , drop = FALSE],
      sample.size = sample_size
    )
    sample_results <- dplyr::mutate(shapley$results, sample_id = i)

    # The values, and what this sample cost. A worker process counts in its
    # own copy of the counter, which stays in the worker; returned with each
    # sample, the counts reach step 19 from wherever the sample ran.
    list(
      results      = sample_results,
      model_calls  = counter$model_calls - model_calls_before,
      reused_calls = counter$reused_calls - reused_calls_before
    )
  }
}


# ── Worker processes for the feature importance (step 19) ───────────────────

# How many worker processes step 19 starts for the feature importance.
# execution.num_threads says how many, but never more than the cores this R
# process may use (parallelly::availableCores(): every core of the machine,
# unless a container CPU limit, a job scheduler or CPU pinning allows fewer;
# the same count as num_threads "auto" in step 03), and, for SHAP, never more
# than the samples to explain (more would sit idle).
# Why: more workers than cores do not run faster, and parallelly (the package
# future starts the workers with) refuses to start more than three times as
# many workers as cores, which would stop the run in step 19, its last step
# (e.g. a config written for a larger machine, num_threads: 32 in a container
# limited to 4 CPUs). The values do not depend on the number of workers (see
# the seeds in the perm and SHAP branches of step 19), so the cap changes no
# number.
# Input:  num_threads     - execution.num_threads, as step 03 set it (a number);
#         tasks           - how many pieces of work can run side by side: the
#                           number of samples SHAP explains; Inf (no limit)
#                           for permutation importance;
#         available_cores - the cores this R process may use (a test passes
#                           its own number).
# Output: a whole number. Used by step 19 for perm_workers and shap_workers.
importance_worker_count <- function(num_threads, tasks = Inf,
                                    available_cores = parallelly::availableCores()) {
  as.integer(min(num_threads, available_cores, tasks))
}

# Can SHAP's worker processes receive what they need, under the size limit?
# future refuses to send a worker more than execution.future_globals_max_gb
# (step 03 sets it as the R option future.globals.maxSize; 2 GB by default),
# with an error that names only that R option. Each SHAP worker receives
# explain_sample, the function made by build_explain_sample(), which carries
# the model, the training table and iml's Predictor; with a large model or
# table this can pass the limit.
# This function measures explain_sample as future does, before any worker
# starts: parallelly::serializedSize(), the size of the object written out
# as bytes, with everything it carries. future checks that size twice: when
# it collects what to send, and again as it starts each worker's share of
# the work, and there it counts the function twice, plus a few KB of its
# own (future 1.75 with future.apply 1.20, the versions of the container
# image: refused with a limit of twice the size plus 512 bytes, sent with
# twice the size plus 1 MB; tests/test_prediction_helpers.R checks this).
# So the workers get explain_sample only when the limit is more than twice
# its size plus 1 MB. Otherwise step 19 explains the samples one after
# another in this R session, where nothing is sent: the same values (each
# sample has its own seed, see build_explain_sample()), only slower, and a
# note names the setting to raise.
# Input:  explain_function - the function made by build_explain_sample();
#         limit_gb         - execution.future_globals_max_gb (step 03);
#         method           - the learner, for the note;
#         n_samples        - how many samples SHAP explains, for the note;
#         n_workers        - how many worker processes it would have used
#                            (importance_worker_count()), for the note.
# Output: TRUE when it fits (step 19 uses the workers), FALSE after the note.
shap_fits_in_workers <- function(explain_function, limit_gb, method, n_samples, n_workers) {
  # The function's size as future measures it, in GB.
  size_gb <- parallelly::serializedSize(explain_function) / 1024^3
  needed_gb <- 2 * size_gb + 1 / 1024   # twice the function, plus 1 MB (1/1024 GB) for future's few KB; see above
  if (needed_gb < limit_gb) {
    return(TRUE)
  }
  # Too large: a note, then FALSE (step 19 then explains the samples in
  # this R session). The value to raise the setting to is printed 1% above
  # needed_gb: rounded to three significant digits, it is then always above
  # what is needed and never the same number as the limit printed before it.
  report_note(sprintf(
    "%s, SHAP: each worker process would receive %.3g GB (the model, the training table and the function that explains a sample). future counts that twice against execution.future_globals_max_gb, so step 19 uses the worker processes only when that setting is more than twice as much plus 1 MB; it is %.3g GB. The %d samples are explained one after another in the run's own R process instead of in %d worker processes: the same values, but slower. To use the worker processes, raise execution.future_globals_max_gb to %.3g or more.",
    method, size_gb, limit_gb, n_samples, n_workers, needed_gb * 1.01
  ))
  FALSE
}

# Run one piece of step 19's work in worker processes, then stop them, however
# the work ends.
# Step 19 has two kinds of work done in worker processes (future's
# "multisession" plan): iml's permutation importance (FeatureImp), and the
# SHAP samples of the R learners (future.apply::future_lapply() over
# build_explain_sample()'s function). This function starts the workers, runs
# the work, and sets the plan back to "sequential" (no worker processes),
# which stops them.
# Why always stop them: when the steps are run by hand
# (docs/getting-started/interactive.md), a step that stopped with an error or
# was interrupted would otherwise leave the plan on multisession and workers
# running in the R session (memory, cores), and later code would run with
# that plan. (In a run of the step runner, the R process ends after a failed
# step, and its workers with it.)
# Input:  workers - how many worker processes: a number, or I(1) for a single
#                   one (with a plain 1, future would do the work in this
#                   R session; see the comment above future::plan() in
#                   step 19);
#         code    - the work, e.g. collect_stand_in_rows(FeatureImp$new(...)).
#                   R evaluates an argument only when it is first used: here
#                   inside tryCatch() on the last lines, after the workers
#                   have started;
#         what    - the learner and the work, for the error message, e.g.
#                   "ranger, permutation importance".
# Output: what code returns. Used by step 19, in its perm and SHAP branches.
with_importance_workers <- function(workers, code, what = "feature importance") {
  # Back to "sequential" whenever this function ends: work done, an error,
  # or a user interrupt (Esc or Ctrl-C; future turns it into an error). Set
  # before the workers start, so a stop while they start is covered too.
  on.exit(future::plan(future::sequential), add = TRUE)
  # Start the workers, one thread each: rscript_envs has parallelly (the
  # package future starts the workers with) set two environment variables
  # in each worker as it starts, before it loads any of the run's packages:
  #   - OMP_NUM_THREADS = 1: the thread count for OpenMP, a common way for
  #     compiled code to use several cores. data.table, which mlr3 and iml
  #     use for their tables, reads it when loaded and then uses one thread.
  #     Without it, data.table uses half the machine's cores in every worker,
  #     and many workers run far more threads than there are cores (32
  #     workers of 16 threads on a 32-core machine: step 19 took about three
  #     times as long, with the same values);
  #   - OPENBLAS_NUM_THREADS = 1: the same for OpenBLAS, the library for
  #     matrix arithmetic in the container image, but it comes too late: R
  #     loads OpenBLAS at start-up, a moment before rscript_envs sets it, so
  #     OpenBLAS keeps its threads (one per core). They stay idle unless a
  #     model multiplies large matrices (in a test with 32 workers, setting
  #     it before they started made them no faster).
  # This R session keeps its threads, and so do TabPFN, which runs in it, and
  # the tuning workers of steps 13 and 14 (started by train_methods()).
  future::plan(future::multisession, workers = workers,
               rscript_envs = c(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1"))
  # Run the work. future refuses to send work larger than
  # execution.future_globals_max_gb, at one of two checks (see
  # shap_fits_in_workers()): when it collects what to send (its message
  # names the R option future.globals.maxSize) or as it starts a worker's
  # share ("Will not launch future due to the size of the globals ...").
  # Those two pieces of text identify the refusal, which is replaced by an
  # error that names the config setting and what to change. Permutation
  # importance cannot run in this R session (see the comment above
  # future::plan() in step 19), so the run stops here, before any taxon is
  # shuffled; SHAP checks the size first (shap_fits_in_workers()) and falls
  # back to this R session. Every other error passes through unchanged.
  tryCatch(code, error = function(e) {
    future_message <- conditionMessage(e)
    refused_for_size <- grepl("future.globals.maxSize", future_message, fixed = TRUE) ||
      grepl("due to the size of the globals", future_message, fixed = TRUE)
    if (!refused_for_size) {
      stop(e)   # any other error: as it came
    }
    # The new error gives the limit in GB and ends with the first sentence of
    # future's message (the sizes; the rest repeats the code sent).
    first_sentence <- strsplit(future_message, ". ", fixed = TRUE)[[1]][1]
    limit_gb <- getOption("future.globals.maxSize") / 1024^3
    stop(sprintf(
      "%s: the work could not be sent to the worker processes: what each one would receive (the model, the training table and the functions that use them) is more than execution.future_globals_max_gb (%.3g GB) allows. Raise execution.future_globals_max_gb in the config and rerun into the same run folder (the saved tuning and models are reused). future: %s.",
      what, limit_gb, first_sentence
    ), call. = FALSE)
  })
}


# ── Saved SHAP values: reuse only what this run would compute anyway ────────

# What identifies the model SHAP explains, beyond its predictions: its settings
# and the versions of the R packages mlr3 lists for it. Step 19 saves it with
# the SHAP values (in shap_inputs, as model_identity).
# Why: the model's probabilities on its own training samples (reference_prob,
# see saved_shap_matches() below) tell most refit models apart, but not models
# that predict every training sample with certainty. A kknn with k = 1 always
# finds the sample itself as its nearest neighbour, and a large network can fit
# every training sample to a probability of 1; two such models with different
# settings give the same probabilities there, yet different SHAP values. Their
# settings differ, though. And another version of a package can fit another
# model from the same settings: a filter step that breaks ties between equally
# scored taxa another way keeps other taxa.
# Input:  model – the fitted learner (or pipeline learner) SHAP explains.
# Output: list(settings, packages):
#           settings – the model's settings that are plain values (numbers,
#                      text, TRUE/FALSE), sorted by name. Settings that are
#                      objects or functions are left out (for mlp the
#                      activation function, its arguments and the two lists of
#                      scores it reports; for the pipeline steps the functions
#                      that convert columns and the rules that pick them):
#                      most never compare as equal after being saved and read
#                      back, and none changes unless the code changes. mlp's
#                      optimiser and loss are part of the learner, not
#                      settings; their numbers, such as opt.lr, are settings
#                      and are kept.
#           packages – the versions of the R packages mlr3 lists for the model
#                      (model$packages), plus those of its filter steps, which
#                      mlr3 does not list (mlr3filters, and FSelectorRcpp for
#                      information gain); NA for one that is not installed in
#                      this R session. For TabPFN this list does not hold its
#                      own code (mlr3extralearners, the Python tabpfn and
#                      torch). A changed TabPFN is caught by its probabilities
#                      instead: it rarely predicts a training sample with
#                      certainty.
shap_model_identity <- function(model) {
  # Plain settings only (is.atomic: numbers, text, TRUE/FALSE), in name order.
  all_settings <- model$param_set$values
  plain_settings <- Filter(is.atomic, all_settings)
  plain_settings <- plain_settings[order(names(plain_settings))]

  # A filter step (preprocessing.filtering: infogain or varcor) names only
  # mlr3pipelines as its package; the packages that score and rank the taxa
  # are named by the filter it carries.
  filter_packages <- character(0)
  if (inherits(model, "GraphLearner")) {
    for (step in model$graph$pipeops) {
      if (inherits(step, "PipeOpFilter")) {
        filter_packages <- c(filter_packages, "mlr3filters", step$filter$packages)
      }
    }
  }
  package_names <- unique(c(model$packages, filter_packages))

  # The installed version of each package; NA when it is not installed.
  package_versions <- vapply(package_names, function(package_name) {
    tryCatch(as.character(utils::packageVersion(package_name)),
             error = function(e) NA_character_)
  }, character(1))
  list(settings = plain_settings, packages = package_versions)
}

# Decide whether the SHAP values an earlier run saved in this run folder can
# be reused instead of computed again.
# Step 19 saves, next to the values, what they depend on: the code version,
# the method, the iml version, the training samples and their classes, the
# rows explained, the number of draws per Shapley value, the seed and the
# model's settings and R package versions (all in `inputs`), and the model's
# probabilities on the training samples (`reference_prob`). The probabilities
# catch what the settings miss: a model refit on other rows or from another
# seed predicts differently. They cannot tell apart models that predict every
# training sample with certainty; the settings in `inputs` can (see
# shap_model_identity() above). The values are reused only when all of it is
# the same now.
# Input:  saved          – list(inputs, reference_prob, shap_all) as read from
#                          <method>_shap_values.rds, or NULL when there is none;
#         inputs         – the same list built in this run;
#         reference_prob – the model's probabilities on the background table,
#                          made in this run (stored_reference_prediction());
#         tolerance      – the largest difference in any probability still
#                          taken as the same model.
# Output: TRUE to reuse the saved values, FALSE to compute them.
# Why a tolerance on the probabilities: an .rds file stores them exactly, and a
# refit on the same machine repeats them exactly, so on one machine this is in
# effect an exact match; 1e-6 only forgives differences in the last digits.
# TabPFN on a GPU computes in half precision (16-bit numbers): if its
# arithmetic differs at all between two runs (another GPU, the CPU instead of
# the GPU, or the work split differently when the GPU is nearly full), the
# difference is larger than 1e-6 and the values are simply computed again.
# Every other input must be identical.
saved_shap_matches <- function(saved, inputs, reference_prob, tolerance = 1e-6) {
  # No saved file, or one without the parts to compare: compute.
  if (is.null(saved) || is.null(saved$inputs) || is.null(saved$reference_prob)) {
    return(FALSE)
  }
  # Any input that differs in any element: compute.
  if (!identical(saved$inputs, inputs)) {
    return(FALSE)
  }
  # Same classes and number of rows, then the largest difference in any
  # probability decides.
  old_prob <- as.matrix(as.data.frame(saved$reference_prob))
  new_prob <- as.matrix(as.data.frame(reference_prob))
  same_shape <- identical(dim(old_prob), dim(new_prob)) &&
    identical(colnames(old_prob), colnames(new_prob))
  if (!same_shape) {
    return(FALSE)
  }
  isTRUE(max(abs(old_prob - new_prob)) <= tolerance)
}
