# Helpers for summarising a "prediction set".
#
# A prediction set is one mlr3 prediction per method on samples the model never
# learned from. The notebook has three, summarised the same way so their tables
# and plots line up column by column:
#   out-of-fold – the Benchmark chunk's outer folds pooled: every training
#                 sample predicted by a model that did not see it (repeated
#                 designs: once per repeat that tested it);
#   internal    – the reserved test split (evaluation.test_split > 0),
#                 predicted by the final models (Prediction chunk);
#   external    – the independent test set (input.test_*), predicted by the
#                 final models (External Test chunk).
# For each: a metric table in the benchmark table's shape, a per-sample table,
# a per-class recall table, a bootstrap interval per metric, and a per-group
# table when the samples carry a group.
#
# Also here: the fold spread behind the benchmark table, ROC and calibration
# curve points, the two plots every prediction set gets (right/wrong per
# class, train-vs-test dumbbell), build_predict_probabilities(), which makes
# the function through which iml asks the importance chunk's model for
# probabilities, with collect_stand_in_rows(), which gathers the stand-in
# answers that function reports from the worker processes, and
# cache_reference_predictions(), which spares the importance chunk the
# predictions iml repeats for every explained sample, with
# build_explain_sample(), which makes the function that explains one sample
# with SHAP, in the importance chunk's R session or in a worker process,
# importance_worker_count(), which says how many worker processes the
# importance starts, shap_fits_in_workers(), which checks that SHAP's workers
# can receive what they need, with_importance_workers(), which starts the
# importance's worker processes (one thread each) for one piece of work and
# stops them however it ends, and
# shap_model_identity() and saved_shap_matches(), which decide when SHAP
# values saved by an earlier render can be reused.
#
# Sourced by analysis/tabflux.qmd. Scoring goes through
# R/tabflux_scoring_helpers.R (score_prediction_metrics, score_base_metrics,
# label_measure_name, recode_method_labels), so a number here means the same
# as in the benchmark table.


# ── Pooling the outer folds ───────────────────────────────────────────────────

# Pool one method's outer-fold predictions into a single object.
# Input:  outer_results – run_outer_evaluation()'s table (one row per learner x
#                         fold, `prediction` holding that fold's mlr3
#                         prediction of its test part);
#         learner_id    – the method to pool ("ranger", "tabpfn", ...).
# Output: one PredictionClassif over all folds' test parts. Under cv / lodo /
#         loo each sample appears once, under repeated_cv / subsampling once
#         per repeat that tested it. Duplicates are kept: they are different
#         predictions from different models.
pool_outer_predictions <- function(outer_results, learner_id) {
  rows <- which(outer_results$learner_id == learner_id)
  if (!length(rows)) stop("No outer-fold predictions for learner '", learner_id, "'.")
  preds <- outer_results$prediction[rows]
  if (length(preds) == 1) return(preds[[1]])
  do.call(c, c(preds, list(keep_duplicates = TRUE)))
}


# ── Per-sample table ──────────────────────────────────────────────────────────

# Flatten one prediction into a plain table, one row per predicted sample.
# Input:  pred          – an mlr3 PredictionClassif;
#         method        – the method key, written into every row;
#         sample_lookup – data.frame(row_id, Sample) from the task chunk, to
#                         restore sample names (NULL = leave NA);
#         group_lookup  – named vector row id -> group (site), the task
#                         chunk's group_lookup (NULL = no group).
# Output: data.frame with method, row_id, Sample, group, truth, response, one
#         prob.<class> column per class, and match (TRUE = right). Written to
#         test_predictions.csv / oof_predictions.csv; read by the
#         right/wrong-per-class plot.
prediction_sample_table <- function(pred, method, sample_lookup = NULL, group_lookup = NULL) {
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
#         measures – the notebook's bmr_measures (ids or Measure objects);
#         n_boot   – resamples (1000 is plenty for a 95 % interval);
#         seed     – for repeatability.
# Output: data.frame(metric, estimate, ci_low, ci_high, n_boot_valid): the
#         estimate on the full set and its interval. n_boot_valid counts the
#         resamples where the metric was defined – one that drew a single
#         class has no AUC and is skipped.
bootstrap_prediction_metrics <- function(pred, measures, n_boot = 1000L, seed = 42L) {
  measures <- normalize_mlr_measures(measures)
  point <- score_base_metrics(pred, measures)
  dt <- data.table::as.data.table(pred)
  n <- nrow(dt)
  prob_cols <- grep("^prob\\.", names(dt), value = TRUE)
  prob_mat <- as.matrix(dt[, prob_cols, with = FALSE])
  colnames(prob_mat) <- sub("^prob\\.", "", prob_cols)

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

# Everything the notebook reports about a prediction set, for every method.
# Input:  preds          – named list, method key -> PredictionClassif;
#         measures       – bmr_measures;
#         sample_lookup, group_lookup – as in prediction_sample_table();
#         n_boot, seed   – bootstrap settings (n_boot = 0 skips the interval);
#         task, positive_class, fairness_active, pta_lookup – passed to
#                          score_prediction_metrics() for the fairness gaps;
#                          NA unless the rows resolve to at least two PTA
#                          groups.
# Output: list(
#   metrics  – one row per method: method, learner_id, n, then metrics under
#              readable names ("balanced accuracy", ...), in the benchmark
#              table's shape;
#   ci       – long: method, learner_id, metric, estimate, ci_low, ci_high
#              (NULL when n_boot = 0);
#   samples  – the per-sample tables of all methods stacked;
#   by_group – one row per method x group with n, the counterpart of the LODO
#              table (NULL without groups);
#   by_class – one row per true class with each method's recall and the
#              classes it is confused with, from per_class_recall_table()
#              on the stacked per-sample tables).
summarise_prediction_set <- function(preds, measures, sample_lookup = NULL, group_lookup = NULL,
                                     n_boot = 1000L, seed = 42L, task = NULL,
                                     positive_class = "", fairness_active = FALSE,
                                     pta_lookup = NULL) {
  measures <- normalize_mlr_measures(measures)
  metric_rows <- list(); ci_rows <- list(); sample_rows <- list(); group_rows <- list()

  for (method in names(preds)) {
    pred <- preds[[method]]
    n_pred <- length(pred$row_ids)

    scores <- score_prediction_metrics(
      pred, measures = measures, task = task, positive_class = positive_class,
      fairness_active = fairness_active, pta_lookup = pta_lookup
    )
    metric_rows[[method]] <- cbind(data.frame(learner_id = method, n = n_pred), scores)

    if (n_boot > 0) {
      ci <- bootstrap_prediction_metrics(pred, measures, n_boot = n_boot, seed = seed)
      ci$learner_id <- method
      ci_rows[[method]] <- ci
    }

    samples <- prediction_sample_table(pred, method, sample_lookup, group_lookup)
    sample_rows[[method]] <- samples

    # Per-group scores: fewer than two samples cannot support a metric; a group
    # with one class only gets accuracy-type numbers but no AUC (NA).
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

  tidy <- function(df) {
    if (!length(df)) return(NULL)
    df <- dplyr::bind_rows(df)
    df$method <- recode_method_labels(df$learner_id)
    df <- dplyr::rename_with(df, label_measure_name)
    df <- dplyr::mutate(df, dplyr::across(dplyr::where(is.numeric), ~ round(.x, 4)))
    dplyr::relocate(df, method, learner_id)
  }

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
#
# Why this table exists: balanced accuracy IS the mean of the per-class recalls,
# so the single number hides which classes a model actually gets. On an
# unbalanced problem two learners can sit within a point of each other on plain
# accuracy while one of them never gets the smallest class right - it has
# learned to answer with the majority class, which is nearly free accuracy. This
# table shows that directly, and the confusion column says where the misses
# went, which is usually the biologically interesting part (a fermented food
# called by its unfermented neighbour, say).
#
# Input:  samples          - a per-sample prediction table with columns method,
#                            truth and response: summarise_prediction_set()$samples,
#                            or the External Test chunk's table. Rows without a
#                            truth label (prediction-only samples, controls) are
#                            dropped, so the external set can be passed whole.
#         reference_method - the method the `confused_with` column describes.
#                            Default: the method with the highest mean recall,
#                            i.e. the best on this set by balanced accuracy.
#         n_confusions     - how many wrong classes to name per row.
# Output: data.frame(class, n, one recall column per method named as the tables
#         label it, confused_with), ordered by the reference method's recall so
#         the classes it fails on are last, then a final "mean (= balanced
#         accuracy)" row.
#
#         That mean is computed on the POOLED predictions of this set. The
#         benchmark table averages the per-fold balanced accuracies instead, so
#         the two differ when the folds hold unequal numbers of samples; both
#         are right, they answer slightly different questions.
#
#         Written to metrics/per_class_recall_<set>.csv by the notebook.
per_class_recall_table <- function(samples, reference_method = NULL, n_confusions = 2L) {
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

  confused <- vapply(classes, function(cl) {
    rows <- method == reference_method & truth == cl & response != cl
    if (!any(rows)) return("-")
    wrong <- sort(table(response[rows]), decreasing = TRUE)
    paste(names(wrong)[seq_len(min(n_confusions, length(wrong)))], collapse = ", ")
  }, character(1))

  out <- data.frame(class = classes, n = as.integer(n_class),
                    stringsAsFactors = FALSE, check.names = FALSE)
  for (m in methods) out[[recode_method_labels(m)]] <- round(recall[classes, m], 3)
  out$confused_with <- unname(confused)

  # Best-handled classes first, so the ones the model loses are at the bottom.
  out <- out[order(-recall[classes, reference_method]), , drop = FALSE]
  rownames(out) <- NULL

  mean_row <- out[1, , drop = FALSE]
  mean_row$class <- "mean (= balanced accuracy)"
  mean_row$n <- sum(out$n)
  for (m in methods) mean_row[[recode_method_labels(m)]] <- round(mean(recall[, m], na.rm = TRUE), 3)
  mean_row$confused_with <- paste("confusions shown for", recode_method_labels(reference_method))
  out <- rbind(out, mean_row)
  rownames(out) <- NULL
  out
}


# ── Spread across the outer folds ─────────────────────────────────────────────

# Mean and SD of every metric across the outer folds, per method: the spread
# behind the benchmark table. The SD is fold-to-fold spread (group to group
# under LODO), reported as such and not as a standard error – folds share
# training data, so cross-validation has no unbiased variance estimate
# (Bengio & Grandvalet 2004).
# Input:  fold_metrics – the Benchmark chunk's labelled per-fold table
#                        (method, iteration, metric columns with readable
#                        names, plus bookkeeping columns).
# Output: long data.frame(method, metric, mean, sd, n_folds).
fold_metric_spread <- function(fold_metrics) {
  bookkeeping <- c("method", "learner_id", "task_id", "resampling_id", "iteration",
                   "n_test", "class_counts", "heldout_group", "heldout_dataset")
  metric_cols <- setdiff(names(fold_metrics)[vapply(fold_metrics, is.numeric, logical(1))], bookkeeping)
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


# ── Curves ────────────────────────────────────────────────────────────────────

# ROC curve points of one prediction (binary tasks).
# Input:  pred, positive_class. Output: data.frame(fpr, tpr) from (0,0) to
# (1,1), samples ranked by P(positive). Tied probabilities keep their row
# order, so a block of ties is drawn as a staircase, not the diagonal chord.
roc_curve_points <- function(pred, positive_class) {
  dt <- data.table::as.data.table(pred)
  p <- dt[[paste0("prob.", positive_class)]]
  y <- dt$truth == positive_class
  ord <- order(p, decreasing = TRUE)
  y <- y[ord]
  n_pos <- sum(y); n_neg <- sum(!y)
  if (n_pos == 0 || n_neg == 0) return(data.frame(fpr = c(0, 1), tpr = c(0, 1)))
  data.frame(fpr = c(0, cumsum(!y) / n_neg), tpr = c(0, cumsum(y) / n_pos))
}

# ROC points per outer fold plus the pooled folds, for one method.
# Output: data.frame(fold, fpr, tpr) with fold = "pooled" for the pooled set;
# the notebook draws the folds in grey behind the pooled curve.
roc_curves_by_fold <- function(outer_results, learner_id, positive_class) {
  rows <- which(outer_results$learner_id == learner_id)
  per_fold <- lapply(rows, function(i) {
    pts <- roc_curve_points(outer_results$prediction[[i]], positive_class)
    pts$fold <- as.character(outer_results$iteration[[i]])
    pts
  })
  pooled <- roc_curve_points(pool_outer_predictions(outer_results, learner_id), positive_class)
  pooled$fold <- "pooled"
  out <- dplyr::bind_rows(c(per_fold, list(pooled)))
  out[, c("fold", "fpr", "tpr")]
}

# Calibration (reliability) curve points: predicted probability binned, and
# the observed fraction of positives in each bin. A well-calibrated model
# lies on the diagonal; the Platt correction in the Benchmark chunk is a fit
# to exactly this relationship.
# Input:  pred, positive_class, bins (equal-width on [0, 1]).
# Output: data.frame(bin, p_mean, obs_frac, n) for the non-empty bins.
calibration_curve_points <- function(pred, positive_class, bins = 10L) {
  dt <- data.table::as.data.table(pred)
  p <- dt[[paste0("prob.", positive_class)]]
  y <- as.numeric(dt$truth == positive_class)
  edges <- seq(0, 1, length.out = bins + 1)
  bin <- pmin(pmax(findInterval(p, edges, rightmost.closed = TRUE), 1L), bins)
  out <- dplyr::summarise(
    dplyr::group_by(data.frame(bin = bin, p = p, y = y), bin),
    p_mean = mean(p), obs_frac = mean(y), n = dplyr::n(), .groups = "drop"
  )
  as.data.frame(out)
}


# ── Plots ─────────────────────────────────────────────────────────────────────

# Right / wrong per true class, one facet row per method. Works for any
# prediction set.
# Input:  samples – the stacked per-sample table (summarise_prediction_set()$samples,
#                   columns method, truth, match); class_levels – class order;
#         title.
# Output: a ggplot; bars are percent of each true class's samples.
plot_prediction_by_class <- function(samples, class_levels, title) {
  method_label <- recode_method_labels(samples$method)
  plot_df <- data.frame(
    method = method_label,
    truth = factor(as.character(samples$truth), levels = class_levels),
    match = factor(ifelse(samples$match, "TRUE", "FALSE"), levels = c("TRUE", "FALSE"))
  )
  plot_df <- dplyr::count(plot_df, method, truth, match, name = "n")
  plot_df <- dplyr::mutate(dplyr::group_by(plot_df, method, truth),
                           pct = 100 * n / sum(n), label = paste0(round(pct, 1), "%"))
  plot_df <- dplyr::ungroup(plot_df)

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
# that either is good; a long one with the test dot to the left is optimism, or
# a shift between the training and the test population.
# Input:  bench_df    – benchmark table (method, learner_id, metrics);
#         fold_spread – fold_metric_spread() output (method, metric, sd);
#         test_df     – a prediction-set metric table of the same shape;
#         test_ci     – its ci table (method, metric, ci_low, ci_high), or NULL;
#         test_label  – "Internal test", "External test", ...
# Output: list(by_method, by_metric): two ggplots, one panel per method and
#         one panel per metric.
plot_dumbbell <- function(bench_df, fold_spread, test_df, test_ci = NULL, test_label = "Test") {
  id_cols <- c("method", "learner_id", "n")
  metric_cols <- setdiff(intersect(names(bench_df), names(test_df)), id_cols)

  bench_long <- tidyr::pivot_longer(bench_df[, c("method", metric_cols)], -method,
                                    names_to = "metric", values_to = "train")
  test_long <- tidyr::pivot_longer(test_df[, c("method", metric_cols)], -method,
                                   names_to = "metric", values_to = "test")
  df <- dplyr::inner_join(bench_long, test_long, by = c("method", "metric"))
  df <- dplyr::left_join(df, fold_spread[, c("method", "metric", "sd")], by = c("method", "metric"))
  if (!is.null(test_ci)) {
    df <- dplyr::left_join(df, test_ci[, c("method", "metric", "ci_low", "ci_high")],
                           by = c("method", "metric"))
  } else {
    df$ci_low <- NA_real_; df$ci_high <- NA_real_
  }
  df$metric <- factor(df$metric, levels = rev(sort(unique(df$metric))))
  x_min <- min(c(df$train - df$sd, df$test, df$ci_low), na.rm = TRUE)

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
      ggplot2::scale_x_continuous(limits = c(min(0, x_min), 1)) +
      ggplot2::labs(x = "Score (bars: +/- 1 SD across folds; bootstrap 95 % interval)",
                    colour = "Prediction set") +
      ggplot2::theme_minimal(base_size = 14) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
                     legend.position = "bottom")
  }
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

# Build the function through which iml asks the model for class probabilities.
#
# iml treats the model as a black box: it hands over a plain data frame of
# samples x taxa and wants back a data frame of class probabilities, one row
# per sample, in the same order. Our model is an mlr3 learner, which predicts
# on an mlr3 task, so the function rebuilds a task around iml's data: it copies
# the template row (a row of the training task) once per sample, so that
# column names, types and factor levels are those of training, writes iml's
# values into the taxon columns, puts a dummy class into the target column,
# and makes the task. It would also copy the training task's other column
# roles (e.g. "group"), but the template holds only the target and the taxa
# (task_train$data() leaves the other columns out), so there are none to
# copy; a prediction does not need them.
#
# Why a function that builds the function, instead of writing it out in step
# 19: for permutation importance iml spreads its work over worker R processes
# (through the future package, which runs R code in parallel), and for SHAP
# step 19 shares the explained samples out to them (build_explain_sample()
# below; R learners with more than one thread). Both send them
# the prediction function, the model and the data, but none of the other
# objects of the step's workspace: the steps run in R's global environment,
# and R sends a function written there without that environment's objects
# (in a worker, the function looks for them in the worker's own global
# environment, which is empty). When step 19 still wrote the function out
# itself, the function looked up feature_cols, task_template, the classes
# and the column roles there, so permutation importance stopped with
# "object 'feature_cols' not found" whenever it used workers.
# Made here, the function keeps those four objects with it: they are the
# arguments of this call, and R sends a function to a worker together with
# the variables of the call that made it. force() makes R take each
# argument's value now; otherwise R would only note where to find it, and
# look for it in the worker, in vain.
# The probabilities are the same as from the former function in step 19.
#
# The function also reports the answers of the majority-class stand-in
# (preprocessing.learner_fallback). When the stand-in answers a prediction,
# mlr3 writes a row in the model's log (stand_in_log_messages,
# R/tabflux_training_helpers.R). In a worker process that log belongs to the
# worker's copy of the model and never comes back, so the stand-in check of
# step 19 could not see those answers. Now, after each prediction, the
# function looks at the rows the prediction added to the log; if the stand-in
# answered, it sends those rows on as a signal (an R condition of class
# "tabflux_stand_in_rows", raised with signalCondition()). future hands the
# signals of its worker processes on to the main R process, and
# collect_stand_in_rows() below receives them there, from the workers and
# from the main process alike: step 19 counts the stand-in's answers this
# way for permutation importance and for SHAP, wherever they ran. A signal
# nobody waits for does nothing.
#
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
#         log_threshold - which messages mlr3's logger prints; by default
#                         the threshold of this R session, which step 03 set
#                         from execution.log_threshold, taken when the
#                         function is made, so that the worker processes print
#                         what this session prints (see the function body).
# Output: function(model, newdata) returning a data frame of class
#         probabilities, one row per row of newdata, in the same order, and
#         signalling the stand-in's answers (above). Step 19 wraps it in
#         cache_reference_predictions() below and hands it to iml::Predictor.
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
    # Restore non-feature roles (group, stratum, etc.) so the learner doesn't complain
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
    # report.
    # mlr3 hands the threshold to its own worker processes; iml does not, so
    # the function does it. In this R session it changes nothing.
    lgr::get_logger("mlr3")$set_threshold(log_threshold)
    # Where the model's log stands before this prediction (0 rows before its
    # first message), for the stand-in check after it.
    log_rows_before <- if (is.null(model$state$log)) 0L else nrow(model$state$log)
    prediction <- model$predict(pred_task)

    # Did the stand-in answer this prediction? Then send the rows it added to
    # the log (see above). The same reading of the log as stand_in_calls() in
    # R/tabflux_training_helpers.R, written out here because a worker process
    # has none of TabFlux's functions.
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
        # (a "muffle" restart, as R's warnings offer). future takes it: it keeps
        # the signal and passes it on to the main R process when it collects
        # the work. Without it, a signal raised while future runs in the main R
        # process itself would reach collect_stand_in_rows() twice, once
        # directly and once from future.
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
    # usually returns them in that order, but not when the majority-class
    # stand-in answered for the samples the learner returned without
    # probabilities (preprocessing.learner_fallback): mlr3 then puts the
    # stand-in's rows last. Matching by row id puts every row back in its
    # place, so the importance pairs each sample with its own prediction.
    sample_order <- match(pred_task$row_ids, prediction$row_ids)
    as.data.frame(prediction$prob[sample_order, , drop = FALSE])
  }
}


# Run iml's permutation importance (step 19: FeatureImp$new(...)), or step
# 19's SHAP (the stored prediction, then the explained samples), and gather,
# while it runs, the stand-in answers that the prediction function of
# build_predict_probabilities() above reports, from the worker processes and
# from this R process.
#
# How: withCallingHandlers() runs `expr` with a listener for those signals
# (conditions of class "tabflux_stand_in_rows"). The listener keeps the log
# rows each signal carries and lets the prediction go on. R evaluates an
# argument only when it is first used, so `expr` runs inside
# withCallingHandlers(), with the listener on for every prediction it makes.
# The rows are kept in an environment, which the listener can add to (a list
# changed inside the listener would be a copy, lost when it returns).
#
# Input:  expr - the call to run, e.g. FeatureImp$new(predictor, ...), or
#                future.apply::future_lapply() or lapply() over the SHAP
#                samples.
# Output: a list: value - what expr returned (the FeatureImp object, the
#         list of the samples' results); log - the gathered rows, one table
#         shaped like a learner's log (columns stage, class, condition), with
#         no rows when the stand-in did not answer. Step 19 hands log to
#         report_importance_stand_in() (R/tabflux_training_helpers.R).
collect_stand_in_rows <- function(expr) {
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
#
# Why: for every explained sample, iml's Shapley$new() asks the model for two
# predictions that it uses only to label its printout, never to compute the
# Shapley values: the prediction for that one sample, and the predictions for
# the whole background table (all training rows). Only the third call, on the
# made-up rows where some taxa are swapped in from other samples, feeds the
# values. With TabPFN every call starts a fresh R process (the learner runs
# encapsulated, see prepare_method_learner()), about 10 s each, so these two
# repeated calls took two thirds of the SHAP step: 52 min for 100 samples in
# the MetaFlux demo. The background table never changes and each explained
# sample is one of its rows, so a single prediction of that table answers all
# of them. Calls on any other data (the made-up rows, permutation importance's
# shuffled copies) go to the model exactly as before, so the Shapley values
# and the importance scores do not change.
#
# Input:  predict_fun – function(model, newdata) returning a data frame of class
#                       probabilities, one row per row of newdata (the function
#                       the importance chunk builds for iml::Predictor);
#         reference   – data frame of the rows iml explains and samples from
#                       (temp_tab in the importance chunk, features only).
# Output: a function(model, newdata) with the same contract. It predicts the
#         reference once, the first time it is needed, and then answers
#           * newdata equal to the whole reference -> the stored table;
#           * one row equal to a reference row     -> that row of the table;
#           * anything else                         -> predict_fun(model, newdata).
#         "Equal" means the same numbers in the same feature columns; a row
#         that differs in anything goes to the model. attr(., "counter") is an
#         environment with model_calls and reused_calls, which the importance
#         chunk prints so the saving is visible. A worker process counts in its
#         own copy of it, so each explained sample reports what it cost
#         (build_explain_sample() below) and step 19 adds that up.
#         attr(., "reference_predictions") is the function that makes (once)
#         and returns the stored table; read it through
#         stored_reference_prediction() below. Made before the samples are
#         sent to worker processes, the stored table goes with them.
cache_reference_predictions <- function(predict_fun, reference) {
  # Take the function now: until its first use R would keep only a note to
  # look up predict_probabilities in step 19's workspace, which iml's worker
  # processes do not have (see build_predict_probabilities() above).
  force(predict_fun)
  reference <- as.data.frame(reference)
  feature_cols <- names(reference)
  reference_matrix <- unname(as.matrix(reference))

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
    newdata <- as.data.frame(newdata)[, feature_cols, drop = FALSE]
    new_matrix <- unname(as.matrix(newdata))

    # The whole background table, as iml passes it for every explained sample.
    if (nrow(new_matrix) == nrow(reference_matrix) &&
        isTRUE(all(new_matrix == reference_matrix))) {
      counter$reused_calls <- counter$reused_calls + 1L
      return(reference_predictions(model))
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
        return(reference_predictions(model)[match_row[1], , drop = FALSE])
      }
    }

    # Anything else is new data for the model.
    counter$model_calls <- counter$model_calls + 1L
    as.data.frame(predict_fun(model, newdata))
  }

  attr(function_with_cache, "counter") <- counter
  attr(function_with_cache, "reference_predictions") <- reference_predictions
  function_with_cache
}

# The model's stored predictions on the reference table, made now if they are
# not there yet.
#
# Why the importance chunk calls this before the SHAP loop: (1) the stored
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
#
# Step 19 explains the samples one after another in its own R session, or,
# for the R learners with execution.num_threads above 1, shares them out to
# worker processes (future.apply::future_lapply()). Both ways call the
# function made here, so a sample's values do not depend on where it is
# explained.
#
# Why a function that builds the function: as for build_predict_probabilities()
# above, R sends a function written in step 19 (in R's global environment) to
# a worker without the objects of that environment, and the worker would not
# find the predictor, the table or the seed. Made here, the function keeps the
# arguments of this call with it; force() makes R take their values now.
#
# What the built function does for the sample at position i of the table:
#   1. notes where the model-call counter of predict_with_cache stands (see 4);
#   2. starts R's random-number generator from the sample's own seed: the run
#      seed + 400 + the sample's task row id, with the generator kind named
#      (Mersenne-Twister, Inversion, Rejection). Whatever generator the R
#      process had before (future gives each sample in a worker a random
#      stream of its own), the sample then draws the same numbers;
#   3. iml's Shapley$new() computes the sample's Shapley values: it draws
#      which samples to mix in and the order of the taxa, and asks the model
#      for the probabilities of the made-up rows (one model call). Its two
#      other requests, the sample itself and the whole table, are answered
#      from the stored prediction (cache_reference_predictions() above), which
#      step 19 makes before the first sample (stored_reference_prediction()):
#      made inside a sample's call, it would fall between that sample's seed
#      and its draws, and ranger, for one, draws a random number for every
#      prediction;
#   4. returns the values with the sample's position (column sample_id), and
#      the model calls and repeated requests the sample cost, read from the
#      counter of predict_with_cache. A worker process counts in its own copy
#      of that counter, which stays in the worker; returned with each
#      sample, the counts reach step 19 from wherever the sample ran.
# The same steps as the loop step 19 had before, sample for sample, so the
# values are the same as that loop's, number for number
# (tests/test_prediction_helpers.R).
#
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
    counter <- attr(predict_with_cache, "counter")
    model_calls_before <- counter$model_calls
    reused_calls_before <- counter$reused_calls

    set.seed(seed + 400L + task_row_ids[i],
             kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    shapley <- iml::Shapley$new(
      predictor,
      x.interest = explained_data[i, , drop = FALSE],
      sample.size = sample_size
    )
    sample_results <- dplyr::mutate(shapley$results, sample_id = i)

    list(
      results      = sample_results,
      model_calls  = counter$model_calls - model_calls_before,
      reused_calls = counter$reused_calls - reused_calls_before
    )
  }
}


# ── Worker processes for the feature importance (step 19) ───────────────────

# How many worker processes step 19 starts for the feature importance.
#
# execution.num_threads says how many, but never more than the cores this R
# process may use (parallelly::availableCores(): every core of the machine,
# unless a container CPU limit, a job scheduler or CPU pinning allows fewer;
# the same count as num_threads "auto" in step 03), and, for SHAP, never more
# than the samples to explain (more would sit idle).
# Why: more workers than cores do not run faster, and parallelly (the package
# future starts the workers with) refuses to start more than three times as
# many workers as cores. Before, only SHAP was kept to the cores: permutation
# importance started num_threads workers, so a config written for a larger
# machine (num_threads: 32 in a container limited to 4 CPUs) stopped the run
# in step 19, its last step. The values do not depend on the number of
# workers (see the seeds in the perm and SHAP branches of step 19), so the
# cap changes no number.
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
#
# future sends each worker process what its work needs, and refuses to send
# more than execution.future_globals_max_gb (step 03 sets it as the R option
# future.globals.maxSize; 2 GB by default): the run then stopped with an
# error that names only that R option. Each SHAP worker receives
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
# its size plus 1 MB, which leaves room for those few KB. Otherwise
# step 19 explains the samples one after another in this R session, where
# nothing is sent: the values are the same (each sample has its own seed,
# see build_explain_sample()), only slower. A note says so and names the
# setting to raise.
# Input:  explain_function - the function made by build_explain_sample();
#         limit_gb         - execution.future_globals_max_gb (step 03);
#         method           - the learner, for the note;
#         n_samples        - how many samples SHAP explains, for the note;
#         n_workers        - how many worker processes it would have used
#                            (importance_worker_count()), for the note.
# Output: TRUE when it fits (step 19 uses the workers), FALSE after the note.
shap_fits_in_workers <- function(explain_function, limit_gb, method, n_samples, n_workers) {
  size_gb <- parallelly::serializedSize(explain_function) / 1024^3
  needed_gb <- 2 * size_gb + 1 / 1024   # twice the function, plus 1 MB (1/1024 GB) for future's few KB; see above
  if (needed_gb < limit_gb) {
    return(TRUE)
  }
  # The value to raise the setting to is printed 1% above needed_gb: rounded
  # to three digits, it is then always above what is needed and never the
  # same number as the limit printed before it.
  report_note(sprintf(
    "%s, SHAP: each worker process would receive %.3g GB (the model, the training table and the function that explains a sample). future counts that twice against execution.future_globals_max_gb, so step 19 uses the worker processes only when that setting is more than twice as much plus 1 MB; it is %.3g GB. The %d samples are explained one after another in the run's own R process instead of in %d worker processes: the same values, but slower. To use the worker processes, raise execution.future_globals_max_gb to %.3g or more.",
    method, size_gb, limit_gb, n_samples, n_workers, needed_gb * 1.01
  ))
  FALSE
}

# Run one piece of step 19's work in worker processes, then stop them, however
# the work ends.
#
# Step 19 has two kinds of work done in worker processes (background R
# processes that the future package starts, its "multisession" plan): iml's
# permutation importance (FeatureImp), and the SHAP samples of the R learners
# (future.apply::future_lapply() over build_explain_sample()'s function).
# This function starts the workers, runs the work, and sets the plan back to
# "sequential" (no worker processes), which stops them. on.exit() runs that
# last part whenever the function ends: when the work is done, when it stops
# with an error, and when the user interrupts it (Esc or Ctrl-C; future turns
# an interrupt into an error). It is set up before the workers start, so a
# stop while they start is covered too.
# Before, step 19 started the workers in its own code and stopped them only
# at its end. When the steps are run by hand
# (docs/getting-started/interactive.md), a step that stopped with an error,
# or was interrupted, left the plan on multisession and workers running in
# the R session (memory, cores); later code then ran with that plan. (In a
# run of the step runner, the R process ends after a failed step, and its
# workers with it.)
#
# The workers compute on one thread each. rscript_envs has parallelly (the
# package future starts the workers with) set two environment variables in
# each worker as it starts (with Sys.setenv()), before the worker loads any
# of the run's packages:
#   - OMP_NUM_THREADS = 1: the number of threads for OpenMP, a common way for
#     compiled code to use several cores. data.table, which mlr3 and iml use
#     for their tables, reads it when the worker loads data.table, and then
#     uses one thread. Without it, data.table uses half the machine's cores
#     in every worker, and many workers then run far more threads than there
#     are cores: with 32 workers of 16 threads each on a 32-core machine,
#     step 19 took about three times as long, with the same values;
#   - OPENBLAS_NUM_THREADS = 1: the same for OpenBLAS, the library for matrix
#     arithmetic in the container image, but in the workers it comes too
#     late. R loads OpenBLAS when it starts, and OpenBLAS reads the variable
#     then, a moment before rscript_envs sets it; so OpenBLAS keeps the
#     threads it started (one per core). They stay idle unless a model
#     multiplies large matrices: in a test with 32 workers, workers whose
#     OpenBLAS ran on one thread (the variable set before they started) were
#     no faster.
# This R session keeps its threads, and so do TabPFN, which runs in it, and
# the tuning workers of steps 13 and 14 (started by train_methods()).
#
# When future refuses to send the work to the workers because it is larger
# than execution.future_globals_max_gb, its error names only the R option
# future.globals.maxSize. It refuses at one of two checks (see
# shap_fits_in_workers()): when it collects what to send (the message then
# names future.globals.maxSize) or as it starts a worker's share of the work
# ("Will not launch future due to the size of the globals ..."); those two
# pieces of text identify the refusal. That error is replaced by one that
# names the config setting, says what to change, and ends with the first
# sentence of future's message (the sizes; the rest repeats the code sent).
# Permutation importance cannot run in this R session (see the comment above
# future::plan() in step 19), so for it the run stops there, before any
# taxon is shuffled; SHAP checks the size first (shap_fits_in_workers()) and
# falls back to this R session. Every other error passes through unchanged.
#
# Input:  workers - how many worker processes: a number, or I(1) for a single
#                   one (future would do the work of a plain 1 in this R
#                   session, see the comment above future::plan() in step
#                   19);
#         code    - the work, e.g. collect_stand_in_rows(FeatureImp$new(...)).
#                   R evaluates an argument only when it is first used: here
#                   inside tryCatch() on the last lines, after the workers
#                   have started;
#         what    - the learner and the work, for the error message, e.g.
#                   "ranger, permutation importance".
# Output: what code returns. Used by step 19, in its perm and SHAP branches.
with_importance_workers <- function(workers, code, what = "feature importance") {
  on.exit(future::plan(future::sequential), add = TRUE)
  future::plan(future::multisession, workers = workers,
               rscript_envs = c(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1"))
  tryCatch(code, error = function(e) {
    future_message <- conditionMessage(e)
    refused_for_size <- grepl("future.globals.maxSize", future_message, fixed = TRUE) ||
      grepl("due to the size of the globals", future_message, fixed = TRUE)
    if (!refused_for_size) {
      stop(e)   # any other error: as it came
    }
    first_sentence <- strsplit(future_message, ". ", fixed = TRUE)[[1]][1]
    limit_gb <- getOption("future.globals.maxSize") / 1024^3
    stop(sprintf(
      "%s: the work could not be sent to the worker processes: what each one would receive (the model, the training table and the functions that use them) is more than execution.future_globals_max_gb (%.3g GB) allows. Raise execution.future_globals_max_gb in the config and rerun into the same run folder (the saved tuning and models are reused). future: %s.",
      what, limit_gb, first_sentence
    ), call. = FALSE)
  })
}


# ── Saved SHAP values: reuse only what this render would compute anyway ─────

# What identifies the model SHAP explains, beyond its predictions: its settings
# and the versions of the R packages mlr3 lists for it. Saved with the SHAP
# values.
#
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
#                      objects or functions are left out: for mlp the
#                      activation function, its arguments and the two lists of
#                      scores it reports; for the pipeline steps the functions
#                      that convert columns and the rules that pick the
#                      columns. Most of them never compare as equal after
#                      being saved and read back, and none of them changes
#                      unless the code changes. (mlp's optimiser and loss are
#                      not settings but part of the learner; their numbers,
#                      such as opt.lr, are settings and are kept.)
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

  package_versions <- vapply(package_names, function(package_name) {
    tryCatch(as.character(utils::packageVersion(package_name)),
             error = function(e) NA_character_)
  }, character(1))
  list(settings = plain_settings, packages = package_versions)
}

# Decide whether SHAP values saved in the run folder by an earlier render can
# be used instead of computing them again.
#
# The importance chunk saves, next to the values, what they depend on: the code
# version, the method, the iml version, the training samples and their
# classes, the rows explained, the number of draws per Shapley value, the seed
# and the model's settings and R package versions (all in `inputs`), and the model's
# probabilities on the training samples (`reference_prob`). The probabilities
# catch what the settings miss: a model refit on other rows or from another
# seed predicts differently. They cannot tell apart models that predict every
# training sample with certainty; the settings in `inputs` can (see
# shap_model_identity() above). The values are reused only when all of it is
# the same now.
# Input:  saved          – list(inputs, reference_prob, shap_all) as read from
#                          <method>_shap_values.rds, or NULL when there is none;
#         inputs         – the same list built in this render;
#         reference_prob – the model's probabilities on the background table,
#                          made in this render (stored_reference_prediction());
#         tolerance      – the largest difference in any probability still
#                          taken as the same model.
# Output: TRUE to reuse the saved values, FALSE to compute them.
# Why a tolerance on the probabilities: an .rds file stores them exactly, and a
# refit on the same machine repeats them exactly, so on one machine this is in
# effect an exact match; 1e-6 only forgives differences in the last digits.
# TabPFN on a GPU computes in half precision (16-bit numbers): if its arithmetic differs at all between two renders (another GPU,
# the CPU instead of the GPU, or the work split differently when the GPU is
# nearly full), the difference is larger than 1e-6 and the values are simply
# computed again. Every other input must be identical.
saved_shap_matches <- function(saved, inputs, reference_prob, tolerance = 1e-6) {
  if (is.null(saved) || is.null(saved$inputs) || is.null(saved$reference_prob)) {
    return(FALSE)
  }
  if (!identical(saved$inputs, inputs)) {
    return(FALSE)
  }
  old_prob <- as.matrix(as.data.frame(saved$reference_prob))
  new_prob <- as.matrix(as.data.frame(reference_prob))
  same_shape <- identical(dim(old_prob), dim(new_prob)) &&
    identical(colnames(old_prob), colnames(new_prob))
  if (!same_shape) {
    return(FALSE)
  }
  isTRUE(max(abs(old_prob - new_prob)) <= tolerance)
}
