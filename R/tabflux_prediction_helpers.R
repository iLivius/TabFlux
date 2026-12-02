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
# class, train-vs-test dumbbell), and cache_reference_predictions(), which
# spares the importance chunk the predictions iml repeats for every explained
# sample, with shap_model_identity() and saved_shap_matches(), which decide
# when SHAP values saved by an earlier render can be reused.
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
#         chunk prints so the saving is visible. attr(., "reference_predictions")
#         is the function that makes (once) and returns the stored table; read
#         it through stored_reference_prediction() below.
cache_reference_predictions <- function(predict_fun, reference) {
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
# table is otherwise made inside the first explained sample's Shapley call,
# between that sample's seed and its random draws, so the first sample would
# draw differently depending on whether the table already existed; (2) the
# table helps identify the model, which is how saved SHAP values are matched
# to the model they explain (saved_shap_matches() below).
# Input:  predict_with_cache – a function made by cache_reference_predictions();
#         model              – the fitted model it predicts with.
# Output: the data frame of class probabilities, one row per reference row.
#         Counted as one model call, not as a reused one.
stored_reference_prediction <- function(predict_with_cache, model) {
  attr(predict_with_cache, "reference_predictions")(model)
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
