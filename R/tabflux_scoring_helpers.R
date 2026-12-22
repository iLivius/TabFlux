# =============================================================================
# Scoring helpers: predictions -> metric tables (R/tabflux_scoring_helpers.R)
# =============================================================================
# Why: TabFlux scores its models on several sets of samples they never learned
#   from (outer folds, pooled out-of-fold predictions, internal and external
#   test set). All go through these functions, so every table carries the
#   same metrics under the same names and can be compared column by column.
#   A metric that cannot be computed (e.g. AUC on a single-class test set)
#   gives a missing value (NA or NaN) instead of stopping the run. For a
#   binary target with a protected attribute, fairness gaps are added.
# Used by: steps 14 (scripts/steps/14_benchmark.R) and 18
#   (scripts/steps/18_external_test.R); R/tabflux_prediction_helpers.R, for the
#   out-of-fold set (step 14), the internal test set (step 15) and the
#   bootstrap intervals; tests/test_prediction_helpers.R. Loaded in step 02.
# Main functions:
#   score_prediction_metrics()   - one prediction -> one row of metrics.
#   score_base_metrics()         - the same without fairness gaps, as a named
#                                  vector (bootstrap and per-group scores).
#   collect_benchmark_scores()   - one row per learner x outer fold.
#   aggregate_benchmark_scores() - fold means per learner -> bench_df.
#   fairness_group_stats(), fairness_gap_note() - the per-group rates behind
#                                  the fairness gaps, and step 14's note on them.
#   label_measure_name(), recode_method_labels() - readable metric and
#                                  method names for tables, CSVs and plots.
# Terms:
#   Prediction - mlr3 object holding, per test sample, the true class (truth),
#                the predicted class (response) and the class probabilities.
#   Measure    - mlr3 object turning a Prediction into one number, e.g.
#                "classif.bacc"; msr("id") builds one from its id.
#   PTA        - protected attribute: the metadata column set in dataset.pta
#                (e.g. site). Fairness gap: how far the model's true-positive
#                rate, false-positive rate or balanced accuracy differs
#                between the PTA groups (highest minus lowest).
#   LODO       - leave-one-dataset-out (evaluation.outer: lodo): each outer
#                fold holds out one whole group of dataset.group, e.g. a study.
# =============================================================================

# The smallest number of DISTINCT samples of a class a PTA group needs for its
# rate of that class to count in a fairness gap: positives for the
# true-positive rate, negatives for the false-positive rate, both for the
# balanced accuracy. A rate from one to four samples moves in steps of 20 % or
# more (one sample gives 0 or 1), so a gap set by such a group says more about
# its size than about the model. A fixed rule, not a config setting.
# Distinct samples, not predictions: under repeated_cv or subsampling a
# sample is predicted once per repeat that tested it, and those repeats must
# not lift a group of two samples over the bar.
fairness_min_class_n <- 5L

# Readable metric names: "classif.bacc" -> "balanced accuracy".
# Input: mlr3 measure ids, as column names (from score_prediction_metrics())
#   or as the values of a "metric" column (bootstrap interval tables).
# Output: the same vector with plain names; an unknown id passes through.
# Applied to bench_df and fold_metrics (step 14), to the tables of
#   summarise_prediction_set() (R/tabflux_prediction_helpers.R; e.g. pred_df
#   in step 15) and to the external-test tables (step 18), so these are the
#   metric column headers of the CSV files in metrics/ and the metric names
#   in the plots.
label_measure_name <- function(x) {
  dplyr::case_when(
    x == "classif.acc" ~ "accuracy",
    x == "classif.bacc" ~ "balanced accuracy",
    x == "classif.precision" ~ "precision",
    x == "classif.recall" ~ "recall",
    x == "classif.specificity" ~ "specificity",
    x == "classif.fbeta" ~ "f1",
    x == "classif.auc" ~ "auc",
    x == "classif.prauc" ~ "pr auc",
    x == "classif.logloss" ~ "logloss",
    x == "fairness.fpr" ~ "fairness fpr gap",
    x == "fairness.tpr" ~ "fairness tpr gap",
    x == "fairness.bacc" ~ "fairness balanced accuracy gap",
    TRUE ~ x
  )
}

# Display names for the methods: "ranger" -> "Random Forest".
# Input: learner_id values. configure_final_learner()
#   (R/tabflux_training_helpers.R) sets each learner's id to its method key
#   ("ranger", "tabpfn", ...). The key is searched inside the id
#   (str_detect), so a longer id such as "scale.classif.ranger" still maps.
# Output: the display names, the same as in `all_methods` (step 02,
#   scripts/steps/02_methods_and_libraries.R; keep the two lists in sync).
#   An unrecognised id becomes "Other" instead of failing.
# Used for the method column of the tables and plots of steps 14 and 18 and
#   of R/tabflux_prediction_helpers.R.
recode_method_labels <- function(x) {
  dplyr::case_when(
    stringr::str_detect(x, "glmnet") ~ "GLM elastic net",
    stringr::str_detect(x, "kknn") ~ "K-Nearest Neighbor",
    stringr::str_detect(x, "mlp") ~ "Multi-layer Perceptron",
    stringr::str_detect(x, "ranger") ~ "Random Forest",
    stringr::str_detect(x, "svm") ~ "Support Vector Machine",
    stringr::str_detect(x, "tabpfn") ~ "TabPFN",
    stringr::str_detect(x, "xgboost") ~ "XGBoost",
    TRUE ~ "Other"
  )
}

# Fairness gaps across PTA groups, binary targets only: does the model do
# about as well in every group (e.g. every site)? With samples from several
# sources a model can look fine on average while being right mostly for one
# group and near random for another. The samples of one prediction are split
# by PTA group; per group the true-positive rate, false-positive rate and
# balanced accuracy are computed; each gap is the highest group's value
# minus the lowest (never negative), so a large gap means the model
# generalises unevenly.
# Inputs:
#   pred           - one mlr3 Prediction: an outer fold, the out-of-fold set
#                    or the internal test set.
#   task           - a task whose rows include pred's samples; read only if
#                    its data still hold a "pta" column. Step 09 removes that
#                    column, so in a TabFlux run pta_lookup gives the groups.
#   positive_class - the class counted as positive (dataset.positive_class,
#                    or the minority class picked in step 06); "" returns
#                    all gaps as NA.
#   pta_lookup     - named character vector, task row id -> PTA group (step
#                    09, from tab$pta); pred$row_ids are the same row ids.
# Output: named numeric vector fairness.fpr, fairness.tpr, fairness.bacc;
#   0 = all groups fare the same. A group's rate counts only with at least
#   fairness_min_class_n distinct samples of the class it is computed on (top
#   of this file). NA without PTA groups, or with fewer than two groups whose
#   rate counts (e.g. a LODO fold whose held-out study has one PTA group only).
# Used by score_prediction_metrics(), which appends the three values. Step 14
#   computes the benchmark's gaps once, on each method's pooled out-of-fold
#   predictions (aggregate_benchmark_scores()), not per fold.
compute_fairness_gaps <- function(pred, task, positive_class, pta_lookup = NULL) {
  # Start from all-NA: the early return below hands back this vector.
  gap_names <- c("fairness.fpr", "fairness.tpr", "fairness.bacc")
  out <- stats::setNames(rep(NA_real_, length(gap_names)), gap_names)

  # The rates per PTA group (fairness_group_stats(), below); NULL when there
  # are no groups to compare.
  group_stats <- fairness_group_stats(pred, task, positive_class, pta_lookup)
  if (is.null(group_stats)) {
    return(out)
  }

  # Gap = highest group value minus lowest, per rate (for the false-positive
  # rate the highest is the worst group). A group whose rate is NA (too few
  # samples of the class, see fairness_min_class_n) is left out; with fewer
  # than two groups left the gap is NA.
  gap_fun <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) < 2) {
      return(NA_real_)
    }
    max(x) - min(x)
  }

  out["fairness.fpr"] <- gap_fun(group_stats$fpr)
  out["fairness.tpr"] <- gap_fun(group_stats$tpr)
  out["fairness.bacc"] <- gap_fun(group_stats$bacc)
  out
}

# The per-group counts and rates behind the fairness gaps.
# Input: as compute_fairness_gaps() above (pred, task, positive_class,
#   pta_lookup), plus min_n, the smallest number of distinct samples of a
#   class for a rate to count (default fairness_min_class_n).
# What it does: splits the predicted samples by PTA group, counts per group
#   the distinct positive and negative samples (n_pos, n_neg) and the
#   confusion-matrix cells (tp, fn, fp, tn, one per prediction), and computes
#   the rates. TPR is NA with fewer than min_n distinct positives, FPR and TNR
#   with fewer than min_n distinct negatives; balanced accuracy needs both.
# Output: a data.table, one row per group (pta, n_pos, n_neg, tp, fn, fp, tn,
#   tpr, fpr, tnr, bacc); NULL without a positive class, without samples, or
#   with fewer than two PTA groups in the prediction.
# Used by compute_fairness_gaps() and, for the groups left out, by
#   fairness_gap_note() in step 14.
fairness_group_stats <- function(pred, task, positive_class, pta_lookup = NULL,
                                 min_n = fairness_min_class_n) {
  # No positive class (target not binary): no rates.
  if (!nzchar(positive_class)) {
    return(NULL)
  }

  # One row per predicted sample: row_ids, truth, response, prob.<class>.
  pred_dt <- data.table::as.data.table(pred)
  if (!nrow(pred_dt)) {
    return(NULL)
  }

  # The PTA group of each predicted sample: from the task's own "pta" column
  # if it has one, otherwise from pta_lookup by row id (the case in a TabFlux
  # run). No groups, or groups that do not line up with the samples: no gaps.
  pta_vals <- NULL
  if (!is.null(task) && "pta" %in% task$backend$colnames) {
    pta_vals <- task$backend$data(rows = pred$row_ids, cols = "pta")[["pta"]]
  } else if (!is.null(pta_lookup)) {
    row_key <- as.character(pred$row_ids)
    pta_vals <- unname(pta_lookup[row_key])
  }
  if (is.null(pta_vals) || length(pta_vals) != nrow(pred_dt)) {
    return(NULL)
  }

  # Attach each sample's group and drop samples without one; at least two
  # groups must remain to be compared.
  pred_dt[, pta := as.character(pta_vals)]
  pred_dt <- pred_dt[!is.na(pta) & nzchar(pta)]
  if (!nrow(pred_dt) || length(unique(pred_dt$pta)) < 2) {
    return(NULL)
  }

  # Per sample: is it truly positive, and was it predicted positive?
  pred_dt[, truth_chr := as.character(truth)]
  pred_dt[, response_chr := as.character(response)]
  pred_dt[, is_pos_truth := truth_chr == positive_class]
  pred_dt[, is_pos_pred := response_chr == positive_class]

  # Counts per group (data.table: `.( )` builds the summary columns, `by =
  # pta` gives one row per group): the distinct positive and negative samples
  # (uniqueN() counts each row id once, however many repeats predicted it),
  # then the confusion-matrix cells, one per prediction. Then the rates per
  # group: TPR (true-positive rate, recall) = positives predicted positive /
  # all positives; FPR = negatives predicted positive / all negatives; TNR
  # (specificity) = 1 - FPR; balanced accuracy = (TPR + TNR) / 2. A rate is
  # NA when the group has fewer than min_n distinct samples of the class it
  # is computed on (this also covers a group with none).
  group_stats <- pred_dt[, .(
    n_pos = data.table::uniqueN(row_ids[is_pos_truth]),
    n_neg = data.table::uniqueN(row_ids[!is_pos_truth]),
    tp = sum(is_pos_truth & is_pos_pred),
    fn = sum(is_pos_truth & !is_pos_pred),
    fp = sum(!is_pos_truth & is_pos_pred),
    tn = sum(!is_pos_truth & !is_pos_pred)
  ), by = pta]

  group_stats[, tpr := ifelse(n_pos >= min_n & tp + fn > 0, tp / (tp + fn), NA_real_)]
  group_stats[, fpr := ifelse(n_neg >= min_n & fp + tn > 0, fp / (fp + tn), NA_real_)]
  group_stats[, tnr := ifelse(n_neg >= min_n & fp + tn > 0, tn / (fp + tn), NA_real_)]
  group_stats[, bacc := ifelse(!is.na(tpr) & !is.na(tnr), (tpr + tnr) / 2, NA_real_)]
  group_stats
}

# The note step 14 prints under the benchmark table when fairness gaps are
# scored (dataset.pta on a binary target): how the gaps were computed, and
# which PTA groups were left out of which gap because they have too few
# samples of a class.
# Input:  group_stats - fairness_group_stats() of the pooled out-of-fold
#                       predictions of one method (every method predicts the
#                       same samples, so the group sizes are the same), or NULL;
#         positive_class - the positive class, for the wording;
#         repeated    - TRUE when the pooled predictions hold a sample more than
#                       once (repeated_cv, subsampling).
#         min_n       - as in fairness_group_stats().
# Output: one string for report_note().
fairness_gap_note <- function(group_stats, positive_class, repeated = FALSE,
                              min_n = fairness_min_class_n) {
  how_text <- sprintf(
    "Fairness gaps (dataset.pta): highest minus lowest PTA group, computed once per method on its pooled out-of-fold predictions (no SD across folds). A group counts only with at least %d samples of the class involved ('%s' samples for the TPR gap, the other class for the FPR gap, both for the balanced-accuracy gap); a gap is NA when fewer than two groups count.",
    min_n, positive_class)
  if (repeated) {
    how_text <- paste(how_text, "A sample tested in several repeats counts once per repeat in the rates, once in the group sizes.")
  }
  if (is.null(group_stats) || !nrow(group_stats)) {
    return(paste(how_text, "No two PTA groups could be compared."))
  }

  # One line per group left out of at least one gap, in alphabetical order of
  # the group names (so numeric codes sort as text: "10" before "3"): its
  # sizes and which gaps it is left out of.
  group_stats <- group_stats[order(group_stats$pta), ]
  too_few_pos <- group_stats$n_pos < min_n
  too_few_neg <- group_stats$n_neg < min_n
  left_out <- which(too_few_pos | too_few_neg)
  if (!length(left_out)) {
    return(paste(how_text, "Every PTA group counts in every gap."))
  }
  left_out_lines <- vapply(left_out, function(i) {
    gaps_missed <- character()
    if (too_few_pos[i]) gaps_missed <- c(gaps_missed, "TPR")
    if (too_few_neg[i]) gaps_missed <- c(gaps_missed, "FPR")
    gaps_missed <- c(gaps_missed, "balanced accuracy")
    sprintf("%s (%d '%s', %d other: left out of %s)",
            group_stats$pta[i], group_stats$n_pos[i], positive_class, group_stats$n_neg[i],
            paste(gaps_missed, collapse = ", "))
  }, character(1))
  paste0(how_text, " Groups left out: ", paste(left_out_lines, collapse = "; "), ".")
}

# Measures may come as mlr3 Measure objects or as ids ("classif.acc"); return
# a list of Measure objects so the scoring code handles one type. The steps
# pass Measure objects (bmr_measures, made with msr() in step 06; step 14's
# accuracy boxplot makes its own); tests/test_prediction_helpers.R passes ids.
# Used by score_base_metrics(), score_prediction_metrics() and the
# prediction-set helpers of R/tabflux_prediction_helpers.R.
normalize_mlr_measures <- function(measures) {
  lapply(measures, function(measure) {
    if (is.character(measure)) {
      return(msr(measure))
    }
    measure
  })
}

# Score one prediction with every measure: named numeric vector, one value
# per measure id; a measure that fails gives NA instead of an error.
# Input: an mlr3 Prediction (outer fold, out-of-fold set, internal or
#   external test set, one group's samples, a bootstrap resample) and the
#   measures, normally bmr_measures (step 06).
# Binary measures count the FIRST class level of truth as positive; step 09
#   (step 18 for the external set) sets task$positive <- positive_class,
#   which puts that class first, so no positive class is passed here.
# Expected NaN:
#   - one class only in the test set (e.g. a LODO fold whose held-out group
#     has one class): AUC and PR-AUC, plus specificity (only positives) or
#     recall and F1 (only negatives);
#   - no sample predicted positive: precision. F1 is then set to 0 when the
#     test set holds positives (none of them found: F1 = 2 TP / (2 TP + FP +
#     FN) = 0), and stays NA only when it holds none. mlr3 gives NaN there,
#     and a fold mean that left such a fold out would overstate F1. The
#     majority-class stand-in (learner_fallback) calls no sample positive
#     when evaluation.prior_correction is off and the positive class is the
#     minority; with the correction on (the default) it calls every sample
#     positive: recall 1, specificity 0, balanced accuracy 0.5 (see
#     R/tabflux_training_helpers.R).
#   aggregate_benchmark_scores() leaves NaN folds out of the means; step 14
#   warns when a metric is missing in some folds.
# Used by score_prediction_metrics(); in R/tabflux_prediction_helpers.R also
#   by bootstrap_prediction_metrics() and summarise_prediction_set().
score_base_metrics <- function(pred, measures) {
  # Start with NA for every measure: whatever cannot be scored below keeps it.
  measures <- normalize_mlr_measures(measures)
  score_names <- vapply(measures, function(m) m$id, character(1))
  out <- stats::setNames(rep(NA_real_, length(score_names)), score_names)

  # A prediction that cannot be read as a table, or holds no samples, has
  # nothing to score.
  pred_dt <- tryCatch(
    data.table::as.data.table(pred),
    error = function(e) NULL
  )
  if (is.null(pred_dt) || !nrow(pred_dt)) {
    return(out)
  }

  # One measure at a time, each in its own tryCatch, so a failure costs only
  # that value. pred$score() returns one number named by the measure id; the
  # data.frame branch and the else branch (first value) below are safety
  # checks only and never run for an mlr3 Prediction.
  for (measure in measures) {
    out[[measure$id]] <- tryCatch({
      value <- pred$score(measure)
      if (is.data.frame(value)) {
        value <- unlist(value[1, , drop = TRUE], use.names = TRUE)
      }
      if (!is.null(value[[measure$id]])) {
        as.numeric(value[[measure$id]])
      } else {
        as.numeric(value[[1]])
      }
    }, error = function(e) NA_real_)
  }

  # F1 when no sample was called positive but the test set holds positives:
  # 0, not NaN (see above). Binary targets only; the positive class is the
  # first class level (task$positive, step 09).
  if ("classif.fbeta" %in% names(out) && is.na(out[["classif.fbeta"]])) {
    class_levels <- levels(pred$truth)
    if (length(class_levels) == 2) {
      positive_level <- class_levels[1]
      has_positives <- any(as.character(pred$truth) == positive_level)
      none_called_positive <- !any(as.character(pred$response) == positive_level, na.rm = TRUE)
      if (has_positives && none_called_positive) out[["classif.fbeta"]] <- 0
    }
  }

  out
}

# Score one prediction: base metrics plus, when fairness_active, the three
# fairness gaps. The main metric row of every evaluation comes from here, so
# the benchmark and test tables carry the same columns:
#   - outer folds: collect_benchmark_scores() (step 14);
#   - out-of-fold set (step 14) and internal test set (step 15):
#     summarise_prediction_set() (R/tabflux_prediction_helpers.R);
#   - external test set, overall and per group: step 18.
# Inputs: see score_base_metrics() and compute_fairness_gaps().
#   fairness_active is set in step 06: TRUE only for a binary target with a
#   PTA column. Step 18 leaves it FALSE: the external samples have no PTA
#   group in pta_lookup.
# Output: one-row data.frame, one column per measure id (+ fairness.fpr,
#   fairness.tpr, fairness.bacc when active); a data.frame, so callers can
#   bind_rows() / bind_cols() it straight into their tables.
score_prediction_metrics <- function(pred,
                                     measures,
                                     task = NULL,
                                     positive_class = "",
                                     fairness_active = FALSE,
                                     pta_lookup = NULL) {
  measures <- normalize_mlr_measures(measures)
  base_scores <- score_base_metrics(pred, measures)
  if (fairness_active) {
    fairness_scores <- compute_fairness_gaps(pred, task, positive_class, pta_lookup = pta_lookup)
    base_scores <- c(base_scores, fairness_scores)
  }
  as.data.frame(as.list(base_scores))
}

# Score every outer fold of every learner.
# Input: bmr - outer_results, the results table of run_outer_evaluation()
#   (R/tabflux_evaluation_helpers.R, called in step 14): one row per learner
#   x outer fold, its `prediction` cell holding that fold's Prediction. Under
#   LODO each fold holds out one group (e.g. a study).
#   measures, task, positive_class, fairness_active, pta_lookup: passed on to
#   score_prediction_metrics().
#   group_lookup (optional) - named character vector, task row id -> group
#   (step 09, from the dataset.group column). With it, each row also gets
#   heldout_group, the group(s) the fold tested (";"-joined), and n_test, the
#   fold's number of test samples. mlr3 assigns groups to folds in random
#   order, so the fold number alone does not say which group a fold tested.
# Output: one row per learner x fold: learner_id, task_id, resampling_id,
#   iteration, (heldout_group, n_test), then one column per metric.
# Used in step 14 for the accuracy boxplot (one measure), for fold_metrics
#   (metrics/fold_metrics.csv; with group_lookup also the per-group table,
#   metrics/lodo_metrics.csv) and, through aggregate_benchmark_scores(), for
#   bench_df.
collect_benchmark_scores <- function(bmr,
                                     measures,
                                     task,
                                     positive_class,
                                     fairness_active = FALSE,
                                     pta_lookup = NULL,
                                     group_lookup = NULL) {
  # bmr has the columns learner_id, task_id, resampling_id, iteration,
  # prediction and resampling (as as.data.table(<BenchmarkResult>) gives).
  # No rows: nothing to score.
  pred_dt <- data.table::as.data.table(bmr)
  if (!nrow(pred_dt)) {
    return(data.frame())
  }

  # One output row per learner x fold: the fold's identifiers, then its scores.
  purrr::map_dfr(seq_len(nrow(pred_dt)), function(i) {
    scores <- score_prediction_metrics(
      pred = pred_dt$prediction[[i]],
      measures = measures,
      task = task,
      positive_class = positive_class,
      fairness_active = fairness_active,
      pta_lookup = pta_lookup
    )
    row <- tibble::tibble(
      learner_id = pred_dt$learner_id[[i]],
      task_id = pred_dt$task_id[[i]],
      resampling_id = pred_dt$resampling_id[[i]],
      iteration = pred_dt$iteration[[i]]
    )
    if (!is.null(group_lookup)) {
      # The resampling object holds the fold assignment: ask it which rows
      # this fold tested, then map those row ids to their groups.
      test_rows <- pred_dt$resampling[[i]]$test_set(pred_dt$iteration[[i]])
      fold_groups <- unique(stats::na.omit(group_lookup[as.character(test_rows)]))
      row$heldout_group <- paste(sort(fold_groups), collapse = ";")
      row$n_test <- length(test_rows)
    }
    row %>% dplyr::bind_cols(scores)
  })
}

# Mean of each metric over the outer folds: one summary row per learner.
# Input: the same arguments as collect_benchmark_scores() (no group_lookup);
#   bmr must hold the folds' predictions (step 14's outer_results).
# Output: one row per learner_id. A fold where a metric is NA or NaN is left
#   out of that metric's mean; a metric missing in every fold stays NA.
#   The fairness gaps (when fairness_active) are not fold means: they are
#   computed once per learner on its pooled out-of-fold predictions
#   (pool_outer_predictions(), R/tabflux_prediction_helpers.R). One fold holds
#   few samples per PTA group, so a per-fold gap is mostly the noise of a
#   handful of samples (with one positive per group a fold's TPR gap can only
#   be 0 or 1), and a mean of such gaps is no gap of the model.
# In step 14 this becomes bench_df (with readable names, rounded), the main
#   benchmark table: printed, compared with the test sets (steps 16 and 18),
#   written by step 17 (metrics/benchmark_metrics.csv) and used to pick the
#   best model (highest balanced accuracy, ties broken by the lowest
#   log-loss), which step 19 explains. The mean hides the fold-to-fold
#   spread; fold_metrics and bench_spread (step 14) show it.
aggregate_benchmark_scores <- function(bmr,
                                       measures,
                                       task,
                                       positive_class,
                                       fairness_active = FALSE,
                                       pta_lookup = NULL) {
  # Score every fold first; the group columns are not needed for a mean.
  # The fairness gaps are left out here and added from the pooled
  # predictions below.
  score_rows <- collect_benchmark_scores(
    bmr = bmr,
    measures = measures,
    task = task,
    positive_class = positive_class,
    fairness_active = FALSE,
    pta_lookup = pta_lookup
  )
  if (!nrow(score_rows)) {
    return(data.frame())
  }

  # Average only the metric columns.
  metric_cols <- setdiff(
    names(score_rows),
    c("learner_id", "task_id", "resampling_id", "iteration",
      "heldout_group", "n_test")   # bookkeeping columns, never averaged
  )

  # Per learner, the mean over folds without NA/NaN; a metric missing in every
  # fold is set to NA (mean() of nothing would give NaN).
  fold_means <- score_rows %>%
    dplyr::group_by(learner_id) %>%
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(metric_cols),
        ~ if (all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)
      ),
      .groups = "drop"
    )
  if (!fairness_active) {
    return(fold_means)
  }

  # The fairness gaps, once per learner, on all its outer folds' predictions
  # pooled into one prediction. They are joined as the last three columns
  # (fairness.fpr, fairness.tpr, fairness.bacc), where step 14 and the later
  # steps expect them.
  fold_table <- data.table::as.data.table(bmr)
  gap_rows <- lapply(fold_means$learner_id, function(id) {
    pooled_pred <- pool_outer_predictions(fold_table, id)
    gaps <- compute_fairness_gaps(pooled_pred, task, positive_class, pta_lookup = pta_lookup)
    data.frame(learner_id = id, as.list(gaps), check.names = FALSE)
  })
  pooled_gaps <- dplyr::bind_rows(gap_rows)
  dplyr::left_join(fold_means, pooled_gaps, by = "learner_id")
}
