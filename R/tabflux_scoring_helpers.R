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
#   0 = all groups fare the same. NA without PTA groups or with fewer than two
#   PTA groups in this prediction (e.g. a LODO fold whose held-out study has
#   one PTA group only).
# Used by score_prediction_metrics(), which appends the three values.
compute_fairness_gaps <- function(pred, task, positive_class, pta_lookup = NULL) {
  # Start from all-NA: every early return below hands back this vector.
  gap_names <- c("fairness.fpr", "fairness.tpr", "fairness.bacc")
  out <- stats::setNames(rep(NA_real_, length(gap_names)), gap_names)

  # No positive class (target not binary): no gaps.
  if (!nzchar(positive_class)) {
    return(out)
  }

  # One row per predicted sample: row_ids, truth, response, prob.<class>.
  pred_dt <- data.table::as.data.table(pred)
  if (!nrow(pred_dt)) {
    return(out)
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
    return(out)
  }

  # Attach each sample's group and drop samples without one; at least two
  # groups must remain to be compared.
  pred_dt[, pta := as.character(pta_vals)]
  pred_dt <- pred_dt[!is.na(pta) & nzchar(pta)]
  if (!nrow(pred_dt) || length(unique(pred_dt$pta)) < 2) {
    return(out)
  }

  # Per sample: is it truly positive, and was it predicted positive?
  pred_dt[, truth_chr := as.character(truth)]
  pred_dt[, response_chr := as.character(response)]
  pred_dt[, is_pos_truth := truth_chr == positive_class]
  pred_dt[, is_pos_pred := response_chr == positive_class]

  # Confusion-matrix counts per group (data.table: `.( )` builds the summary
  # columns, `by = pta` gives one row per group), then the rates per group:
  # TPR (true-positive rate, recall) = positives predicted positive / all
  # positives; FPR = negatives predicted positive / all negatives; TNR
  # (specificity) = 1 - FPR; balanced accuracy = (TPR + TNR) / 2. A rate is
  # NA when its denominator is 0, e.g. TPR in a group with no positives.
  group_stats <- pred_dt[, .(
    tp = sum(is_pos_truth & is_pos_pred),
    fn = sum(is_pos_truth & !is_pos_pred),
    fp = sum(!is_pos_truth & is_pos_pred),
    tn = sum(!is_pos_truth & !is_pos_pred)
  ), by = pta]

  group_stats[, tpr := ifelse(tp + fn > 0, tp / (tp + fn), NA_real_)]
  group_stats[, fpr := ifelse(fp + tn > 0, fp / (fp + tn), NA_real_)]
  group_stats[, tnr := ifelse(fp + tn > 0, tn / (fp + tn), NA_real_)]
  group_stats[, bacc := ifelse(!is.na(tpr) & !is.na(tnr), (tpr + tnr) / 2, NA_real_)]

  # Gap = highest group value minus lowest, per rate (for the false-positive
  # rate the highest is the worst group). A group whose rate is NA (no
  # samples of one class) is left out; with fewer than two groups left the
  # gap is NA.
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
#   - no sample predicted positive: precision and F1. The majority-class
#     stand-in (learner_fallback) does this when evaluation.prior_correction
#     is off and the positive class is the minority; with the correction on
#     (the default) it calls every sample positive: recall 1, specificity 0,
#     balanced accuracy 0.5 (see R/tabflux_training_helpers.R).
#   aggregate_benchmark_scores() leaves NaN folds out of the means.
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
# Input: the same arguments as collect_benchmark_scores() (no group_lookup).
# Output: one row per learner_id. A fold where a metric is NA or NaN is left
#   out of that metric's mean; a metric missing in every fold stays NA.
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
  score_rows <- collect_benchmark_scores(
    bmr = bmr,
    measures = measures,
    task = task,
    positive_class = positive_class,
    fairness_active = fairness_active,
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
  score_rows %>%
    dplyr::group_by(learner_id) %>%
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(metric_cols),
        ~ if (all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)
      ),
      .groups = "drop"
    )
}
