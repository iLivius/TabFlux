# =============================================================================
# Step 14 of 19: Benchmark
# =============================================================================
# Report section "Benchmark". This code was the chunk "benchmarking" of the former
# notebook analysis/tabflux.qmd; it is copied below unchanged, apart from five
# changes:
#   - the loading of the final models (point 2 below): a model that cannot be
#     read, set to one thread or refit now stops the run, and so does a method
#     without a model. Before, the method was left out with a printed line.
#   - the line printed when a final model is read from its file (a resumed
#     run), with a comment above it: it names the file (e.g.
#     "ranger_tuned_learner.rds"), no longer its full path.
#   - the records of the majority-class stand-in (preprocessing.learner_fallback,
#     see "The majority-class stand-in" in R/tabflux_training_helpers.R): each
#     final model gets the stand-in of this run before its refit, a failed
#     refit is warned about and recorded instead of reported as a success, its
#     preprocessing summary is left out, fold_metrics gets the column stand_in,
#     metrics/stand_in_log.csv is written, and a method the stand-in answered
#     for in some outer folds gets a warning after the benchmark table.
#   - get_final_preproc_summary(): its comment no longer gives a separate R
#     process as a cause of missing step outputs, because with
#     preprocessing.learner_fallback the pipelines of the final models now
#     run in this R session, and its warning no longer asks about that or
#     about a failed fit (a model whose fit failed is not passed in): it
#     names the cause left, a graph without a scaling step
#     (preprocessing.filtering false and no class balancing).
#   - the future plan (point 1 below), with the comment above it: the step no
#     longer starts num_jobs worker processes. Nothing ran on them (the folds
#     run one after another, and the tuning of nested folds starts its own
#     workers), and they kept running after the step (until step 19, with
#     evaluation.nested false) or, with the steps run by hand, after it stopped
#     with an error.
#
# What it is for
#   Answers the main question of a run: how well does each method predict the
#   target from the taxa of samples it never learned from? All methods are scored
#   on the same outer folds (in each fold the models learn on part of the training
#   samples and predict the rest; with dataset.group, whole groups are held out).
#   The best method is picked on these scores, never on a test set; the final
#   models are refit here.
#
# Takes in
#   - <method>_tuned_learner (made by step 13 Train models): each tuned model, in
#     memory or else the <method>_tuned_learner.rds step 13 saved (a resumed run
#     has only the file for methods finished earlier; a method with neither
#     stops the run)
#   - task_train (step 09 Define Task, cut to the selected taxa by step 11 if
#     selecting): training samples x taxa, what the final models are fit on
#   - task_train_base (step 09): the same samples with every candidate taxon; the
#     outer folds run on it, so a nested fold selects from all taxa
#   - outer_resampling (the folds) and sample_lookup, group_lookup, pta_lookup
#     (task row id -> sample name, group, protected-attribute group), step 09
#   - bmr_measures (the metric set), dataset_attr, positive_class,
#     fairness_active and tab (only its group column), step 06 Preprocess Data
#   - for the tuning inside nested folds: learners, tuning_workers, eval_metrics
#     (step 13), training_preprocessing_pipe and training_preproc_params (step
#     10), train_measures (step 06), fast_tuning (as resolved by step 09) and
#     inner_resampling (step 09; NULL for evaluation.inner "auto", and then each
#     fold picks its tuning folds per method). Step 13 tunes the final models
#     with the same inner_resampling.
#   - settings from step 03 (seed, save_dir, metrics_dir, the eval_* and tuning
#     settings, learner_fallback, selecting, calibration, group_col), methods
#     (step 02), selected_feats (step 11), smote (as resolved by step 10)
#   - files: the .rds models above; timings.csv in the run folder and in each
#     outer_fold_NN/; stand_in.csv in the run folder (step 13's records of the
#     majority-class stand-in) and in each outer_fold_NN/; on a rerun into the
#     same folder, each fold's saved predictions_<method>.rds (if all are
#     there, the fold is not recomputed, and its stand_in.csv says whether the
#     stand-in answered for them) and, nested, its saved tuning and model
#     (<method>_tuned_instance.rds, <method>_tuned_learner.rds: in a fold cut
#     off halfway, a learner with both saved is fitted again from its saved
#     model, not tuned again)
#
# What it does
#   1. Defines get_final_preproc_summary() (used in point 2) and sets the future
#      plan (how many parallel R processes may be used) to sequential: no worker
#      processes. The folds run one after another and the helpers set their own
#      plan, so code comments saying the folds run in parallel are outdated.
#   2. Rebuilds learners_best: each tuned model is unpacked (only MLP models are
#      stored packed; for the others this does nothing), set to one thread, given
#      the majority-class stand-in of this run or none (learner_fallback) and
#      refit on task_train with step 13's refit seed, to rebuild the model step 13
#      saved; a failed refit, which only the stand-in lets through, is warned
#      about and recorded; prints what its preprocessing kept.
#   3. Runs the outer folds on task_train_base (run_outer_evaluation(),
#      R/tabflux_evaluation_helpers.R). Nested (evaluation.nested): each fold
#      repeats feature selection (with selecting) and tuning on its own training
#      part: the honest estimate. Not nested: the final models are only refit per
#      fold (on selected_feats, with selecting); their selection and tuning saw
#      every training sample, so the estimate is mildly optimistic. With
#      evaluation.prior_correction each label is decided again from the class
#      frequencies of the fold's training part. Each fold's predictions are
#      checked for answers of the stand-in, which are warned about and recorded;
#      a fold read back from disk brings its saved record, and its recorded
#      answers are warned about again.
#   4. Scores the folds: bench_df (mean per method of every metric, plus fairness
#      gaps when fairness_active; rounded to 4 decimals), fold_metrics (per method
#      x fold, with the stand-in flag of each fold), bench_spread (mean and SD
#      across folds) and, with a group column, a per-group table. Gathers the
#      stand-in records into metrics/stand_in_log.csv and warns for each method
#      the stand-in answered for in some folds. Best model: highest balanced
#      accuracy in the rounded bench_df, ties broken by the lowest log-loss.
#   5. Out-of-fold predictions (made by a model that never saw the sample): the
#      best model's averaged per sample; every method's pooled, with per-class
#      recall. Binary target: ROC curves and, with calibration = "platt", Platt
#      scaling (a two-number S-curve from predicted probability to observed
#      frequency) fitted on the best model's out-of-fold probabilities.
#   6. Writes timings and tables; draws, in this order: accuracy per fold
#      (boxplot), per-group bars (group column only), metric bars, right/wrong
#      per class for every method, ROC and calibration curve (binary only), and
#      an overview of the best model's out-of-fold predictions.
#
# Produces
#   - learners_best (the final fitted models, one per method; a model that
#     cannot be loaded or refit stops the run, apart from a failed refit under
#     preprocessing.learner_fallback, which the stand-in answers for, see above)
#     -> step 15 Prediction, 18 External Test and 19 Feature Importance
#   - bench_df (one row per method) and bench_spread (mean and SD across folds) ->
#     steps 16 Performance Comparison, 17 Save Metrics and 18; bench_df also 15
#   - best_model_id (method key, e.g. "ranger") -> step 18 (which model gets the
#     Platt-calibrated columns) and 19 (the model it explains); best_method
#     (display name) -> step 18 (a table label)
#   - platt_cal (NULL unless Platt calibration ran) -> step 18
#   - fold_metrics (also written to metrics/fold_metrics.csv, below) -> step 17
#     (counts each method's folds the stand-in answered for)
#   - files in the run folder:
#       outer_fold_NN/predictions_<method>.rds -> read again on a resumed run;
#         nested runs add the fold's tuning files, timings.csv and (with
#         selecting) selected_features.csv, plus feature_selection_stability.csv
#         when a fold trains on 10 samples or fewer
#       outer_fold_NN/stand_in.csv, and the rows "final model" in the run
#         folder's stand_in.csv (records of the majority-class stand-in) ->
#         read again on a resumed run (the folds') and by steps 15, 18 and 19,
#         which rewrite metrics/stand_in_log.csv
#       metrics/stand_in_log.csv (every answer of the stand-in so far) -> the user
#       metrics/fold_metrics.csv -> scripts/run_multi_tax_levels.R
#       metrics/lodo_metrics.csv (group column only) -> run_multi_tax_levels.R,
#         scripts/make_cfmd_comparison.R
#       metrics/benchmark_metrics_spread.csv, metrics/oof_predictions.csv ->
#         make_cfmd_comparison.R
#       metrics/timings.csv, metrics/predictions.csv (best model),
#         metrics/per_class_recall_oof.csv, calibration.json (Platt) -> the user
#       figures/per_group_balanced_accuracy (group column), out_of_fold_by_class,
#         calibration_curve (binary) (.png, and .svg with svglite) -> the user
#   - in the report: the printouts of points 2-6 (nested folds add their feature
#     selection and tuning messages), any stand-in warnings, and the figures of
#     point 6
#
# Random numbers
#   The parts that compute results first restart R's random-number generator at
#   their own seed, with its kind (the algorithm) fixed, so they do not depend on
#   what ran before:
#   - final refits: set_learner_seed(seed + 200, method, "refit") before each
#     learner$train(), i.e. seed + 200 + 10 x the learner's fixed number (e.g.
#     ranger 4) + 1 (learner_seed(), R/tabflux_training_helpers.R): the seed of
#     step 13's refit.
#   - outer fold i: set.seed(seed + 1000 x i) first; inside, each learner re-seeds
#     from seed + 1000 x i the same way ("tune" before tuning unless saved tuning
#     is reused, "refit" before refitting); nested feature selection resets to
#     seed + 1000, the same in every fold and in step 11.
#   - predicting sets no seed: ranger takes one random number per prediction and
#     mlr3 breaks ties between equal class probabilities at random. Probabilities
#     do not depend on these draws; with evaluation.prior_correction labels are
#     decided again, ties to the first class.
#   - picture only: geom_jitter in the overview draws once when printed; it moves
#     only the points (and the random state step 15 starts from).
#   No bootstrap here; the Platt fit has no random part.
#
# To run it by hand: run steps 01 to 13 first in the same R session; normally
# scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md). A plain source() skips the figures
# made by lines that only show a plot: run the file with
# source(<file>, print.eval = TRUE), or line by line, to see them.
# =============================================================================

# ---- Step code (moved from the notebook chunk "benchmarking") ----
# Compare the tuned learners on equal footing, pick the best, and look at its
# cross-validated predictions.
#
# Input:  the tuned learners (from memory or save_dir), task_train and
#         task_train_base, the outer folds (outer_resampling, Define Task
#         chunk), the metric set bmr_measures from the pre-process chunk, the
#         group_col/pta lookups from the task chunk and the evaluation settings.
# Output: outer_results (one row per learner x outer fold, from
#         run_outer_evaluation()), bench_df (mean metrics per method, written
#         to benchmark_metrics.csv in the Save Metrics chunk), fold_metrics
#         (metrics/fold_metrics.csv), metrics/lodo_metrics.csv (grouped designs
#         only), metrics/predictions.csv, learners_best (the fitted learners the
#         Prediction and External Test chunks loop over) and best_model_id /
#         best_method, used for the prediction plots below and by the
#         importance/SHAP chunk. Prediction and External Test score every
#         learner, not just the best one.

# Measure for the per-fold boxplot only; the tables use the full bmr_measures.
measure = c('accuracy' = "classif.acc")

# Inspect what the preprocessing pipeline produced after training — a sanity
# check before reading the benchmark results. Two outcomes:
#   - the pipeop named by `after` (the SMOTE step by default) has a Task
#     output: return the taxa the learner saw and the class counts after
#     oversampling; the filters are not reported.
#   - no such pipeop, or no Task output (filtering is FALSE, so there is no
#     scale step either): warn, print a per-filter table (taxa considered /
#     kept) and return it with NA for the rest. That table is always empty
#     here: with filtering FALSE the graph has no filter step either. (A model
#     whose fit failed is not passed in, see below. In 1.6.0 and earlier, with
#     preprocessing.learner_fallback on, every learner but TabPFN was fitted
#     in a separate R process, which kept no step outputs here, and the
#     warning asked whether the learner was trained with "fallback
#     encapsulation" or its training failed. Neither can cause the warning
#     now, so it names the one cause left: no scaling step.)
# Reads the pipeop outputs kept by keep_results = TRUE in
# configure_final_learner(); learner$train() below refreshes them.
get_final_preproc_summary <- function(graph_learner, after = smote) {
  stopifnot(inherits(graph_learner, "GraphLearner"))

  # `after` arrives as the SMOTE setting from the config, not as a pipeop id.
  # Map it to the id of the last preprocessing step in the graph:
  # no SMOTE -> the scaling step is last; "adasyn" was built as po("adas") and
  # "balance" as po("classbalancing"). Without this mapping, "none" (the usual
  # case) would match no pipeop and the feature summary would be skipped silently.
  after <- switch(after, none = "scale", adasyn = "adas", balance = "classbalancing", after)

  po_out <- graph_learner$graph_model$pipeops[[after]]$.result$output
  features_summary <- NULL
  class_counts <- NULL
  
  if (is.null(po_out) || !("Task" %in% class(po_out))) {
    report_warning(
      sprintf(
        "The graph has no step '%s' with a Task output (with preprocessing.filtering false and no class balancing there is no scaling step). Only the filter summary is shown.",
        after
      )
    )
    # Always print filter summary regardless of po_out
    pipeops_out <- graph_learner$graph_model$pipeops
    filter_summary <- data.frame(
      filter_id = character(),
      considered = integer(),
      selected = integer(),
      stringsAsFactors = FALSE
    )
    features_per_filter <- list()
    for (id in names(pipeops_out)) {
      po = pipeops_out[[id]]
      if (inherits(po, "PipeOpFilter")) {
        considered = length(po$state$affected_cols)
        selected   = length(po$state$features)
        filter_summary <- rbind(
          filter_summary,
          data.frame(
            filter_id = id,
            considered = considered,
            selected = selected,
            stringsAsFactors = FALSE
          )
        )
        features_per_filter[[id]] <- po$state$features
      }
    }
    print(filter_summary)
    return(list(
      features = NA,
      n_features = NA,
      class_distribution = NA,
      filter_summary = filter_summary,
      features_per_filter = features_per_filter
    ))
  }
  
  # If po_out is a Task, proceed as normal
  features_summary <- po_out$feature_names
  class_data <- po_out$data(cols = "target")
  class_counts <- if ("target" %in% colnames(class_data)) table(class_data$target) else NA
  
  list(
    features = features_summary,
    n_features = length(features_summary),
    class_distribution = class_counts
  )
}

# R's parallel back end (future) stays sequential (no worker processes): the
# folds run one after another, and the tuning inside nested folds starts and
# stops its own workers (train_methods(), R/tabflux_training_helpers.R).
# Before, num_jobs worker processes were started here, which nothing used;
# when the steps were run by hand they kept running after the step (until
# step 19 with evaluation.nested false) or after it stopped with an error.
future::plan(sequential)

# The folds every learner is scored on (outer_resampling) were built and
# instantiated in the Define Task chunk from config `evaluation`, so all
# methods meet exactly the same folds and the design is printed there.

# Load each tuned learner in priority order: (1) in memory from the training
# chunk, (2) saved .rds on disk, (3) neither: stop. They come back already
# fitted (train_methods() refits the best setting on all of task_train before
# saving), and every fold refits them anyway. The learner$train(task_train)
# below is for get_final_preproc_summary(): it refreshes the pipeop outputs so
# the filter / SMOTE summary reflects this run. learners_best is rebuilt here on
# purpose — in a fresh session only the .rds files exist.
learners_best <- list()
for (method in names(methods)) {
  obj_name <- paste(method, "tuned", "learner", sep = "_")
  learner_name <- paste0(method, "_tuned_learner.rds")
  learner_path <- file.path(save_dir, learner_name)

  # Priority 1: already in memory from this session's training chunk
  if (exists(obj_name, envir = .GlobalEnv)) {
    cat("\nMethod:", method, "| found in memory (", obj_name, ")\n")
    learner <- get(obj_name, envir = .GlobalEnv)
  } else if (file.exists(learner_path)) {
    # Priority 2: .rds file from a previous session. The printed line names
    # the file only (learner_name, in the run folder): the full path would
    # show where the run folder sits on this machine. The two errors below
    # keep the full path, for the person who has to delete or check the file.
    cat("\nMethod:", method, "->", learner_name, "| file exists, loading from disk\n")
    # A file that cannot be read (for example one damaged by a power cut
    # while step 13 saved it) stops the run, and so does a method without a
    # model (below). Before, the method was left out of
    # learners_best with a printed line: step 18 (External Test) then left it
    # out without a word; steps 15 and 19 (19 only for the best model) read
    # its saved file again and fitted it, or failed there with a less clear
    # error; and a run without nested folds stopped in the outer evaluation
    # below ("attempt to apply non-function").
    learner <- tryCatch(
      readRDS(learner_path),
      error = function(e) {
        stop(sprintf("%s: the saved model %s cannot be read (%s). Delete the file and run again: step 13 (Train models) then refits %s from its saved tuning.",
                     method, learner_path, conditionMessage(e), method), call. = FALSE)
      }
    )
  } else {
    stop(sprintf("%s: no tuned model, neither in memory nor in %s. Step 13 (Train models) makes one for every method in methods.pick: run step 13 first.",
                 method, learner_path), call. = FALSE)
  }
  
  # Torch (MLP) models are saved in a "marshalled" form — converted to plain
  # R objects so they survive saveRDS — and must be unpacked before use.
  # For every other learner this call does nothing.
  learner$unmarshal()
  
  # One thread per learner: the folds run in parallel via future, so
  # internal multithreading would only start more threads than there are
  # cores and slow all of them down.
  learner <- tryCatch(
    set_threads(learner, n = 1),
    error = function(e) {
      stop(sprintf("%s: could not set the model to one thread: %s", method, conditionMessage(e)), call. = FALSE)
    }
  )

  # The majority-class stand-in of this run (preprocessing.learner_fallback),
  # or none: a model read from its .rds file keeps the one of the run that
  # saved it (set_stand_in(), R/tabflux_training_helpers.R).
  set_stand_in(learner, learner_fallback)

  cat("  --> Training learner:", method, "\n")
  # The learner's refit seed of the final-model step (seed + 200), the one
  # train_methods() used for the saved model: this fit gives that same model
  # again, whether the learner came from memory (it was tuned in this render)
  # or from the .rds file (re-render). Without it, the forest drew from
  # wherever the random stream stood: after all the tuning in a fresh render,
  # right after the seed in a re-render, so the two renders explained two
  # different forests. This fit runs on one thread (set_threads above), the
  # saved model possibly on several; ranger and xgboost build the same model
  # either way. These are the models used for the test sets and SHAP (TabPFN
  # is refit once more for SHAP, with the same seed, Feature Importance chunk).
  set_learner_seed(seed + 200L, method, "refit")
  # A failed fit stops the run with the learner's own error, which names it
  # (for TabPFN "TabPFN failed (train): ..."). Before, the error was printed
  # and the learner left out, with the consequences given above. With
  # preprocessing.learner_fallback the fit raises no error, for any learner:
  # the majority-class stand-in answers instead, as during tuning. The check
  # after the fit warns and records it ("final model" in
  # metrics/stand_in_log.csv): every prediction of this model is then the
  # stand-in's, and step 19 computes no feature importance for it.
  learner$train(task_train)
  learners_best[[method]] <- learner
  if (report_final_model_stand_in(learner, method, save_dir)) {
    cat("  --> FIT FAILED: the majority-class stand-in answers for", method, "\n")
  } else {
    cat("  --> SUCCESS: Trained and stored learner for", method, "\n")
  }
}

# For each fitted learner, print the taxa that survived its preprocessing
# filters and the class counts after SMOTE, so the benchmark results below
# can be read knowing what each model saw. A model whose fit failed (the
# stand-in answers for it, see above) has no such numbers: its pipeline
# kept nothing, or what an earlier fit kept, so it is left out.
for (method in names(learners_best)) {
  if (fit_failed(learners_best[[method]])) {
    cat(sprintf("\n--- [%s] ---\nThe fit failed: the majority-class stand-in answers for this model.\n", method))
    next
  }
  summary <- suppressWarnings(get_final_preproc_summary(learners_best[[method]]))
  if (!is.null(summary)) {
    cat(sprintf("\n--- [%s] ---\n", method))
    if (!is.na(summary$n_features)) {
      cat(sprintf("Final features (%d):\n", summary$n_features))
      print(summary$features)
      cat("Class distribution:\n")
      print(summary$class_distribution)
    } else {
      cat("No Task output; see filter summary above.\n")
    }
  }
}

# ── The outer evaluation loop ─────────────────────────────────────────────────
# One row per learner x outer fold, each holding that fold's prediction on its
# test part (run_outer_evaluation(), R/tabflux_evaluation_helpers.R):
#   nested = TRUE  – feature selection and tuning repeated inside every fold on
#                    its training part; that fold's tuned learners predict its
#                    test part. The honest estimate.
#   nested = FALSE – the final learners above (tuned once on all training data,
#                    features selected once, so selection saw every fold's test
#                    samples) are refit on each fold's training part and predict
#                    its test part.
# The loop runs over task_train_base (the training samples before feature
# selection), on which the outer folds were instantiated; a reserved internal
# test set never enters it. Per-fold files land in
# <save_dir>/outer_fold_<i>/ and are reused on rerun. outer_results has the same
# columns as as.data.table(<BenchmarkResult>).
start_time <- Sys.time()
cat(" Start time: ", format(start_time, "%Y-%m-%d %H:%M:%S"), "\n")

outer_evaluation <- run_outer_evaluation(
  # task_train_base, NOT task_train: the Feature Selection chunk above replaced
  # task_train with the reduced task, and handing that to the outer loop would
  # have every fold select from a shortlist drawn with the held-out samples in
  # view - selection leakage, and the one thing a nested design exists to stop.
  # On the cFMD category run the one-shot selection keeps 15 of 7,847 SGBs;
  # starting the folds from those 15 would make every per-fold selection a
  # subset of them. The final model still uses task_train; only the estimate
  # has to start from the full feature space.
  #   nested = TRUE  - each fold selects from all features, on its own training part
  #   nested = FALSE - each fold is reduced to selected_feats, the one-shot
  #                    selection, which is what that (optimistic) mode means
  task = task_train_base,
  outer_resampling = outer_resampling,
  methods = methods,
  nested = eval_nested,
  selecting = selecting,
  learners_best = learners_best,
  selected_feats = if (selecting) selected_feats else NULL,
  train_args = list(
    methods = methods, learners = learners,
    preprocessing_pipe = training_preprocessing_pipe, preproc_params = training_preproc_params,
    tab = tab, train_measures = train_measures, fast_tuning = fast_tuning,
    learner_fallback = learner_fallback, num_threads = num_threads, tuning_workers = tuning_workers,
    inner_folds = eval_inner_folds, inner_repeats = eval_inner_repeats, term_min = term_min,
    selection_rule = tuning_selection,
    eval_metrics = eval_metrics, inner_resampling = inner_resampling,
    prior_correction = eval_prior_correction
  ),
  fs_args = list(seed = seed, num_threads = num_threads, prior_correction = eval_prior_correction),
  save_dir = save_dir,
  prior_correction = eval_prior_correction
)
outer_results <- outer_evaluation$results
cat("\nOuter folds:\n"); print(outer_evaluation$fold_info)

end_time <- Sys.time()
cat(" End time: ", format(end_time, "%Y-%m-%d %H:%M:%S"), "\n")

# Report duration
time_diff <- difftime(end_time, start_time, units = "secs")

# Collect the per-learner timings into one table: the final models (run root)
# and each outer fold, plus the outer loop as a whole. This is the source for
# any statement about what a run costs.
# Only these two places are read, by exact path. A search through every
# subfolder would also find the summary this chunk writes to
# metrics/timings.csv on an earlier render: it has other columns, so re-rendering
# into an existing run folder (to resume or to redo a later chunk) stopped
# here with an rbind() column mismatch.
timing_files <- c(
  file.path(save_dir, "timings.csv"),
  Sys.glob(file.path(save_dir, "outer_fold_*", "timings.csv"))
)
timing_files <- unique(timing_files[file.exists(timing_files)])
timings <- do.call(rbind, lapply(timing_files, function(f) {
  d <- readr::read_csv(f, show_col_types = FALSE)
  where <- basename(dirname(f))
  d$stage <- if (grepl("^outer_fold_", where)) sub("^outer_fold_0*", "fold ", where) else "final model"
  d
}))
timings <- rbind(
  timings[, c("stage", "method", "seconds", "started", "finished")],
  data.frame(stage = "outer loop, all folds", method = "all",
             seconds = round(as.numeric(time_diff), 1),
             started = format(start_time, "%Y-%m-%d %H:%M:%S"),
             finished = format(end_time, "%Y-%m-%d %H:%M:%S"))
)
timings$minutes <- round(timings$seconds / 60, 1)
readr::write_csv(timings, file.path(metrics_dir, "timings.csv"))
if (time_diff < 60) {
  cat(" Time taken for benchmarking:", time_diff, " seconds\n")
} else {
  time_diff <- difftime(end_time, start_time, units = "mins")
  cat(" Time taken for benchmarking: ", time_diff, " minutes\n")
}

# Boxplot of accuracy per fold and method (one row per learner x fold).
# The spread across folds is what a single mean hides.
bmr_scores <- collect_benchmark_scores(
  bmr = outer_results,
  measures = list(msr(measure[[1]])),
  task = task_train,
  positive_class = positive_class,
  fairness_active = FALSE,
  pta_lookup = pta_lookup
)

bmr_scores %<>%
  mutate(
    method = recode_method_labels(learner_id)
  )

ggplot(bmr_scores, aes(x = method, y = .data[[measure[[1]]]])) +
  geom_boxplot(fill = "skyblue3", alpha = 0.8, outlier.alpha = 0.5) +
  labs(x = "Method", y = paste(names(measure[1]), "measure")) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    plot.title = element_text(size = 18, hjust = 0.5),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )

# bench_df: the full metric set averaged over folds, one row per method.
# Fairness gaps (best-vs-worst PTA group) are added when fairness_active.
# Consumed by the barplot and best-model choice below, and later by the
# Performance Comparison and Save Metrics chunks.
bench_df <- aggregate_benchmark_scores(
  bmr = outer_results,
  measures = bmr_measures,
  task = task_train,
  positive_class = positive_class,
  fairness_active = fairness_active,
  pta_lookup = pta_lookup
)

# Tidy for display: readable method names in the first column, metric ids
# turned into plain labels ("classif.bacc" -> "balanced accuracy"), 4 decimals.
bench_df %<>%
  mutate(
    method = recode_method_labels(learner_id)
  ) %>%
  relocate(tail(names(.), 1), .before = names(.)[1]) %>%
  rename_with(~ label_measure_name(.x)) %>%
  mutate(across(where(is.numeric), ~ round(., 4)))

print(bench_df %>% select(-learner_id))

# ── Per-fold benchmark metrics ─────────────────────────────────────────────────
# bench_df above is the average over folds; these fold-level scores show how
# much performance varies. Exported for every resampling mode, one row per
# method x fold, full metric set. Under LODO each fold is one held-out study, so
# the table also names it (heldout_group, via group_lookup from the task chunk):
# mlr3 shuffles fold order, so the iteration number alone would not tell.
fold_scores <- collect_benchmark_scores(
  bmr = outer_results,
  measures = bmr_measures,
  task = task_train,
  positive_class = positive_class,
  fairness_active = FALSE,   # PTA gaps are not meaningful within a single fold
  pta_lookup = NULL,
  group_lookup = group_lookup # NULL in plain CV mode -> no heldout_group column
)

# How many samples of each class each fold's test set held: a fold of 4 + 4
# supports much weaker conclusions than one of 30 + 30, so the class balance
# belongs next to the scores.
bmr_pred_dt <- outer_results
fold_class_counts <- purrr::map_dfr(seq_len(nrow(bmr_pred_dt)), function(i) {
  truth_counts <- table(bmr_pred_dt$prediction[[i]]$truth)
  tibble::tibble(
    learner_id = bmr_pred_dt$learner_id[[i]],
    iteration = bmr_pred_dt$iteration[[i]],
    n_test = length(bmr_pred_dt$prediction[[i]]$row_ids),
    class_counts = paste(names(truth_counts), truth_counts, sep = "=", collapse = "; ")
  )
})
# n_test already exists when a group lookup was used; keep one copy.
if ("n_test" %in% names(fold_scores)) fold_class_counts$n_test <- NULL

# stand_in: did the majority-class stand-in answer for the fold's test part
# ("none", "all samples", "samples without probabilities", or "not recorded"
# for a resumed fold whose predictions were saved before these records
# existed; run_outer_evaluation())? A fold it answered for is scored on the
# stand-in's answers, not the learner's, for all its samples or for those the
# learner returned without probabilities. Text,
# not a number, so the code that summarises the numeric columns of
# fold_metrics as metrics (fold_metric_spread()) leaves it alone.
fold_metrics <- fold_scores %>%
  left_join(fold_class_counts, by = c("learner_id", "iteration")) %>%
  left_join(outer_evaluation$stand_in, by = c("learner_id", "iteration")) %>%
  mutate(method = recode_method_labels(learner_id)) %>%
  rename_with(~ label_measure_name(.x)) %>%
  mutate(across(where(is.numeric), ~ round(., 4))) %>%
  relocate(method, iteration, n_test, class_counts, stand_in) %>%
  arrange(method, iteration)
readr::write_csv(fold_metrics, file.path(metrics_dir, "fold_metrics.csv"))

# Every answer of the stand-in up to here (tuning, final models, outer folds)
# in one table, metrics/stand_in_log.csv (gather_stand_in_log(),
# R/tabflux_training_helpers.R). Steps 15, 18 and 19 add theirs.
gather_stand_in_log(save_dir, metrics_dir, names(methods))

# Say it next to the benchmark table: a method the stand-in answered for in
# some outer folds has those folds' scores, and so its mean above, partly
# from the stand-in. One warning per such method (each fold was warned about
# on its own in the outer loop, also a fold read back from disk). A fold
# "not recorded" is not counted: whether the stand-in answered there is not
# known, and the outer loop warned about it.
for (m in unique(fold_metrics$learner_id)) {
  fold_flags <- fold_metrics$stand_in[fold_metrics$learner_id == m]
  n_answered <- sum(!fold_flags %in% c("none", "not recorded"))
  if (n_answered > 0) {
    report_warning(sprintf("%s: the majority-class stand-in answered in %d of %d outer folds (column stand_in of metrics/fold_metrics.csv), so its benchmark scores above are partly the stand-in's. %s",
                           m, n_answered, length(fold_flags), stand_in_warning_end), call. = FALSE)
  }
}

# Mean and SD of every metric across the outer folds: the spread behind
# bench_df. Reported as "SD across folds" (groups under LODO), not as a
# standard error — folds share training data, so a proper confidence
# interval does not exist for cross-validation (see fold_metric_spread()).
# Read by the dumbbell plots (error bars) and the Save Metrics export.
bench_spread <- fold_metric_spread(fold_metrics)
readr::write_csv(bench_spread, file.path(metrics_dir, "benchmark_metrics_spread.csv"))
cat("\nSpread across outer folds (SD) of balanced accuracy and AUC:\n")
print(bench_spread %>% filter(metric %in% c("balanced accuracy", "auc", "logloss")) %>%
        mutate(across(c(mean, sd), ~ round(., 3))))

# ── Metrics per held-out group ─────────────────────────────────────────────────
# Runs for every grouped design, not only LODO. Under leave-one-dataset-out a
# fold holds out exactly one study, so the fold-wise scores ARE the per-study
# generalisation results: "how does the model do on a study it has never seen?",
# answered once per study. Under grouped k-fold (outer: cv with dataset.group
# set) a fold holds out a slice of the groups, so the same question is answered
# per fold instead. Same rows as fold_metrics, labelled by held-out group,
# printed, exported to lodo_metrics.csv (the filename is the convention for both
# designs), and plotted.
#
# How to report these numbers, depending on config evaluation.nested:
#   nested = TRUE  – feature selection and tuning were repeated inside every
#                    fold on its training part, so each held-out group was
#                    genuinely unseen by everything that learned from data:
#                    these are honest nested-resampling estimates.
#   nested = FALSE – selection and tuning ran once on task_train, which
#                    includes every group; only the fold's model fit excluded
#                    the held-out group. Mildly optimistic. Either way, the
#                    external test set is the evaluation no part of the
#                    pipeline ever saw.
if ("group" %in% names(tab)) {
  lodo_metrics <- fold_metrics %>%
    rename(heldout_dataset = heldout_group) %>%
    relocate(method, heldout_dataset, n_test, class_counts) %>%
    arrange(method, heldout_dataset)

  # "LODO" is literally true only when a fold holds out one group. With
  # outer: cv + dataset.group a fold holds out several, so heading, title and
  # axis follow the strategy that was actually configured.
  # Labels name the grouping column itself ('field', 'study', 'site', ...),
  # since "dataset" is only right when the groups are datasets.
  is_lodo    <- eval_outer == "lodo"
  group_unit <- if (is_lodo) sprintf("'%s' groups", group_col) else "groups"
  fold_axis  <- if (is_lodo) sprintf("Held-out '%s'", group_col) else "Held-out groups (per fold)"
  fold_title <- if (is_lodo) sprintf("Balanced accuracy per held-out '%s' (each held out once)", group_col)
                else sprintf("Balanced accuracy per outer fold (%s grouped by '%s')", eval_outer, group_col)
  heading    <- if (is_lodo) sprintf("Performance per held-out '%s' (each held out once):", group_col)
                else sprintf("Outer-fold performance per held-out group of '%s':", group_col)

  # Print a narrow table that fits the page. The full table (every metric) is
  # in lodo_metrics.csv; printed as a tibble it was cut to its first columns,
  # which on balanced groups are accuracy and balanced accuracy, always equal,
  # while the columns that show HOW a group went wrong were hidden. For a
  # binary target: recall = share of the positive class called positive,
  # specificity = share of the other class called correctly; a held-out group
  # with high AUC but one of the two low has its samples ranked well with the
  # decision cut-off in the wrong place for that group.
  per_group_cols <- intersect(c("balanced accuracy", "recall", "specificity", "auc", "logloss"),
                              names(lodo_metrics))
  per_group_table <- lodo_metrics %>%
    select(method, heldout_dataset, n_test, class_counts, all_of(per_group_cols)) %>%
    mutate(across(all_of(per_group_cols), ~ round(.x, 3)))
  names(per_group_table)[names(per_group_table) == "heldout_dataset"] <- paste0("held-out ", group_col)

  cat("\n", heading, "\n", sep = "")
  if (all(c("recall", "specificity") %in% per_group_cols) && exists("positive_class")) {
    cat(sprintf("(recall: '%s' samples called '%s'; specificity: the other class called correctly)\n",
                positive_class, positive_class))
  }
  print(as.data.frame(per_group_table), row.names = FALSE)
  readr::write_csv(lodo_metrics, file.path(metrics_dir, "lodo_metrics.csv"))

  # One panel per method: balanced accuracy per held-out group, with the
  # across-group mean as a dashed reference line. The spread across groups is
  # the honest picture of transferability that a single averaged number hides.
  #
  # Two things the raw table cannot be plotted with (both shared with the
  # multi-level wrapper, hence the helpers):
  #   shorten_heldout_label() – a grouped fold is labelled with every group in
  #     it, joined by ";", which runs to a couple of hundred characters and
  #     leaves no canvas for the bars; it becomes "fold i (k groups)" and the
  #     full membership stays in lodo_metrics.csv.
  #   lodo_chance_level()     – balanced accuracy averages the per-class
  #     recalls, so guessing scores 1 / number of classes: 0.5 only when the
  #     target is binary, and much lower on a multi-class one. Read off the
  #     class_counts column written above, not hard-coded.
  chance <- lodo_chance_level(lodo_metrics)
  lodo_plot_df <- lodo_metrics %>%
    mutate(heldout_dataset = shorten_heldout_label(heldout_dataset, iteration)) %>%
    mutate(heldout_dataset = reorder(heldout_dataset, `balanced accuracy`))
  lodo_means <- lodo_plot_df %>%
    group_by(method) %>%
    summarise(mean_bacc = mean(`balanced accuracy`, na.rm = TRUE), .groups = "drop")

  lodo_plot <- ggplot(lodo_plot_df, aes(x = heldout_dataset, y = `balanced accuracy`)) +
    geom_col(fill = "steelblue4", width = 0.7) +
    geom_text(aes(label = sprintf("n=%d", n_test)), vjust = -0.4, size = 3) +
    geom_hline(data = lodo_means, aes(yintercept = mean_bacc),
               linetype = "dashed", color = "tomato3") +
    geom_hline(yintercept = chance, linetype = "dotted", color = "grey40") +
    facet_wrap(~method, ncol = 1) +
    scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.08))) +
    labs(
      title = fold_title,
      subtitle = paste(
        sprintf("Dashed red = mean across %s; dotted grey = chance (%.2f).", group_unit, chance),
        if (eval_nested) "Nested: feature selection and tuning repeated inside every fold."
        else sprintf("Internal estimates: feature selection and tuning used all %s.", group_unit)
      ),
      x = fold_axis, y = "Balanced accuracy"
    ) +
    theme_bw(base_size = 14) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_text(face = "bold"))
  show_and_save_figure(lodo_plot, "per_group_balanced_accuracy", save_dir)
}

# Side-by-side bars per method for accuracy, balanced accuracy and logloss
# (from bench_df above), with custom colors.
bench_long <- bench_df %>%
  select(method, accuracy, `balanced accuracy`, logloss) %>%
  pivot_longer(cols = c(accuracy, `balanced accuracy`, logloss), names_to = "measure", values_to = "value")

# Define the color palette
metric_colors <- c("accuracy" = "skyblue3", "balanced accuracy" = "dodgerblue3", "logloss" = "tomato3")

ggplot(bench_long, aes(x = method, y = value, fill = measure)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  scale_fill_manual(values = metric_colors) +
  geom_text(aes(label = round(value, 2)), 
            position = position_dodge(width = 0.9), 
            vjust = 1.5, 
            color = "white", 
            size = 3) +
  theme_minimal() +
  labs(title = "Model performance measures",
       x = "Method",
       y = "Value") +
  theme(
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    plot.title = element_text(size = 18),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )

# Pick the best model from the benchmark (training CV), not from the test split:
# choosing the winner on the same data whose score you report inflates it. Sort
# by balanced accuracy (desc), ties broken by logloss (asc). best_model_id pulls
# this model's cross-validated predictions below and drives the importance/SHAP
# chunk; best_method only labels the prediction plots. Prediction and External
# Test score every learner in learners_best, not just this one.
best_row <- bench_df %>%
  arrange(desc(`balanced accuracy`), logloss) %>%
  slice(1)

best_model_id <- best_row$learner_id
best_method <- best_row$method

# Say the outcome plainly in the report, so nobody has to reconstruct the
# winner from the table: this is the model every later section uses.
cat(sprintf(
  "\n>>> Best model by balanced accuracy: %s (%.3f). This model is used for the prediction overview and the SHAP analysis; the external test set is scored with every tuned model.\n",
  best_method, best_row$`balanced accuracy`
))

# Take the best model's fold-wise predictions and average the predicted
# probabilities across folds, so each sample ends with one score however often
# it was in a test fold. With plain CV or LODO a sample is tested exactly once,
# so that average is its single out-of-fold prediction; averaging only matters
# for repeated CV.
pred_dt <- outer_results
best_preds <- pred_dt[str_detect(learner_id, best_model_id)]

# best_preds$prediction is a table column whose cells each hold one whole
# mlr3 prediction object (one per fold). Expand it into a flat tibble with
# one row per (fold × sample) combination.
all_preds <- best_preds$prediction %>%
  map_dfr(~ as.data.table(.x) %>% as_tibble())

# Detect probability columns (one per class, named "prob.<classname>")
prob_cols <- grep("^prob\\.", names(all_preds), value = TRUE)

# One row per sample. Without the class-prior correction the label is decided
# again from the fold-averaged probabilities (threshold 0.5, or the largest
# mean probability). With it, each sample keeps the label its fold decided under
# that rule - the one oof_predictions.csv and the per-class table use - so this
# overview agrees with them; under plain cross-validation a sample has exactly one
# fold. prob_positive is kept either way for the Platt calibration below.
# Binary: average P(positive class) across folds.
if (length(prob_cols) == 2) {
  positive_col <- paste0("prob.", positive_class)
  avg_preds <- all_preds %>%
    group_by(row_ids) %>%
    summarise(
      prob_positive = mean(.data[[positive_col]]),
      truth = first(truth),
      fold_response = names(which.max(table(as.character(response)))),
      .groups = "drop"
    ) %>%
    mutate(
      response = if (eval_prior_correction) fold_response else
        if_else(prob_positive >= 0.5, positive_class, setdiff(levels(truth), positive_class)),
      response = factor(response, levels = levels(truth)),
      correct = response == truth
    )
} else {
  # Multiclass: take the class with the highest mean predicted probability across folds.
  avg_preds <- all_preds %>%
    group_by(row_ids) %>%
    summarise(
      mean_response = sub("prob\\.", "", names(which.max(colMeans(across(all_of(prob_cols)))))),
      fold_response = names(which.max(table(as.character(response)))),
      truth = first(truth),
      .groups = "drop"
    ) %>%
    mutate(
      response = if (eval_prior_correction) fold_response else mean_response,
      response = factor(response, levels = levels(truth)),
      correct = response == truth
    )
}

# One prediction per training sample: the one it received in the round where
# it was held out, so the model that made it never saw that sample ("out-of-
# fold"). The sample name is restored from sample_lookup (the task only knows
# integer row ids). Useful for asking which samples or studies the best model
# gets wrong.
readr::write_csv(
  dplyr::left_join(avg_preds, sample_lookup, by = c("row_ids" = "row_id")),
  file.path(metrics_dir, "predictions.csv")
)

# ── Out-of-fold prediction set, every method ──────────────────────────────────
# The outer folds pooled (pool_outer_predictions): every training sample
# predicted by a model that never saw it, for every method, summarised like the
# internal and external test sets (summarise_prediction_set,
# R/tabflux_prediction_helpers.R). No bootstrap — the fold spread above already
# carries the uncertainty. Under LODO the per-group table is lodo_metrics.csv
# seen from the sample side.
# Output: oof_predictions.csv, one row per predicted sample x method, with
# sample name, group, truth, response, probabilities and right/wrong.
oof_preds <- list()
for (m in names(methods)) {
  if (m %in% outer_results$learner_id) oof_preds[[m]] <- pool_outer_predictions(outer_results, m)
}
oof_summary <- summarise_prediction_set(
  oof_preds, measures = bmr_measures, sample_lookup = sample_lookup, group_lookup = group_lookup,
  n_boot = 0, task = task_train, positive_class = positive_class,
  fairness_active = fairness_active, pta_lookup = pta_lookup
)
readr::write_csv(oof_summary$samples, file.path(metrics_dir, "oof_predictions.csv"))

# Per-class recall: which classes each method actually gets, and what it calls
# them instead. Balanced accuracy is the mean of this column, so this table is
# the benchmark number taken apart - worth reading whenever the classes are
# unequal, where a method can score well on plain accuracy by answering with
# the majority class and never predicting the rarest one at all.
if (!is.null(oof_summary$by_class)) {
  cat("\nPer-class recall, pooled out-of-fold predictions:\n")
  print(oof_summary$by_class, row.names = FALSE)
  readr::write_csv(oof_summary$by_class, file.path(metrics_dir, "per_class_recall_oof.csv"))
}

show_and_save_figure(
  plot_prediction_by_class(oof_summary$samples, class_levels = levels(task_train$truth()),
                           title = "Out-of-fold predictions by class and method"),
  "out_of_fold_by_class", save_dir)

# ROC curves (binary tasks): one grey line per outer fold, the pooled folds
# in colour, one panel per method. The fan of grey lines is the fold-to-fold
# spread of the ranking quality; under LODO each line is one group.
if (dataset_attr == "binary") {
  roc_df <- bind_rows(lapply(names(oof_preds), function(m) {
    d <- roc_curves_by_fold(outer_results, m, positive_class)
    d$method <- recode_method_labels(m)
    d
  }))
  print(
    ggplot() +
      geom_path(data = roc_df %>% filter(fold != "pooled"), aes(fpr, tpr, group = fold),
                colour = "grey70", linewidth = 0.5) +
      geom_path(data = roc_df %>% filter(fold == "pooled"), aes(fpr, tpr),
                colour = "dodgerblue4", linewidth = 1.1) +
      geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey40") +
      facet_wrap(~method) +
      coord_equal() +
      labs(title = "ROC per outer fold (grey) and pooled (blue)",
           x = "False positive rate", y = "True positive rate") +
      theme_bw(base_size = 14) +
      theme(plot.title = element_text(face = "bold"))
  )
}

# ── Probability calibration (binary tasks) ─────────────────────────────────────
# The out-of-fold probabilities above come from models that never saw the
# sample's fold, so they are legitimate material for learning a probability
# correction without touching a test set. Platt scaling fits a two-parameter
# S-curve (shift + squeeze) mapping the model's probability to the observed
# frequency of the positive class. The parameters are saved next to the models
# (calibration.json) and applied to the external test set. AUC is unaffected
# (the map is monotone); only the meaning of the 0.5 threshold changes.
platt_cal <- NULL
if (calibration == "platt" && dataset_attr == "binary") {
  cal_p <- pmin(pmax(avg_preds$prob_positive, 1e-6), 1 - 1e-6)
  cal_fit <- stats::glm((avg_preds$truth == positive_class) ~ stats::qlogis(cal_p),
                        family = stats::binomial)
  platt_cal <- list(
    intercept = unname(coef(cal_fit)[1]),
    slope = unname(coef(cal_fit)[2])
  )
  # The cut a calibrated probability is compared with: 0.5, or with the
  # class-prior correction the positive class's training frequency (the same
  # rule the raw labels use). raw_threshold is the raw-scale probability at
  # which the calibrated value crosses that cut.
  platt_cal$cut <- if (eval_prior_correction) mean(task_train$truth() == positive_class) else 0.5
  platt_cal$raw_threshold <- stats::plogis((stats::qlogis(platt_cal$cut) - platt_cal$intercept) / platt_cal$slope)
  jsonlite::write_json(
    c(platt_cal, list(model = best_model_id, positive_class = positive_class,
                      fitted_on = "out-of-fold benchmark predictions", n = nrow(avg_preds))),
    file.path(save_dir, "calibration.json"), auto_unbox = TRUE, pretty = TRUE
  )
  cat(sprintf(
    "\nPlatt calibration (%s, %d out-of-fold samples): intercept %.3f, slope %.3f; decision cut %.3f, raw-scale threshold %.3f.\n",
    best_method, nrow(avg_preds), platt_cal$intercept, platt_cal$slope, platt_cal$cut, platt_cal$raw_threshold
  ))
}

# Calibration curve of the best model's out-of-fold probabilities: predicted
# probability (binned) against the observed positive fraction. On the diagonal
# = calibrated; the dashed line is the Platt correction fitted above, i.e.
# where the same probabilities land after calibration.
if (dataset_attr == "binary" && best_model_id %in% names(oof_preds)) {
  cal_df <- calibration_curve_points(oof_preds[[best_model_id]], positive_class, bins = 10)
  cal_plot <- ggplot(cal_df, aes(x = p_mean, y = obs_frac)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey40") +
    geom_line(colour = "dodgerblue4") +
    geom_point(aes(size = n), colour = "dodgerblue4") +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(title = sprintf("Calibration of out-of-fold P(%s) - %s", positive_class, best_method),
         x = sprintf("Mean predicted P(%s) in bin", positive_class),
         y = sprintf("Observed fraction of %s", positive_class), size = "Samples") +
    theme_bw(base_size = 14) +
    theme(plot.title = element_text(face = "bold"))
  if (!is.null(platt_cal)) {
    platt_line <- data.frame(p = seq(0.01, 0.99, by = 0.01))
    platt_line$cal <- stats::plogis(platt_cal$intercept + platt_cal$slope * stats::qlogis(platt_line$p))
    cal_plot <- cal_plot + geom_line(data = platt_line, aes(x = p, y = cal),
                                     linetype = "dashed", colour = "tomato3")
  }
  show_and_save_figure(cal_plot, "calibration_curve", save_dir)
}

# Per-class tally of the best model's out-of-fold predictions (right / wrong /
# accuracy), printed for the record. Not used by later chunks: the plots below
# are built from pred_summary instead.
# The counts get NEW names (n_correct, n_incorrect): inside summarise(), a
# column created earlier in the same call replaces the original one for the
# lines after it, so writing `correct = sum(correct)` first made the later
# mean(correct) the mean of that count (58), not the share of TRUE values (0.81).
class_errors <- avg_preds %>%
  group_by(truth) %>%
  summarise(
    n_correct = sum(correct),
    n_incorrect = sum(!correct),
    accuracy = round(mean(correct), 3),
    .groups = "drop"
  )
cat("\nOut-of-fold accuracy per true class (best benchmark model):\n")
print(class_errors)

# Prepare a count + proportion table used by all three prediction plots below.
pred_summary <- avg_preds %>%
  group_by(truth, correct) %>%
  summarise(N = n(), .groups = "drop") %>%
  group_by(truth) %>%
  mutate(prop = N / sum(N)) %>%
  ungroup()

# p1: stacked bar of absolute correct/incorrect counts per true class
p1 <- ggplot(pred_summary, aes(x = truth, y = N, fill = correct, label = N)) +
  geom_bar(stat = "identity", position = "stack") +
  geom_text(position = position_stack(vjust = 0.5), color = "white") +
  scale_fill_manual(values = c("TRUE" = "dodgerblue3", "FALSE" = "red3")) +
  theme_minimal() +
  labs(title = "Absolute Counts", x = "True Class", y = "Count", fill = "Correct") +
  theme(
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    plot.title = element_text(size = 18, hjust = 0.5),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )

# p2: proportion correct/incorrect — useful when class sizes differ
p2 <- ggplot(pred_summary, aes(x = truth, y = prop, fill = correct, label = sprintf("%.0f%%", prop * 100))) +
  geom_bar(stat = "identity", position = "fill") +
  geom_text(position = position_stack(vjust = 0.5), color = "white") +
  scale_fill_manual(values = c("TRUE" = "dodgerblue3", "FALSE" = "red3")) +
  theme_minimal() +
  labs(title = "Proportion Correct", x = "True Class", y = "Proportion", fill = "Correct") +
  theme(
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    plot.title = element_text(size = 18, hjust = 0.5),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )

# p3: true vs predicted class, one point per sample, nudged randomly so
# overlapping samples can be seen — shows confusion patterns at sample level
p3 <- ggplot(avg_preds, aes(x = truth, y = response, color = correct)) +
  geom_jitter(alpha = 0.4, width = 0.25, height = 0.25) +
  scale_color_manual(values = c("TRUE" = "dodgerblue3", "FALSE" = "red3")) +
  theme_minimal() +
  labs(title = "True vs Predicted", x = "True Class", y = "Predicted Class", color = "Correct") +
  theme(
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    plot.title = element_text(size = 18, hjust = 0.5),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )

# Side by side (patchwork): counts, proportions and confusion jitter for the
# best model's cross-validated predictions.
(p1 + p2 + p3) +
  plot_layout(ncol = 3) +
  plot_annotation(
    title = paste("Prediction Overview –", best_method),
    theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))
  )
# ---- End of step code ----
