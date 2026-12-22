# =============================================================================
# Step 14 of 19: Benchmark
# =============================================================================
# Why this step
#   The main question of a run: how well does each method predict the class
#   of samples it never learned from? All methods are scored on the same outer
#   folds (step 09); with evaluation.nested (the default) each fold repeats
#   feature selection (when on) and tuning on its own training part, so the
#   estimate is honest. The best method is picked here, never on a test set.
#
# Takes in
#   - step 02: methods
#   - step 03: seed, save_dir, metrics_dir, eval_*, num_threads, term_min,
#     tuning_selection, learner_fallback, selecting, calibration, group_col
#   - step 06: tab, bmr_measures, train_measures, dataset_attr, positive_class,
#     fairness_active
#   - step 09: task_train, task_train_base, outer_resampling, inner_resampling,
#     fast_tuning, sample_lookup, group_lookup, pta_lookup
#   - step 10: training_preprocessing_pipe, training_preproc_params, smote
#   - step 11: selected_feats, and task_train cut to them when selecting
#   - step 13: <method>_tuned_learner, learners, tuning_workers, eval_metrics
#   - files: timings.csv, stand_in.csv, <method>_tuned_learner.rds, saved folds
# What it does
#   1. Rebuilds learners_best: step 13's final models, refit on task_train.
#   2. Runs the outer folds on task_train_base (run_outer_evaluation()).
#   3. Scores them per method, per fold and, with a group column, per group.
#   4. Picks the best model: highest balanced accuracy, then lowest log-loss.
#   5. Pools the out-of-fold predictions: per-class recall; binary target: ROC
#      curves and, with preprocessing.calibration "platt", Platt calibration.
# Produces
#   - learners_best (one final model per method) -> steps 15, 18, 19
#   - bench_df (mean scores per method) -> steps 15 to 18; bench_spread (mean
#     and SD across folds) -> steps 16 to 18; fold_metrics -> step 17
#   - best_model_id -> steps 18, 19; best_method, platt_cal -> step 18
#   - run folder: outer_fold_NN/, stand_in.csv, calibration.json, figures/
#   - metrics/*.csv: fold_metrics, lodo_metrics -> the wrapper; lodo_metrics,
#     oof_predictions, benchmark_metrics_spread -> make_cfmd_comparison.R;
#     predictions, per_class_recall_oof, timings, stand_in_log -> the user
#   - In the report: fold and benchmark tables, figures, stand-in warnings
# Random numbers
#   Final refits from seed + 200 and outer fold i from seed + 1000 x i, each
#   learner deriving its own seed from these; nested feature selection at
#   seed + 1000 (generator kind fixed too); predicting sets no seed.
# Run by hand: run steps 01 to 13 first in the same R session; normally the
#   step runner runs all 19 (docs/getting-started/interactive.md). Use
#   source(<file>, print.eval = TRUE): a plain source() skips some plots.
# Former notebook chunk: "benchmarking" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----

# Measure for the per-fold boxplot only; the tables use the full bmr_measures.
measure = c('accuracy' = "classif.acc")

# What a final model's preprocessing passed on to its learner: a check to read
# before the benchmark results. Used by the print loop after the refits below.
# Input:  graph_learner - a fitted final model from learners_best (step 10's
#           preprocessing graph + learner); a model whose fit failed is not
#           passed in;
#         after - the class-balancing setting (smote, as resolved by step 10).
# Reads the output of each pipeline step (pipeop), which mlr3 keeps because
# configure_final_learner() sets keep_results = TRUE; the refit below
# refreshes it. Two outcomes:
#   - the last preprocessing step (from `after`) has a Task output: returns
#     the taxa the learner saw and the class counts after class balancing
#     (filters not reported).
#   - no such step (preprocessing.filtering false and no class balancing: the
#     graph has no scaling step): warns, prints a per-filter table (taxa
#     considered / kept) and returns it with NA for the rest. The table is
#     empty there, as that graph has no filter step either.
get_final_preproc_summary <- function(graph_learner, after = smote) {
  stopifnot(inherits(graph_learner, "GraphLearner"))

  # `after` arrives as the class-balancing setting, not as a pipeop id. Map it
  # to the id of the last preprocessing step in the graph: "none" -> the
  # scaling step; "adasyn" was built as po("adas") and "balance" as
  # po("classbalancing"); "smote" and "blsmote" pass through as they are.
  # Without this, "none" (the usual case) would match no step and the taxa
  # summary would be lost.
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
    # No such step: print and return what each filter step considered and kept.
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
  
  # The last preprocessing step's output: the taxa it passed on and the class
  # counts.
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
future::plan(sequential)

# The folds every method is scored on (outer_resampling) were drawn once in
# step 09 (Define Task) from the config's evaluation settings, so all methods
# meet exactly the same folds; step 09 prints their design. Each fold trains on
# part of the training samples and predicts the rest; with dataset.group,
# whole groups are held out.

# Rebuild learners_best, one final model per method, from (1) the
# <method>_tuned_learner object step 13 left in this R session, or else (2)
# the <method>_tuned_learner.rds it saved in the run folder; (3) neither stops
# the run. Rebuilt here, not taken from step 13's own list: on a rerun into
# the same run folder, step 13 skips the methods it finished before, and those
# exist only as .rds files. Each model is then set up for this run and refit
# on task_train (below).
learners_best <- list()
for (method in names(methods)) {
  obj_name <- paste(method, "tuned", "learner", sep = "_")
  learner_name <- paste0(method, "_tuned_learner.rds")
  learner_path <- file.path(save_dir, learner_name)

  # (1) In memory: fitted by step 13 in this R session.
  if (exists(obj_name, envir = .GlobalEnv)) {
    cat("\nMethod:", method, "| found in memory (", obj_name, ")\n")
    learner <- get(obj_name, envir = .GlobalEnv)
  } else if (file.exists(learner_path)) {
    # (2) The .rds file step 13 saved, from an earlier R session. The printed
    # line names the file only: the full path would show where the run folder
    # sits on this machine. The two errors below give the full path, for the
    # person who has to check or delete the file.
    cat("\nMethod:", method, "->", learner_name, "| file exists, loading from disk\n")
    # A file that cannot be read (for example one damaged by a power cut
    # while step 13 saved it) stops the run with what to do, and so does a
    # method with no model at all (below). Left out instead, the method would
    # be missing from step 18's results without a word, or stop a later part
    # with a less clear error.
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
  
  # One thread per model (step 13 may have given ranger and xgboost several).
  # The models keep it in the outer folds without nesting (which refit copies
  # of them) and in steps 15, 18 and 19; step 19 relies on it, because each of
  # its worker processes is meant to compute on one thread.
  learner <- tryCatch(
    set_threads(learner, n = 1),
    error = function(e) {
      stop(sprintf("%s: could not set the model to one thread: %s", method, conditionMessage(e)), call. = FALSE)
    }
  )

  # Give the model this run's setting for the majority-class stand-in
  # (preprocessing.learner_fallback: on, a model that ignores the taxa answers
  # for a failed fit or prediction, and each answer is recorded; off, a
  # failure stops the run). A model read from its .rds file would otherwise
  # keep the setting of the run that saved it (set_stand_in(),
  # R/tabflux_training_helpers.R).
  set_stand_in(learner, learner_fallback)

  cat("  --> Training learner:", method, "\n")
  # Refit at the learner's own refit seed of the final-model stage, the one
  # train_methods() used in step 13: seed + 200 + 10 x the learner's fixed
  # number (e.g. ranger 4) + 1 (learner_seed(), R/tabflux_training_helpers.R).
  # The fit then gives back the model step 13 saved, whether it came from
  # memory or from the .rds file; without its own seed it would draw from
  # wherever the random stream stood, which differs between a full run and a
  # rerun. This fit runs on one thread, the saved model possibly on several;
  # ranger and xgboost build the same model either way. These are the models
  # the test sets (steps 15, 18) and the feature importance (step 19) use;
  # step 19 refits TabPFN once more for SHAP, with the same seed.
  set_learner_seed(seed + 200L, method, "refit")
  # A failed fit stops the run with the learner's own error, which names it
  # (for TabPFN "TabPFN failed (train): ..."). With
  # preprocessing.learner_fallback the fit raises no error, for any learner:
  # the stand-in answers instead, as during tuning. The check after the fit
  # warns and records it (row "final model" of the run folder's stand_in.csv,
  # copied into metrics/stand_in_log.csv below and again by steps 15, 18 and
  # 19): every prediction of this model is then the stand-in's, and step 19
  # computes no feature importance for it.
  learner$train(task_train)
  learners_best[[method]] <- learner
  if (report_final_model_stand_in(learner, method, save_dir)) {
    cat("  --> FIT FAILED: the majority-class stand-in answers for", method, "\n")
  } else {
    cat("  --> SUCCESS: Trained and stored learner for", method, "\n")
  }
}

# For each final model, print the taxa that passed its preprocessing and the
# class counts after class balancing (get_final_preproc_summary(), above), so
# the benchmark results below can be read knowing what each model saw. A model
# whose fit failed (the stand-in answers for it) has no such numbers: its
# pipeline kept nothing, or what an earlier fit kept, so it is left out.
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
# run_outer_evaluation() (R/tabflux_evaluation_helpers.R) returns $results
# (-> outer_results: one row per learner x outer fold, each holding that
# fold's prediction of its test part), $fold_info (per fold: numbers of
# training and test samples and of taxa used, test classes missing from
# training; printed below) and $stand_in (-> fold_metrics). The predictions
# come from:
#   nested = TRUE  – feature selection (with selecting) and tuning repeated
#                    inside every fold on its training part; that fold's tuned
#                    learners predict its test part. The honest estimate.
#   nested = FALSE – copies of the final models above (tuned once on all
#                    training samples, taxa selected once, so selection saw
#                    every fold's test samples) are refit on each fold's
#                    training part and predict its test part. Mildly optimistic.
# The loop runs over task_train_base (the training samples before feature
# selection), on which the outer folds were drawn; the internal test set never
# enters it. With evaluation.prior_correction each label is decided again from
# the class frequencies of the fold's training part (ties to the first class).
# Each fold's predictions are checked for answers of the stand-in: warned
# about and recorded in outer_fold_NN/stand_in.csv.
# Files: each fold writes outer_fold_NN/ (predictions_<method>.rds,
# stand_in.csv, design.csv; nested also its tuning files, timings.csv and,
# with selecting, selected_features.csv, plus feature_selection_stability.csv
# when the fold trains on 10 samples or fewer). A rerun into the same run
# folder reuses a fold whose predictions are all saved, with its stand-in
# record (its answers are warned about again); it stops if they no longer fit
# this run (other samples, the other design, or nested tuning on other inner
# folds). In a nested fold cut off halfway, a learner with saved tuning and
# model is fitted again from that model, not tuned again.
# Seeds: fold i starts with set.seed(seed + 1000 x i); each learner re-seeds
# from that ("tune" before tuning unless saved tuning is reused, "refit"
# before refitting); nested feature selection resets to seed + 1000, the same
# in every fold and in step 11. Predicting sets no seed: ranger takes one
# random number per prediction and mlr3 breaks ties between equal class
# probabilities at random; the probabilities do not depend on these draws.
# outer_results has the columns of as.data.table(<BenchmarkResult>), so the
# scoring helpers below read it as they would an mlr3 benchmark.
start_time <- Sys.time()
cat(" Start time: ", format(start_time, "%Y-%m-%d %H:%M:%S"), "\n")

outer_evaluation <- run_outer_evaluation(
  # task_train_base, NOT task_train: step 11 (Feature Selection) cut
  # task_train to the taxa it selected on all training samples, the held-out
  # samples of every fold included. Folds started from that shortlist would
  # each select from taxa chosen with their test samples in view: selection
  # leakage, the one thing a nested design exists to stop. The final models
  # still use task_train; only the estimate starts from every candidate taxon.
  #   nested = TRUE  - each fold selects from all taxa, on its own training part
  #   nested = FALSE - each fold is reduced to selected_feats, the one-shot
  #                    selection, which is what that (optimistic) mode means
  task = task_train_base,
  outer_resampling = outer_resampling,
  methods = methods,
  nested = eval_nested,
  selecting = selecting,
  learners_best = learners_best,
  selected_feats = if (selecting) selected_feats else NULL,
  # train_args: what train_methods() needs to tune each learner inside a
  # nested fold, as step 13 did for the final models. inner_resampling is
  # NULL for evaluation.inner "auto": each fold then picks its tuning folds
  # per method. Of tab only the group column is read, for that choice.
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

# How long the outer loop took: printed below and a row of the timings table.
time_diff <- difftime(end_time, start_time, units = "secs")

# One table of what the run cost, per learner: the final models (timings.csv
# that step 13 wrote in the run folder) and each outer fold of a nested run
# (outer_fold_NN/timings.csv), plus the outer loop as a whole ->
# metrics/timings.csv, for the user. Only these two places are read, by exact
# path: a search through every subfolder would also find metrics/timings.csv
# from an earlier run into the same folder, whose columns differ, and the
# rbind() below would stop the rerun.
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

# Boxplot of plain accuracy (`measure`, above) per method across the folds
# (bmr_scores: one row per learner x fold): the spread across folds is what a
# single mean hides. Shown in the report only, not saved to figures/.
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

# bench_df: the full metric set (bmr_measures) averaged over the folds, one
# row per method (aggregate_benchmark_scores(), R/tabflux_scoring_helpers.R).
# Fairness gaps (best minus worst dataset.pta subgroup) are added when
# fairness_active. pta = protected attribute, a metadata column such as site
# whose subgroups the fairness gaps compare; pta_lookup (step 09) maps each
# task row id to its subgroup.
# Used below (metric bars, best-model choice) and by steps 15 (its column
# names), 16, 17 (-> metrics/benchmark_metrics.csv) and 18.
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
# The best model is picked on these rounded values (below).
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
# much performance varies. One row per method x fold, full metric set, for
# every resampling design. With a group column each row also names the
# group(s) the fold held out (heldout_group, via group_lookup from step 09:
# task row id -> group): mlr3 shuffles fold order, so the iteration number
# alone would not tell.
fold_scores <- collect_benchmark_scores(
  bmr = outer_results,
  measures = bmr_measures,
  task = task_train,
  positive_class = positive_class,
  fairness_active = FALSE,   # PTA gaps are not meaningful within a single fold
  pta_lookup = NULL,
  group_lookup = group_lookup # NULL without a group column -> no heldout_group column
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

# fold_metrics: scores, test-set class counts and the stand_in flag of each
# method x fold -> metrics/fold_metrics.csv (stacked across taxonomic levels
# by scripts/run_multi_tax_levels.R) and step 17.
# stand_in (from run_outer_evaluation()): did the majority-class stand-in
# answer for the fold's test part? "none", "all samples", "samples without
# probabilities" (those the learner returned without them), or "not recorded"
# (a resumed fold whose predictions were saved before these records
# existed). A fold it answered for is scored on the stand-in's answers, not
# the learner's. Text, not a number, so fold_metric_spread() does not take it
# for a metric.
fold_metrics <- fold_scores %>%
  left_join(fold_class_counts, by = c("learner_id", "iteration")) %>%
  left_join(outer_evaluation$stand_in, by = c("learner_id", "iteration")) %>%
  mutate(method = recode_method_labels(learner_id)) %>%
  rename_with(~ label_measure_name(.x)) %>%
  mutate(across(where(is.numeric), ~ round(., 4))) %>%
  relocate(method, iteration, n_test, class_counts, stand_in) %>%
  arrange(method, iteration)
readr::write_csv(fold_metrics, file.path(metrics_dir, "fold_metrics.csv"))

# Every answer of the stand-in up to here (tuning, final models, outer folds),
# read from stand_in.csv of the run folder and of each outer_fold_NN/, in one
# table, metrics/stand_in_log.csv (gather_stand_in_log(),
# R/tabflux_training_helpers.R). The file is always written; with no answer it
# holds only its header. Steps 15, 18 and 19 rewrite it with their own answers
# added.
gather_stand_in_log(save_dir, metrics_dir, names(methods))

# Say it next to the benchmark table: a method the stand-in answered for in
# some outer folds has those folds' scores, and so its mean above, partly
# from the stand-in. One warning per such method (the outer loop already
# warned about each fold, also one read back from disk). A fold "not
# recorded" is not counted: whether the stand-in answered there is not known,
# and the outer loop warned about it.
for (m in unique(fold_metrics$learner_id)) {
  fold_flags <- fold_metrics$stand_in[fold_metrics$learner_id == m]
  n_answered <- sum(!fold_flags %in% c("none", "not recorded"))
  if (n_answered > 0) {
    report_warning(sprintf("%s: the majority-class stand-in answered in %d of %d outer folds (column stand_in of metrics/fold_metrics.csv), so its benchmark scores above are partly the stand-in's. %s",
                           m, n_answered, length(fold_flags), stand_in_warning_end), call. = FALSE)
  }
}

# bench_spread: mean and SD of every metric across the outer folds, the
# spread behind bench_df. Reported as "SD across folds" (across groups under
# LODO, leave-one-dataset-out: each fold holds out one group), not as a
# standard error: folds share training data, so cross-validation has no
# unbiased estimate of its variance (see fold_metric_spread(),
# R/tabflux_prediction_helpers.R). Used by steps 16 and 18 (error bars of
# the dumbbell plots) and 17; the file it is written to,
# metrics/benchmark_metrics_spread.csv, is read by
# scripts/make_cfmd_comparison.R.
bench_spread <- fold_metric_spread(fold_metrics)
readr::write_csv(bench_spread, file.path(metrics_dir, "benchmark_metrics_spread.csv"))
cat("\nSpread across outer folds (SD) of balanced accuracy and AUC:\n")
print(bench_spread %>% filter(metric %in% c("balanced accuracy", "auc", "logloss")) %>%
        mutate(across(c(mean, sd), ~ round(., 3))))

# ── Metrics per held-out group ─────────────────────────────────────────────────
# Runs whenever there is a group column (dataset.group), not only under LODO.
# Under leave-one-dataset-out a fold holds out exactly one study, so the
# fold-wise scores ARE the per-study generalisation results: "how does the
# model do on a study it has never seen?", answered once per study. Under
# grouped k-fold (outer: cv with dataset.group set) a fold holds out a slice
# of the groups, so the same question is answered per fold instead. Same rows
# as fold_metrics, labelled by held-out group: printed, written to
# metrics/lodo_metrics.csv (the file name is the convention for both designs;
# stacked across levels by scripts/run_multi_tax_levels.R, read by
# scripts/make_cfmd_comparison.R) and plotted.
#
# How to report these numbers, depending on config evaluation.nested:
#   nested = TRUE  – feature selection and tuning were repeated inside every
#                    fold on its training part, so each held-out group was
#                    genuinely unseen by everything that learned from data:
#                    these are honest nested-resampling estimates.
#   nested = FALSE – selection and tuning ran once on task_train, which
#                    includes every group; only the fold's model fit excluded
#                    the held-out group. Mildly optimistic. Either way, the
#                    external test set (step 18) is the evaluation no part of
#                    the pipeline ever saw.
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
  # in lodo_metrics.csv; printed as a tibble it would be cut to its first
  # columns, which on balanced groups are accuracy and balanced accuracy,
  # always equal, and hide the columns that show HOW a group went wrong. For a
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
  # Shown in the report and saved as figures/per_group_balanced_accuracy
  # (.png, and .svg when svglite is installed; show_and_save_figure()).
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
# (from bench_df above), with custom colors. Shown in the report only.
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

# Pick the best model from the benchmark (the outer folds), not from a test
# set: choosing the winner on the same data whose score you report inflates
# it. Sort by balanced accuracy (desc), ties broken by logloss (asc).
# best_model_id (method key, e.g. "ranger") selects this model's out-of-fold
# predictions below, the model step 19 explains, and the one whose
# external-test probabilities step 18 calibrates; best_method (display name)
# labels the plots below and a table of step 18. Steps 15 and 18 score every
# model in learners_best, not just this one.
best_row <- bench_df %>%
  arrange(desc(`balanced accuracy`), logloss) %>%
  slice(1)

best_model_id <- best_row$learner_id
best_method <- best_row$method

# Say the outcome plainly in the report, so nobody has to reconstruct the
# winner from the table: this is the model the overview below and step 19 use.
cat(sprintf(
  "\n>>> Best model by balanced accuracy: %s (%.3f). This model is used for the prediction overview and the SHAP analysis; the external test set is scored with every tuned model.\n",
  best_method, best_row$`balanced accuracy`
))

# Take the best model's fold-wise predictions and average the predicted
# probabilities across folds, so each sample ends with one score however often
# it was in a test fold. Under cv, loo or LODO a sample is tested exactly once,
# so that average is its single out-of-fold prediction; averaging matters only
# under repeated_cv and subsampling, which can test a sample more than once.
pred_dt <- outer_results
best_preds <- pred_dt[str_detect(learner_id, best_model_id)]

# best_preds$prediction is a table column whose cells each hold one whole
# mlr3 prediction object (one per fold). Expand it into a flat tibble with
# one row per (fold × sample) combination.
all_preds <- best_preds$prediction %>%
  map_dfr(~ as.data.table(.x) %>% as_tibble())

# Detect probability columns (one per class, named "prob.<classname>")
prob_cols <- grep("^prob\\.", names(all_preds), value = TRUE)

# avg_preds: one row per sample. Without the class-prior correction the label
# is decided again from the fold-averaged probabilities (threshold 0.5, or the
# largest mean probability). With it, each sample keeps the label its fold
# decided under that rule, the one oof_predictions.csv and the per-class table
# (per_class_recall_oof.csv) use, so this overview agrees with them. Exception:
# a sample tested in several folds (repeated_cv, subsampling) gets its most
# frequent fold label here, while those two files count the label of every
# fold that tested it (one row per fold in oof_predictions.csv).
# prob_positive is kept either way for the Platt calibration below.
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
  # Multiclass: mean_response = the class with the highest mean probability
  # across folds; fold_response = the label the sample's folds gave most often.
  # The label is fold_response with the class-prior correction (the default),
  # mean_response without it.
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

# The best model's prediction of each training sample, made in the fold that
# held the sample out, so the model that made it never saw that sample
# ("out-of-fold"). The sample name is restored from sample_lookup (the task
# only knows integer row ids) -> metrics/predictions.csv, for the user: which
# samples or studies does the best model get wrong?
readr::write_csv(
  dplyr::left_join(avg_preds, sample_lookup, by = c("row_ids" = "row_id")),
  file.path(metrics_dir, "predictions.csv")
)

# ── Out-of-fold prediction set, every method ──────────────────────────────────
# The outer folds pooled (pool_outer_predictions()): every training sample
# predicted by a model that never saw it, for every method, summarised like the
# internal and external test sets (summarise_prediction_set(),
# R/tabflux_prediction_helpers.R). No bootstrap — the fold spread above already
# carries the uncertainty. The summary's per-group table (by_group) is not
# saved: under LODO each fold holds out one group, so it would repeat
# lodo_metrics.csv.
# Output: metrics/oof_predictions.csv (sample name, group, truth, response,
# probabilities, right/wrong), one row per method x out-of-fold prediction:
# under repeated_cv or subsampling a sample has one row per fold that tested
# it. Read by scripts/make_cfmd_comparison.R.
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
# Printed and written to metrics/per_class_recall_oof.csv.
if (!is.null(oof_summary$by_class)) {
  cat("\nPer-class recall, pooled out-of-fold predictions:\n")
  print(oof_summary$by_class, row.names = FALSE)
  readr::write_csv(oof_summary$by_class, file.path(metrics_dir, "per_class_recall_oof.csv"))
}

# Right / wrong per true class for every method, from the pooled out-of-fold
# predictions: shown in the report and saved as figures/out_of_fold_by_class.
show_and_save_figure(
  plot_prediction_by_class(oof_summary$samples, class_levels = levels(task_train$truth()),
                           title = "Out-of-fold predictions by class and method"),
  "out_of_fold_by_class", save_dir)

# ROC curves (binary tasks): one grey line per outer fold, the pooled folds
# in colour, one panel per method. The fan of grey lines is the fold-to-fold
# spread of the ranking quality; under LODO each line is one group. Shown in
# the report only, not saved to figures/.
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
# Only with preprocessing.calibration "platt" and a binary target. The best
# model's out-of-fold probabilities (avg_preds$prob_positive, above) come from
# models that never saw the sample's fold, so they are legitimate material for
# learning a probability correction without touching a test set. Platt
# scaling fits a two-parameter S-curve (shift + squeeze) mapping the model's
# probability to the observed frequency of the positive class; the fit draws
# no random numbers. platt_cal -> step 18, which applies it to the best
# model's external-test probabilities (NULL without Platt calibration);
# calibration.json keeps the parameters in the run folder. AUC is unaffected
# (the map is monotone); for the labels, only the raw probability at which the
# decision cut falls changes (raw_threshold, below).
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
# where the same probabilities land after calibration. Binary targets only;
# shown in the report and saved as figures/calibration_curve.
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
# accuracy), printed for the record and not used later: the overview plots
# below come from pred_summary (counts, proportions) and avg_preds (jitter).
# The counts get NEW names (n_correct, n_incorrect): inside summarise(), a
# column created earlier in the same call replaces the original one for the
# lines after it, so `correct = sum(correct)` first would make the later
# mean(correct) the mean of that count, not the share of correct predictions.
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

# pred_summary: count and proportion of right / wrong per true class, from
# avg_preds; used by the count and proportion plots below.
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

# p3: true vs predicted class, one point per sample (from avg_preds), nudged
# randomly so overlapping samples can be seen — shows confusion patterns at
# sample level. geom_jitter draws its random numbers, without a seed, when the
# plot is printed: they move only the points (and the random state step 15
# starts from).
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
# best model's out-of-fold predictions. Shown in the report only; a plain
# source() skips it (see "Run by hand" in the header).
(p1 + p2 + p3) +
  plot_layout(ncol = 3) +
  plot_annotation(
    title = paste("Prediction Overview –", best_method),
    theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))
  )
# ---- End of step code ----
