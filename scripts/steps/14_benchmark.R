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
#     tuning_selection, learner_fallback, selecting, calibration, group_col,
#     importance_method, external_test_configured (best-model line only)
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
#   3. Scores them per method: fold means (warning or note when folds with one
#      class, one sample or missing classes make them mislead), the pooled
#      out-of-fold predictions (with dataset.pta, a note on the fairness
#      gaps), per fold and, with a group column, per group (an earlier run's
#      per-group table and figure are removed first).
#   4. Picks the best model: highest balanced accuracy, then lowest log-loss.
#   5. From the pooled out-of-fold predictions: per-class recall (a note when
#      its pooled balanced accuracy differs from the benchmark's, unless the
#      note on folds lacking classes in 3 has explained it already); binary
#      target: ROC curves and, with preprocessing.calibration "platt", Platt
#      calibration.
# Produces
#   - learners_best (one final model per method) -> steps 15, 18, 19
#   - bench_df (mean scores per method) -> steps 15 to 18; bench_spread (mean
#     and SD across folds) -> steps 16 to 18; fold_metrics -> step 17
#   - best_model_id -> steps 18, 19; best_method, platt_cal -> step 18
#   - run folder: outer_fold_NN/, stand_in.csv, calibration.json, figures/
#   - metrics/*.csv: fold_metrics, lodo_metrics -> the wrapper; lodo_metrics,
#     oof_predictions, benchmark_metrics_spread -> make_cfmd_comparison.R;
#     predictions, oof_metrics, per_class_recall_oof, timings, stand_in_log,
#     final_features (taxa each final model saw) -> the user
#   - In the report: fold and benchmark tables, figures, stand-in warnings,
#     notes on untested samples (subsampling) and skipped Platt calibration,
#     and for glmnet a note counting its convergence warnings (final model,
#     outer-fold refits)
# Random numbers
#   Final refits from seed + 200 and outer fold i from seed + 1000 x i, each
#   learner deriving its own seed from these; nested feature selection at
#   seed + 1000 (generator kind fixed too), and again at seed + 1007 right
#   after its information-gain prefilter (above 10 training samples);
#   predicting sets no seed. The jitter of the prediction overview uses the
#   run seed and leaves R's random state as it was.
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
  # glmnet's convergence warnings of this fit are counted and printed as one
  # line instead of the raw warning (count_glmnet_convergence_warnings() and
  # report_glmnet_convergence(), R/tabflux_training_helpers.R); every other
  # warning shows as before. The learner is trained in place, so the
  # returned value is not needed.
  final_fit <- count_glmnet_convergence_warnings(learner$train(task_train))
  report_glmnet_convergence(method, "final model", final_fit$count)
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
# The report shows at most the first max_names_shown taxa per model (without
# feature selection a model can see several hundred, one per line), and says
# how many more there are. The full lists go to metrics/final_features.csv
# (one row per method and taxon, model-safe names): with
# preprocessing.selecting off and a varcor / infogain filter, each learner
# tunes its own filter, and this list is the only record of which taxa each
# final model saw. selected_features.csv exists only with selection on, and
# reference_features.csv (step 08) is the list before the filters.
max_names_shown <- 50
final_feature_rows <- list()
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
      print(utils::head(summary$features, max_names_shown))
      n_not_shown <- summary$n_features - max_names_shown
      if (n_not_shown > 0) {
        cat(sprintf("... and %d more; every model's full list is in metrics/final_features.csv\n", n_not_shown))
      }
      final_feature_rows[[method]] <- data.frame(method = method, feature = summary$features)
      cat("Class distribution:\n")
      print(summary$class_distribution)
    } else {
      cat("No Task output; see filter summary above.\n")
    }
  }
}
# One table for all models (stacked), written only when at least one model
# had a list. When none has (every fit failed, or preprocessing.filtering
# false and no class balancing), a final_features.csv left by an earlier
# run into the same folder is deleted, so it cannot be mistaken for this
# run's list.
final_features_file <- file.path(metrics_dir, "final_features.csv")
if (length(final_feature_rows) > 0) {
  final_features <- do.call(rbind, final_feature_rows)
  readr::write_csv(final_features, final_features_file)
} else if (file.exists(final_features_file)) {
  unlink(final_features_file)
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
# in every fold and in step 11, and again to seed + 1007 right after its
# information-gain prefilter (above 10 training samples). Predicting sets no
# seed: ranger takes one random number per prediction and mlr3 breaks ties
# between equal class probabilities at random; the probabilities do not
# depend on these draws.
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
# fairness_active, computed once per method on its pooled out-of-fold
# predictions, not averaged over folds. pta = protected attribute, a metadata
# column such as site whose subgroups the fairness gaps compare; pta_lookup
# (step 09) maps each task row id to its subgroup.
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

# Printed as a plain data.frame, not as a tibble: a tibble is cut to the
# console width and hides the last columns (AUC, PR AUC, the fairness gaps)
# and shortens method names; a data.frame wraps every column onto further
# lines. bench_df itself stays a tibble for the code below.
cat("\nBenchmark metrics, mean over the outer folds:\n")
print(as.data.frame(bench_df %>% select(-learner_id)), row.names = FALSE)

# ── Out-of-fold prediction set, every method ──────────────────────────────────
# The outer folds pooled (pool_outer_predictions()): every training sample an
# outer fold tested (under subsampling not all: see the note on untested
# samples further down) predicted by a model that never saw it, for every
# method, summarised like the internal and external test sets
# (summarise_prediction_set(), R/tabflux_prediction_helpers.R). No bootstrap — the fold spread below
# already carries the uncertainty. The summary's per-group table (by_group) is
# not saved: under LODO each fold holds out one group, so it would repeat
# lodo_metrics.csv.
# Why next to the fold means above: the fold means stay the headline and pick
# the best model (comparable with earlier TabFlux versions), but a fold whose
# test part holds one class or one sample, or lacks some classes, gives
# per-fold scores that do not add up to the model's performance (see the
# warning or note after the per-fold table below). The pooled metrics score
# all predictions together and have no such problem. Their balanced accuracy
# is the same number as the last row of the per-class recall table below.
# Output: printed under the fold means; metrics/oof_metrics.csv (one row per
# method: n predictions, the metrics under the benchmark table's names, and
# the fairness gaps when fairness_active, the same as in bench_df);
# metrics/oof_predictions.csv (sample name, group, truth, response,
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
cat("\nPooled out-of-fold metrics (all outer folds' test predictions scored together):\n")
print(oof_summary$metrics %>% select(-learner_id), row.names = FALSE)
readr::write_csv(oof_summary$metrics, file.path(metrics_dir, "oof_metrics.csv"))
readr::write_csv(oof_summary$samples, file.path(metrics_dir, "oof_predictions.csv"))

# With dataset.pta on a binary target: say how the fairness gaps above were
# computed, and which PTA groups had too few samples of a class to count
# (fairness_group_stats() and fairness_gap_note(),
# R/tabflux_scoring_helpers.R). Every method predicts the same samples, so
# the group sizes are taken from the first method's pooled predictions.
if (fairness_active && length(oof_preds) > 0) {
  first_pooled <- oof_preds[[1]]
  pooled_group_stats <- fairness_group_stats(first_pooled, task_train, positive_class, pta_lookup)
  pooled_repeated <- anyDuplicated(first_pooled$row_ids) > 0
  report_note(fairness_gap_note(pooled_group_stats, positive_class, repeated = pooled_repeated))
}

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
  fairness_active = FALSE,   # no fairness gaps per fold: bench_df has them, from the pooled predictions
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

# Folds that make the fold means mislead (fold_mean_problems(),
# R/tabflux_prediction_helpers.R), from fold_metrics (each fold's test-part
# class counts) and bench_spread (n_folds per metric):
#   warning - folds that test a single sample (outer loo without
#             dataset.group) or a single class (groups holding one class),
#             or metrics that have no value in some folds;
#   note    - a multi-class target whose folds test only some of the classes.
# Both point to the pooled out-of-fold metrics printed above
# (metrics/oof_metrics.csv); the note lists each method's pooled balanced
# accuracy. When the note is given, the per-class recall section below
# leaves out its own note on the same gap. The fold means and the best-model
# pick stay as they are.
fold_problems <- fold_mean_problems(fold_metrics, bench_spread, oof_summary$metrics)
if (!is.null(fold_problems$warning)) report_warning(fold_problems$warning, call. = FALSE)
if (!is.null(fold_problems$note)) report_note(fold_problems$note)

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
#
# A run without dataset.group writes neither the table nor the figure. A
# rerun into the same run folder after dataset.group was removed (possible
# once the saved tunings and outer_fold_*/ folders were deleted) would
# otherwise leave the earlier grouped run's per-group table next to this
# run's results, and the wrapper and make_cfmd_comparison.R would read it as
# this run's. Remove both first; the block below writes them again when
# there is a group column. unlink() passes over files that do not exist.
unlink(c(
  file.path(metrics_dir, "lodo_metrics.csv"),
  file.path(save_dir, "figures", c("per_group_balanced_accuracy.png", "per_group_balanced_accuracy.svg"))
))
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
  # What the dashed line in the figure below averages: its bars. Under lodo
  # there is one bar per group; under every other design one bar per outer
  # fold, so the mean is "across folds" there. group_unit itself stays as it
  # is for the subtitle's "used all training groups".
  mean_unit  <- if (is_lodo) group_unit else "folds"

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
  # mean of the bars (across groups under lodo, across folds otherwise) as a
  # dashed reference line. The spread across groups is
  # the honest picture of transferability that a single averaged number hides.
  # Shown in the report and saved as figures/per_group_balanced_accuracy
  # (.png, and .svg when svglite is installed; show_and_save_figure()).
  #
  # Two things the raw table cannot be plotted with (both shared with the
  # multi-level wrapper, hence the helpers):
  #   shorten_heldout_label() – a grouped fold is labelled with every group in
  #     it, joined by ";", which runs to a couple of hundred characters and
  #     leaves no canvas for the bars; it becomes "fold i (k groups)" and the
  #     full membership stays in lodo_metrics.csv. A group held out alone in
  #     several folds (grouped repeated_cv or subsampling) becomes
  #     "<group> (fold i)", so each fold keeps its own bar.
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

  # The figure is drawn 10 inches wide, in the report and in figures/. With
  # many bars per panel (e.g. one group per plant or patient) the "n=" labels
  # above the bars run into one band and the group names overprint each
  # other. Above max_labelled_bars bars, the n= labels are left out (n_test
  # stays in the table above and in lodo_metrics.csv; a caption says so) and
  # group names that would overlap are skipped. The shipped examples have
  # far fewer bars and keep their labels.
  max_labelled_bars <- 25
  n_bars <- dplyr::n_distinct(lodo_plot_df$heldout_dataset)
  many_bars <- n_bars > max_labelled_bars
  many_bars_caption <- NULL
  if (many_bars) {
    many_bars_caption <- sprintf("%d bars: n= labels left out, overlapping names skipped (n per bar: metrics/lodo_metrics.csv).", n_bars)
  }

  # The subtitle has two lines (sep = "\n"): on one line, at this text size,
  # the second sentence would run past the figure's edge and be cut off. The
  # second line (fold_design_sentence(), R/tabflux_summary_helpers.R) names
  # feature selection only when preprocessing.selecting is on.
  lodo_subtitle <- paste(
    sprintf("Dashed red = mean across %s; dotted grey = chance (%.2f).", mean_unit, chance),
    fold_design_sentence(eval_nested, selecting, group_unit),
    sep = "\n"
  )

  lodo_plot <- ggplot(lodo_plot_df, aes(x = heldout_dataset, y = `balanced accuracy`)) +
    geom_col(fill = "steelblue4", width = 0.7)
  if (!many_bars) {
    lodo_plot <- lodo_plot +
      geom_text(aes(label = sprintf("n=%d", n_test)), vjust = -0.4, size = 3)
  }
  lodo_plot <- lodo_plot +
    geom_hline(data = lodo_means, aes(yintercept = mean_bacc),
               linetype = "dashed", color = "tomato3") +
    geom_hline(yintercept = chance, linetype = "dotted", color = "grey40") +
    facet_wrap(~method, ncol = 1) +
    scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.08))) +
    labs(
      title = fold_title,
      subtitle = lodo_subtitle,
      caption = many_bars_caption,
      x = fold_axis, y = "Balanced accuracy"
    ) +
    theme_bw(base_size = 14) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_text(face = "bold"))
  if (many_bars) {
    # check.overlap = TRUE: ggplot2 draws an axis label only where it does
    # not overlap one already drawn.
    lodo_plot <- lodo_plot +
      scale_x_discrete(guide = guide_axis(check.overlap = TRUE))
  }
  show_and_save_figure(lodo_plot, "per_group_balanced_accuracy", save_dir)
}

# Side-by-side bars per method for accuracy and balanced accuracy (from
# bench_df above), with custom colors, on a fixed 0-1 axis so the methods
# compare at a glance. Shown in the report only. Log-loss is left out: it
# has no upper limit and lower is better, so on the same axis as two
# "higher is better" scores between 0 and 1 its bar reads as a good score or
# squashes the others. Its value is in the benchmark table and the fold
# spread table printed above.
bench_long <- bench_df %>%
  select(method, accuracy, `balanced accuracy`) %>%
  pivot_longer(cols = c(accuracy, `balanced accuracy`), names_to = "measure", values_to = "value")

# Define the color palette
metric_colors <- c("accuracy" = "skyblue3", "balanced accuracy" = "dodgerblue3")

ggplot(bench_long, aes(x = method, y = value, fill = measure)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  scale_fill_manual(values = metric_colors) +
  scale_y_continuous(limits = c(0, 1)) +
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
# The sentence names only what this run does with the model:
#   - feature importance follows importance.method (importance_method, step
#     03): "shap" -> SHAP; "perm" -> permutation importance, except for mlp
#     and tabpfn, which get SHAP instead (step 19 decides the same way);
#     "none" -> nothing. A level that importance.levels leaves out arrives
#     here as "none" (the multi-level wrapper sets it).
#   - the external-test clause appears only when input.test_counts_path is
#     set (external_test_configured, step 03).
best_model_uses <- "the prediction overview"
if (importance_method == "shap") {
  best_model_uses <- paste(best_model_uses, "and the SHAP analysis")
} else if (importance_method == "perm" && best_model_id %in% c("mlp", "tabpfn")) {
  best_model_uses <- paste(best_model_uses, "and the SHAP analysis (permutation importance cannot run for it)")
} else if (importance_method == "perm") {
  best_model_uses <- paste(best_model_uses, "and the permutation importance")
}
external_test_clause <- ""
if (external_test_configured) {
  external_test_clause <- "; the external test set is scored with every tuned model"
}
cat(sprintf(
  "\n>>> Best model by balanced accuracy: %s (%.3f). This model is used for %s%s.\n",
  best_method, best_row$`balanced accuracy`, best_model_uses, external_test_clause
))

# Take the best model's fold-wise predictions and average the predicted
# probabilities across folds, so each sample ends with one score however often
# it was in a test fold. Under cv, loo or LODO a sample is tested exactly once,
# so that average is its single out-of-fold prediction; averaging matters only
# under repeated_cv and subsampling, which can test a sample more than once.
# Subsampling can also test a sample never: such a sample has no prediction
# here at all (a note below says how many).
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
# a sample tested in several folds (repeated_cv, subsampling) gets the label
# most of its folds gave it (fold_response), while those two files count the
# label of every fold that tested it (one row per fold in
# oof_predictions.csv), so under these designs the overview and the pooled
# per-class table can differ. A tie between fold labels is decided by the
# averaged probabilities, with the rule the folds used (majority_fold_label(),
# R/tabflux_prediction_helpers.R): class_weight is each class's share of the
# training samples under the class-prior correction, else 1 for every class.
# prob_positive is kept either way for the Platt calibration below.
class_names <- sub("^prob\\.", "", prob_cols)
if (eval_prior_correction) {
  class_weight <- class_prior_threshold(task_train$truth(), class_names)
} else {
  class_weight <- stats::setNames(rep(1, length(class_names)), class_names)
}
# Binary: average P(positive class) across folds.
if (length(prob_cols) == 2) {
  positive_col <- paste0("prob.", positive_class)
  avg_preds <- all_preds %>%
    group_by(row_ids) %>%
    summarise(
      prob_positive = mean(.data[[positive_col]]),
      truth = first(truth),
      fold_response = majority_fold_label(
        fold_labels = as.character(response),
        mean_prob = stats::setNames(colMeans(across(all_of(prob_cols))), class_names),
        class_weight = class_weight
      ),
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
      fold_response = majority_fold_label(
        fold_labels = as.character(response),
        mean_prob = stats::setNames(colMeans(across(all_of(prob_cols))), class_names),
        class_weight = class_weight
      ),
      truth = first(truth),
      .groups = "drop"
    ) %>%
    mutate(
      response = if (eval_prior_correction) fold_response else mean_response,
      response = factor(response, levels = levels(truth)),
      correct = response == truth
    )
}

# Training samples no outer fold tested (evaluation.outer subsampling only:
# its test parts are drawn at random; untested_outer_samples(),
# R/tabflux_evaluation_helpers.R). They have no out-of-fold prediction, so
# every per-sample output below covers only the tested samples. Step 09
# already said so before training; this note repeats it next to the outputs
# it concerns. With a group column it names the groups none of whose samples
# were tested. Nothing is printed under cv, repeated_cv, loo or lodo, which
# test every sample.
untested <- untested_outer_samples(task_train$row_ids, avg_preds$row_ids, group_lookup)
if (length(untested$row_ids) > 0) {
  untested_groups_text <- ""
  if (length(untested$groups) > 0) {
    untested_groups_text <- sprintf(" (groups never tested: %s)", paste(untested$groups, collapse = ", "))
  }
  # The per-sample outputs the note names: only those this run really makes.
  # The ROC and calibration figures are drawn only for a binary target
  # (dataset_attr, step 06); the Platt calibration also needs
  # preprocessing.calibration "platt" (calibration, step 03).
  per_sample_outputs_text <- "predictions.csv, oof_predictions.csv, the per-class tables and the prediction-overview figure"
  if (dataset_attr == "binary") {
    per_sample_outputs_text <- "predictions.csv, oof_predictions.csv, the per-class tables, the ROC, calibration and prediction-overview figures"
  }
  if (dataset_attr == "binary" && calibration == "platt") {
    per_sample_outputs_text <- paste(per_sample_outputs_text, "and the Platt calibration")
  }
  report_note(sprintf(
    "%d of %d training samples%s were in no outer test part, so %s cover only the %d tested samples. The benchmark scores are still valid. To cover every sample, set evaluation.outer to cv or repeated_cv.",
    length(untested$row_ids), task_train$nrow, untested_groups_text, per_sample_outputs_text, nrow(avg_preds)
  ))
}

# The best model's prediction of each training sample that an outer fold
# tested (all of them except under subsampling, see the note above), made in
# the fold that held the sample out, so the model that made it never saw that
# sample ("out-of-fold"). The sample name is restored from sample_lookup (the
# task only knows integer row ids) -> metrics/predictions.csv, for the user:
# which samples or studies does the best model get wrong?
readr::write_csv(
  dplyr::left_join(avg_preds, sample_lookup, by = c("row_ids" = "row_id")),
  file.path(metrics_dir, "predictions.csv")
)

# ── Per-class recall of the pooled out-of-fold predictions ────────────────────
# From the out-of-fold summary computed after the benchmark table above
# (oof_summary). Per-class recall: which classes each method actually gets,
# and what it calls them instead - worth reading whenever the classes are
# unequal, where a method can score well on plain accuracy by answering with
# the majority class and never predicting the rarest one at all. The mean of
# each method's column is its balanced accuracy on the POOLED predictions:
# the pooled table above, not the fold mean of the benchmark table. The two
# differ when folds differ in size or class make-up (a fold scores only the
# classes in its test part). The last row keeps the label that
# per_class_recall_table() gives it, "mean (pooled balanced accuracy)", the
# same label as in the test-set tables of steps 15 and 18.
# When the two values differ by more than 0.01 for the best model,
# pooled_balanced_accuracy_note() (R/tabflux_prediction_helpers.R) gives both
# numbers and the reason in a note under the table. That note is skipped
# when fold_mean_problems() has already given its note above (multi-class
# folds that test only some of the classes): that note already explains
# the gap and lists every method's pooled balanced accuracy, so the reader
# gets one explanation, not two.
# Printed and written to metrics/per_class_recall_oof.csv.
if (!is.null(oof_summary$by_class)) {
  by_class_oof <- oof_summary$by_class
  cat("\nPer-class recall, pooled out-of-fold predictions:\n")
  print(by_class_oof, row.names = FALSE)
  readr::write_csv(by_class_oof, file.path(metrics_dir, "per_class_recall_oof.csv"))
  fold_note_given <- !is.null(fold_problems$note)
  if (!fold_note_given) {
    pooled_note <- pooled_balanced_accuracy_note(oof_summary$metrics, best_model_id, best_method,
                                                 best_row$`balanced accuracy`)
    if (!is.null(pooled_note)) report_note(pooled_note)
  }
}

# Right / wrong per true class for every method, from the pooled out-of-fold
# predictions: shown in the report and saved as figures/out_of_fold_by_class.
show_and_save_figure(
  plot_prediction_by_class(oof_summary$samples, class_levels = levels(task_train$truth()),
                           title = "Out-of-fold predictions by class and method"),
  "out_of_fold_by_class", save_dir)

# ROC curves (binary tasks): one grey line per outer fold, the pooled folds
# in colour, one panel per method. The fan of grey lines is the fold-to-fold
# spread of the ranking quality; under LODO each line is one group. A fold
# whose test part holds one class has no curve and no line
# (roc_curves_by_fold()); the subtitle says how many folds have one. Each
# panel's title gives the method's AUC on the pooled out-of-fold predictions
# (oof_summary$metrics, above), the number behind the blue curve. Shown in
# the report only, not saved to figures/.
if (dataset_attr == "binary") {
  roc_df <- bind_rows(lapply(names(oof_preds), function(m) {
    d <- roc_curves_by_fold(outer_results, m, positive_class)
    d$method <- recode_method_labels(m)
    d
  }))
  # Folds with a curve, counted for the first method: every method runs the
  # same outer folds, so the count is the same for all.
  first_method <- names(oof_preds)[1]
  first_label <- recode_method_labels(first_method)
  n_outer_folds <- length(unique(outer_results$iteration[outer_results$learner_id == first_method]))
  fold_rows_first <- roc_df$method == first_label & roc_df$fold != "pooled"
  n_folds_with_curve <- length(unique(roc_df$fold[fold_rows_first]))
  # Panel titles: "<method> (pooled AUC 0.xxx)", looked up by the display
  # name that both roc_df and oof_summary$metrics carry in `method`.
  pooled_auc <- setNames(oof_summary$metrics$auc, oof_summary$metrics$method)
  panel_titles <- setNames(sprintf("%s (pooled AUC %.3f)", names(pooled_auc), pooled_auc),
                           names(pooled_auc))
  print(
    ggplot() +
      geom_path(data = roc_df %>% filter(fold != "pooled"), aes(fpr, tpr, group = fold),
                colour = "grey70", linewidth = 0.5) +
      geom_path(data = roc_df %>% filter(fold == "pooled"), aes(fpr, tpr),
                colour = "dodgerblue4", linewidth = 1.1) +
      geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey40") +
      facet_wrap(~method, labeller = as_labeller(panel_titles)) +
      coord_equal() +
      labs(title = "ROC per outer fold (grey) and pooled (blue)",
           subtitle = sprintf("%d of %d outer folds hold both classes and have a curve",
                              n_folds_with_curve, n_outer_folds),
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
} else if (calibration == "platt") {
  # Platt scaling corrects one probability, that of the positive class, so it
  # needs a two-class target. "platt" is the default (and the config.yaml
  # template's value), so on a multi-class target say that it was skipped
  # and how to silence the note, instead of skipping it without a word.
  report_note("preprocessing.calibration is 'platt', but Platt calibration is skipped because the target is not binary (no calibration.json is written). Set preprocessing.calibration to 'none' to remove this note.")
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
# sample level. The nudges have their own seed (the run seed, from step 03),
# so the points sit in the same places in every run on the same data, also
# when a run is resumed; ggplot2 puts R's random state back afterwards, so the
# figure draws nothing from it. width and height go only inside
# position_jitter(): ggplot2 stops with an error when geom_jitter() gets them
# as well as a position.
p3 <- ggplot(avg_preds, aes(x = truth, y = response, color = correct)) +
  geom_jitter(alpha = 0.4,
              position = position_jitter(width = 0.25, height = 0.25, seed = seed)) +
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
