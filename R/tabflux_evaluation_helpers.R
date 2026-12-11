# Helpers for the outer evaluation loop: how the test folds are
# made, and the loop that scores every learner on every fold.
#
# Vocabulary, shared with the `evaluation` block of config.yaml:
#   outer resampling – the folds whose scores are REPORTED; a fold's test part
#                      is never used for learning.
#   inner resampling – resampling inside a fold's training part, used to tune
#                      hyperparameters (see train_methods()).
#   nested           – TRUE: selection and tuning repeated inside every outer
#                      fold, on its training part only; the honest estimate
#                      (Varma & Simon 2006). FALSE: both run once on all
#                      training data, folds only refit and score those settings
#                      — fast, mildly optimistic.
#   test split       – samples reserved before any of the above
#                      (evaluation.test_split). Not an outer fold: outer folds
#                      come from the training part only, and these samples are
#                      scored once by the final models in the Prediction
#                      section, like an external test set.
#   outer = "lodo"   – leave-one-out over the groups in dataset.group.
#
# Every design runs through the same loop, so the report looks the same.
# Sourced by analysis/tabflux.qmd: the "task" chunk (build_test_split,
# build_outer_resampling, describe_outer_folds) and the "benchmarking" chunk
# (run_outer_evaluation). train_methods() and select_features() are in the
# training and selection helpers.


# Reserve an internal test set from the full task (config evaluation.test_split).
#
# Input:  task       – the full modelling task, roles already set. A "group"
#                      role (dataset.group) keeps whole groups on one side of
#                      the split; without it the target carries a "stratum"
#                      role and the class ratio is kept equal in both parts.
#                      Either/or: mlr3 cannot combine grouping and stratifying.
#         test_split – fraction of samples to reserve, 0 = none. 0.5 or more is
#                      refused: nobody means to reserve as much test data as
#                      training data.
#         seed       – repeatable split; offset so it does not reuse the
#                      tuning draws.
# Output: NULL if test_split is 0, else list(train_ids, test_ids) of task row
#         ids. The task chunk filters task_train / task_test from them;
#         everything that learns sees train_ids only.
build_test_split <- function(task, test_split, seed) {
  test_split <- as.numeric(test_split)
  if (is.na(test_split) || test_split < 0 || test_split >= 0.5) {
    stop("evaluation.test_split must be 0 (no internal test set) or a fraction below 0.5 (got ",
         test_split, ").")
  }
  if (test_split == 0) return(NULL)
  set.seed(as.integer(seed) + 2000L)
  split <- rsmp("holdout", ratio = 1 - test_split)
  split$instantiate(task)
  list(train_ids = split$train_set(1), test_ids = split$test_set(1))
}


# Build and instantiate the outer resampling from the config.
#
# Input:  outer          – "subsampling" | "cv" | "repeated_cv" | "loo" | "lodo"
#         outer_folds, outer_repeats – from the config. subsampling draws
#                          outer_repeats random splits, each testing
#                          1/outer_folds of the samples (10 folds -> 10 %),
#                          so one fold count serves every strategy.
#         min_count      – size of the rarest class (get_training_task_stats);
#                          caps the folds so each can hold both classes.
#         task           – the TRAINING task (task_train: all of it, or what is
#                          left after build_test_split). With a group role set
#                          (dataset.group) every strategy works on WHOLE groups:
#                          subsampling, cv and repeated_cv put whole groups in
#                          a fold, loo = one group per fold.
# Output: an instantiated mlr3 Resampling; $train_set(i) / $test_set(i) give
#         each fold's row ids. Instantiated once, so every learner sees the
#         same folds.
build_outer_resampling <- function(outer, outer_folds, outer_repeats, min_count, task) {
  outer <- tolower(outer)
  has_groups <- length(task$col_roles$group) > 0
  n_groups <- if (has_groups) length(unique(task$groups$group)) else NA_integer_

  # Fold cap: never more folds than the rarest class can populate (plain
  # samples) or than there are groups (grouped task); never fewer than 2.
  cap_folds <- function(k) {
    limit <- if (has_groups) n_groups else as.integer(min_count)
    max(2L, min(as.integer(k), limit))
  }

  resampling <- switch(
    outer,
    subsampling = rsmp("subsampling", repeats = as.integer(outer_repeats),
                       ratio = 1 - 1 / cap_folds(outer_folds)),
    cv = rsmp("cv", folds = cap_folds(outer_folds)),
    repeated_cv = rsmp("repeated_cv", folds = cap_folds(outer_folds), repeats = as.integer(outer_repeats)),
    loo = rsmp("loo"),
    lodo = {
      if (!has_groups) {
        stop("evaluation.outer = 'lodo' needs dataset.group set to the grouping column (study, site, ...).")
      }
      rsmp("loo")   # leave-one-out over the groups = one fold per group
    },
    stop("evaluation.outer must be one of: subsampling, cv, repeated_cv, loo, lodo (got '",
         outer, "').")
  )
  if (outer %in% c("cv", "repeated_cv") && cap_folds(outer_folds) < as.integer(outer_folds)) {
    report_note(sprintf("Outer folds reduced from %d to %d (rarest class / number of groups).",
                    as.integer(outer_folds), cap_folds(outer_folds)))
  }

  resampling$instantiate(task)
  resampling
}

# Build the inner (tuning) resampling when the config names one explicitly;
# "auto" is handled in train_methods() via choose_tuning_resampling(). Folds
# are capped by the rarest class, or by the number of groups when grouped.
# Grouped tasks stay grouped: mlr3 keeps whole groups in the inner splits too.
build_inner_resampling <- function(inner, inner_folds, inner_repeats, min_count, task) {
  inner <- tolower(inner)
  has_groups <- length(task$col_roles$group) > 0
  limit <- if (has_groups) length(unique(task$groups$group)) else as.integer(min_count)
  folds <- max(2L, min(as.integer(inner_folds), limit))
  switch(
    inner,
    cv = rsmp("cv", folds = folds),
    repeated_cv = rsmp("repeated_cv", folds = folds, repeats = as.integer(inner_repeats)),
    loo = rsmp("loo"),
    stop("evaluation.inner must be one of: auto, cv, repeated_cv, loo (got '", inner, "').")
  )
}

# Lower the number of inner (tuning) folds to the number of groups in the
# training part they are drawn on, before they are drawn.
#
# Why: with dataset.group set, every inner fold holds out whole groups. The
# fold count of cv and repeated_cv is set before the training part is known:
# build_inner_resampling() above (evaluation.inner set) caps it at the groups
# of the whole training data, once, in step 09; choose_tuning_resampling()
# (evaluation.inner: auto, R/tabflux_training_helpers.R) takes
# evaluation.inner_folds folds when the data have more than
# max(inner_folds, 10) groups. The training part tuned on can keep fewer
# groups than that: the training part of a nested outer fold lacks the groups
# the fold holds out (8 of 9 groups under lodo), and that of the final models
# lacks the groups evaluation.test_split reserved. With more folds than
# groups, a fold gets no group at all, and mlr3 stops the run on that empty
# fold with an error that does not say why: "DataBackend did not return the
# queried rows correctly ... The resampling was probably instantiated on a
# different task" for cv, "Assertion on 'truth' failed: Must have length >=
# 1" for repeated_cv. With as many folds as groups, each fold holds out one
# group. Feature selection caps its own folds the same way in its simple mode
# (select_features(), R/tabflux_selection_helpers.R); its ensemble mode
# (training parts of 10 samples or fewer) keeps 5 folds inside each 80%
# subsample of the groups, which needs 6 or more groups. loo holds out one
# group per fold, so it never has more folds than groups.
# No scheme works on a training part with a single group: the inner fold that
# holds it out leaves no sample to fit on, and mlr3 stops with "No
# observations". That happens when the data hold a single group (dataset.group
# names a column with one value), or when an outer fold of a nested run
# (evaluation.outer: lodo over two groups) or evaluation.test_split leaves a
# single group for training; the run then stops here, with a message that
# says why and what to change. With preprocessing.selecting: true, feature
# selection runs on that training part first and stops the same way, with
# the same advice (select_features()).
# Draws no random numbers, and changes only the fold count of folds not drawn
# yet: a tuning whose training part has enough groups gets exactly the folds
# it got before.
#
# Input:  resampling - the inner resampling one learner is tuned with
#                      (inner_resampling_for_method(), training helpers),
#                      folds not drawn yet; one whose folds are already
#                      drawn is returned as it is;
#         task       - the training part the folds are drawn on (task_train
#                      in train_methods(), the fold's training part in
#                      run_outer_evaluation());
#         method     - the learner's short name, for the note;
#         dir        - the folder of the tuning: an outer fold's folder puts
#                      the fold into the note, "kknn, outer fold 2, tuning"
#                      (stand_in_label(), training helpers).
# Output: the resampling, with as many folds as the training part has groups
#         when it had more (a note, report_note(), says so); otherwise the
#         resampling unchanged. Stops when a grouped training part keeps a
#         single group. Called by train_methods() for every learner, before
#         it reads a saved tuning or draws the folds of a new one, and by
#         run_outer_evaluation() for a nested fold it skips because its
#         predictions are saved, so that the report gives the note again;
#         both then compare a saved tuning with the result
#         (check_saved_inner_folds(), below).
fit_inner_folds_to_groups <- function(resampling, task, method, dir) {
  # Nothing to fit: no grouping column, folds already drawn, or no folds at
  # all ("insample", TabPFN's single fit on the training rows).
  if (length(task$col_roles$group) == 0) return(resampling)
  if (resampling$is_instantiated) return(resampling)
  if (!resampling$id %in% c("cv", "repeated_cv", "loo")) return(resampling)

  n_groups <- length(unique(task$groups$group))
  label <- stand_in_label(dir, "tuning")
  if (n_groups < 2) {
    # What leaves a single group, and so what to change, depends on where the
    # tuning runs: in an outer fold's folder, the outer folds; in the run
    # folder (the final models), the data themselves (one group in all, with
    # evaluation.test_split 0) or the internal test set. The final models are
    # tuned first (step 13), so data with a single group stop there, before
    # any outer fold (in step 11 already with feature selection on). The
    # advice is the same as in select_features().
    in_outer_fold <- grepl("^outer_fold_[0-9]+$", basename(dir))
    advice <- if (in_outer_fold) {
      paste("The outer fold leaves a single group for training (for example evaluation.outer: lodo over",
            "two groups). Use data with more groups, or set evaluation.nested: false: the outer folds then",
            "refit the final models, which are tuned on all the groups, instead of tuning their own.")
    } else {
      paste("The data hold a single group, or evaluation.test_split leaves a single group for training.",
            "Use data with more groups, or a smaller evaluation.test_split.")
    }
    stop(sprintf("%s, %s: the training part keeps a single group (dataset.group), so no inner fold can hold out a whole group and still leave samples to fit on. %s",
                 method, label, advice), call. = FALSE)
  }

  # loo has no fold count: one fold per group.
  folds <- resampling$param_set$values$folds
  if (is.null(folds) || folds <= n_groups) return(resampling)

  report_note(sprintf("%s, %s: inner folds reduced from %d to %d (number of groups in the training part).",
                      method, label, as.integer(folds), n_groups))
  # A deep copy: a plain $clone() shares the settings (param_set) with the
  # resampling handed in, which step 09 made once for every learner and
  # fold, so the lower count would carry over to them.
  fitted <- resampling$clone(deep = TRUE)
  fitted$param_set$values$folds <- n_groups
  fitted
}

# One row per outer fold: how many samples train and test it, and which
# group(s) the test part holds (under LODO: the held-out group). Printed in
# the task chunk so the design is visible before anything runs.
describe_outer_folds <- function(resampling, group_lookup = NULL) {
  rows <- lapply(seq_len(resampling$iters), function(i) {
    test_ids <- resampling$test_set(i)
    heldout <- if (is.null(group_lookup)) NA_character_ else
      paste(sort(unique(stats::na.omit(group_lookup[as.character(test_ids)]))), collapse = ";")
    data.frame(
      iteration = i,
      n_train = length(resampling$train_set(i)),
      n_test = length(test_ids),
      heldout_group = heldout,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# The outer evaluation loop.
#
# For every outer fold:
#   nested = TRUE : select features on the fold's training part, tune every
#                   learner there (train_methods, own inner resampling), refit
#                   the chosen settings on the whole training part, predict the
#                   fold's test part.
#   nested = FALSE: refit learners_best (tuned once on all training data) on
#                   the fold's training part, keeping only the taxa already
#                   selected, then predict its test part. Written out rather
#                   than left to mlr3's benchmark(), so both modes share one
#                   code path.
# Each fold writes its tuning files and predictions to
# <save_dir>/outer_fold_<i>/, with design.csv, the record of the design
# (evaluation.nested) the predictions were made with. A rerun skips folds
# whose predictions are on disk, so a crashed overnight run resumes where it
# stopped; in a nested fold cut off halfway, the learners that had finished
# are fitted again from their saved models, not tuned again. It stops with a
# message if a fold's saved predictions or tuning were made for other samples
# than the fold uses now (a run folder from an earlier version, or rendered
# before a change that moves samples between the folds), if the saved
# predictions were made by the other design (saved_fold_design(), below),
# and if a nested fold's saved tuning used other inner folds than this run
# would draw (check_saved_inner_folds(), below; train_methods() checks a
# tuning it reuses the same way).
# With preprocessing.learner_fallback, the majority-class stand-in can answer
# for a learner whose fit or prediction failed (see "The majority-class
# stand-in", R/tabflux_training_helpers.R). After each fold's predictions, every
# learner's log is checked: an answer is warned about and recorded in the
# fold's stand_in.csv, before the predictions are saved. A resumed fold reads
# that record back with its predictions (saved_fold_stand_in(), below).
# A nested fold skipped on a rerun also repeats the warning about inner folds
# without a class (report_inner_folds_without_class(),
# R/tabflux_training_helpers.R), from its saved tunings, and the note on
# inner folds lowered to the number of groups in its training part
# (fit_inner_folds_to_groups(), above).
# With preprocessing.smote: smote or adasyn, a note says where the class
# balancing lowers K because a training part keeps too few samples of the
# smaller class: for a nested fold in the note on its tuning, otherwise once
# per learner and fold (outer_fold_k_note_text(), training helpers).
#
# Input:  task            – the FULL task (all candidate taxa), the one the
#                           outer resampling was instantiated on
#         outer_resampling – from build_outer_resampling()
#         methods         – named list of methods (config methods.pick)
#         nested, selecting – config flags
#         learners_best   – tuned learners (nested = FALSE only)
#         selected_feats  – taxa kept by the final selection (nested = FALSE
#                           only; NULL = all taxa)
#         train_args      – fully named list of the arguments train_methods()
#                           needs beyond task/save_dir/assign_env (learners,
#                           preprocessing_pipe, preproc_params, tab, ...)
#         fs_args         – list(seed, num_threads, prior_correction) for
#                           select_features(); seed also seeds every fold
#                           (seed + 1000 x fold) and, from there, every
#                           learner in it (set_learner_seed())
#         save_dir        – run folder; per-fold subfolders are created in it
# Output: list(
#   results   – data.table, one row per learner x fold: learner_id, task_id,
#               resampling_id, iteration, prediction (list column of mlr3
#               Prediction objects), resampling (list column). Same columns as
#               as.data.table(<BenchmarkResult>), so the scoring helpers and
#               the benchmark chunk consume it unchanged.
#   fold_info – data.frame: iteration, n_train, n_test, n_features,
#               classes_untrainable (test classes absent from training, ";"-joined)
#   stand_in  – data.frame, one row per learner x fold: learner_id, iteration,
#               stand_in = did the majority-class stand-in answer for the
#               fold's test part? "none", "all samples", "samples without
#               probabilities", or "not recorded" (a resumed fold whose saved
#               predictions of that learner were made before these records
#               existed). Step 14 adds it to metrics/fold_metrics.csv.
# )
run_outer_evaluation <- function(task, outer_resampling, methods, nested, selecting,
                                 learners_best = NULL, selected_feats = NULL,
                                 train_args, fs_args, save_dir,
                                 prior_correction = FALSE) {
  results <- list()
  fold_info <- list()
  stand_in_rows <- list()

  for (i in seq_len(outer_resampling$iters)) {
    fold_dir <- file.path(save_dir, sprintf("outer_fold_%02d", i))
    dir.create(fold_dir, recursive = TRUE, showWarnings = FALSE)
    cat(sprintf("\n=== Outer fold %d of %d ===\n", i, outer_resampling$iters))

    # The fold's seed, from its index. Selection and tuning draw random
    # numbers (RFE splits, random forests, Hyperband settings), and none of
    # them may depend on what earlier folds drew. fold_seed is the stage seed
    # of this fold's learners: each learner restarts the generator from its
    # own seed derived from it, before its tuning and before its refit
    # (learner_seed(), R/tabflux_training_helpers.R), so a learner's fold
    # result depends neither on the other learners nor on earlier folds.
    # Feature selection seeds itself (select_features()). The set.seed() here
    # is a safety net: a random draw added before those seeds would still
    # repeat on every render. The offset (1000 x the fold number) keeps these
    # seeds apart from the stage seeds of the other steps.
    fold_seed <- as.integer(fs_args$seed) + 1000L * i
    set.seed(fold_seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")

    fold_train <- task$clone(deep = TRUE)$filter(outer_resampling$train_set(i))
    fold_test  <- task$clone(deep = TRUE)$filter(outer_resampling$test_set(i))

    # A class that is in this fold's test part but not in its training part can
    # never be predicted here: every such sample is scored wrong and its
    # near-zero probability blows up the log-loss. It happens when a class lives
    # in one or two groups and those groups are held out together. Say so
    # loudly and record it, so a collapsed fold is explained rather than
    # puzzled over. Some learners cannot be fitted on such a training part at
    # all (glmnet; svm left with a single class; every learner with
    # preprocessing.smote: adasyn) and stop the run there with an error that
    # does not say why: the warning names them and the setting that lets the
    # run go on (outer_fold_class_warning_text(), R/tabflux_training_helpers.R).
    truth_col <- fold_train$target_names
    train_classes <- unique(as.character(fold_train$data(cols = truth_col)[[1]]))
    test_classes  <- unique(as.character(fold_test$data(cols = truth_col)[[1]]))
    untrainable <- setdiff(test_classes, train_classes)
    if (length(untrainable) > 0) {
      report_warning(outer_fold_class_warning_text(
        fold_index = i,
        missing_classes = untrainable,
        classes_left = length(train_classes),
        methods = names(methods),
        preprocessing_pipe = train_args$preprocessing_pipe
      ), call. = FALSE)
    }
    # A class that keeps a single sample in the fold's training part: glmnet
    # cannot be fitted there either and stops the run with an error that does
    # not say why (outer_fold_single_sample_warning_text(), training
    # helpers). Only when no class is missing: that warning already names
    # glmnet.
    if (length(untrainable) == 0) {
      single_sample_text <- outer_fold_single_sample_warning_text(
        fold_index = i,
        train_truth = fold_train$truth(),
        methods = names(methods),
        preprocessing_pipe = train_args$preprocessing_pipe
      )
      if (!is.null(single_sample_text)) report_warning(single_sample_text, call. = FALSE)
    }

    # With evaluation.nested false, each learner is refitted below on the
    # fold's training part with the settings chosen on the whole training
    # data. With preprocessing.smote: smote or adasyn, the chosen K can need
    # more samples of the smaller class than this training part keeps; the
    # class balancing then lowers K for that fit (PipeOpSmoteCapped,
    # R/tabflux_training_helpers.R), and a note says so. Given here, before
    # the check for saved predictions, so that a rerun that skips the fold
    # gives it again. (A nested fold gets the note of its own tuning.)
    if (!nested) {
      for (m in names(methods)) {
        k_note <- outer_fold_k_note_text(i, m, learners_best[[m]], fold_train)
        if (!is.null(k_note)) report_note(k_note)
      }
    }

    # Resume: if every learner's prediction for this fold is on disk, reuse it,
    # but only if it predicts the samples this fold holds out now. The split
    # into folds is seeded (seed + 300, notebook), so a re-render with the
    # same samples and settings gives the same folds. A run folder written by
    # TabFlux 1.6.0 or earlier drew its folds differently, and so did one
    # rendered before a change to the seed, the fold settings or the samples:
    # reusing such a fold would credit one group's scores to another, with no
    # error. Stop instead and point to a new run folder (deleting only the
    # fold folders would not do: the run folder's saved final models were
    # tuned the old way too). The check compares which samples are held out,
    # not their values: other data on the same samples is not caught.
    pred_files <- file.path(fold_dir, paste0("predictions_", names(methods), ".rds"))
    if (all(file.exists(pred_files))) {
      cat("  predictions found on disk, fold skipped\n")
      preds <- lapply(pred_files, readRDS)
      names(preds) <- names(methods)
      held_out_now <- sort(outer_resampling$test_set(i))
      for (m in names(methods)) {
        held_out_saved <- sort(preds[[m]]$row_ids)
        if (!identical(as.integer(held_out_saved), as.integer(held_out_now))) {
          stop(moved_fold_message(i, "predictions", fold_dir), call. = FALSE)
        }
      }
      # Reuse them only if they were made by this run's design: a nested run
      # selects and tunes inside the fold, a run with evaluation.nested false
      # refits the final models there. Their predictions differ, and the
      # fold's number alone does not tell them apart, so a rerun with the
      # other setting would report the other design's estimate as its own.
      # The fold's design.csv says which design saved them (written with
      # them, below); a fold saved before that record existed is judged by
      # its saved tunings, which only a nested run writes, and stops the run
      # with either setting when only some learners have one
      # (saved_fold_design(), below).
      saved_design <- saved_fold_design(fold_dir, names(methods))
      if (!identical(saved_design$nested, isTRUE(nested))) {
        stop(other_design_message(i, fold_dir, saved_design, isTRUE(nested)), call. = FALSE)
      }
      n_features_used <- NA_integer_
      # Did the stand-in answer for these saved predictions? Their record was
      # written with them (below), one row per learner; predictions saved
      # before these records existed have none, and say so. The answers that
      # are recorded are warned about again, as for a fold predicted now, so
      # the report of a resumed run says the same as that of a full run
      # (report_saved_fold_stand_in(), below).
      stand_in_flags <- saved_fold_stand_in(fold_dir, names(methods))
      not_recorded <- names(stand_in_flags)[stand_in_flags == "not recorded"]
      if (length(not_recorded) > 0) {
        # The warning reaches the report, so it names the fold's folder from
        # the run folder ("outer_fold_03/"), not by its full path.
        fold_folder_name <- paste0(basename(fold_dir), "/")
        report_warning(sprintf("Outer fold %d: the saved predictions of %s in %s have no record of the majority-class stand-in (stand_in.csv), so whether it answered for them is not known: column stand_in of metrics/fold_metrics.csv says \"not recorded\". Delete the fold's predictions_*.rds files to predict the fold again.",
                               i, paste(not_recorded, collapse = ", "), fold_folder_name), call. = FALSE)
      }
      report_saved_fold_stand_in(fold_dir, names(methods))
      # The check for inner folds whose training part lacks a class
      # (report_inner_folds_without_class(), R/tabflux_training_helpers.R),
      # repeated for the same reason. train_methods() runs it before each
      # tuning, and again for a tuning it reads back from disk, but it is not
      # called for a fold skipped here. So the check runs here, on the task,
      # the inner folds and the learner kept in each learner's saved tuning
      # (<method>_tuned_instance.rds in the fold's folder). Only a nested run
      # tunes inside the folds. A tuning file that is missing or cannot be
      # read gets a note instead of the check: the saved predictions above do
      # not need it. A nested run always saves it, so a missing file means it
      # was deleted (predictions made by a run with evaluation.nested false
      # stop the run above).
      # The note on inner folds lowered to the groups of the fold's training
      # part (fit_inner_folds_to_groups(), above) is given again too, before
      # that check, as train_methods() gives it: from the inner resampling
      # this run gives each learner on that training part
      # (inner_resampling_for_method(), training helpers), with the counts
      # of the training part (get_training_task_stats()) that
      # evaluation.inner: auto chooses by. That resampling is also compared
      # with the one the saved tuning used: one made with other inner folds
      # (evaluation.inner changed since) stops the run, as in
      # train_methods() (check_saved_inner_folds(), below).
      if (nested) {
        fold_stats <- get_training_task_stats(fold_train)
        for (m in names(methods)) {
          saved_tuning_file <- file.path(fold_dir, paste0(m, "_tuned_instance.rds"))
          if (!file.exists(saved_tuning_file)) {
            report_note(sprintf("%s, %s: the check for inner folds without a class could not run (no saved tuning, %s).",
                                m, stand_in_label(fold_dir, "tuning"), basename(saved_tuning_file)))
            next
          }
          saved_tuning <- tryCatch(readRDS(saved_tuning_file), error = function(e) e)
          if (inherits(saved_tuning, "error")) {
            report_note(sprintf("%s, %s: the check for inner folds without a class could not run (%s).",
                                m, stand_in_label(fold_dir, "tuning"), short_failure_message(saved_tuning)))
            next
          }
          # TabPFN's single fit on the training rows ("insample") has no
          # inner folds: no note, and nothing in the config to compare it
          # with (it does not depend on evaluation.inner). identical() and
          # not "!=": a saved tuning without a resampling (NULL) must not
          # stop the run with an R error here.
          if (!identical(saved_tuning$objective$resampling$id, "insample")) {
            fold_resampling <- fit_inner_folds_to_groups(
              resampling = inner_resampling_for_method(
                method = m, inner_resampling = train_args$inner_resampling, tab = train_args$tab,
                min_count = fold_stats$min_count, inner_folds = train_args$inner_folds,
                inner_repeats = train_args$inner_repeats, num_obs = fold_stats$num_obs
              ),
              task = fold_train, method = m, dir = fold_dir
            )
            # The saved predictions of this fold come from that tuning: stop
            # if it used other inner folds than this run would draw, as
            # train_methods() does before it reuses a saved tuning
            # (check_saved_inner_folds(), below).
            check_saved_inner_folds(saved_tuning, fold_resampling, fold_train, m, saved_tuning_file)
          }
          report_inner_folds_without_class(
            method = m,
            task = saved_tuning$objective$task,
            resampling = saved_tuning$objective$resampling,
            dir = fold_dir,
            learner = saved_tuning$objective$learner,
            search_space = saved_tuning$search_space
          )
        }
      }
    } else if (nested) {
      # A fold cut off after some of its tuning was saved has no predictions
      # for the check above, but train_methods() would reuse that tuning:
      # check that it was made on the samples this fold trains on now.
      check_saved_fold_tuning(fold_dir, outer_resampling$train_set(i), i)

      # Feature selection on the fold's training part only.
      if (selecting) {
        fs_result <- select_features(
          task_train = fold_train, task_test = fold_test,
          seed = fs_args$seed, num_threads = fs_args$num_threads,
          out_dir = fold_dir,
          prior_correction = isTRUE(fs_args$prior_correction)
        )
        fold_train <- fs_result$task_train
        fold_test <- fs_result$task_test
      }
      n_features_used <- length(fold_train$feature_names)

      # Tuning on the fold's training part; the tuned learners are refit on
      # it by train_methods() itself. A private environment keeps the fold's
      # <method>_tuned_learner objects away from the final model's globals.
      stats <- get_training_task_stats(fold_train)
      # call_by_name(), not do.call(): see the helper at the end of this file.
      fold_learners <- call_by_name(train_methods, c(
        list(task_train = fold_train, save_dir = fold_dir, assign_env = new.env(),
             min_count = stats$min_count, num_feat = stats$num_feat, num_obs = stats$num_obs,
             seed = fold_seed),
        train_args
      ))

      # A fold cut off after some of its learners had finished: train_methods()
      # skips a learner whose tuning and fitted model are both saved in
      # fold_dir, and returns only the learners it fitted in this call. Load
      # each skipped learner's saved model and fit it again on the fold's
      # training part, with the refit seed train_methods() used: that gives the
      # saved model again. Fitting again, rather than predicting with the saved
      # model, is needed for TabPFN, whose saved model cannot predict in a new R
      # session; for the others it costs one fit. The saved model keeps the
      # majority-class stand-in of the run that saved it, or none:
      # set_stand_in() gives it that of this run (preprocessing.learner_fallback).
      for (m in setdiff(names(methods), names(fold_learners))) {
        learner_file <- file.path(fold_dir, paste0(m, "_tuned_learner.rds"))
        learner <- tryCatch(readRDS(learner_file), error = function(e) {
          stop(sprintf("Outer fold %d: the saved model %s cannot be read (%s). Delete it and run again: the fold then refits %s from its saved tuning.",
                       i, learner_file, conditionMessage(e), m), call. = FALSE)
        })
        learner$unmarshal()   # MLP models are saved packed; for the others this does nothing
        set_stand_in(learner, train_args$learner_fallback)
        set_learner_seed(fold_seed, m, "refit")
        learner$train(fold_train)
        fold_learners[[m]] <- learner
      }
      # Predict the fold's test part with each learner, then check its log
      # for answers of the stand-in: warned about and recorded in the fold's
      # stand_in.csv (report_stand_in_answer(), training helpers).
      preds <- list()
      stand_in_flags <- character()
      for (m in names(methods)) {
        rows_before <- log_rows(fold_learners[[m]])
        preds[[m]] <- fold_learners[[m]]$predict(fold_test)
        stand_in_flags[[m]] <- fold_stand_in_flag(fold_learners[[m]], rows_before, m, fold_dir, fold_test$nrow)
      }
    } else {
      # Fixed settings: reduce both parts to the selected taxa, refit, predict.
      if (!is.null(selected_feats)) {
        fold_train$select(selected_feats)
        fold_test$select(selected_feats)
      }
      n_features_used <- length(fold_train$feature_names)
      # Each learner is a copy of the final model, with the stand-in that
      # step 14 gave it (set_stand_in()). Its log is checked right after its
      # prediction, as in the nested branch above: the copy is not kept.
      preds <- list()
      stand_in_flags <- character()
      for (m in names(methods)) {
        learner <- learners_best[[m]]$clone(deep = TRUE)
        set_learner_seed(fold_seed, m, "refit")   # the learner's own seed in this fold, see above
        learner$train(fold_train)
        rows_before <- log_rows(learner)
        preds[[m]] <- learner$predict(fold_test)
        stand_in_flags[[m]] <- fold_stand_in_flag(learner, rows_before, m, fold_dir, fold_test$nrow)
      }
    }

    # The decision rule the scores are computed with: each prediction's category is
    # the largest probability divided by the class's frequency in THIS fold's
    # training part (apply_prior_correction(), training helpers). Idempotent, so a
    # prediction resumed from disk gets the same rule as a fresh one.
    if (isTRUE(prior_correction)) {
      train_truth <- task$truth(outer_resampling$train_set(i))
      preds <- lapply(preds, apply_prior_correction, train_truth = train_truth)
    }

    # Save each learner's predictions of this fold, also those just read back
    # (every run saves them again). Each file is written under a temporary
    # name and renamed once complete (write_complete_file(),
    # R/tabflux_config_helpers.R): a run stopped during one of these saves
    # leaves the earlier file or none, never one cut short. A cut-short file
    # would pass the check for saved predictions above, and the rerun would
    # stop on it with "error reading from connection".
    for (m in names(methods)) {
      write_complete_file(saveRDS, preds[[m]], file.path(fold_dir, paste0("predictions_", m, ".rds")))
      results[[length(results) + 1]] <- data.table::data.table(
        learner_id = m,
        task_id = task$id,
        resampling_id = outer_resampling$id,
        iteration = i,
        prediction = list(preds[[m]]),
        resampling = list(outer_resampling)
      )
    }
    # Record the design these predictions were made with, for the check of
    # a later rerun above: design.csv, one row "evaluation.nested" with
    # "true" or "false". Written after the predictions, also for a fold
    # read back (the check above has just confirmed its design), so a fold
    # folder saved before these records existed gets one too.
    write_complete_file(utils::write.csv,
                        data.frame(setting = "evaluation.nested", value = tolower(isTRUE(nested))),
                        file.path(fold_dir, "design.csv"), row.names = FALSE)
    fold_info[[i]] <- data.frame(
      iteration = i, n_train = fold_train$nrow, n_test = fold_test$nrow,
      n_features = n_features_used,
      classes_untrainable = paste(untrainable, collapse = ";"),   # "" when every test class was seen in training
      stringsAsFactors = FALSE
    )
    stand_in_rows[[i]] <- data.frame(
      learner_id = names(methods), iteration = i,
      stand_in = unname(stand_in_flags[names(methods)]),
      stringsAsFactors = FALSE
    )
  }

  list(
    results = data.table::rbindlist(results),
    fold_info = do.call(rbind, fold_info),
    stand_in = do.call(rbind, stand_in_rows)
  )
}

# The flag for metrics/fold_metrics.csv, from what the stand-in answered for:
# NULL (no answer) gives "none"; samples "all" gives "all samples"; "missing"
# (the samples the learner returned without probabilities, some or all) gives
# "samples without probabilities".
stand_in_flag <- function(answer) {
  if (is.null(answer)) return("none")
  if (answer$samples == "all") "all samples" else "samples without probabilities"
}

# One learner's prediction of an outer fold's test part: did the
# majority-class stand-in answer? Warns and records it in the fold's
# stand_in.csv, or records "none" (report_stand_in_answer(),
# R/tabflux_training_helpers.R). Called by run_outer_evaluation() right after
# the prediction, before the prediction is saved: saved predictions then
# always come with their record, one row per learner.
# Input:  learner     - the fold's fitted learner, after $predict();
#         rows_before - log_rows(learner), taken just before $predict();
#         method      - its short name;
#         fold_dir    - the fold's folder (the warning names the fold from
#                       it); n_samples - samples predicted.
# Output: the flag (stand_in_flag()).
fold_stand_in_flag <- function(learner, rows_before, method, fold_dir, n_samples) {
  answer <- report_stand_in_answer(learner, rows_before, method, "test part", n_samples, fold_dir,
                                   record_none = TRUE)
  stand_in_flag(answer)
}

# The stand-in flags of a resumed fold, read from its stand_in.csv
# (record_stand_in(), training helpers), which was written with the saved
# predictions, one row per learner with `where` "test part": "none" when the
# stand-in did not answer, else what it answered for, which starts with "all"
# ("all 12 samples") or not ("the samples returned without probabilities
# ...").
# Input:  fold_dir - the fold's folder; method_names - the learners.
# Output: a named character vector, one flag per learner: "none", "all
#         samples", "samples without probabilities", or "not recorded" when
#         the learner has no row (its predictions were saved before these
#         records existed; also when the folder has no stand_in.csv at all).
saved_fold_stand_in <- function(fold_dir, method_names) {
  flags <- stats::setNames(rep("not recorded", length(method_names)), method_names)
  file <- file.path(fold_dir, "stand_in.csv")
  if (!file.exists(file)) return(flags)
  rows <- utils::read.csv(file, colClasses = "character")
  for (m in method_names) {
    answered <- rows$answered[rows$method == m & rows$where == "test part"]
    if (length(answered) == 0) next   # no row: "not recorded"
    flags[[m]] <- if (answered[[1]] == "none") {
      "none"
    } else if (startsWith(answered[[1]], "all")) {
      "all samples"
    } else {
      "samples without probabilities"
    }
  }
  flags
}

# A resumed fold: warn again about the answers of the stand-in recorded in its
# stand_in.csv (its test part, and in a nested fold its tuning), as they were
# warned about when the fold was predicted. Called by run_outer_evaluation()
# for a fold whose predictions are read back from disk; the rows stay as they
# are.
# Input:  fold_dir - the fold's folder; method_names - the learners of this
#         run (rows of other learners are not reported).
# Output: nothing; one warning per recorded answer.
report_saved_fold_stand_in <- function(fold_dir, method_names) {
  file <- file.path(fold_dir, "stand_in.csv")
  if (!file.exists(file)) return(invisible(NULL))
  rows <- utils::read.csv(file, colClasses = "character")
  rows <- rows[rows$method %in% method_names & rows$answered != "none", , drop = FALSE]
  for (r in seq_len(nrow(rows))) {
    report_warning(sprintf("%s, %s: the majority-class stand-in answered for %s, because %s (read back with the fold's saved results). %s",
                           rows$method[r], stand_in_label(fold_dir, rows$where[r]),
                           rows$answered[r], rows$cause[r], stand_in_warning_end), call. = FALSE)
  }
  invisible(NULL)
}


# Call a function with a list of named arguments, like do.call(), but without
# copying the argument VALUES into the recorded call.
#
# Why: do.call(f, list(task = big_task)) records the call
# `f(task = <the whole task object>)`, and R keeps that call (sys.call(),
# tracebacks). train_methods() then starts its parallel workers and the future
# package serialises and hashes the calling context, that copy included. On a
# fold of a few thousand samples that copy passes R's 2 GB limit for a single
# vector and the run dies with "long vectors not supported yet", while the
# same call written by hand is fine. Calling by NAME from an environment
# records only the names.
#
# Input:  fun  - the function to call
#         args - a fully named list of its arguments
# Output: whatever fun returns.
call_by_name <- function(fun, args) {
  if (is.null(names(args)) || any(!nzchar(names(args)))) {
    stop("call_by_name(): every argument must be named.")
  }
  arg_env <- list2env(args, parent = parent.frame())
  the_call <- as.call(c(list(fun), lapply(names(args), as.name)))
  names(the_call) <- c("", names(args))
  eval(the_call, envir = arg_env)
}

# The message for a fold folder whose saved files were made for other samples
# than the fold uses now (the resume check in run_outer_evaluation() and
# check_saved_fold_tuning() below).
# Input:  fold_index - the fold's number;
#         saved_what - what was found: "predictions" or "tuning files";
#         fold_dir   - the fold's folder.
# Output: one string, the text the render stops with.
moved_fold_message <- function(fold_index, saved_what, fold_dir) {
  sprintf(paste(
    "Outer fold %d: the %s saved in %s were made for other samples than this fold uses now.",
    "This happens when the run folder was written by TabFlux 1.6.0 or earlier, or",
    "before a change that moves samples between the folds (execution.seed, evaluation.outer,",
    "evaluation.outer_folds, evaluation.test_split, dataset.group, or samples added or removed).",
    "Use a new run folder: change dataset.version and run again."
  ), fold_index, saved_what, fold_dir)
}

# Stop when a fold folder holds tuning made on other samples.
#
# Why: a render stopped in the middle of a nested fold can leave a learner's
# tuning run (<method>_tuned_instance.rds) without predictions. The check of
# saved predictions in run_outer_evaluation() then has nothing to compare, and
# train_methods() would reuse the setting tuned on the samples the fold trained
# on when the file was written. If the folds have moved since, that tuning may
# have seen the samples this fold now holds out.
# Input:  fold_dir   - the fold's folder (outer_fold_NN);
#         train_rows - the task row ids this fold trains on now;
#         fold_index - the fold's number, for the message.
# Output: nothing; stops with moved_fold_message() on a mismatch. A tuning file
#         that does not say which samples it used is left alone.
check_saved_fold_tuning <- function(fold_dir, train_rows, fold_index) {
  trains_on_now <- sort(as.integer(train_rows))
  instance_files <- list.files(fold_dir, pattern = "_tuned_instance\\.rds$", full.names = TRUE)
  for (instance_file in instance_files) {
    saved_instance <- readRDS(instance_file)
    # the tuning run keeps the task it tuned on, and with it the sample row ids
    tuned_on <- sort(as.integer(saved_instance$objective$task$row_ids))
    if (length(tuned_on) > 0 && !identical(tuned_on, trains_on_now)) {
      stop(moved_fold_message(fold_index, "tuning files", fold_dir), call. = FALSE)
    }
  }
  invisible(NULL)
}

# How the message below describes an inner resampling: its scheme (the
# evaluation.inner value it comes from), whether its folds hold out whole
# groups (dataset.group), and its fold count and repeats. Two resamplings
# with the same text draw their folds the same way. Examples: "cv over
# groups, 8 folds", "repeated_cv, 5 folds x 3 repeats", "loo over groups,
# one group per fold", "loo, one sample per fold", and "a single fit on the
# training rows" for TabPFN's one fixed setting ("insample").
# Input:  resampling - an mlr3 Resampling, folds drawn or not;
#         grouped    - TRUE when the task it splits has a group role.
# Output: one string.
inner_resampling_text <- function(resampling, grouped) {
  values <- resampling$param_set$values
  over_groups <- if (grouped) " over groups" else ""
  switch(
    resampling$id,
    cv = sprintf("cv%s, %d folds", over_groups, as.integer(values$folds)),
    repeated_cv = sprintf("repeated_cv%s, %d folds x %d repeats", over_groups,
                          as.integer(values$folds), as.integer(values$repeats)),
    loo = if (grouped) "loo over groups, one group per fold" else "loo, one sample per fold",
    insample = "a single fit on the training rows",
    resampling$id   # any other scheme: its name
  )
}

# Stop when a saved tuning scored its settings on other inner folds than
# this run would draw.
#
# Why: a rerun into an existing run folder reuses each learner's saved tuning
# (<method>_tuned_instance.rds): train_methods() refits its chosen setting,
# or keeps the saved model, and a nested outer fold whose predictions are
# saved is skipped as a whole. A tuning saved before a change of
# evaluation.inner, evaluation.inner_folds or evaluation.inner_repeats was
# reused without a word, so the final models and the outer folds' estimate
# came from another inner resampling than the config names. The saved tuning
# keeps the resampling it used and the task it tuned on (with the group role
# of dataset.group), so the two can be compared before anything is reused.
# The comparison is on how the folds are drawn (inner_resampling_text(),
# above), not on which samples each fold holds: other folds from another
# execution.seed or other samples are the business of the check on the outer
# folds (moved_fold_message(), above), which stops such a rerun in step 14.
# Input:  saved_instance - the tuning read back from <method>_tuned_instance.rds;
#         resampling     - the inner resampling this run gives the learner on
#                          this training part (inner_resampling_for_method(),
#                          training helpers, then fit_inner_folds_to_groups(),
#                          above), or "insample" for TabPFN's single fit;
#         task           - the training part this run tunes on;
#         method         - the learner's short name;
#         instance_file  - the path of the saved tuning, for the message.
# Output: nothing; stops with a message that names the learner, the file,
#         both resamplings and what to do. A saved tuning that does not keep
#         its resampling is left alone. Called by train_methods() before it
#         reuses a saved tuning, and by run_outer_evaluation() for each saved
#         tuning of a nested fold it skips.
check_saved_inner_folds <- function(saved_instance, resampling, task, method, instance_file) {
  saved_resampling <- saved_instance$objective$resampling
  if (is.null(saved_resampling)) return(invisible(NULL))
  saved_grouped <- length(saved_instance$objective$task$col_roles$group) > 0
  saved_text <- inner_resampling_text(saved_resampling, saved_grouped)
  text_now <- inner_resampling_text(resampling, length(task$col_roles$group) > 0)
  if (identical(saved_text, text_now)) return(invisible(NULL))

  stop(sprintf(paste(
    "%s, %s: the saved tuning (%s) scored its settings on other inner folds (%s) than this run",
    "would use (%s). This happens when evaluation.inner, evaluation.inner_folds,",
    "evaluation.inner_repeats or dataset.group changed since it was saved, or the samples did",
    "(evaluation.inner: auto chooses by the number of samples and groups), or when the run folder",
    "was written by an earlier TabFlux version. Use a new run folder: change dataset.version and run",
    "again. To tune again in this run folder instead, delete the <method>_tuned_instance.rds and",
    "<method>_tuned_learner.rds files of every method and the outer_fold_*/ folders."
  ), method, stand_in_label(dirname(instance_file), "tuning"), run_folder_file_label(instance_file),
  saved_text, text_now), call. = FALSE)
}

# The evaluation design an outer fold's saved predictions were made with:
# by a nested run (selection and tuning inside the fold) or by a run with
# evaluation.nested false (the final models refit on the fold's training
# part).
# Why: a rerun reuses a fold's saved predictions by the fold's number alone.
# A rerun with the other setting into the same run folder took the other
# design's predictions without a word (run_outer_evaluation() now checks).
# Where it is read from:
#   - the fold's design.csv, which run_outer_evaluation() writes with the
#     predictions (setting "evaluation.nested", value "true" or "false");
#   - without a readable record (a fold folder saved before these records
#     existed), from what the fold folder holds: a nested run saves a tuning
#     of every learner (<method>_tuned_instance.rds) next to its
#     predictions, a run with evaluation.nested false saves none. Tunings
#     of only some learners tell nothing: a nested run cut off inside the
#     fold leaves those of the learners it finished, and a rerun with
#     evaluation.nested false then refit the fold next to them (it keeps
#     the tunings). Such a fold stops a rerun with either setting (NA).
#     Two cases stay out of reach: a nested fold whose tuning files were
#     all deleted is taken for one made with evaluation.nested false, and
#     a fold refit with evaluation.nested false next to tunings of every
#     learner, left by a nested run cut off just before its predictions,
#     for a nested one. The message says what the judgement is based on.
# Input:  fold_dir     - the fold's folder (outer_fold_NN);
#         method_names - the learners of this run.
# Output: list(nested = TRUE, FALSE or NA (cannot be told), evidence =
#         what that is based on, in words for other_design_message(),
#         below).
saved_fold_design <- function(fold_dir, method_names) {
  record_file <- file.path(fold_dir, "design.csv")
  if (file.exists(record_file)) {
    record <- tryCatch(utils::read.csv(record_file, colClasses = "character"),
                       error = function(e) NULL)
    value <- record$value[record$setting == "evaluation.nested"]
    if (length(value) == 1 && value %in% c("true", "false")) {
      return(list(nested = identical(value, "true"), evidence = "its design.csv says so"))
    }
  }
  tuning_files <- file.path(fold_dir, paste0(method_names, "_tuned_instance.rds"))
  has_tuning <- file.exists(tuning_files)
  if (all(has_tuning)) {
    list(nested = TRUE,
         evidence = "the fold's folder holds a saved tuning of every learner, which only a nested run writes")
  } else if (!any(has_tuning)) {
    list(nested = FALSE, evidence = "the fold's folder holds no saved tuning")
  } else {
    list(nested = NA,
         evidence = sprintf("the fold's folder holds the saved tuning of %s but not of %s",
                            paste(method_names[has_tuning], collapse = ", "),
                            paste(method_names[!has_tuning], collapse = ", ")))
  }
}

# The message for an outer fold whose saved predictions were made by the
# other evaluation design than this run's, or by a design that cannot be
# told (saved_fold_design() gives NA), the check in run_outer_evaluation().
# Input:  fold_index   - the fold's number;
#         fold_dir     - the fold's folder, named from the run folder
#                        ("outer_fold_03/") as the report names files;
#         saved_design - saved_fold_design() of the fold;
#         nested       - this run's evaluation.nested (TRUE or FALSE).
# Output: one string, the text the run stops with.
other_design_message <- function(fold_index, fold_dir, saved_design, nested) {
  if (is.na(saved_design$nested)) {
    return(sprintf(paste(
      "Outer fold %d: which evaluation.nested setting made the predictions saved in %s cannot be",
      "told (%s). Use a new run folder: change dataset.version and run again. To compute the folds",
      "again in this run folder instead, delete its outer_fold_*/ folders (the final models can stay)."
    ), fold_index, paste0(basename(fold_dir), "/"), saved_design$evidence))
  }
  sprintf(paste(
    "Outer fold %d: the predictions saved in %s were made by a run with evaluation.nested: %s (%s),",
    "and this run has evaluation.nested: %s. Reusing them would report the estimate of the other",
    "design. Use a new run folder: change dataset.version and run again. To compute the folds again",
    "in this run folder instead, delete its outer_fold_*/ folders (the final models can stay)."
  ), fold_index, paste0(basename(fold_dir), "/"), tolower(saved_design$nested), saved_design$evidence,
  tolower(nested))
}
