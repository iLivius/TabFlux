# =============================================================================
# Evaluation helpers (R/tabflux_evaluation_helpers.R)
# =============================================================================
# Why: a score means something only on samples the model never learned from,
#   and learners compare fairly only on the same splits. These functions set
#   the evaluation design (internal test set, outer folds, inner tuning folds)
#   and run the outer loop that scores every learner on every outer fold.
#   With dataset.group set, every split keeps whole groups (studies, sites)
#   on one side, so the scores measure how well a model carries over to
#   groups it has not seen. Nested and non-nested runs share one hand-written
#   loop instead of mlr3's benchmark(), so their results have the same shape.
#   Each fold saves its results in the run folder: a rerun reuses them, and
#   stops when they were made with other folds, the other design, other
#   inner folds, other data or another class order.
# Used by: step 09 (build_test_split(), build_outer_resampling(),
#   build_inner_resampling(), describe_outer_folds(),
#   untested_outer_samples() and the design checks), step 10
#   (certain_inner_fold_stop_text()), step 14 (run_outer_evaluation(),
#   untested_outer_samples()) and train_methods() in
#   R/tabflux_training_helpers.R (fit_inner_folds_to_groups(),
#   check_saved_inner_folds(), check_saved_tuning_data()); sourced in step 02.
#   The advice in step 09's and step 10's class checks comes from the
#   helpers in R/tabflux_training_helpers.R (class_change_advice(),
#   stand_in_advice(), advice_sentence()), also sourced in step 02, so it
#   matches the advice of steps 13 and 14.
# Main functions:
#   build_test_split()          - reserve the internal test set, or none
#   build_outer_resampling()    - draw the outer folds once, on task_train
#   build_inner_resampling()    - the tuning folds evaluation.inner names
#   fit_inner_folds_to_groups() - never more inner folds than groups
#   describe_outer_folds()      - the fold table step 09 prints
#   untested_outer_samples()    - samples no outer fold tests (subsampling)
#   describe_test_split(), check_outer_fold_groups(),
#   outer_fold_class_warnings(), tuning_worker_stop_text() - step 09's
#                                 checks of the design, before any training
#   certain_inner_fold_stop_text() - step 10's check for a tuning certain to
#                                 stop on an inner fold without a class
#   run_outer_evaluation()      - per fold: select and tune, or refit; predict
#   check_saved_inner_folds()   - stop reuse of a tuning whose inner folds
#                                 were drawn another way
#   check_saved_tuning_data(), check_saved_fold_data() - stop reuse of a
#                                 tuning or fold predictions made on other
#                                 data or with another class order
# Terms (as in the evaluation block of config.yaml):
#   outer folds - splits of the training data whose test parts give the
#                 REPORTED scores; a test part never trains its fold's models.
#   inner folds - splits of a training part, used only to tune (rank a
#                 learner's settings, e.g. kknn's number of neighbours); their
#                 scores pick a setting and are never the performance estimate.
#   nested      - TRUE: feature selection and tuning are repeated inside every
#                 outer fold, on its training part only: the honest estimate
#                 (Varma & Simon 2006). FALSE: both run once on all training
#                 data and the folds only refit and score: fast, mildly
#                 optimistic.
#   test split  - samples reserved before all of the above
#                 (evaluation.test_split); not an outer fold, scored once by
#                 the final models in step 15 (Prediction).
#   lodo        - leave-one-dataset-out: one outer fold per group (needs
#                 dataset.group).
# =============================================================================


# Reserve the internal test set (evaluation.test_split) before anything
# learns. Called by step 09 on the full task.
# Input:  task       - the full task, roles set by step 09. With a "group" role
#                      (dataset.group) whole groups go to one side; without
#                      it the target's "stratum" role keeps the class ratio
#                      equal in both parts (mlr3 cannot do both).
#         test_split - the fraction to reserve; 0 = none. Without
#                      dataset.group it is a fraction of the samples (drawn
#                      within each class); with it, a fraction of the GROUPS
#                      (whole groups), so the share of samples reserved
#                      depends on which groups are drawn. 0.5 or more is
#                      refused (as much test data as training data, or more).
#         seed       - the run seed (execution.seed); set.seed(seed + 2000)
#                      before the draw, so the same seed gives the same split.
# Output: NULL for 0, else list(train_ids, test_ids) of task row ids. Step 09
#         builds task_train and task_test from them; only train_ids reach
#         selection, tuning, the outer folds and the final models.
# Stops when the draw reserves no sample at all, or every sample of a class
#   (see the two checks below).
build_test_split <- function(task, test_split, seed) {
  test_split <- as.numeric(test_split)
  if (is.na(test_split) || test_split < 0 || test_split >= 0.5) {
    stop("evaluation.test_split must be 0 (no internal test set) or a fraction below 0.5 (got ",
         test_split, ").")
  }
  if (test_split == 0) return(NULL)
  set.seed(as.integer(seed) + 2000L)
  # One random split (mlr3's "holdout"); ratio = the share kept for training.
  split <- rsmp("holdout", ratio = 1 - test_split)
  split$instantiate(task)
  train_ids <- split$train_set(1)
  test_ids  <- split$test_set(1)
  has_groups <- length(task$col_roles$group) > 0

  # Check 1: the draw reserved nothing. mlr3 rounds the share it keeps for
  # training: with dataset.group it keeps round(number of groups x (1 -
  # test_split)) whole groups, which is every group when there are few groups
  # and test_split is small (3 groups at 0.1). Without groups the same
  # rounding happens within each class. An empty test part would only stop
  # the run in step 15, after selection, tuning and every outer fold, with an
  # error that does not say why. Neither check draws random numbers, so they
  # do not change a split that passes.
  if (length(test_ids) == 0) {
    if (has_groups) {
      n_groups <- length(unique(task$groups$group))
      if (n_groups < 3) {
        # Reserving a whole group would leave fewer than two groups to train
        # on, which the grouped outer folds need: no test_split can work.
        advice <- sprintf("With %d group%s in the data, reserving a whole group leaves fewer than two groups for training, which the grouped outer folds need. Set evaluation.test_split: 0.",
                          n_groups, if (n_groups == 1) "" else "s")
      } else {
        # Above 0.5 / number of groups the rounding keeps at least one group
        # out of training. The advice gives the first two-decimal value
        # strictly above that limit (cut down to two decimals, plus 0.01):
        # exactly at the limit the rounding can still keep every group (10
        # groups at 0.05), so the value shown always works.
        smallest_useful <- floor(100 * 0.5 / n_groups) / 100 + 0.01
        advice <- sprintf("Whole groups are reserved (dataset.group), and %s of %d groups rounds to none. Use an evaluation.test_split of at least %s, or 0.",
                          test_split, n_groups, smallest_useful)
      }
    } else {
      advice <- sprintf("The test part is drawn within each class, and %s of each class rounds to no sample. Use a larger evaluation.test_split, or 0.",
                        test_split)
    }
    stop(sprintf("evaluation.test_split = %s reserves no sample. %s", test_split, advice), call. = FALSE)
  }

  # Check 2: a class whose every sample was reserved. With dataset.group a
  # class found only in the reserved groups vanishes from training: the
  # models could never learn it, every reserved sample of it would be scored
  # wrong, and some learners (glmnet) stop on it later with errors that do
  # not say why. Compared with the classes present in the data, not with the
  # task's list of class names. Without groups the split is drawn within
  # each class and keeps every class in training.
  all_classes <- unique(as.character(task$truth()))
  train_classes <- unique(as.character(task$truth(train_ids)))
  lost_classes <- sort(setdiff(all_classes, train_classes))
  if (length(lost_classes) > 0) {
    where_text <- ""
    if (has_groups) {
      # Name the reserved groups that carry the lost class(es).
      group_table <- task$groups
      test_rows_of_lost <- test_ids[as.character(task$truth(test_ids)) %in% lost_classes]
      lost_groups <- sort(unique(as.character(group_table$group[group_table$row_id %in% test_rows_of_lost])))
      where_text <- sprintf(" (found only in the reserved group%s %s)",
                            if (length(lost_groups) == 1) "" else "s", paste(lost_groups, collapse = ", "))
    }
    stop(sprintf("evaluation.test_split = %s reserved every sample of class %s%s, so no model could learn it. Use another execution.seed (another draw), a smaller evaluation.test_split, or 0.",
                 test_split, paste(lost_classes, collapse = ", "), where_text), call. = FALSE)
  }

  list(train_ids = train_ids, test_ids = test_ids)
}

# The report line on the internal test set and, with dataset.group, a
# warning when the draw reserved half of the samples or more.
# Why: with dataset.group set, evaluation.test_split counts groups, not
#   samples; groups of unequal size can make the share of samples reserved
#   far larger than asked (a few large groups drawn), leaving fewer samples
#   to train on than are tested. The check of the config value (below 0.5)
#   cannot see that.
# Input:  task       - the full task (step 09), before the split;
#         test_ids   - the reserved row ids (build_test_split());
#         test_split - evaluation.test_split.
# Output: list(line = the text step 09 prints, warning = the warning text or
#         NULL). Step 09 prints the line and passes a warning to
#         report_warning(). Reads only; draws no random numbers.
describe_test_split <- function(task, test_ids, test_split) {
  n_all <- task$nrow
  n_test <- length(test_ids)
  has_groups <- length(task$col_roles$group) > 0
  if (!has_groups) {
    line <- sprintf("Internal test set: %d of %d samples reserved (test_split = %s, stratified by class)",
                    n_test, n_all, test_split)
    return(list(line = line, warning = NULL))
  }
  # Grouped: also give the share of samples and the number of groups, so a
  # lopsided draw is visible at once.
  group_table <- task$groups
  n_groups_all <- length(unique(group_table$group))
  n_groups_test <- length(unique(group_table$group[group_table$row_id %in% test_ids]))
  share_test <- n_test / n_all
  line <- sprintf("Internal test set: %d of %d samples (%d %%), %d of %d groups reserved (test_split = %s, whole groups)",
                  n_test, n_all, round(100 * share_test), n_groups_test, n_groups_all, test_split)
  warning_text <- NULL
  if (share_test >= 0.5) {
    warning_text <- sprintf("evaluation.test_split = %s drew %d %% of the samples: whole groups are reserved (dataset.group), so as many samples or more are tested as are left for training. Change execution.seed for another draw, or lower evaluation.test_split.",
                            test_split, round(100 * share_test))
  }
  list(line = line, warning = warning_text)
}


# Build the outer folds from the evaluation.* settings and draw them, once.
# Called by step 09 right after set.seed(seed + 300), so the same seed gives
# the same folds; step 14 runs every learner on them.
# Input:  outer          - evaluation.outer: "subsampling", "cv",
#                          "repeated_cv", "loo" or "lodo";
#         outer_folds, outer_repeats - evaluation.outer_folds and
#                          evaluation.outer_repeats. subsampling draws
#                          outer_repeats random splits, each testing
#                          1/outer_folds of the samples (10 -> 10 %), so one
#                          fold count serves every strategy;
#         min_count      - size of the rarest class in task (step 09);
#         task           - the TRAINING task (task_train, step 09: all
#                          samples, or those build_test_split() left). With a
#                          group role (dataset.group) every strategy splits
#                          whole groups: cv, repeated_cv and subsampling put
#                          whole groups in a fold, loo holds out one group per
#                          fold. Without it, the target's stratum role keeps
#                          the class ratio of cv, repeated_cv and subsampling
#                          folds.
# Output: an mlr3 Resampling with its folds drawn; $train_set(i) and
#         $test_set(i) give each fold's task row ids. Grouped repeated_cv
#         left with one group per fold comes back as cv (with a note).
build_outer_resampling <- function(outer, outer_folds, outer_repeats, min_count, task) {
  outer <- tolower(outer)
  has_groups <- length(task$col_roles$group) > 0
  n_groups <- if (has_groups) length(unique(task$groups$group)) else NA_integer_

  # Fold cap: never more folds than the rarest class can fill (no groups) or
  # than there are groups (grouped task); never fewer than 2.
  cap_folds <- function(k) {
    limit <- if (has_groups) n_groups else as.integer(min_count)
    max(2L, min(as.integer(k), limit))
  }

  # One mlr3 resampling per evaluation.outer value. "lodo" is "loo" on a
  # grouped task, so it needs dataset.group.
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
  # Grouped repeated_cv with as many folds as groups: each fold can only
  # hold out one group, so there is a single way to split, and every repeat
  # holds out the same groups again. The repeats would multiply the work
  # (and list every group several times in metrics/lodo_metrics.csv)
  # without testing any new split. Plain cv over the groups gives the same
  # split once. Without dataset.group the cap follows the rarest class and
  # each repeat still draws another split, so nothing changes there.
  one_group_per_fold <- has_groups && outer == "repeated_cv" && cap_folds(outer_folds) == n_groups
  if (one_group_per_fold) {
    resampling <- rsmp("cv", folds = n_groups)
    # One note, which also says when the fold count was lowered.
    reduced_text <- if (n_groups < as.integer(outer_folds)) {
      sprintf("Outer folds reduced from %d to %d (number of groups); ", as.integer(outer_folds), n_groups)
    } else {
      sprintf("Outer folds: %d folds over %d groups; ", n_groups, n_groups)
    }
    report_note(reduced_text, "with one group per fold every repeat holds out the same groups, so evaluation.outer_repeats has no effect: each group is tested once (cv, ",
                n_groups, " folds).")
  } else if (outer %in% c("cv", "repeated_cv") && cap_folds(outer_folds) < as.integer(outer_folds)) {
    # A note in the report when the cap lowered the fold count of cv or
    # repeated_cv. (For subsampling the cap raises the share tested per
    # split instead, without a note.)
    report_note(sprintf("Outer folds reduced from %d to %d (rarest class / number of groups).",
                    as.integer(outer_folds), cap_folds(outer_folds)))
  }

  # Draw the folds now, once: every learner meets the same folds.
  resampling$instantiate(task)
  resampling
}

# The inner (tuning) resampling that evaluation.inner names: cv, repeated_cv
# or loo. Step 09 calls it only when evaluation.inner is not "auto"; for
# "auto", train_methods() picks per learner (inner_resampling_for_method()
# and choose_tuning_resampling(), R/tabflux_training_helpers.R).
# The folds are not drawn here: each tuning draws its own, on its own
# training part. The fold count is capped by the rarest class, or by the
# number of groups when the task is grouped (mlr3 keeps whole groups in the
# inner folds too).
# Input:  inner          - evaluation.inner: "cv", "repeated_cv" or "loo";
#         inner_folds, inner_repeats - evaluation.inner_folds and
#                          evaluation.inner_repeats;
#         min_count      - size of the rarest class in task (step 09);
#         task           - task_train (step 09); with dataset.group, its
#                          number of groups is the cap.
# Output: an mlr3 Resampling, step 09's inner_resampling -> step 13 (final
#         models) and step 14 (nested outer folds).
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
# training part they are about to be drawn on; stop when it keeps a single
# group.
#
# Why: with dataset.group set, each inner fold holds out whole groups, but
# the fold count is set before the training part is known: by
# build_inner_resampling() (step 09, from the groups of all training data)
# or, for evaluation.inner "auto", by choose_tuning_resampling() (k-fold
# with evaluation.inner_folds folds above max(inner_folds, 10) groups in the
# data). A training part can keep fewer groups: a nested outer fold's lacks
# the groups the fold holds out (8 of 9 groups left under lodo), the final
# models' lacks those evaluation.test_split reserved. A fold left with no
# group makes mlr3 stop with an error that does not say why ("DataBackend
# did not return the queried rows correctly ..." for cv, "Assertion on
# 'truth' failed: Must have length >= 1" for repeated_cv). With as many
# folds as groups, each fold holds out one group; loo already does. Feature
# selection caps its folds the same way in its simple mode
# (select_features(), R/tabflux_selection_helpers.R); its ensemble mode
# (training parts of 10 samples or fewer) draws up to 5 folds inside each
# 80 % subsample of the groups, so it needs 5 or more groups.
# Draws no random numbers: a training part with enough groups keeps exactly
# the folds it would get without this function.
#
# Input:  resampling - the learner's inner resampling, folds not drawn yet
#                      (inner_resampling_for_method(), training helpers); one
#                      whose folds are drawn is returned as it is;
#         task       - the training part the folds will be drawn on;
#         method     - the learner's short name, for the note;
#         dir        - the tuning's folder; an outer fold's folder puts the
#                      fold into the note ("kknn, outer fold 2, tuning";
#                      stand_in_label(), training helpers);
#         quiet      - TRUE = no note (default FALSE). The early check of
#                      saved tunings in step 09 (check_saved_tunings_early(),
#                      training helpers) uses it: step 13 gives the note
#                      when it tunes, and it would otherwise appear twice.
#                      suppressMessages() would not silence it, because
#                      under the step runner report_note() prints with cat().
#                      It silences both notes below (fewer folds, and
#                      repeated_cv turned into cv).
# Output: the resampling, with as many folds as groups (and a note,
#         report_note()) when it had more; repeated_cv left with one group
#         per fold becomes cv (one note); otherwise unchanged. Called by
#         train_methods() for every learner, before it reads a saved tuning
#         or draws new folds, and by run_outer_evaluation() for a nested fold
#         it skips on a rerun, so the note appears again; both then compare
#         a saved tuning with the result (check_saved_inner_folds(), below).
fit_inner_folds_to_groups <- function(resampling, task, method, dir, quiet = FALSE) {
  # Nothing to fit: no grouping column, folds already drawn, or no folds at
  # all ("insample", TabPFN's single fit on the training rows).
  if (length(task$col_roles$group) == 0) return(resampling)
  if (resampling$is_instantiated) return(resampling)
  if (!resampling$id %in% c("cv", "repeated_cv", "loo")) return(resampling)

  n_groups <- length(unique(task$groups$group))
  label <- stand_in_label(dir, "tuning")
  if (n_groups < 2) {
    # A single group: the inner fold that holds it out leaves no sample to
    # fit on, and mlr3 would stop with "No observations". What left one
    # group, and so the advice, depends on where the tuning runs: in an
    # outer fold's folder, the outer folds (e.g. lodo over two groups); in
    # the run folder (the final models), the data or evaluation.test_split.
    # The final models are tuned first (step 13), so data with a single
    # group stop there, before any outer fold, or in step 11 already with
    # feature selection on (select_features() stops with the same advice).
    # Step 09 already stops such designs (check_outer_fold_groups(), below);
    # this stop remains as a safety net.
    in_outer_fold <- grepl("^outer_fold_[0-9]+$", basename(dir))
    advice <- if (in_outer_fold) {
      paste("The outer fold leaves a single group for training (for example two groups in all: lodo, or cv,",
            "which gets one fold per group). Use data with more groups, or set evaluation.nested: false: the outer folds then",
            "refit the final models, which are tuned on all the groups, instead of tuning their own.")
    } else {
      paste("The data hold a single group, or evaluation.test_split leaves a single group for training.",
            "Use data with more groups, or a smaller evaluation.test_split.")
    }
    stop(sprintf("%s, %s: the training part keeps a single group (dataset.group), so no inner fold can hold out a whole group and still leave samples to fit on. %s",
                 method, label, advice), call. = FALSE)
  }

  # loo has no fold count: one fold per group. Fewer folds than groups: each
  # fold holds out several groups, and each repeat of repeated_cv draws
  # another split. Both are left as they are.
  folds <- resampling$param_set$values$folds
  if (is.null(folds) || folds < n_groups) return(resampling)

  # repeated_cv with at least as many folds as groups ends up with one group
  # per fold: there is only one way to split, so every repeat holds out the
  # same groups again. The repeats would multiply the tuning work and, in
  # the one-SE rule (R/tabflux_training_helpers.R), count copies of the same
  # splits as independent scores, which makes the standard error too small.
  # Learners with randomness of their own (ranger, xgboost, mlp) are refit
  # with new random draws in each repeat, but no new split is tested. Plain
  # cv over the groups scores each setting once on that split. One note per
  # learner and tuning, which also says when the fold count was lowered.
  # A fresh resampling, so nothing is shared with step 09's object.
  if (resampling$id == "repeated_cv") {
    reduced_text <- if (folds > n_groups) {
      sprintf("inner folds reduced from %d to %d (number of groups in the training part); with one group per fold",
              as.integer(folds), n_groups)
    } else {
      sprintf("%d inner folds over %d groups leave one group per fold, so", n_groups, n_groups)
    }
    if (!quiet) {
      report_note(sprintf("%s, %s: %s every repeat holds out the same groups, and evaluation.inner_repeats has no effect: the settings are scored once (cv, %d folds).",
                          method, label, reduced_text, n_groups))
    }
    return(rsmp("cv", folds = n_groups))
  }
  if (folds == n_groups) return(resampling)

  if (!quiet) {
    report_note(sprintf("%s, %s: inner folds reduced from %d to %d (number of groups in the training part).",
                        method, label, as.integer(folds), n_groups))
  }
  # A deep copy: a plain $clone() would share the settings (param_set) with
  # the resampling handed in and, with evaluation.inner set, with step 09's
  # one inner resampling for every learner and fold: the lower count would
  # carry over to them.
  fitted <- resampling$clone(deep = TRUE)
  fitted$param_set$values$folds <- n_groups
  fitted
}

# The fold table of the report: one row per outer fold with its numbers of
# training and test samples and the group(s) its test part holds (under
# lodo, the held-out group). Step 09 prints it, so the design is visible
# before anything is fitted.
# Input:  resampling   - the drawn outer folds (build_outer_resampling());
#         group_lookup - task row id (as text) -> group, from step 09; NULL
#                        without dataset.group (heldout_group is then NA).
# Output: data.frame(iteration, n_train, n_test, heldout_group); several
#         groups in one test part are joined with ";".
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

# ── Checks on the outer folds, made in step 09 before anything is trained ───
# The functions below only read the drawn folds: no random numbers, nothing
# changed. Each catches, in seconds, a design that would otherwise stop or
# mislead only after feature selection and tuning have run.

# The number of groups (dataset.group) in each outer fold's training part.
# Input:  outer_resampling - the drawn outer folds (build_outer_resampling());
#         task             - the task they were drawn on (task_train), with
#                            its group role.
# Output: an integer vector, one count per outer fold.
outer_fold_train_group_counts <- function(outer_resampling, task) {
  group_table <- task$groups   # one row per sample: row_id, group
  counts <- integer(outer_resampling$iters)
  for (i in seq_len(outer_resampling$iters)) {
    train_rows <- outer_resampling$train_set(i)
    groups_in_fold <- unique(group_table$group[group_table$row_id %in% train_rows])
    counts[i] <- length(groups_in_fold)
  }
  counts
}

# Stop when the grouped outer folds cannot work.
# Why: with dataset.group set, every fit holds out whole groups. (1) Training
#   data with a single group give every outer fold 0 training samples, and
#   the run would stop in step 11, 13 or 14 with advice that may not fit, or
#   with mlr3's bare "No observations". (2) In a nested run, an outer fold
#   whose training part keeps a single group cannot hold out a group for its
#   own selection and tuning: the run would stop inside step 14, after the
#   whole selection and tuning of the final models. Both are known as soon
#   as the folds are drawn.
# Input:  outer_resampling - the drawn outer folds;
#         task             - task_train (step 09);
#         nested           - evaluation.nested;
#         outer            - evaluation.outer, for the message;
#         group_col        - dataset.group (the column name), for the message;
#         test_split       - evaluation.test_split; named in the advice only
#                            when above 0.
# Output: nothing; stops with a message naming what to change. Without a
#   group role it does nothing. Called by step 09 after the fold table.
check_outer_fold_groups <- function(outer_resampling, task, nested, outer, group_col, test_split) {
  if (length(task$col_roles$group) == 0) return(invisible(NULL))
  n_groups_all <- length(unique(task$groups$group))

  # (1) A single group in the training data. Changing evaluation.outer alone
  # does not help: every strategy holds out whole groups.
  if (n_groups_all < 2) {
    outer_text <- if (outer == "lodo") " and evaluation.outer: cv" else ""
    test_split_text <- if (as.numeric(test_split) > 0) ", or a smaller evaluation.test_split" else ""
    stop(sprintf("dataset.group '%s' holds a single group in the training data, so every outer fold would train on 0 samples. For data from one study or site, set dataset.group: \"\"%s; otherwise use data with more groups%s.",
                 group_col, outer_text, test_split_text), call. = FALSE)
  }

  # (2) Nested: every outer training part needs two groups or more. This
  # holds whatever the learners: with selection on, or with any setting to
  # tune, the fold holds out whole groups inside its training part. (Only
  # TabPFN with one fixed setting and no selection would get by; for such a
  # run nested and non-nested do the same work, so the advice costs nothing.)
  if (!isTRUE(nested)) return(invisible(NULL))
  train_group_counts <- outer_fold_train_group_counts(outer_resampling, task)
  folds_with_one_group <- which(train_group_counts < 2)
  if (length(folds_with_one_group) > 0) {
    stop(sprintf("Outer fold %d of a nested run trains on a single group of dataset.group '%s' (%d groups in the training data; evaluation.outer '%s' makes %d folds), so selection and tuning inside the fold cannot hold out whole groups. With 3 or more groups use evaluation.outer: lodo or evaluation.outer_folds equal to the number of groups; with 2 groups set evaluation.nested: false (the outer folds then refit the final models) or use data with more groups.",
                 folds_with_one_group[1], group_col, n_groups_all, outer, outer_resampling$iters), call. = FALSE)
  }
  invisible(NULL)
}

# Warnings about what the outer folds can measure, given the classes in
# each fold.
# Why: a test part with a single class cannot give AUC or PR-AUC, and its
#   balanced accuracy is just that class's recall; a training part without a
#   class cannot learn it, and every held-out sample of it is scored wrong.
#   With dataset.group this happens when groups hold one class each (e.g.
#   grouping by plant or patient), or when a class lives in a single group.
#   Step 14 warns fold by fold only for the training side, and only after
#   the long steps; nothing warned about single-class test parts.
# Input:  outer_resampling - the drawn outer folds;
#         task             - task_train (step 09);
#         is_binary        - TRUE for a binary target (AUC and PR-AUC are
#                            computed only then);
#         outer            - evaluation.outer;
#         group_col        - dataset.group (the column name), or "".
# Output: a character vector with 0, 1 or 2 warning texts; step 09 passes
#   each to report_warning(). The advice of the second warning follows the
#   number of classes, as in steps 13 and 14 (class_change_advice()).
outer_fold_class_warnings <- function(outer_resampling, task, is_binary, outer, group_col) {
  all_classes <- unique(as.character(task$truth()))
  is_grouped <- length(task$col_roles$group) > 0
  n_folds <- outer_resampling$iters

  # Count, fold by fold, the test parts with one class and the training
  # parts that lack a class (and which classes).
  n_single_test <- 0L
  n_train_missing <- 0L
  classes_not_trained <- character(0)
  for (i in seq_len(n_folds)) {
    test_classes <- unique(as.character(task$truth(outer_resampling$test_set(i))))
    train_classes <- unique(as.character(task$truth(outer_resampling$train_set(i))))
    if (length(test_classes) < 2) n_single_test <- n_single_test + 1L
    missing_here <- setdiff(all_classes, train_classes)
    if (length(missing_here) > 0) {
      n_train_missing <- n_train_missing + 1L
      classes_not_trained <- union(classes_not_trained, missing_here)
    }
  }

  warnings_out <- character(0)
  if (n_single_test > 0) {
    auc_text <- if (isTRUE(is_binary)) "AUC and PR-AUC cannot be computed there, and " else ""
    # The advice depends on why the test parts hold one class.
    if (!is_grouped && outer == "loo") {
      advice <- " Each fold of evaluation.outer: loo tests a single sample; evaluation.outer: cv scores every class in each fold."
    } else if (is_grouped && n_train_missing == 0) {
      advice <- sprintf(" The held-out groups of '%s' hold one class each; evaluation.outer: cv with a few folds puts several groups in each fold.",
                        group_col)
    } else {
      # A class found in a single group: cv does not help (see the second
      # warning below).
      advice <- ""
    }
    warnings_out <- c(warnings_out, sprintf(
      "%d of %d outer folds test samples of a single class: %sbalanced accuracy in such a fold is that class's recall.%s",
      n_single_test, n_folds, auc_text, advice))
  }
  if (n_train_missing > 0) {
    class_list <- paste(sort(classes_not_trained), collapse = ", ")
    # What to change about the classes: the advice shared with the warnings
    # of steps 13 and 14 (class_change_advice(),
    # R/tabflux_training_helpers.R). It depends on the number of classes: on
    # a two-class target, merging or dropping one leaves a single class and
    # step 06 stops the run, so only more groups (or samples) of the class
    # can help. add_groups = TRUE also offers "add groups that carry it" on
    # targets of more than two classes, as step 14's outer warning does.
    n_classes <- length(all_classes)
    pronoun <- if (length(classes_not_trained) == 1) "it" else "them"
    change_items <- class_change_advice(is_grouped, n_classes, pronoun, add_groups = TRUE)
    if (is_grouped) {
      # Specific to this check: dropping dataset.group also helps, at the
      # cost of an estimate that covers known groups only.
      advice_items <- c(change_items, "remove dataset.group (the estimate then covers known groups only)")
      warnings_out <- c(warnings_out, sprintf(
        "In %d of %d outer folds the training part has no sample of class(es) %s: every group of '%s' that carries them is held out together. A class found in a single group cannot be tested on an unseen group under any grouped design, outer cv included. %s",
        n_train_missing, n_folds, class_list, group_col, advice_sentence(advice_items)))
    } else {
      warnings_out <- c(warnings_out, sprintf(
        "In %d of %d outer folds the training part has no sample of class(es) %s, so those samples are scored wrong there. %s",
        n_train_missing, n_folds, class_list, advice_sentence(change_items)))
    }
  }
  warnings_out
}

# The text of the stop when step 13 would start more tuning workers than
# the future package allows on this run's cores, or NULL when it is fine.
# Why: step 13 starts num_jobs worker processes through the future package.
#   Its helper package parallelly refuses more than limits[2] workers per
#   core (3 by default; the R_PARALLELLY_MAXWORKERS_LOCALHOST setting changes
#   it), with a message that names no TabFlux setting, and only after steps
#   10 to 12 (and TabPFN's tuning) have run. A num_threads pinned for a
#   bigger machine, with num_jobs auto, leads there too.
# Input:  num_jobs          - the resolved worker count (step 09);
#         cores             - the cores this run may use
#                             (parallelly::availableCores());
#         limits            - the option parallelly.maxWorkers.localhost: a
#                             soft and a hard limit per core. A single value
#                             sets only the soft limit (a warning, no stop);
#         r_learners_picked - TRUE when methods.pick has a learner other
#                             than TabPFN (TabPFN alone starts no workers).
# Output: the message text, or NULL. Step 09 stops with it.
tuning_worker_stop_text <- function(num_jobs, cores, limits, r_learners_picked) {
  if (!isTRUE(r_learners_picked)) return(NULL)
  if (num_jobs <= 1) return(NULL)
  if (length(limits) < 2) return(NULL)
  hard_limit_per_core <- as.numeric(limits[2])
  if (num_jobs / cores <= hard_limit_per_core) return(NULL)
  max_workers <- floor(hard_limit_per_core * cores)
  sprintf("execution.num_jobs comes to %d tuning workers, but this run may use %d cores, and the future package starts at most %d workers on them. Set execution.num_jobs to %d or fewer (with num_jobs: auto it follows execution.num_threads: lower that, or pin num_jobs), give the run more cores, or start the container with -e R_PARALLELLY_MAXWORKERS_LOCALHOST=1,32 (slower, same numbers).",
          as.integer(num_jobs), as.integer(cores), as.integer(max_workers), as.integer(max_workers))
}

# The text of the stop when a tuning is certain to fail on an inner fold
# without a class, or NULL when none is.
# Why: with dataset.group set, every grouped inner scheme TabFlux uses (loo,
#   cv and repeated_cv over the groups) holds each group out once. A class
#   found in a single group of a training part is then missing from one
#   inner training part, whatever the scheme. glmnet cannot be fitted there,
#   svm cannot when a single class is left, and the class balancing of
#   preprocessing.smote: adasyn cannot run there for any learner; with
#   preprocessing.learner_fallback false each stops the run with its own
#   error. In a nested run that happens inside step 14, after feature
#   selection and the tuning of the final models. Known from the folds alone.
# Which training parts are checked: the final models' (all of task, tuned
#   in step 13) and, with nested, each outer fold's (tuned in step 14). A
#   part already tuned in this run folder is skipped for a learner whose
#   saved tuning, model or fold predictions a rerun reuses: it does not fit
#   those inner folds again. Outer training parts with fewer than 2 groups
#   are left to check_outer_fold_groups().
# Input:  task               - task_train (step 09), with its group role;
#         outer_resampling   - the drawn outer folds;
#         method_names       - the learners' short names (methods.pick);
#         preprocessing_pipe - step 10's graph; po("adas") in it means
#                              preprocessing.smote: adasyn after step 10's
#                              rules;
#         nested             - evaluation.nested;
#         save_dir           - the run folder (saved files are looked up there
#                              and in its outer_fold_NN/ folders);
#         tabpfn_has_inner_folds - FALSE when step 10's preprocessing ranges
#                              hold a single setting: TabPFN is then fitted
#                              once on the whole training part, without
#                              inner folds (train_methods()), so adasyn
#                              cannot stop it there.
# Output: the message text, or NULL. Step 10 stops with it when
#   preprocessing.learner_fallback is false. Its advice follows the number
#   of classes, as in steps 13 and 14 (class_change_advice()).
certain_inner_fold_stop_text <- function(task, outer_resampling, method_names, preprocessing_pipe,
                                         nested, save_dir, tabpfn_has_inner_folds = TRUE) {
  if (length(task$col_roles$group) == 0) return(NULL)
  adasyn_in_graph <- !is.null(preprocessing_pipe) && "adas" %in% names(preprocessing_pipe$pipeops)
  group_table <- task$groups   # one row per sample: row_id, group

  # The training parts to check, each a list: label (for the message),
  # folder (where its tuning files are saved), rows (its task row ids) and
  # outer_fold (TRUE for an outer fold's part, whose folder also holds
  # fold predictions).
  parts <- list(list(label = "the final models (step 13)", folder = save_dir, rows = task$row_ids,
                     outer_fold = FALSE))
  if (isTRUE(nested)) {
    for (i in seq_len(outer_resampling$iters)) {
      parts[[length(parts) + 1]] <- list(label = sprintf("outer fold %d (step 14)", i),
                                         folder = file.path(save_dir, sprintf("outer_fold_%02d", i)),
                                         rows = outer_resampling$train_set(i), outer_fold = TRUE)
    }
  }

  findings <- character(0)          # one line per training part that fails
  stopping_learners <- character(0)
  final_models_fail <- FALSE
  for (part in parts) {
    part_truth <- as.character(task$truth(part$rows))
    part_groups <- as.character(group_table$group[match(part$rows, group_table$row_id)])
    group_names <- sort(unique(part_groups))
    if (length(group_names) < 2) next
    part_classes <- unique(part_truth)

    # For each group: which classes of the training part does it alone carry,
    # and how many classes are left without it?
    class_and_group_found <- NULL
    learners_here <- character(0)
    for (g in group_names) {
      classes_left <- unique(part_truth[part_groups != g])
      missing_classes <- setdiff(part_classes, classes_left)
      if (length(missing_classes) == 0) next
      for (m in method_names) {
        # adasyn runs inside every learner's inner fits, so it stops any
        # learner that has inner folds; TabPFN with a single setting has none.
        adasyn_stops_learner <- adasyn_in_graph
        if (m == "tabpfn" && !tabpfn_has_inner_folds) adasyn_stops_learner <- FALSE
        stops_here <- adasyn_stops_learner || learner_stops_without_class(m, length(classes_left))
        if (stops_here) learners_here <- union(learners_here, m)
      }
      if (is.null(class_and_group_found)) {
        # "class" for one missing class, "classes" for several.
        class_word <- if (length(missing_classes) == 1) "class" else "classes"
        class_and_group_found <- sprintf("%s %s in group %s", class_word,
                                         paste(sort(missing_classes), collapse = ", "), g)
      }
    }

    # Leave out a learner whose saved files a rerun reuses in this folder.
    still_stopping <- character(0)
    for (m in learners_here) {
      saved_files <- file.path(part$folder, c(paste0(m, "_tuned_instance.rds"), paste0(m, "_tuned_learner.rds"),
                                              if (part$outer_fold) paste0("predictions_", m, ".rds")))
      if (!any(file.exists(saved_files))) still_stopping <- c(still_stopping, m)
    }
    if (length(still_stopping) == 0) next

    findings <- c(findings, sprintf("%s, %s (%s)", part$label, class_and_group_found,
                                    paste(still_stopping, collapse = ", ")))
    stopping_learners <- union(stopping_learners, still_stopping)
    if (!part$outer_fold) final_models_fail <- TRUE
  }
  if (length(findings) == 0) return(NULL)

  # What fails there, with the errors quoted so that a user who meets one
  # can find this message.
  effect_parts <- character(0)
  if (adasyn_in_graph) {
    effect_parts <- c(effect_parts, "the class balancing of preprocessing.smote: adasyn cannot run there (\"missing value where TRUE/FALSE needed\")")
  }
  if ("glmnet" %in% stopping_learners) {
    effect_parts <- c(effect_parts, "glmnet cannot be fitted there (\"one multinomial or binomial class has 1 or 0 observations\")")
  }
  if ("svm" %in% stopping_learners) {
    effect_parts <- c(effect_parts, "svm cannot be fitted where a single class is left (\"Model is empty!\")")
  }

  # evaluation.nested: false helps only when the final models' tuning is fine
  # and every outer training part keeps each class with 2 samples or more
  # (the refit of the final models on each fold's training part needs that).
  offer_not_nested <- FALSE
  if (isTRUE(nested) && !final_models_fail) {
    all_classes <- unique(as.character(task$truth()))
    offer_not_nested <- TRUE
    for (i in seq_len(outer_resampling$iters)) {
      fold_truth <- as.character(task$truth(outer_resampling$train_set(i)))
      fold_counts <- table(factor(fold_truth, levels = all_classes))
      if (any(fold_counts < 2)) offer_not_nested <- FALSE
    }
  }

  # The advice, built with the helpers the tuning warnings of steps 13 and 14
  # use (R/tabflux_training_helpers.R), so every step gives the same advice
  # for the same case:
  #   class_change_advice() - what to change about the classes. This check
  #                           runs only with dataset.group, so on a two-class
  #                           target it is "add groups that carry it"
  #                           (merging or dropping one class would leave a
  #                           single class, and step 06 stops then); on more
  #                           classes "merge or drop classes found in only
  #                           one or two groups".
  #   stand_in_advice()     - turn preprocessing.learner_fallback on. Step 10
  #                           calls this check only when it is off, so the
  #                           advice is always given here.
  # Then, specific to this check, evaluation.nested: false when it helps.
  # advice_sentence() joins the pieces into one sentence: "A, b, or c."
  n_classes <- length(unique(as.character(task$truth())))
  advice_items <- c(class_change_advice(TRUE, n_classes, "it"), stand_in_advice(FALSE))
  if (offer_not_nested) advice_items <- c(advice_items, "set evaluation.nested: false")
  advice_text <- advice_sentence(advice_items)

  # At most five training parts are listed; the rest are counted.
  shown <- head(findings, 5)
  more_text <- if (length(findings) > 5) sprintf("; and %d more", length(findings) - 5) else ""
  sprintf("Stopped before training: a tuning would stop the run for certain, because a class is found in a single group of its training part: %s%s. The inner folds hold out each group (dataset.group) once, so one inner training part lacks that class: %s, and with preprocessing.learner_fallback false the run stops with that error. %s",
          paste(shown, collapse = "; "), more_text, paste(effect_parts, collapse = "; "), advice_text)
}

# Which training samples no outer fold ever tests. Under cv, repeated_cv, loo
# and lodo every sample is in exactly one test part per repeat, so the answer
# is none. Under subsampling each split draws its test part at random, so
# some samples (with dataset.group: whole groups) can be left out of every
# test part; their out-of-fold predictions then simply do not exist.
# Called by step 09 (right after the fold table, before any training: the
# tested rows come from the drawn folds) and step 14 (the tested rows come
# from the best model's out-of-fold predictions). Both print a note when
# something is left out.
# Input:  all_row_ids    - the task row ids of every training sample
#                          (task_train$row_ids);
#         tested_row_ids - the row ids that are in at least one test part
#                          (repeats allowed);
#         group_lookup   - task row id (as text) -> group, from step 09; NULL
#                          without dataset.group.
# Output: list(row_ids = the untested row ids, groups = the groups none of
#         whose samples were tested, sorted; character(0) without
#         group_lookup). A group with some samples tested is not listed.
untested_outer_samples <- function(all_row_ids, tested_row_ids, group_lookup = NULL) {
  untested_ids <- setdiff(all_row_ids, tested_row_ids)
  untested_groups <- character(0)
  if (!is.null(group_lookup) && length(untested_ids) > 0) {
    groups_of_untested <- unique(group_lookup[as.character(untested_ids)])
    groups_of_tested <- unique(group_lookup[as.character(tested_row_ids)])
    untested_groups <- sort(setdiff(groups_of_untested, groups_of_tested))
  }
  list(row_ids = untested_ids, groups = untested_groups)
}

# The outer evaluation loop: score every learner on every outer fold.
# For each fold:
#   nested = TRUE : select features (with selecting; select_features(),
#                   R/tabflux_selection_helpers.R) and tune every learner
#                   (train_methods(), R/tabflux_training_helpers.R) on the
#                   fold's training part only, refit the chosen settings
#                   there, predict the test part;
#   nested = FALSE: refit each final model (learners_best, its taxa selected
#                   and settings tuned once on all training data) on the
#                   fold's training part, cut to those taxa, predict the
#                   test part.
# Each fold saves into <save_dir>/outer_fold_NN/: predictions_<method>.rds,
# stand_in.csv (did the majority-class stand-in answer), design.csv (the
# evaluation.nested value, a fingerprint of the data and the class order) and,
# nested, each learner's tuning files. A rerun
# skips a fold whose predictions are all saved, so a stopped run resumes
# where it stopped; in a nested fold cut off halfway, the learners that
# had finished are refit from their saved models, not tuned again. It stops
# rather than reuse results made for other samples, by the other design,
# with other inner folds, on other data or with another class order (the
# checks below).
# With preprocessing.learner_fallback on, the majority-class stand-in (a
# model that ignores the taxa) answers for a learner whose fit or prediction
# failed, and the run goes on ("The majority-class stand-in",
# R/tabflux_training_helpers.R); stand_in.csv records whether it did.
#
# Input:  task             - task_train_base (step 09): a copy of task_train
#                            made before feature selection, so it holds every
#                            candidate taxon and the samples the outer folds
#                            were drawn on;
#         outer_resampling - the drawn folds (build_outer_resampling());
#         methods          - named list, names = the learners of
#                            methods.pick (step 02);
#         nested, selecting - evaluation.nested, preprocessing.selecting;
#         learners_best    - the final models refit by step 14 (used with
#                            nested = FALSE);
#         selected_feats   - taxa kept by step 11 (nested = FALSE; NULL = all
#                            taxa);
#         train_args       - fully named list of the other arguments of
#                            train_methods() (learners, preprocessing_pipe,
#                            tab, inner_resampling, learner_fallback, ...),
#                            never one of the seven the loop sets per fold
#                            (task_train, save_dir, assign_env, min_count,
#                            num_feat, num_obs, seed): a name given twice
#                            stops the call. The loop reads some of them too;
#         fs_args          - list(seed, num_threads, prior_correction) for
#                            select_features(); its seed also gives fold i
#                            its stage seed, seed + 1000 x i;
#         save_dir         - the run folder;
#         prior_correction - evaluation.prior_correction (see the block on it
#                            below).
# Output: list(
#   results   - data.table, one row per learner x fold: learner_id, task_id,
#               resampling_id, iteration, prediction (list column of mlr3
#               Prediction objects), resampling (list column): the columns of
#               as.data.table(<BenchmarkResult>) that step 14 and the scoring
#               helpers use (mlr3's table also has uhash, task and learner),
#               so they read this table like mlr3's own benchmark result;
#   fold_info - data.frame: iteration, n_train, n_test, n_features (NA for
#               a fold read back from disk), classes_untrainable (test
#               classes absent from training, ";"-joined); step 14 prints it;
#   stand_in  - data.frame, one row per learner x fold: learner_id,
#               iteration, stand_in = did the majority-class stand-in answer
#               for the fold's test part? "none", "all samples", "samples
#               without probabilities", or "not recorded" (saved predictions
#               without a record). Step 14 adds it to metrics/fold_metrics.csv.
# )
run_outer_evaluation <- function(task, outer_resampling, methods, nested, selecting,
                                 learners_best = NULL, selected_feats = NULL,
                                 train_args, fs_args, save_dir,
                                 prior_correction = FALSE) {
  # Collected over the folds, bound into the three returned tables at the end.
  results <- list()
  fold_info <- list()
  stand_in_rows <- list()

  # What the folds' predictions are made from, worked out once: the data of
  # the task the folds are drawn on (task_data_fingerprint(), below) and the
  # order of its classes (task_class_order(), below; for two classes the
  # first is dataset.positive_class). Each fold saves both in its design.csv
  # with its predictions; a rerun that would skip the fold compares them
  # first (check_saved_fold_data(), below).
  data_fingerprint <- task_data_fingerprint(task)
  class_order <- task_class_order(task)

  # glmnet's convergence warnings of the refits below (the refit of each
  # final model in every fold without nesting, and of a saved model in a
  # nested fold that was cut off), added up per method over all folds and
  # printed as one line per method after the last fold
  # (count_glmnet_convergence_warnings() and report_glmnet_convergence(),
  # R/tabflux_training_helpers.R). A nested fold's tuning gets its own line
  # from train_methods().
  glmnet_convergence_counts <- stats::setNames(integer(length(methods)), names(methods))

  for (i in seq_len(outer_resampling$iters)) {
    # The fold's folder in the run folder: outer_fold_01, outer_fold_02, ...
    fold_dir <- file.path(save_dir, sprintf("outer_fold_%02d", i))
    dir.create(fold_dir, recursive = TRUE, showWarnings = FALSE)
    cat(sprintf("\n=== Outer fold %d of %d ===\n", i, outer_resampling$iters))

    # The fold's stage seed, from execution.seed and the fold number only.
    # Selection and tuning draw random numbers (the splits of recursive
    # feature elimination, random forests, the settings the tuner tries), and
    # none may depend on what earlier folds drew. Each learner restarts the
    # generator from its own seed derived from fold_seed, before its tuning
    # and before its refit (learner_seed(), R/tabflux_training_helpers.R), so
    # its result depends neither on the other learners nor on earlier folds;
    # feature selection seeds itself (select_features()). This set.seed() is a
    # safety net: a draw added before those seeds would still repeat on every
    # run. The offset (1000 x the fold number) keeps each fold's learner
    # seeds apart from those of the other folds and of the final models
    # (seed + 200).
    fold_seed <- as.integer(fs_args$seed) + 1000L * i
    set.seed(fold_seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")

    # The fold's training and test parts, as deep copies: filtering, and
    # below selecting taxa, change a task in place, and `task` must stay
    # whole for the next fold.
    fold_train <- task$clone(deep = TRUE)$filter(outer_resampling$train_set(i))
    fold_test  <- task$clone(deep = TRUE)$filter(outer_resampling$test_set(i))

    # A class in the test part but not in the training part cannot be
    # predicted in this fold: its samples are all scored wrong, and their
    # near-zero probabilities inflate the log-loss. It happens when a class
    # lives in one or two groups that are held out together. Warn, and record
    # it in fold_info, so a collapsed fold is explained. Some learners cannot
    # be fitted on such a training part at all (glmnet; svm left with a
    # single class; any learner with preprocessing.smote: adasyn) and stop
    # the run with an error that does not say why: the warning names them
    # and what to change (outer_fold_class_warning_text(),
    # R/tabflux_training_helpers.R).
    truth_col <- fold_train$target_names
    train_classes <- unique(as.character(fold_train$data(cols = truth_col)[[1]]))
    test_classes  <- unique(as.character(fold_test$data(cols = truth_col)[[1]]))
    untrainable <- setdiff(test_classes, train_classes)
    # The advice in these warnings follows the run: grouped folds (the class
    # sits in the held-out groups) or not, and whether the majority-class
    # stand-in is on already (isTRUE(): train_args may not carry it).
    fold_has_groups <- length(fold_train$col_roles$group) > 0
    fold_learner_fallback <- isTRUE(train_args$learner_fallback)
    if (length(untrainable) > 0) {
      report_warning(outer_fold_class_warning_text(
        fold_index = i,
        missing_classes = untrainable,
        classes_left = length(train_classes),
        methods = names(methods),
        preprocessing_pipe = train_args$preprocessing_pipe,
        has_groups = fold_has_groups,
        learner_fallback = fold_learner_fallback
      ), call. = FALSE)
    }
    # A class with a single sample in the training part: glmnet cannot be
    # fitted there either and stops with an error that does not say why
    # (outer_fold_single_sample_warning_text(), training helpers). Checked
    # only when no class is missing: that warning already names glmnet.
    if (length(untrainable) == 0) {
      single_sample_text <- outer_fold_single_sample_warning_text(
        fold_index = i,
        train_truth = fold_train$truth(),
        methods = names(methods),
        preprocessing_pipe = train_args$preprocessing_pipe,
        has_groups = fold_has_groups,
        learner_fallback = fold_learner_fallback
      )
      if (!is.null(single_sample_text)) report_warning(single_sample_text, call. = FALSE)
    }

    # nested = FALSE: each learner is refit below with the settings chosen on
    # all training data. With preprocessing.smote: smote or adasyn, the
    # chosen K can need more samples of the smaller class than this training
    # part keeps; the class balancing then lowers K for that fit
    # (PipeOpSmoteCapped, PipeOpADASCapped, R/tabflux_training_helpers.R),
    # and a note says so.
    # Given here, before the check for saved predictions, so that a rerun
    # that skips the fold gives it again. (A nested fold gets the note on its
    # inner folds instead: inner_folds_k_note_text(), training helpers.)
    if (!nested) {
      for (m in names(methods)) {
        k_note <- outer_fold_k_note_text(i, m, learners_best[[m]], fold_train)
        if (!is.null(k_note)) report_note(k_note)
      }
    }

    # Resume: when every learner's predictions of this fold are on disk,
    # reuse them, but only if they predict the samples this fold holds out
    # now. The folds are seeded (seed + 300, step 09), so a rerun with the
    # same samples and settings gets the same folds. A run folder written by
    # TabFlux 1.6.0 or earlier holds other folds, and so does one written
    # before a change of the seed, the fold settings or the samples: reusing
    # such a fold would credit one group's scores to another, with no error.
    # Stop instead and ask for a new run folder (deleting only the fold
    # folders is not always enough: in a run folder of TabFlux 1.6.0 or
    # earlier, or after a change of the seed, the test split, the groups or
    # the samples, the saved final models are out of date too). This first
    # check compares which samples are held out, not their values; other
    # data on the same samples, or another class order, are caught after the
    # design check below (check_saved_fold_data()).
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
      # Reuse them only if this run's design made them: a nested run selects
      # and tunes inside the fold, a run with evaluation.nested false refits
      # the final models there. Their predictions differ and the fold number
      # does not tell them apart, so a rerun with the other setting would
      # report the other design's estimate as its own. The fold's design.csv
      # (written with the predictions, below) says which design saved them;
      # without a readable one, the saved tunings decide
      # (saved_fold_design(), below).
      saved_design <- saved_fold_design(fold_dir, names(methods))
      if (!identical(saved_design$nested, isTRUE(nested))) {
        stop(other_design_message(i, fold_dir, saved_design, isTRUE(nested)), call. = FALSE)
      }
      # Reuse them only if they were made on this run's data, with the
      # classes in this run's order: the same samples with other values
      # (other input files or preprocessing) would report another run's
      # scores, and another class order (dataset.positive_class changed)
      # would report the other class's recall, precision, F1 and PR-AUC
      # under this run's class name. The fold's design.csv records both
      # (check_saved_fold_data(), below); a fold without that record stops
      # too.
      check_saved_fold_data(fold_dir, i, data_fingerprint, class_order)
      # The number of taxa the fold used is not read back: NA in fold_info.
      n_features_used <- NA_integer_
      # Did the stand-in answer for these saved predictions? Their record
      # (stand_in.csv, one row per learner) was written with them, below;
      # predictions saved without one are flagged "not recorded" and warned
      # about. Recorded answers are warned about again, so the report of a
      # resumed run says what a full run says (report_saved_fold_stand_in(),
      # below).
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
      # Nested runs only: train_methods() is not called for a skipped fold,
      # so its checks of a saved tuning run here, for the same report as a
      # full run. For each learner's saved tuning
      # (<method>_tuned_instance.rds in the fold's folder):
      #   - the note on inner folds lowered to the groups of the training
      #     part (fit_inner_folds_to_groups(), above), on the inner
      #     resampling this run would give the learner
      #     (inner_resampling_for_method(), training helpers, with the
      #     counts that evaluation.inner: auto chooses by);
      #   - a stop if the saved tuning used other inner folds than this run
      #     would draw (check_saved_inner_folds(), below);
      #   - the warning on inner folds whose training part lacks a class
      #     (report_inner_folds_without_class(), training helpers), on the
      #     task, folds and learner the saved tuning keeps.
      # A tuning file that is missing or cannot be read gets a note instead:
      # the saved predictions do not need it. A nested run always saves it,
      # so a missing file was deleted.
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
          # inner folds: nothing to note or compare (it does not depend on
          # evaluation.inner). identical(), not "!=": a saved tuning without
          # a resampling (NULL) must not stop the run with an R error here.
          if (!identical(saved_tuning$objective$resampling$id, "insample")) {
            fold_resampling <- fit_inner_folds_to_groups(
              resampling = inner_resampling_for_method(
                method = m, inner_resampling = train_args$inner_resampling, tab = train_args$tab,
                min_count = fold_stats$min_count, inner_folds = train_args$inner_folds,
                inner_repeats = train_args$inner_repeats, num_obs = fold_stats$num_obs
              ),
              task = fold_train, method = m, dir = fold_dir
            )
            # This fold's saved predictions come from that tuning: stop if it
            # used other inner folds than this run would draw, as
            # train_methods() does before it reuses a saved tuning.
            check_saved_inner_folds(saved_tuning, fold_resampling, fold_train, m, saved_tuning_file)
          }
          report_inner_folds_without_class(
            method = m,
            task = saved_tuning$objective$task,
            resampling = saved_tuning$objective$resampling,
            dir = fold_dir,
            learner = saved_tuning$objective$learner,
            search_space = saved_tuning$search_space,
            learner_fallback = isTRUE(train_args$learner_fallback)
          )
        }
      }
    } else if (nested) {
      # Nested: selection and tuning inside the fold.
      # A fold cut off after some of its tuning was saved has no predictions
      # for the check above, but train_methods() would reuse that tuning:
      # check that it was made on the samples this fold trains on now.
      check_saved_fold_tuning(fold_dir, outer_resampling$train_set(i), i)

      # Feature selection on the fold's training part only, so the held-out
      # samples play no part in choosing the taxa; both parts are cut to the
      # taxa it keeps (selected_features.csv in the fold's folder).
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

      # Tune every learner on the fold's training part; train_methods() also
      # refits the chosen settings there and saves the tuning files in
      # fold_dir. It gets the fold's own counts (rarest class, taxa, samples)
      # and fold_seed. A private environment keeps the fold's
      # <method>_tuned_learner objects apart from the final models (step 13)
      # in the R session.
      stats <- get_training_task_stats(fold_train)
      # call_by_name(), not do.call(): see call_by_name(), below.
      fold_learners <- call_by_name(train_methods, c(
        list(task_train = fold_train, save_dir = fold_dir, assign_env = new.env(),
             min_count = stats$min_count, num_feat = stats$num_feat, num_obs = stats$num_obs,
             seed = fold_seed),
        train_args
      ))

      # A fold cut off after some of its learners had finished: train_methods()
      # skips a learner whose tuning and fitted model are both saved in
      # fold_dir, and returns only the learners it fitted now. Load each
      # skipped learner's saved model and fit it again on the training part,
      # with the refit seed train_methods() used, which gives the saved model
      # again. Refitting, not predicting with the saved model, is needed for
      # TabPFN, whose saved model cannot predict in a new R session; for the
      # others it costs one fit. set_stand_in() gives the model this run's
      # preprocessing.learner_fallback, not that of the run that saved it.
      for (m in setdiff(names(methods), names(fold_learners))) {
        learner_file <- file.path(fold_dir, paste0(m, "_tuned_learner.rds"))
        learner <- tryCatch(readRDS(learner_file), error = function(e) {
          stop(sprintf("Outer fold %d: the saved model %s cannot be read (%s). Delete it and run again: the fold then refits %s from its saved tuning.",
                       i, learner_file, conditionMessage(e), m), call. = FALSE)
        })
        learner$unmarshal()   # MLP models are saved packed; for the others this does nothing
        set_stand_in(learner, train_args$learner_fallback)
        set_learner_seed(fold_seed, m, "refit")
        # Trained in place; glmnet's convergence warnings counted (see the
        # top of this function).
        refit_run <- count_glmnet_convergence_warnings(learner$train(fold_train))
        glmnet_convergence_counts[[m]] <- glmnet_convergence_counts[[m]] + refit_run$count
        fold_learners[[m]] <- learner
      }
      # Predict the fold's test part with each learner, then check its log
      # for answers of the majority-class stand-in (see "The majority-class
      # stand-in", R/tabflux_training_helpers.R): warned about and recorded
      # in the fold's stand_in.csv (fold_stand_in_flag(), below).
      preds <- list()
      stand_in_flags <- character()
      for (m in names(methods)) {
        rows_before <- log_rows(fold_learners[[m]])
        preds[[m]] <- fold_learners[[m]]$predict(fold_test)
        stand_in_flags[[m]] <- fold_stand_in_flag(fold_learners[[m]], rows_before, m, fold_dir, fold_test$nrow)
      }
    } else {
      # Not nested: the settings and taxa chosen on all training data. Cut
      # both parts to the selected taxa, refit, predict.
      if (!is.null(selected_feats)) {
        fold_train$select(selected_feats)
        fold_test$select(selected_feats)
      }
      n_features_used <- length(fold_train$feature_names)
      # Each learner is a copy of the final model, with the stand-in that
      # step 14 gave it (set_stand_in()), refit with its own seed in this
      # fold. Its log is checked right after its prediction, as in the nested
      # branch above, because the copy is not kept.
      preds <- list()
      stand_in_flags <- character()
      for (m in names(methods)) {
        learner <- learners_best[[m]]$clone(deep = TRUE)
        set_learner_seed(fold_seed, m, "refit")   # the learner's own seed in this fold, see above
        # Trained in place; glmnet's convergence warnings counted (see the
        # top of this function).
        refit_run <- count_glmnet_convergence_warnings(learner$train(fold_train))
        glmnet_convergence_counts[[m]] <- glmnet_convergence_counts[[m]] + refit_run$count
        rows_before <- log_rows(learner)
        preds[[m]] <- learner$predict(fold_test)
        stand_in_flags[[m]] <- fold_stand_in_flag(learner, rows_before, m, fold_dir, fold_test$nrow)
      }
    }

    # evaluation.prior_correction: each prediction's label becomes the class
    # with the largest probability divided by its frequency in THIS fold's
    # training part (apply_prior_correction(), training helpers). Label
    # scores (accuracy, balanced accuracy, ...) use these labels; the
    # probabilities are not changed. Applying it twice gives the same labels,
    # so predictions read back from disk (saved after it) get the same rule
    # as fresh ones.
    if (isTRUE(prior_correction)) {
      train_truth <- task$truth(outer_resampling$train_set(i))
      preds <- lapply(preds, apply_prior_correction, train_truth = train_truth)
    }

    # Save each learner's predictions of this fold (also those just read
    # back) and add its row to the results. write_complete_file()
    # (R/tabflux_config_helpers.R) writes under a temporary name and renames
    # once complete: a run stopped during a save leaves the earlier file or
    # none, never one cut short, which would pass the resume check above and
    # stop the rerun with "error reading from connection".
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
    # design.csv: what these predictions were made with, for the checks of
    # a later rerun, one row per setting: "evaluation.nested" ("true" or
    # "false", the design check), "data_fingerprint" and "class_order" (the
    # data check, check_saved_fold_data()). Written after the predictions,
    # also for a fold read back (it was just checked).
    fold_record <- data.frame(
      setting = c("evaluation.nested", "data_fingerprint", "class_order"),
      value = c(tolower(isTRUE(nested)), data_fingerprint, class_order)
    )
    write_complete_file(utils::write.csv, fold_record,
                        file.path(fold_dir, "design.csv"), row.names = FALSE)
    # The fold's row of fold_info and its learners' rows of stand_in.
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

  # One line per method for glmnet's convergence warnings of the refits in
  # the folds (nothing for a method without any).
  for (m in names(methods)) {
    report_glmnet_convergence(m, "outer folds, refit", glmnet_convergence_counts[[m]])
  }

  # One table each, with the rows of every fold.
  list(
    results = data.table::rbindlist(results),
    fold_info = do.call(rbind, fold_info),
    stand_in = do.call(rbind, stand_in_rows)
  )
}

# The stand-in flag of one learner and fold (column stand_in of
# metrics/fold_metrics.csv), from what the stand-in answered for
# (report_stand_in_answer(), training helpers): NULL (no answer) -> "none";
# samples "all" -> "all samples"; "missing" (the samples the learner returned
# without probabilities, some or all) -> "samples without probabilities".
stand_in_flag <- function(answer) {
  if (is.null(answer)) return("none")
  if (answer$samples == "all") "all samples" else "samples without probabilities"
}

# After one learner predicted an outer fold's test part: did the
# majority-class stand-in answer? Warns and records it in the fold's
# stand_in.csv, or records "none" (report_stand_in_answer(),
# R/tabflux_training_helpers.R). run_outer_evaluation() calls it before the
# prediction is saved, so saved predictions always come with their record,
# one row per learner.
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

# The stand-in flags of a fold read back from disk, from the stand_in.csv
# saved with its predictions (record_stand_in(), training helpers): each
# learner's row with `where` "test part", whose `answered` is "none" or what
# the stand-in answered for, starting with "all" ("all 12 samples") or not
# ("the samples returned without probabilities ...").
# Input:  fold_dir - the fold's folder; method_names - the learners.
# Output: a named character vector, one flag per learner, as stand_in_flag()
#         gives, or "not recorded" when the learner has no row or the folder
#         has no stand_in.csv (predictions saved without the record).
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

# A fold read back from disk: warn again about each answer of the stand-in
# recorded in its stand_in.csv (its test part and, in a nested fold, its
# tuning), as when the fold was computed, so the report of a resumed run
# says the same. Called by run_outer_evaluation(); the file is not changed.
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
# tracebacks). When train_methods() starts its parallel workers, the future
# package serialises (turns into bytes) and hashes the calling context, that
# copy included. On a fold of a few thousand samples the copy passes R's
# 2 GB limit for a single vector and the run dies with "long vectors not
# supported yet", while the same call written by hand works. Calling by NAME
# from an environment records only the names.
#
# Input:  fun  - the function to call (run_outer_evaluation() passes
#                train_methods());
#         args - a fully named list of its arguments.
# Output: whatever fun returns.
call_by_name <- function(fun, args) {
  if (is.null(names(args)) || any(!nzchar(names(args)))) {
    stop("call_by_name(): every argument must be named.")
  }
  # Put the values in an environment and build the call from their names:
  # fun(task_train = task_train, ...), evaluated in that environment.
  arg_env <- list2env(args, parent = parent.frame())
  the_call <- as.call(c(list(fun), lapply(names(args), as.name)))
  names(the_call) <- c("", names(args))
  eval(the_call, envir = arg_env)
}

# The stop message for a fold folder whose saved files were made for other
# samples than the fold uses now (the resume check in run_outer_evaluation()
# and check_saved_fold_tuning(), below).
# Input:  fold_index - the fold's number;
#         saved_what - what was found: "predictions" or "tuning files";
#         fold_dir   - the fold's folder.
# Output: one string, the text the run stops with.
moved_fold_message <- function(fold_index, saved_what, fold_dir) {
  sprintf(paste(
    "Outer fold %d: the %s saved in %s were made for other samples than this fold uses now.",
    "This happens when the run folder was written by TabFlux 1.6.0 or earlier, or",
    "before a change that moves samples between the folds (execution.seed, evaluation.outer,",
    "evaluation.outer_folds, evaluation.test_split, dataset.group, or samples added or removed).",
    "Use a new run folder: change dataset.version and run again."
  ), fold_index, saved_what, fold_dir)
}

# Stop when a fold folder holds a tuning made on other samples.
#
# Why: a run stopped in the middle of a nested fold can leave a learner's
# tuning (<method>_tuned_instance.rds) without predictions. The check of
# saved predictions in run_outer_evaluation() then has nothing to compare,
# and train_methods() would reuse the setting tuned on the samples the fold
# trained on when the file was written. If the folds have moved since, that
# tuning may have seen the samples this fold now holds out.
# Called by run_outer_evaluation() before it tunes a nested fold.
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
    # the saved tuning keeps the task it tuned on, and with it the row ids
    tuned_on <- sort(as.integer(saved_instance$objective$task$row_ids))
    if (length(tuned_on) > 0 && !identical(tuned_on, trains_on_now)) {
      stop(moved_fold_message(fold_index, "tuning files", fold_dir), call. = FALSE)
    }
  }
  invisible(NULL)
}

# An inner resampling in words, for check_saved_inner_folds() (below): its
# scheme (the evaluation.inner value it comes from), whether its folds hold
# out whole groups (dataset.group), and its fold count and repeats. Two
# resamplings with the same text draw their folds the same way. Examples:
# "cv over groups, 8 folds", "repeated_cv, 5 folds x 3 repeats", "loo over
# groups, one group per fold", "loo, one sample per fold", and "a single fit
# on the training rows" for TabPFN's one fixed setting ("insample").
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
# saved is skipped as a whole. Without this check, a tuning saved before a
# change of evaluation.inner, evaluation.inner_folds or
# evaluation.inner_repeats would be reused without a word, and the final
# models and the estimate would come from another inner resampling than the
# config names. The saved tuning keeps the resampling it used and the task
# it tuned on (with the group role of dataset.group), so the two can be
# compared before anything is reused.
# The comparison is on how the folds are drawn (inner_resampling_text(),
# above), not on which samples each fold holds: other folds from another
# execution.seed or other samples are left to the check on the outer folds
# (moved_fold_message(), above), which stops such a rerun in step 14.
# Input:  saved_instance - the tuning read back from <method>_tuned_instance.rds;
#         resampling     - the inner resampling this run gives the learner on
#                          this training part (inner_resampling_for_method(),
#                          training helpers, then fit_inner_folds_to_groups(),
#                          above), or "insample" for TabPFN's single fit;
#         task           - the training part this run tunes on;
#         method         - the learner's short name;
#         instance_file  - the path of the saved tuning, for the message.
# Output: nothing; stops with a message that names the learner, the file,
#         both resamplings and what to do (the same advice as every other
#         rerun stop: new_run_folder_advice(), R/tabflux_config_helpers.R).
#         A saved tuning that does not keep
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
    "was written by an earlier TabFlux version. %s"
  ), method, stand_in_label(dirname(instance_file), "tuning"), run_folder_file_label(instance_file),
  saved_text, text_now, new_run_folder_advice()), call. = FALSE)
}

# A fingerprint of the data a task holds: one short text that changes when
# any sample, class label, group or taxon value changes.
# Why: a rerun into an existing run folder reuses the tunings and the outer
#   folds' predictions saved there. When the data changed since (other input
#   files, or other preprocessing.feat_to_keep, samples_to_keep,
#   normalization, pseudocount or relative_to), the held-out samples can be
#   the same while every value differs, and the old scores would be reported
#   as this run's. Comparing fingerprints catches that
#   (check_saved_tuning_data(), check_saved_fold_data(), below).
# What goes in: the row ids (which sample is which row), each sample's class
#   as text, its group (dataset.group) as text, and every taxon's values,
#   taxa sorted by name so their order in the table does not matter.
# What is left out on purpose: the order of the classes, which
#   dataset.positive_class sets. It is compared on its own, so that a stop
#   can name it as the cause. mlr3's own task$hash is not used: mlr3 works it
#   out the first time it is asked for and then keeps it, so whether it
#   includes the class order depends on where in the steps that happened.
# Input:  task - an mlr3 classification task (the training part of a run or
#         of an outer fold).
# Output: one string, a hash (mlr3misc::calculate_hash(), installed with
#   mlr3): the same data give the same string in every R session.
task_data_fingerprint <- function(task) {
  target_col <- task$target_names
  group_cols <- task$col_roles$group
  taxon_cols <- sort(task$feature_names)
  task_table <- task$data(cols = c(target_col, group_cols, taxon_cols))
  # Classes and groups as plain text: a factor would also carry its list of
  # levels, whose order is not part of the data.
  for (col in c(target_col, group_cols)) {
    task_table[[col]] <- as.character(task_table[[col]])
  }
  mlr3misc::calculate_hash(task$row_ids, task_table)
}

# The order of a task's classes, as text ("yes;no"). For two classes the
# first is the positive class (dataset.positive_class): recall, precision,
# F1 and PR-AUC refer to it. Saved in each outer fold's design.csv and
# compared by check_saved_fold_data() (below).
# Input: task. Output: one string.
task_class_order <- function(task) {
  paste(task$class_names, collapse = ";")
}

# Stop when a saved tuning was made on other data, or with the classes in
# another order, than the training part this run tunes on.
# Why: train_methods() (R/tabflux_training_helpers.R) reuses a saved tuning
#   (<method>_tuned_instance.rds) and, when it is there, the saved model
#   (<method>_tuned_learner.rds). A tuning made on other data (see
#   task_data_fingerprint(), above) would give this run another run's model
#   and settings without a word. A tuning made with the classes in another
#   order (dataset.positive_class changed) is stopped too: some learners
#   (xgboost, TabPFN) fit differently with another class order, so the saved
#   model is not the one this run would make.
# The saved tuning keeps the task it tuned on ($objective$task), so both are
# compared on what they hold. The check reads only; it draws no random
# numbers.
# Input:  saved_instance - the tuning read back from <method>_tuned_instance.rds;
#         task           - the training part this run tunes on;
#         method         - the learner's short name;
#         instance_file  - the path of the saved tuning, for the message.
# Output: nothing; stops with a message that names the learner, the file, the
#   cause and what to do (new_run_folder_advice(),
#   R/tabflux_config_helpers.R). A saved tuning that keeps no task is left
#   alone. Called by train_methods() right after check_saved_inner_folds()
#   (above).
check_saved_tuning_data <- function(saved_instance, task, method, instance_file) {
  saved_task <- saved_instance$objective$task
  if (is.null(saved_task)) return(invisible(NULL))
  where <- sprintf("%s, %s", method, stand_in_label(dirname(instance_file), "tuning"))
  file_label <- run_folder_file_label(instance_file)

  if (!identical(task_data_fingerprint(saved_task), task_data_fingerprint(task))) {
    stop(sprintf(paste(
      "%s: the saved tuning (%s) was made on other data (%d samples, %d taxa) than this run",
      "uses (%d samples, %d taxa), or on the same samples and taxa with other values, classes",
      "or groups. This happens after a change of the input files, of evaluation.test_split,",
      "dataset.group or execution.seed, or of preprocessing settings such as feat_to_keep,",
      "samples_to_keep, normalization, pseudocount or relative_to. %s"
    ), where, file_label, saved_task$nrow, length(saved_task$feature_names),
    task$nrow, length(task$feature_names), new_run_folder_advice()), call. = FALSE)
  }

  saved_order <- paste(saved_task$class_names, collapse = ", ")
  order_now <- paste(task$class_names, collapse = ", ")
  if (!identical(saved_order, order_now)) {
    stop(sprintf(paste(
      "%s: the saved tuning (%s) was made with the classes in another order (%s) than this run",
      "uses (%s): dataset.positive_class changed since it was saved. For two classes the first",
      "is the positive class, and some learners (xgboost, TabPFN) fit differently with another",
      "order. %s"
    ), where, file_label, saved_order, order_now, new_run_folder_advice()), call. = FALSE)
  }
  invisible(NULL)
}

# Stop when an outer fold's saved predictions were made on other data, or
# with the classes in another order, than this run's.
# Why: run_outer_evaluation() (above) reuses a fold's saved predictions
#   when they hold out the samples the fold holds out now. Other values on
#   the same samples (other input files, other preprocessing) pass that
#   check, and their old scores would be reported as this run's. A change
#   of dataset.positive_class passes it too, and the saved predictions keep
#   the old class order: recall, precision, F1 and PR-AUC would be those of
#   the other class, under this run's class name.
# Where it is read from: the fold's design.csv, which run_outer_evaluation()
#   writes with the predictions: rows "data_fingerprint"
#   (task_data_fingerprint() of the task the folds were drawn on) and
#   "class_order" (task_class_order()). A fold folder without them was saved
#   before TabFlux kept this record: whether its predictions belong to this
#   run's data cannot be told, so the run stops too.
# Input:  fold_dir         - the fold's folder (outer_fold_NN);
#         fold_index       - the fold's number, for the message;
#         data_fingerprint - task_data_fingerprint() of this run's task;
#         class_order      - task_class_order() of this run's task.
# Output: nothing; stops with a message that names the fold, the cause and
#   what to do. Called by run_outer_evaluation() for every fold it would
#   skip, after the design check (other_design_message(), below).
check_saved_fold_data <- function(fold_dir, fold_index, data_fingerprint, class_order) {
  fold_folder <- paste0(basename(fold_dir), "/")
  record_file <- file.path(fold_dir, "design.csv")
  record <- NULL
  if (file.exists(record_file)) {
    record <- tryCatch(utils::read.csv(record_file, colClasses = "character"),
                       error = function(e) NULL)
  }
  saved_fingerprint <- record$value[record$setting == "data_fingerprint"]
  saved_order <- record$value[record$setting == "class_order"]

  if (length(saved_fingerprint) != 1 || length(saved_order) != 1) {
    stop(sprintf(paste(
      "Outer fold %d: the predictions saved in %s have no record of the data they were made on",
      "(no data_fingerprint and class_order rows in its design.csv): they were saved before TabFlux",
      "kept this record, so whether they belong to this run's data cannot be told. Use a new run",
      "folder: change dataset.version (in quotes, e.g. \"2\") and run again. To compute the folds",
      "again in this run folder instead, delete its outer_fold_*/ folders (the final models can stay)."
    ), fold_index, fold_folder), call. = FALSE)
  }
  if (!identical(saved_fingerprint, data_fingerprint)) {
    stop(sprintf(paste(
      "Outer fold %d: the predictions saved in %s were made on other data than this run uses",
      "(other samples, taxa, values, classes or groups). This happens after a change of the input",
      "files, of evaluation.test_split, dataset.group or execution.seed, or of preprocessing",
      "settings such as feat_to_keep, samples_to_keep, normalization, pseudocount or relative_to. %s"
    ), fold_index, fold_folder, new_run_folder_advice()), call. = FALSE)
  }
  if (!identical(saved_order, class_order)) {
    stop(sprintf(paste(
      "Outer fold %d: the predictions saved in %s were made with the classes in another order (%s)",
      "than this run uses (%s): dataset.positive_class changed since they were saved. Reused,",
      "their recall, precision, F1 and PR-AUC would be those of the other class. %s"
    ), fold_index, fold_folder, gsub(";", ", ", saved_order, fixed = TRUE),
    gsub(";", ", ", class_order, fixed = TRUE), new_run_folder_advice()), call. = FALSE)
  }
  invisible(NULL)
}

# The evaluation design an outer fold's saved predictions were made with:
# by a nested run (selection and tuning inside the fold) or by a run with
# evaluation.nested false (the final models refit on the fold's training
# part).
# Why: both designs save predictions of the same held-out samples under the
# same file names, so the resume check cannot tell them apart; a rerun with
# the other evaluation.nested setting would report the other design's
# estimate as its own. run_outer_evaluation() stops such a rerun
# (other_design_message(), below).
# Where it is read from:
#   - the fold's design.csv, which run_outer_evaluation() writes with the
#     predictions (setting "evaluation.nested", value "true" or "false");
#   - without a readable design.csv, from what the fold folder holds: a
#     nested run saves a tuning of every learner
#     (<method>_tuned_instance.rds) next to its predictions, a run with
#     evaluation.nested false saves none. Tunings of only some learners tell
#     nothing: a nested run cut off inside the fold leaves those of the
#     learners it finished, and a rerun with evaluation.nested false may
#     have refit the fold next to them (it keeps the tunings). Such a fold
#     stops a rerun with either setting (NA).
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
  # No readable design.csv: judge by the saved tunings (see above).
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

# The stop message for an outer fold whose saved predictions were made by
# the other evaluation design than this run's, or by a design that cannot be
# told (saved_fold_design() gives NA): the design check in
# run_outer_evaluation(). Two forms: design unknown, or design different.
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
