# =============================================================================
# Feature selection helpers (R/tabflux_selection_helpers.R)
# =============================================================================
# Why: taxon tables hold far more taxa than samples, and many taxa carry no
#   class signal. Feature selection keeps a small set of taxa that predicts
#   the class about as well as all of them; fewer taxa at near-equal accuracy
#   tend to generalise better and are easier to read. It is one function so
#   that the same code runs on all training samples (the final models) and,
#   with evaluation.nested: true, again inside every outer fold on that
#   fold's training part alone: the fold's test samples then play no part in
#   choosing the taxa, so the selection does not inflate the outer scores.
#   Both modes use RFE (recursive feature elimination: drop the taxa a model
#   ranks least important, score the smaller set by cross-validation (CV),
#   repeat). The mode follows the number of training samples:
#     - simple (more than 10): a prefilter keeps the taxa with the highest
#       information gain (how much a taxon's abundance tells about the
#       class), then random forest RFE; keeps the smallest subset within one
#       standard error of the best CV balanced accuracy (the one-SE rule);
#     - ensemble (10 or fewer): four learners each run RFE on 50 random 80%
#       subsamples; a vote over the 200 runs, weighted by their balanced
#       accuracy, picks the taxa.
# Used by: step 11 (scripts/steps/11_feature_selection.R) for the final
#   models; run_outer_evaluation() (R/tabflux_evaluation_helpers.R, step 14)
#   in every outer fold when evaluation.nested is true. Both call it only
#   with preprocessing.selecting: true (the default). Sourced in step 02;
#   tested by tests/test_selection_helpers.R.
# Main functions:
#   select_features() - the whole selection on one training task; its simple
#     mode uses make_fs_prefilter_budget() and make_fs_subset_sizes().
# =============================================================================

# How many taxa the information-gain prefilter keeps for RFE (simple mode of
# select_features()). p = number of taxa, n = number of training samples.
# Keeps the largest of min_keep (500), 5 x n and 1% of p, capped at max_keep
# (2,500) and at p itself, so RFE never starts from more taxa than it can
# score in reasonable time.
make_fs_prefilter_budget <- function(p, n, min_keep = 500L, max_keep = 2500L,
                                     keep_frac = 0.01) {
  budget <- max(
    as.integer(min_keep),
    as.integer(ceiling(5 * n)),
    as.integer(ceiling(keep_frac * p))
  )
  as.integer(min(p, max_keep, budget))
}

# The subset sizes RFE scores in simple mode of select_features(), largest
# first: coarse steps as fractions of `start` (the prefiltered taxa count:
# 100%, 85%, 70% ... 16%) merged with a fixed fine ladder (400, 300, 250 ...
# 3, 2), keeping only sizes from `start` down to `stop` (the smallest subset
# allowed). With start <= stop it returns stop alone. The result goes
# straight into fs("rfe", subset_sizes = ...).
make_fs_subset_sizes <- function(start, stop) {
  if (start <= stop) return(as.integer(stop))
  
  coarse <- unique(as.integer(round(start * c(1, 0.85, 0.70, 0.55, 0.40, 0.30, 0.22, 0.16))))
  fine <- c(400L, 300L, 250L, 200L, 175L, 150L, 125L, 100L,
            80L, 60L, 50L, 40L, 30L, 25L, 20L, 15L, 12L, 10L,
            8L, 6L, 5L, 4L, 3L, 2L)
  
  sizes <- sort(unique(c(coarse, fine, stop)), decreasing = TRUE)
  sizes[sizes <= start & sizes >= stop]
}

# Select the taxa on one training task and cut the task(s) to them.
# Input:  task_train – mlr3 task with every candidate taxon: a deep clone of
#                      step 09's task_train_base, or an outer fold's
#                      training part. Cut in place (mlr3 tasks are shared,
#                      not copied, when passed on), hence the fresh copy.
#         task_test  – optional task cut to the same taxa (internal test set
#                      or the fold's test part; NULL if none). It plays no
#                      part in choosing them.
#         seed, num_threads – execution.seed, execution.num_threads (step 03)
#         out_dir    – folder for the records: the run's metrics folder (final
#                      models) or an outer fold's folder (outer_fold_01, ...)
#         num_col    – fewer columns than this (taxa + class column): RFE may
#                      go down to 2 taxa, otherwise to 10
#         num_row    – this many training samples or fewer: ensemble mode
#         prior_correction – evaluation.prior_correction: simple mode ranks
#                      subsets by the class-prior corrected balanced accuracy
# Output: list(selected_feats = the kept taxa, task_train, task_test = the
#         tasks cut to them, task_test NULL if none was given). Writes
#         <out_dir>/selected_features.csv and, in ensemble mode,
#         feature_selection_stability.csv: records for the user, no step
#         reads them.
# Stops on grouped data (dataset.group) with a single group for training;
#   in ensemble mode also on three or more classes (svm_rfe), on grouped
#   data with fewer than 6 groups, and on data without groups where no class
#   has 6 or more training samples, e.g. 5 + 5 (explained at those blocks).
# Leaves R's random-number generator where the selection's draws ended, and
# the future plan at sequential.
select_features <- function(task_train, task_test = NULL, seed, num_threads, out_dir,
                            num_col = 100L, num_row = 10L, prior_correction = FALSE) {
  # Grouped data (dataset.group): every CV fold below holds out whole groups.
  # A training part with a single group cannot be split that way (the fold
  # holding it out leaves no sample to fit on), and mlr3 would stop later
  # with "No observations", which does not say why. That happens when the
  # data hold one group, or when evaluation.test_split (final models) or an
  # outer fold (e.g. evaluation.outer: lodo over two groups) leaves one group
  # for training. Stop here with advice instead. The tuning after selection
  # stops the same way (fit_inner_folds_to_groups(),
  # R/tabflux_evaluation_helpers.R); with selection on, this stop comes first.
  if (length(task_train$col_roles$group) > 0 &&
      length(unique(task_train$groups$group)) < 2) {
    # The folder says where this runs, and so what the user should change.
    fold_folder <- basename(out_dir)
    if (grepl("^outer_fold_[0-9]+$", fold_folder)) {
      # "outer_fold_02" -> ", outer fold 2", as in the other fold messages.
      where <- paste0(", ", sub("^outer_fold_0*", "outer fold ", fold_folder))
      advice <- paste("The outer fold leaves a single group for training (for example evaluation.outer: lodo over",
                      "two groups). Use data with more groups, or set evaluation.nested: false: the outer folds then",
                      "refit the final models, whose taxa were selected and settings tuned on all the groups,",
                      "instead of choosing their own.")
    } else {
      where <- ""
      advice <- paste("The data hold a single group, or evaluation.test_split leaves a single group for training.",
                      "Use data with more groups, or a smaller evaluation.test_split.")
    }
    stop(sprintf("Feature selection%s: the training part keeps a single group (dataset.group), so no fold can hold out a whole group and still leave samples to fit on. %s",
                 where, advice), call. = FALSE)
  }

  # Everything below runs one fit after another; the only parallel work is
  # the threads given to ranger and xgboost (set_threads(), below).
  future::plan(sequential)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # Candidate taxa before any prefilter, for the messages (ncol also counts
  # the class column).
  n_candidates <- task_train$ncol - 1L
  report_note("Feature selection starting from ", n_candidates, " candidate features.")

  # Restart the generator before the first random draw, so the CV splits,
  # subsamples and model fits depend only on the data and the seed, not on
  # what ran before. Both callers pass the run's seed (execution.seed), so the
  # final models and every outer fold select with seed + 1000.
  fs_seed <- as.integer(seed + 1000L)
  # Name the generator kind as well: set.seed() alone keeps the active kind,
  # and parallel back ends switch R to "L'Ecuyer-CMRG". From the same seed
  # the two kinds draw different CV splits and can keep different numbers of
  # taxa. tests/test_selection_helpers.R checks that the result does not
  # depend on the active kind.
  set.seed(fs_seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  report_note("Feature selection RNG seed reset to ", fs_seed)
  
  # Smallest subset RFE may reach: 2 taxa when the task has fewer than
  # num_col columns (taxa + class column), otherwise 10.
  if (task_train$ncol < num_col) {
    n_features = 2
  } else {
    n_features = 10
  }
  # Mode by number of training samples: "simple" (one random forest RFE)
  # above num_row; "ensemble" (200 RFE runs: four learners x 50 subsamples)
  # at num_row or fewer, where 200 runs are still affordable.
  if (task_train$nrow > num_row) {
    fs_method = "simple"
  } else {
    fs_method = "ensemble"
  }
  report_note("Feature selection mode: ", fs_method)
  
  # Callbacks = add-on routines that mlr3fselect runs at fixed points of the
  # search (https://mlr-org.com/gallery/technical/2025-01-12-efs/):
  #   svm_rfe         – rank taxa by the linear SVM's weights. Two classes
  #                     only: on three or more, ensemble mode stops with an
  #                     mlr3fselect error ("only works on binary
  #                     classification tasks")
  #   internal_tuning – xgboost builds its trees in rounds; early stopping ends
  #                     the fit once the score on a 20% validation split has
  #                     not improved for 10 rounds (early_stopping_rounds,
  #                     below); the best round gives nrounds (number of rounds)
  #   one_se_rule     – keep the smallest subset whose CV score is within one
  #                     standard error of the best; mlr3fselect takes the
  #                     standard error over the scores of all subsets tried
  svm_rfe = clbk("mlr3fselect.svm_rfe")
  
  # Search space of xgboost's internal tuning: nrounds up to max_nrounds,
  # set by early stopping. Each CV fold stops at its own best nrounds; aggr
  # merges them into the single value used for the final fit on the kept
  # taxa (their mean), which then runs without a validation split.
  max_nrounds = 500
  internal_ss = ps(nrounds = p_int(
    upper = max_nrounds,
    aggr = function(x)
      as.integer(mean(unlist(x)))
  ))
  xgb_clbk = clbk("mlr3fselect.internal_tuning", internal_search_space = internal_ss)
  
  one_se_clbk = clbk("mlr3fselect.one_se_rule")
  
  # The learners that drive the elimination. RFE drops the taxa a learner
  # ranks least important, so each needs an importance measure: decision
  # tree, random forest, linear SVM (via svm_rfe), xgboost (gain). Simple
  # mode uses the forest alone, ensemble mode all four. Forest importance:
  # "impurity" (how much splits on a taxon purify the tree nodes) is fast;
  # "permutation" (accuracy lost when the taxon's values are shuffled) is
  # slower but less biased toward taxa with many distinct values, such as
  # abundant ones.
  fs_rpart <- lrn("classif.rpart")
  fs_ranger <- lrn(
    "classif.ranger",
    importance = if (fs_method == "simple") "impurity" else "permutation",
    # probabilities, needed to score subsets with the class-prior corrected
    # decision (evaluation.prior_correction), as the tuning and scoring do
    predict_type = if (isTRUE(prior_correction)) "prob" else "response"
  )
  fs_svm <- lrn("classif.svm", type = "C-classification", kernel = "linear")
  fs_xgboost <- lrn("classif.xgboost", nrounds = max_nrounds, early_stopping_rounds = 10)
  # 20% of each xgboost fit's samples are held out for its early stopping.
  set_validate(fs_xgboost, 0.2)
  # ranger and xgboost each get ceiling(num_threads / 5) threads
  # (num_threads = execution.num_threads). The fifth is a fixed choice, not
  # derived from the data or the config; under plan(sequential) nothing else
  # runs alongside, so it only sets how fast the selection runs.
  set_threads(fs_ranger, n = ceiling(num_threads / 5))
  set_threads(fs_xgboost, n = ceiling(num_threads / 5))
  
  # Short learner ids: ensemble_fselect() below picks each learner's
  # callbacks by id, so they must match the names of its callbacks list.
  # The list of all four is for ensemble mode; simple mode uses fs_ranger.
  fs_rpart$id <- "rpart"
  fs_ranger$id <- "rf"
  fs_svm$id <- "svm"
  fs_xgboost$id <- "xgboost"
  
  learners = list(fs_rpart, fs_ranger, fs_svm, fs_xgboost)
  
  # Simple mode: draw the CV folds, prefilter the taxa on the training task
  # only, then set up RFE. The tasks are already numeric without missing
  # values, so no imputation or encoding is needed before the filter.
  if (fs_method == "simple") {
    # Five CV folds, but never more than the data can fill and never fewer
    # than 2. Grouped data (dataset.group) are split by whole groups, so 3
    # studies give at most 3 folds; more would leave empty folds, and the run
    # would die later with "DataBackend did not return the queried rows
    # correctly". Without groups the rarest class sets the limit (same rule as
    # cap_folds() in R/tabflux_evaluation_helpers.R). Drawn once, so every
    # subset size is scored on the same folds.
    fs_group_count <- if (length(task_train$col_roles$group))
      length(unique(task_train$groups$group)) else NA_integer_
    fs_class_min <- min(table(task_train$truth()))
    fs_folds <- max(2L, min(5L, if (is.na(fs_group_count)) as.integer(fs_class_min) else fs_group_count))
    if (fs_folds < 5L) {
      report_note("Feature-selection resampling reduced to ", fs_folds,
              " folds (", if (is.na(fs_group_count)) "rarest class" else "number of groups", ").")
    }
    fs_resampling <- rsmp("cv", folds = fs_folds)
    fs_resampling$instantiate(task_train)

    # Information-gain prefilter (how much knowing a taxon's abundance
    # reduces uncertainty about the class): RFE starts from at most 2,500
    # taxa (make_fs_prefilter_budget()). Scored once on the whole training
    # task, not inside each CV fold.
    fs_prefilter_max <- make_fs_prefilter_budget(
      p = task_train$ncol - 1L,
      n = task_train$nrow
    )

    fs_prefilter <- flt("information_gain")
    fs_prefilter$calculate(task_train)
    prefilter_scores <- sort(fs_prefilter$scores, decreasing = TRUE, na.last = NA)
    prefilter_feats <- head(names(prefilter_scores), fs_prefilter_max)
    task_train$select(prefilter_feats)
    if (!is.null(task_test)) task_test$select(prefilter_feats)  # keep train/test feature sets aligned
    
    # The subset sizes RFE scores, from all prefiltered taxa down to
    # n_features (make_fs_subset_sizes()).
    fs_subset_sizes <- make_fs_subset_sizes(
      start = length(prefilter_feats),
      stop = n_features
    )
    
    # recursive = FALSE: the taxa are ranked once, by the forest's importance
    # on all prefiltered taxa (mean rank over the CV folds), and each smaller
    # subset keeps the top of that one ranking. Every subset is still refit
    # and scored by CV.
    rfe = fs(
      "rfe",
      n_features = n_features,
      subset_sizes = fs_subset_sizes,
      recursive = FALSE
    )
    
    report_note(
      "Applied information-gain prefilter before RFE: keeping ",
      length(prefilter_feats), " of ", n_candidates,
      " features; subset sizes = ",
      paste(fs_subset_sizes, collapse = ", ")
    )
  } else {
    # Ensemble mode: classic recursive RFE, dropping 20% of the remaining
    # taxa per step and re-ranking on the smaller set, down to about
    # n_features.
    rfe = fs(
      "rfe",
      n_features = n_features,
      feature_fraction = 0.8,
      recursive = TRUE
    )
  }
  
  if (fs_method == "ensemble") {
    # Ensemble feature selection (EFS): 50 random 80% subsamples of the
    # training samples; on each, every learner runs its own RFE with 5-fold
    # CV inside the subsample (200 runs). Taxa that keep being selected
    # across subsamples and learners are the stable signal; those picked by
    # one learner on one draw are not. The 5 folds are not capped as in
    # simple mode, so each subsample must fill them, or mlr3 stops with
    # "DataBackend did not return the queried rows correctly": grouped data
    # need 6 or more groups (5 left in each 80% subsample); without groups
    # the folds are drawn class by class (step 09 makes the class the
    # stratum), so at least one class needs 6 or more training samples
    # (5 + 5 stops, 6 + 4 runs).
    fs_init_resampling <- rsmp("subsampling", repeats = 50, ratio = 0.8)
    fs_init_resampling$instantiate(task_train)
    
    # inner_measure (classif.ce = plain error rate, as in the mlr3 gallery
    # example linked above) scores the subsets inside each RFE. measure
    # (balanced accuracy, TabFlux's headline metric, here without the
    # class-prior correction) scores each finished run on the 20% of samples
    # its subsample left out: those scores make the Pareto front and the vote
    # weights below. Both are fixed choices.
    # store_benchmark_result = FALSE: the 200 fitted runs (models and
    # predictions) are not kept; only each run's kept taxa and scores are
    # used below.
    efs = ensemble_fselect(
      fselector = rfe,
      task = task_train,
      learners = learners,
      init_resampling = fs_init_resampling,
      inner_resampling = rsmp("cv", folds = 5),
      inner_measure = msr("classif.ce"),
      measure = msr("classif.bacc"),
      terminator = trm("none"),
      callbacks = list(
        rpart = list(one_se_clbk),
        rf = list(one_se_clbk),
        svm  = list(one_se_clbk, svm_rfe),
        xgboost  = list(one_se_clbk, xgb_clbk)
      ),
      store_benchmark_result = FALSE
    )
    
    # efs$result: one row per learner x subsample, with the kept taxa, their
    # number and the balanced accuracy reached. print(efs) shows subsample,
    # learner and number of taxa of each row.
    print(efs)
    
    # Plots for the report (inside a function a plot reaches the report only
    # when printed). Pareto front = for each number of taxa its best run, kept
    # when it scores better than every run with fewer taxa. The "estimated"
    # front fits a linear model of the score on 1 / number of taxa to the
    # front's points.
    print(autoplot(efs, type = "performance", theme = theme_minimal(base_size = 14))) # score of each learner's runs
    print(autoplot(efs, type = "n_features", theme = theme_minimal(base_size = 14))) # number of taxa each learner kept
    print(autoplot(efs, type = "pareto", theme = theme_minimal(base_size = 14))) # Pareto front: score against number of taxa
    print(
      autoplot(
        efs,
        type = "pareto",
        pareto_front = "estimated",
        theme = theme_minimal(base_size = 14)
      ) + scale_color_brewer(palette = "Set1") + labs(title = "Estimated Pareto front")
    ) # the estimated front
    
    # Knee point of the estimated front (the point farthest from the straight
    # line between its two ends): beyond it, more taxa buy little accuracy. It
    # sets how many taxa the vote below keeps. The NA branch (median number of
    # taxa over all runs) does not run with mlr3fselect 1.7.0 (the version in
    # the TabFlux image): when the Pareto front is a single run (a run with
    # the fewest taxa scores at least as well as every other run, common when
    # each run is scored on about 2 samples), the estimated front is flat, and
    # mlr3fselect warns and returns 1, so the vote keeps a single taxon.
    kp = efs$knee_points(type = "estimated")
    if (is.na(kp$n_features)) {
      median_feats = median(efs$result$n_features, na.rm = TRUE)
      report_note("Estimated knee point is NA; using the median feature count = ",
              median_feats)
      n_feat = median_feats
    } else {
      n_feat = kp$n_features
      report_note("Estimated knee point: ", n_feat, " features")
    }
    
    # Stability: mean pairwise Jaccard overlap of the taxa sets the runs kept
    # (1 = always the same taxa, 0 = no taxon shared), over all runs and per
    # learner. Low values mean the runs disagree, so single taxa should not
    # be over-read. Saved to feature_selection_stability.csv (columns scope,
    # jaccard).
    global_stab = efs$stability("jaccard", global = TRUE) # all 200 runs together
    report_note("Global stability (Jaccard): ", global_stab)
    per_learner_stab = efs$stability("jaccard", global = FALSE) # each learner's 50 runs
    print(per_learner_stab) # higher = more stable
    readr::write_csv(
      data.frame(scope = c("global", names(per_learner_stab)), jaccard = c(global_stab, unname(per_learner_stab))),
      file.path(out_dir, "feature_selection_stability.csv")
    )
    # Stability per learner, as a plot.
    print(autoplot(efs, type = "stability", theme = theme_minimal(base_size = 14)) + scale_fill_brewer(palette = "Set1"))
    
    # Consensus by approval voting: each run approves the taxa it kept, with
    # a weight equal to its balanced accuracy; the n_feat taxa with the most
    # weighted approvals are the final set (ties broken at random, from the
    # seed set above).
    consensus_av = efs$feature_ranking(
      method = "av",
      committee_size = n_feat,
      use_weights = TRUE
    )
    print(consensus_av)
    selected_feats = consensus_av$feature
  } else {
    # Simple mode: random forest RFE, each subset scored over the fs_folds CV
    # folds drawn above; the one-SE callback keeps the smallest subset within
    # one standard error of the best, and equal scores go to the smaller
    # subset (ties_method = "least_features").
    fs = fselect(
      fselector = rfe,
      task = task_train,
      learner = fs_ranger,
      resampling = fs_resampling,
      # With the class-prior correction on, subsets are ranked by the decision
      # rule the models are scored with (MeasureClassifBaccPrior,
      # R/tabflux_training_helpers.R). It keeps the id "classif.bacc", the
      # column the print below reads.
      measures = if (isTRUE(prior_correction)) MeasureClassifBaccPrior$new() else msr("classif.bacc"),
      terminator = trm("none"),
      callbacks = list(one_se_clbk),
      ties_method = "least_features"
    )
    
    # Show the kept subset and its CV balanced accuracy (every subset tried is
    # in fs$archive).
    print(as.data.table(fs$result)[, .(features, classif.bacc)])
    report_note(
      "One-SE rule selected ", fs$result$n_features[[1]],
      " features from the smallest subset within one standard error of the best score."
    )
    
    # The kept taxa.
    selected_feats = fs$result_feature_set
  }
  
  # Cut both tasks to the kept taxa (in place). The caller works with these
  # taxa only from here on; for the final models, step 18 (External Test
  # Set) aligns the external table to task_train$feature_names, so it
  # follows too.
  task_train$select(selected_feats)

  # Keep the test task's columns identical to the training task's.
  if (!is.null(task_test)) task_test$select(selected_feats)
  # Record of the kept taxa for the user; no step reads it.
  readr::write_csv(
    data.frame(feature = selected_feats),
    file.path(out_dir, "selected_features.csv")
  )

  list(
    selected_feats = selected_feats,
    task_train = task_train,
    task_test = task_test
  )
}
