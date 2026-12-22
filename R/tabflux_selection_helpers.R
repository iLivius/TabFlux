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
#     - simple (more than 10): a prefilter leaves out taxa with one value in
#       every training sample (e.g. no reads), ranks the others by
#       information gain (how much a taxon's abundance tells about the
#       class; equal gains by variance across the samples, highest first,
#       then by name) and keeps the top of that list, then random forest
#       RFE; keeps the smallest subset within one standard error of the best
#       CV balanced accuracy (the one-SE rule). The prefilter's budget and
#       the smallest subset RFE may reach are counted from the taxa left
#       after the constant ones, so adding empty or flat taxa cannot change
#       the pick. With fewer than 2 taxa left nothing is selected (all taxa
#       kept, with a warning); with no more than RFE's smallest subset, those
#       taxa are all kept without RFE (a note);
#     - ensemble (10 or fewer): four learners (three on more than two
#       classes) each run RFE on 50 random 80% subsamples; a vote over the
#       runs, weighted by their balanced accuracy, picks the taxa.
# Used by: step 11 (scripts/steps/11_feature_selection.R) for the final
#   models; run_outer_evaluation() (R/tabflux_evaluation_helpers.R, step 14)
#   in every outer fold when evaluation.nested is true. Both call it only
#   with preprocessing.selecting: true (the default). Sourced in step 02;
#   tested by tests/test_selection_helpers.R. Its warnings take their advice
#   from class_change_advice() and advice_sentence() in
#   R/tabflux_training_helpers.R (also sourced in step 02).
# Main functions:
#   select_features() - the whole selection on one training task; its simple
#     mode uses make_fs_prefilter_budget(), rank_prefilter_taxa(),
#     make_fs_subset_sizes() and selection_folds_without_class(); its
#     ensemble mode (no prefilter) ensemble_inner_folds() and
#     ensemble_committee_size().
# =============================================================================

# How many taxa the information-gain prefilter keeps for RFE (simple mode of
# select_features()). p = number of taxa (select_features() passes the usable
# taxa: those that are not constant, rank_prefilter_taxa() below),
# n = number of training samples.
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

# The ranked list the information-gain prefilter cuts for RFE (simple mode of
# select_features()), and the counts its report note gives.
# Why: when fewer taxa than the budget have information gain above 0, the
#   budget is filled with taxa of gain 0. mlr3filters orders equal scores at
#   random, so which gain-0 taxa entered RFE used to be a random draw that
#   changed with the number of empty or flat taxa in the table, and so did
#   the size RFE kept. Here:
#   - taxa with one value in every training sample (constant: no reads in
#     any of them, or the same value everywhere) are left out first. They
#     cannot separate any samples, so they have nothing to offer RFE;
#   - the rest are ranked by gain, highest first. Taxa with gain 0 stay in:
#     the gain is computed on abundances cut into a few bins, and a weak but
#     real signal can come out as 0, so they still fill the budget;
#   - equal gains are ordered by variance across the training samples,
#     highest first: a taxon whose abundance moves more between samples is
#     more likely to carry a weak signal that the binned gain misses. (Name
#     order alone would favour taxa early in the alphabet, which means
#     nothing biologically.)
#   - equal gain and exactly equal variance (rare) are ordered by taxon
#     name, so the cut at the budget is the same on every run, whatever the
#     order of the taxa in the table. method = "radix" sorts names the same
#     way on every computer (capital letters before small ones; it ignores
#     the language settings of the R session).
# No budget here: select_features() counts the budget, and the smallest
#   subset RFE may reach, from n_usable (below), so that taxa left out as
#   constant cannot change either. It then keeps the top of `taxa`.
# "Constant" and the variance are judged on the values as the training task
#   holds them, after step 08's normalisation. A taxon with no reads in the
#   training samples is one value there under none, tss and tss_log, but not
#   under tss_clr, where each sample's mean shifts it (step 06 drops taxa
#   with no reads in any sample for that reason; within an outer fold some
#   can remain).
# Input:  feature_table - the training samples' taxon values, one column
#                         per candidate taxon (task_train$data(), in
#                         select_features());
#         gain_scores   - named numbers, one information gain per taxon (the
#                         scores of flt("information_gain") after
#                         $calculate()); NA, or a taxon without a score,
#                         counts as gain 0.
# Output: list(
#   taxa        - every usable taxon, ranked: highest gain first, equal
#                 gains by highest variance, then by name;
#   n_constant  - candidate taxa left out as constant;
#   n_usable    - candidate taxa that are not constant (the length of taxa);
#   n_with_gain - usable taxa with information gain above 0
# ) -> select_features(), which counts the budget and the smallest subset
#   from n_usable, cuts `taxa` at the budget and reports the counts.
rank_prefilter_taxa <- function(feature_table, gain_scores) {
  # 1. Find the constant taxa: one distinct value across the training rows.
  candidate_taxa <- names(feature_table)
  is_constant <- logical(length(candidate_taxa))
  for (k in seq_along(candidate_taxa)) {
    taxon_values <- feature_table[[candidate_taxa[k]]]
    is_constant[k] <- length(unique(taxon_values)) < 2
  }
  usable_taxa <- candidate_taxa[!is_constant]

  # 2. The gain of each usable taxon, in the same order; a missing gain
  # counts as 0.
  usable_gain <- unname(gain_scores[usable_taxa])
  usable_gain[is.na(usable_gain)] <- 0

  # 3. The variance of each usable taxon across the training samples, in the
  # same order (the tie-break for equal gains).
  usable_variance <- numeric(length(usable_taxa))
  for (k in seq_along(usable_taxa)) {
    usable_variance[k] <- var(feature_table[[usable_taxa[k]]])
  }

  # 4. Rank: gain from highest to lowest; for equal gains, variance from
  # highest to lowest; for equal gain and variance, taxon name. (The minus
  # signs turn "highest first" into the ascending order that order() uses.)
  rank_order <- order(-usable_gain, -usable_variance, usable_taxa, method = "radix")
  ranked_taxa <- usable_taxa[rank_order]

  list(
    taxa = ranked_taxa,
    n_constant = sum(is_constant),
    n_usable = length(usable_taxa),
    n_with_gain = sum(usable_gain > 0)
  )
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

# Where a selection runs, for its messages: ", outer fold 2" when out_dir is
# an outer fold's folder (outer_fold_02), "" for the final models (the run's
# metrics folder). Same wording as the other fold messages.
selection_place_text <- function(out_dir) {
  fold_folder <- basename(out_dir)
  if (!grepl("^outer_fold_[0-9]+$", fold_folder)) return("")
  paste0(", ", sub("^outer_fold_0*", "outer fold ", fold_folder))
}

# The number of inner CV folds of the ensemble mode (10 or fewer training
# samples), or a stop when the mode cannot run on this training part.
# Why: each of the ensemble's runs draws an 80 % subsample and splits it into
#   CV folds: whole groups with dataset.group, otherwise class by class (the
#   class is the stratum, step 09). Five folds need 5 groups, or a class with
#   5 samples, left in the subsample; with fewer a fold is empty and mlr3
#   stops with "DataBackend did not return the queried rows correctly",
#   which points at a wrong cause. So the folds follow what an 80 % subsample
#   keeps: round(0.8 x groups), or round(0.8 x samples of the largest class),
#   at most 5. Below 5 groups (or a largest class of 5) no fold count works:
#   xgboost also holds back a fifth of each fold's training part for its
#   early stopping, which then comes out empty. Using the largest class (not
#   the rarest) keeps 5 folds for every training part that ran before.
# Input:  task_train - the training task (grouped or stratified, step 09);
#         where      - selection_place_text(out_dir), for the messages.
# Output: the fold count (4 or 5); a note when it is 4. Stops with advice
#   when the training part is too small.
ensemble_inner_folds <- function(task_train, where = "") {
  grouped <- length(task_train$col_roles$group) > 0
  # What an 80 % subsample is split by: whole groups, or the samples of each
  # class (the largest class sets how many folds can be filled).
  if (grouped) {
    n_units <- length(unique(task_train$groups$group))
    units_text <- paste(n_units, "groups")
  } else {
    n_units <- as.integer(max(table(task_train$truth())))
    units_text <- paste("largest class", n_units, "samples")
  }
  if (n_units < 5) {
    # In an outer fold, larger training parts (fewer outer folds) or the
    # non-nested design also help.
    fold_advice <- if (nchar(where) > 0) ", fewer evaluation.outer_folds, or evaluation.nested: false" else ""
    # With dataset.group only the number of groups counts (the folds are
    # whole groups); without it, the size of the largest class.
    if (grouped) {
      need_text <- "needs 5 or more groups (dataset.group)"
    } else {
      need_text <- "needs a class with 5 or more training samples"
    }
    stop(sprintf("Feature selection%s: the training part has %d samples (%s). The small-sample mode (10 or fewer training samples) %s. Set preprocessing.selecting: false, or use more samples%s.",
                 where, task_train$nrow, units_text, need_text, fold_advice), call. = FALSE)
  }
  ens_folds <- min(5L, as.integer(round(0.8 * n_units)))   # 4 when n_units is 5, otherwise 5
  if (ens_folds < 5L) {
    report_note("Feature selection", where, " (small-sample mode): inner folds reduced to ", ens_folds,
                if (grouped) " (5 groups)." else " (largest class has 5 samples).")
  }
  ens_folds
}

# How many taxa the vote of the ensemble mode keeps (its committee size).
# Why: each ensemble run is scored on the ~20 % of samples its subsample left
#   out, 2 samples when there are 10, so its balanced accuracy is 0, 0.5 or
#   1 and the Pareto front (for each number of taxa its best run, kept when
#   it beats every run with fewer taxa) is often a single point. mlr3fselect
#   then fits a flat line through it and returns a knee of 1 taxon, with only
#   a warning in the log, and the vote would keep a single taxon. So look at
#   the front first: with fewer than two points there is no knee, and the
#   median subset size the runs chose is used instead (rounded: the vote
#   needs a whole number).
# Input:  efs - the ensemble result (mlr3fselect's ensemble_fselect()).
# Output: the committee size, a whole number; a note says how it was found.
ensemble_committee_size <- function(efs) {
  pareto_points <- efs$pareto_front()
  if (nrow(pareto_points) < 2) {
    n_feat <- as.integer(round(median(efs$result$n_features, na.rm = TRUE)))
    report_note("The Pareto front has a single point, so it has no knee; using the median subset size across runs = ",
                n_feat, " features")
  } else {
    # Knee point of the estimated front (the point farthest from the
    # straight line between its two ends): beyond it, more taxa buy little
    # accuracy.
    n_feat <- efs$knee_points(type = "estimated")$n_features
    report_note("Estimated knee point: ", n_feat, " features")
  }
  n_feat
}

# Folds of the simple mode whose training part lacks a class.
# Why: with dataset.group the CV folds hold out whole groups and are not
#   stratified, so a class found in one or a few groups can be missing from a
#   fold's training part. The random forest is then fitted there without it
#   and cannot predict it, so subset sizes are ranked partly on folds that
#   cannot give credit for it. Compared with the classes present in the
#   task's rows, not with its list of class names: an outer fold's training
#   task keeps the names of classes it lacks, and step 14 warns about those.
# Input:  task       - the selection's training task;
#         resampling - its CV folds, drawn (instantiated).
# Output: list(n_folds, folds_without_class, missing_classes).
selection_folds_without_class <- function(task, resampling) {
  task_classes <- unique(as.character(task$truth()))
  folds_without_class <- 0L
  missing_classes <- character(0)
  for (k in seq_len(resampling$iters)) {
    fold_classes <- unique(as.character(task$truth(rows = resampling$train_set(k))))
    not_in_fold <- setdiff(task_classes, fold_classes)
    if (length(not_in_fold) > 0) {
      folds_without_class <- folds_without_class + 1L
      missing_classes <- union(missing_classes, not_in_fold)
    }
  }
  list(n_folds = resampling$iters, folds_without_class = folds_without_class,
       missing_classes = sort(missing_classes))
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
#                      go down to 2 taxa, otherwise to 10. Simple mode counts
#                      the usable taxa only (not constant in the training
#                      samples), ensemble mode every candidate taxon
#         num_row    – this many training samples or fewer: ensemble mode
#         prior_correction – evaluation.prior_correction: simple mode ranks
#                      subsets by the class-prior corrected balanced accuracy
# Output: list(selected_feats = the kept taxa, task_train, task_test = the
#         tasks cut to them, task_test NULL if none was given). Writes
#         <out_dir>/selected_features.csv and, in ensemble mode,
#         feature_selection_stability.csv: records for the user, no step
#         reads them.
# Stops on grouped data (dataset.group) with a single group for training;
#   in ensemble mode also on grouped data with fewer than 5 groups, and on
#   data without groups where no class has 5 or more training samples
#   (ensemble_inner_folds()).
# Does not stop when too few taxa vary across the training samples (simple
#   mode): with fewer than 2 it keeps every candidate taxon, with a warning;
#   with no more than the smallest subset RFE may keep (2 below 99 usable
#   taxa with the default num_col), it keeps those taxa without RFE, with a
#   note.
# Random numbers: the generator is set to seed + 1000 at the start and, in
#   simple mode, again to seed + 1007 right after the prefilter (see there
#   why).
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
  # Step 09 already stops such designs (check_outer_fold_groups(), evaluation
  # helpers); this stop remains as a safety net, e.g. for a call by hand.
  if (length(task_train$col_roles$group) > 0 &&
      length(unique(task_train$groups$group)) < 2) {
    # The folder says where this runs, and so what the user should change.
    fold_folder <- basename(out_dir)
    if (grepl("^outer_fold_[0-9]+$", fold_folder)) {
      # "outer_fold_02" -> ", outer fold 2", as in the other fold messages.
      where <- paste0(", ", sub("^outer_fold_0*", "outer fold ", fold_folder))
      advice <- paste("The outer fold leaves a single group for training (for example two groups in all: lodo, or cv,",
                      "which gets one fold per group). Use data with more groups, or set evaluation.nested: false: the outer folds then",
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
  
  # Mode by number of training samples: "simple" (one random forest RFE)
  # above num_row; "ensemble" (200 RFE runs: four learners x 50 subsamples;
  # 150 on more than two classes, without the SVM) at num_row or fewer,
  # where that many runs are still affordable.
  if (task_train$nrow > num_row) {
    fs_method = "simple"
  } else {
    fs_method = "ensemble"
  }
  report_note("Feature selection mode: ", fs_method)
  
  # Callbacks = add-on routines that mlr3fselect runs at fixed points of the
  # search (https://mlr-org.com/gallery/technical/2025-01-12-efs/):
  #   svm_rfe         – rank taxa by the linear SVM's weights. Two classes
  #                     only (on three or more mlr3fselect stops: "only works
  #                     on binary classification tasks"), so on three or more
  #                     classes ensemble mode leaves the SVM out (below)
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
  # mode uses the forest alone, ensemble mode all four (three on more than
  # two classes). Forest importance:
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
  # The list of all four is for ensemble mode (the SVM is dropped there on
  # more than two classes); simple mode uses fs_ranger.
  fs_rpart$id <- "rpart"
  fs_ranger$id <- "rf"
  fs_svm$id <- "svm"
  fs_xgboost$id <- "xgboost"
  
  learners = list(fs_rpart, fs_ranger, fs_svm, fs_xgboost)

  # Where this selection runs (", outer fold 2" or ""), for the messages
  # below.
  fs_where <- selection_place_text(out_dir)
  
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
    # The note that fewer than 5 folds are used is put together here
    # (fs_folds_note, NULL with 5 folds) but given only after the prefilter,
    # when RFE runs: with too few usable taxa no CV runs on these folds.
    fs_folds_note <- NULL
    if (fs_folds < 5L) {
      fs_folds_note <- paste0("Feature-selection resampling reduced to ", fs_folds,
                              " folds (", if (is.na(fs_group_count)) "rarest class" else "number of groups", ").")
    }
    fs_resampling <- rsmp("cv", folds = fs_folds)
    fs_resampling$instantiate(task_train)

    # Grouped folds are not stratified: warn once when some fold's training
    # part lacks a class (selection_folds_without_class(), above), since
    # subset sizes are then ranked partly on folds that cannot credit it.
    # Reads the folds only; no random numbers. The warning text is put
    # together here (fs_fold_warning, NULL when every fold has every class)
    # but given only after the prefilter, when RFE runs: with too few usable
    # taxa no subset sizes are ranked, and the warning would not apply.
    fs_fold_check <- selection_folds_without_class(task_train, fs_resampling)
    # What to do about it, for this warning and the tie warning after
    # fselect() below. With dataset.group a class found in few groups is the
    # cause; without groups, a class with very few samples (the folds then
    # follow the rarest class, and can be as few as 2). The advice comes from
    # class_change_advice() (R/tabflux_training_helpers.R), the same helper
    # as the tuning form of this warning (report_inner_folds_without_class()),
    # so both give the same advice. It follows the number of classes: on a
    # two-class target, merging or dropping one would leave a single class
    # (step 06 stops then), so it says to add groups or samples instead.
    # fs_class_items is a list of advice pieces; advice_sentence() joins them.
    fs_grouped <- length(task_train$col_roles$group) > 0
    fs_n_classes <- length(task_train$class_names)
    fs_pronoun <- if (length(fs_fold_check$missing_classes) > 1) "them" else "it"
    fs_class_items <- class_change_advice(fs_grouped, fs_n_classes, fs_pronoun)
    fs_fold_warning <- NULL
    if (fs_fold_check$folds_without_class > 0) {
      fs_missing_list <- paste(fs_fold_check$missing_classes, collapse = ", ")
      if (length(fs_fold_check$missing_classes) == 1) {
        fs_found_text <- sprintf("Feature selection%s: in %d of %d folds the training part has no sample of class %s.",
                                 fs_where, fs_fold_check$folds_without_class, fs_fold_check$n_folds, fs_missing_list)
      } else {
        fs_found_text <- sprintf("Feature selection%s: in %d of %d folds the training part lacks at least one of the classes %s.",
                                 fs_where, fs_fold_check$folds_without_class, fs_fold_check$n_folds, fs_missing_list)
      }
      fs_why_text <- if (fs_grouped) {
        " These folds hold out whole groups (dataset.group), so a class found in one or a few groups can be held out entirely."
      } else {
        ""
      }
      fs_fold_warning <- paste0(fs_found_text, fs_why_text,
                                " The random forest is fitted there without that class and cannot predict it, so the subset sizes are ranked partly on folds that cannot give credit for it. ",
                                advice_sentence(fs_class_items))
    }

    # Information-gain prefilter (how much knowing a taxon's abundance
    # reduces uncertainty about the class). Scored once on the whole training
    # task (in a nested run: on the outer fold's training part), not inside
    # each CV fold. In three steps:
    #   1. rank_prefilter_taxa() (above) leaves out the taxa with one value
    #      in every training sample and ranks the others (the usable taxa) by
    #      gain; equal gains by variance, highest first, then by name;
    #   2. the budget and n_features (the smallest subset RFE may reach) are
    #      counted from the usable taxa only, so empty or flat taxa added to
    #      the table cannot change either of them;
    #   3. the ranked list is cut at the budget: RFE starts from at most
    #      2,500 taxa (make_fs_prefilter_budget(), above).
    fs_prefilter <- flt("information_gain")
    fs_prefilter$calculate(task_train)
    # The training samples' values of every candidate taxon, as the task
    # holds them (normalised in step 08), to find the constant taxa and to
    # measure each taxon's variance.
    fs_feature_table <- task_train$data(cols = task_train$feature_names)
    # Step 1: every usable taxon, ranked.
    fs_ranking <- rank_prefilter_taxa(
      feature_table = fs_feature_table,
      gain_scores = fs_prefilter$scores
    )
    n_usable <- fs_ranking$n_usable

    # Step 2a: the budget, from the usable taxa and the training samples.
    fs_prefilter_max <- make_fs_prefilter_budget(
      p = n_usable,
      n = task_train$nrow
    )
    # Step 2b: the smallest subset RFE may reach. 2 taxa when the usable
    # taxa plus the class column make fewer than num_col columns, otherwise
    # 10. (Ensemble mode, below, counts every candidate taxon instead: it
    # has no prefilter.)
    fs_usable_columns <- n_usable + 1L
    if (fs_usable_columns < num_col) {
      n_features <- 2
    } else {
      n_features <- 10
    }

    # Step 3: the taxa passed on to RFE, the top of the ranked list.
    prefilter_feats <- head(fs_ranking$taxa, fs_prefilter_max)

    # Restart the generator here, right after the prefilter. Why: to order
    # equal scores, the filter draws one random number per taxon it scores
    # (mlr3filters, Filter$calculate()), constant or not. Without this
    # restart, every later random draw (the forests' bootstrap samples and
    # split candidates in RFE, and step 12's pictures after step 11) would
    # follow on from a point that moves with the number of taxa in the
    # table, for example with or without taxa that have no reads, and the
    # kept subset could change with it. The CV folds were drawn before the
    # filter, from seed + 1000, so they do not move either.
    # fs_seed + 7 is a fixed offset from the seed set at the top, so that
    # this stream differs from the one that drew the CV folds; the number
    # itself has no meaning. Same generator kind as there (see the
    # set.seed() call at the top).
    fs_rfe_seed <- as.integer(fs_seed + 7L)
    set.seed(fs_rfe_seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    report_note("Feature selection RNG seed reset to ", fs_rfe_seed, " after the prefilter")

    # What follows depends on how many taxa are usable (not constant):
    #   - fewer than 2: nothing to select from. The selection is skipped and
    #     every candidate taxon is kept, as with preprocessing.selecting:
    #     false, with a warning. Not a stop: in a nested run one small outer
    #     fold would end the whole run. Not the single usable taxon alone:
    #     later steps need at least 2 taxa (glmnet, tuned and trained in step
    #     13, stops on a single taxon, for example).
    #   - 2 up to n_features (the smallest subset RFE may reach, counted
    #     from the usable taxa above; 2 with fewer than 99 usable taxa and
    #     the default num_col, so in practice exactly 2 usable taxa): RFE
    #     could not go below them anyway (at n_features exactly it could not
    #     drop any), so it is skipped and all of them are kept, with a note.
    #   - more than n_features: RFE starts from the ranked taxa (below).
    # fs_run_rfe tells the fselect() call further down whether to run; when
    # it does not, selected_feats is set here.
    if (n_usable < 2) {
      fs_run_rfe <- FALSE
      selected_feats <- task_train$feature_names
      report_warning(sprintf(
        "Feature selection%s: %d of the %d candidate taxa %s more than one value across the %d training samples, too few to select from (2 or more are needed), so the selection is skipped and all %d taxa are kept, as with preprocessing.selecting: false. The other taxa have the same value in every training sample (for example no reads); check the taxon table and the samples kept.",
        fs_where, n_usable, n_candidates, if (n_usable == 1) "has" else "have",
        task_train$nrow, n_candidates))
    } else if (n_usable <= n_features) {
      fs_run_rfe <- FALSE
      selected_feats <- prefilter_feats
      report_note("Feature selection", fs_where, ": only ", n_usable, " of ", n_candidates,
                  " candidate taxa vary across the training samples, no more than the smallest subset RFE may keep (",
                  n_features, "), so RFE is skipped and all ", n_usable, " are kept.")
    } else {
      fs_run_rfe <- TRUE
      task_train$select(prefilter_feats)
      if (!is.null(task_test)) task_test$select(prefilter_feats)  # keep train/test feature sets aligned

      # The note on fewer folds (fs_folds_note) and the warning about CV
      # folds without a class (fs_fold_warning), both put together above,
      # given here because only now is it certain that subset sizes will be
      # ranked on those folds.
      if (!is.null(fs_folds_note)) {
        report_note(fs_folds_note)
      }
      if (!is.null(fs_fold_warning)) {
        report_warning(fs_fold_warning)
      }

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

      # The prefilter's counts: candidates, constant taxa left out, taxa
      # with information gain above 0 (the others passed on have gain 0),
      # and the taxa passed to RFE.
      report_note(
        "Applied information-gain prefilter before RFE: ",
        n_candidates, " candidate features; ",
        fs_ranking$n_constant, " constant in the training samples, dropped; ",
        fs_ranking$n_with_gain, " with information gain above 0; ",
        length(prefilter_feats), " passed to RFE (at most ", fs_prefilter_max,
        "); subset sizes = ",
        paste(fs_subset_sizes, collapse = ", ")
      )
    }
  } else {
    # Ensemble mode has no prefilter: every candidate taxon goes in,
    # constant ones included, and the generator is not reset a second time
    # (no filter draws come in between).
    # Smallest subset RFE may reach, counted from every candidate taxon
    # here: 2 taxa when the task has fewer than num_col columns (taxa +
    # class column), otherwise 10.
    if (task_train$ncol < num_col) {
      n_features <- 2
    } else {
      n_features <- 10
    }
    # Classic recursive RFE, dropping 20% of the remaining taxa per step and
    # re-ranking on the smaller set, down to about n_features.
    rfe = fs(
      "rfe",
      n_features = n_features,
      feature_fraction = 0.8,
      recursive = TRUE
    )
  }
  
  if (fs_method == "ensemble") {
    # Ensemble feature selection (EFS): 50 random 80% subsamples of the
    # training samples; on each, every learner runs its own RFE with up to
    # 5-fold CV inside the subsample (200 runs, 150 without the SVM). Taxa
    # that keep being selected across subsamples and learners are the stable
    # signal; those picked by one learner on one draw are not. The fold
    # count follows what each subsample can fill: 5, or 4 with 5 groups (or
    # a largest class of 5 samples); with fewer the selection stops with
    # advice (ensemble_inner_folds(), above). That check draws no random
    # numbers, so it does not change the subsamples drawn below.
    ens_folds <- ensemble_inner_folds(task_train, where = fs_where)
    fs_init_resampling <- rsmp("subsampling", repeats = 50, ratio = 0.8)
    fs_init_resampling$instantiate(task_train)

    # Each learner's callbacks (see above), by learner id. The linear SVM
    # ranks taxa for two classes only, so on three or more classes it is
    # left out, with its callbacks (ensemble_fselect() requires every
    # callback name to be a learner id). task_train$class_names is the list
    # the svm_rfe callback itself checks.
    fs_callbacks <- list(
      rpart = list(one_se_clbk),
      rf = list(one_se_clbk),
      svm  = list(one_se_clbk, svm_rfe),
      xgboost  = list(one_se_clbk, xgb_clbk)
    )
    if (length(task_train$class_names) > 2L) {
      learners <- list(fs_rpart, fs_ranger, fs_xgboost)
      fs_callbacks$svm <- NULL
      report_note("Feature selection", fs_where, ": the linear SVM ranks taxa for two classes only, so on this ",
                  length(task_train$class_names),
                  "-class target the vote uses three learners (decision tree, random forest, xgboost).")
    }
    
    # inner_measure (classif.ce = plain error rate, as in the mlr3 gallery
    # example linked above) scores the subsets inside each RFE. measure
    # (balanced accuracy, TabFlux's headline metric, here without the
    # class-prior correction) scores each finished run on the 20% of samples
    # its subsample left out: those scores make the Pareto front and the vote
    # weights below. Both are fixed choices.
    # store_benchmark_result = FALSE: the fitted runs (models and
    # predictions) are not kept; only each run's kept taxa and scores are
    # used below.
    efs = ensemble_fselect(
      fselector = rfe,
      task = task_train,
      learners = learners,
      init_resampling = fs_init_resampling,
      inner_resampling = rsmp("cv", folds = ens_folds),
      inner_measure = msr("classif.ce"),
      measure = msr("classif.bacc"),
      terminator = trm("none"),
      callbacks = fs_callbacks,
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
    # front's points; with a single point it would be a flat line with no
    # meaning, so that plot is left out then.
    print(autoplot(efs, type = "performance", theme = theme_minimal(base_size = 14))) # score of each learner's runs
    print(autoplot(efs, type = "n_features", theme = theme_minimal(base_size = 14))) # number of taxa each learner kept
    print(autoplot(efs, type = "pareto", theme = theme_minimal(base_size = 14))) # Pareto front: score against number of taxa
    if (nrow(efs$pareto_front()) >= 2) {
      print(
        autoplot(
          efs,
          type = "pareto",
          pareto_front = "estimated",
          theme = theme_minimal(base_size = 14)
        ) + scale_color_brewer(palette = "Set1") + labs(title = "Estimated Pareto front")
      ) # the estimated front
    }
    
    # How many taxa the vote below keeps: the knee of the estimated front,
    # or the median subset size of the runs when the front is a single point
    # (ensemble_committee_size(), above).
    n_feat <- ensemble_committee_size(efs)
    
    # Stability: mean pairwise Jaccard overlap of the taxa sets the runs kept
    # (1 = always the same taxa, 0 = no taxon shared), over all runs and per
    # learner. Low values mean the runs disagree, so single taxa should not
    # be over-read. Saved to feature_selection_stability.csv (columns scope,
    # jaccard).
    global_stab = efs$stability("jaccard", global = TRUE) # all runs together (200, or 150 without the SVM)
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
  } else if (fs_run_rfe) {
    # (Skipped when too few taxa are usable for RFE: selected_feats was then
    # set at the prefilter, above.)
    # Simple mode: random forest RFE, each subset scored over the fs_folds CV
    # folds drawn above; the one-SE callback keeps the smallest subset within
    # one standard error of the best, and equal scores go to the smaller
    # subset (ties_method = "least_features").
    # ranger warns "Dropped unused factor level(s) in dependent variable"
    # on every fit of a fold whose training part lacks a class: dozens of
    # raw lines in the log. Both causes already get a TabFlux warning (a
    # selection fold without a class, above; an outer fold without a class,
    # step 14), so only that warning is silenced (withCallingHandlers(): run
    # the code and handle each warning as it is raised); all others pass.
    # This works because the selection runs in this R process
    # (plan(sequential), above).
    fs = withCallingHandlers(
      fselect(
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
      ),
      warning = function(w) {
        if (grepl("Dropped unused factor level", conditionMessage(w), fixed = TRUE)) {
          invokeRestart("muffleWarning")
        }
      }
    )

    # Every subset size scored the same, on folds that lack a class: the
    # one-SE rule then keeps the smallest subset by the tie, not because the
    # data chose it. (On well separated data every subset can score 1; the
    # smallest is then a sound choice, so the warning needs both conditions.)
    # The score is named only when it is 0 (no fold credited the held-out
    # class at all), the case worth spelling out. The advice is the one of
    # the fold warning above, plus switching the selection off, since its
    # choice carries no information here.
    fs_scores <- fs$archive$data[["classif.bacc"]]
    if (fs_fold_check$folds_without_class > 0 && length(unique(fs_scores)) == 1) {
      if (isTRUE(fs_scores[1] == 0)) {   # isTRUE(): a missing score counts as not 0
        fs_score_text <- "scored 0"
      } else {
        fs_score_text <- "scored the same"
      }
      fs_tie_advice <- advice_sentence(c(fs_class_items, "set preprocessing.selecting: false"))
      report_warning(sprintf("Feature selection%s: every subset size %s, so the one-SE rule kept the smallest (%d taxa); the data did not choose it. %s",
                             fs_where, fs_score_text, as.integer(fs$result$n_features[[1]]), fs_tie_advice))
    }
    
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
