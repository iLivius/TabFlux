# =============================================================================
# Step 11 of 19: Feature Selection
# =============================================================================
# Report section "Feature Selection". This code was the chunk "feature
# selection" of the former notebook analysis/tabflux.qmd; it is copied below
# unchanged, apart from one message, reworded so it no longer speaks of the
# notebook or of rendering.
#
# What it is for
#   Optional (preprocessing.selecting): shrinks the taxa of the final models to a
#   small set that predicts the class about as well as all of them. Fewer taxa at
#   near-equal accuracy tend to generalise better and are easier to read. The same
#   function runs again inside every outer fold of step 14 when evaluation.nested is
#   on. With selecting off, this step does nothing.
#
# Takes in
#   - task_train_base, task_test_base (made by step 09 Define Task): untouched
#     copies of the training and test tasks with every taxon (test may be NULL).
#   - settings from step 03: selecting, seed, num_threads, metrics_dir (the run
#     folder's metrics/ subfolder), eval_prior_correction.
#   - select_features() (R/tabflux_selection_helpers.R, sourced in step 02).
#   - files: none.
#
# What it does (only when selecting is TRUE)
#   1. Stops if task_train_base is missing (step 09 has not run).
#   2. Calls select_features() on fresh copies of the two base tasks:
#      - more than 10 training samples: keeps the taxa with the highest information
#        gain (how much a taxon's abundance tells about the class; the larger of
#        500, 5 per sample and 1 % of the taxa, at most 2,500). A random forest
#        ranks them once by importance; the top-ranked sets of shrinking size are
#        each scored by cross-validation (up to 5 folds, whole groups when
#        grouped) on balanced accuracy (class-prior corrected when
#        evaluation.prior_correction is on), and the smallest set within one
#        standard error of the best score is kept (the one-SE rule);
#      - 10 or fewer: four learners (tree, random forest, linear SVM, xgboost)
#        each run recursive elimination (drop 20 % of the taxa, re-rank, repeat)
#        on 50 random 80 % subsamples; a vote over all runs, weighted by their
#        scores, picks the taxa, as many as the knee of the score-versus-size
#        curve suggests.
#   3. Takes over the two reduced tasks and the names of the kept taxa.
#
# Produces
#   - task_train, now only the kept taxa (same samples) -> steps 12 to 15 and
#     17 to 19; task_test, reduced the same way -> steps 15 and 17.
#   - selected_feats (the kept taxa) -> step 14 Benchmark, whose folds use it
#     only when evaluation.nested is off.
#   - files in the run folder: metrics/selected_features.csv (the kept taxa, a
#     record for the user; no later step reads it) and, with 10 or fewer
#     training samples, metrics/feature_selection_stability.csv.
#   - in the report: what select_features() prints (start count, mode, prefilter
#     size, subset sizes tried, the subset kept and its score); the small-sample
#     mode adds plots and stability tables.
#
# Random numbers
#   set.seed(seed + 100) before the call, but select_features() restarts the
#   generator at its start, before it draws anything, with set.seed(seed + 1000)
#   (generator type named in both). That seed drives which samples or groups form
#   each cross-validation fold and every random-forest fit; in the small-sample
#   mode also the 50 subsamples and the other learners. The generator is left at
#   the end of that stream, where step 12's unseeded draws (t-SNE, downsampling)
#   pick it up.
#
# To run it by hand: run steps 01 to 10 first in the same R session;
# normally scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md).
# =============================================================================

# ---- Step code (moved from the notebook chunk "feature selection") ----
# The selection lives in R/tabflux_selection_helpers.R (select_features), so the
# same code runs here — once, on all training data, for the final model — and
# again inside every outer evaluation fold when evaluation.nested is TRUE.
# Skipped when the config flag `selecting` is FALSE.
#
# Input:  task_train_base / task_test_base (frozen in the task chunk).
# Output: task_train and task_test reduced to `selected_feats`, plus
#         metrics/selected_features.csv (a record of the selected taxa) and, in
#         ensemble mode, feature_selection_stability.csv. The reduced
#         task_train is what the final tuning then works on.
if (selecting) {
  if (!exists("task_train_base")) {
    stop("Feature selection requires saved base tasks. Run step 09 (Define Task) first.")
  }

  # Always restart from the frozen copies, so rerunning this chunk does not
  # select from an already-reduced task.
  set.seed(seed + 100L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")   # own seed AND generator kind, independent of what ran before
fs_result <- select_features(
    task_train = task_train_base$clone(deep = TRUE),
    task_test = if (!is.null(task_test_base)) task_test_base$clone(deep = TRUE) else NULL,
    seed = seed,
    num_threads = num_threads,
    out_dir = metrics_dir,
    prior_correction = eval_prior_correction
  )
  selected_feats <- fs_result$selected_feats
  task_train <- fs_result$task_train
  task_test <- fs_result$task_test
}
# ---- End of step code ----
