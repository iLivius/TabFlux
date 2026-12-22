# =============================================================================
# Step 11 of 19: Feature Selection
# =============================================================================
# Why this step
#   Taxon tables usually hold far more taxa than samples, and many carry no
#   class signal. This optional step (preprocessing.selecting) keeps the
#   smallest set of taxa that predicts the class about as well as the best set
#   tried: the smaller set tends to generalise better and is easier to read. The
#   set is chosen once, for the final models, on all training samples, which
#   include every outer fold's test part; with evaluation.nested on, step 14
#   selects again on each fold's training part, so its score is not inflated.
#
# Takes in
#   - step 09: task_train_base, task_test_base
#   - step 03: selecting, seed, num_threads, metrics_dir, eval_prior_correction
#   - step 02: select_features() (R/tabflux_selection_helpers.R)
#   - files: none
# What it does (only when selecting is TRUE)
#   1. Stops if task_train_base is missing (step 09 has not run).
#   2. Runs select_features() on copies of both base tasks: random-forest
#      ranking above 10 training samples, a four-learner vote at 10 or fewer
#      (three learners on more than two classes). Above 10 samples, with too
#      few taxa that vary across the training samples, the selection or the
#      ranking is skipped instead (a warning or a note).
#   3. Replaces task_train and task_test with the reduced tasks.
# Produces
#   - task_train (kept taxa only, same samples) -> steps 12 to 15 and 17 to
#     19; task_test, reduced the same way -> steps 15 and 17.
#   - selected_feats (kept taxa) -> step 14, only with evaluation.nested off.
#   - metrics/selected_features.csv (kept taxa; no step reads it); with 10 or
#     fewer training samples also metrics/feature_selection_stability.csv.
#   - In the report: start taxa count and mode; then the prefilter counts
#     (candidates, constant taxa left out, taxa with information gain above
#     0, taxa passed to the ranking), subset sizes tried, the subset kept and
#     its score (above 10 samples; with too few usable taxa, a warning or note
#     that the selection or the ranking was skipped instead), or a table of
#     the runs, five plots, knee point, stability and the vote (10 or fewer).
# Random numbers
#   set.seed(seed + 100) before the call; select_features() reseeds with
#   seed + 1000 before its first draw and, above 10 samples, with seed + 1007
#   right after the prefilter. Step 12's unseeded draws continue from here
#   (details at the set.seed() call below).
# Run by hand: run steps 01 to 10 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs all 19.
# Former notebook chunk: "feature selection" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# selecting is preprocessing.selecting (read in step 03). With it FALSE nothing
# below runs: task_train and task_test keep every taxon, and step 14 gets no
# selected_feats.
if (selecting) {
  if (!exists("task_train_base")) {
    stop("Feature selection requires saved base tasks. Run step 09 (Define Task) first.")
  }

  # Random numbers: seed + 100 is set here, but select_features() reseeds with
  # seed + 1000 before its first draw; all of them also name the generator
  # kind (the algorithm). That second seed decides the cross-validation folds
  # and, with 10 or fewer samples, the 50 subsamples and the model fits.
  # Above 10 samples select_features() reseeds once more, with seed + 1007,
  # right after the information-gain prefilter, so that the random-forest
  # fits do not depend on how many taxa the prefilter scored (it draws one
  # random number per taxon). Step 12's unseeded draws (t-SNE, downsampling)
  # continue from where this step leaves off.
  set.seed(seed + 100L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  # select_features() picks its mode by the number of training samples:
  #   - more than 10: leaves out the taxa with one value in every training
  #     sample (for example no reads), ranks the others by information gain
  #     (how much a taxon's abundance tells about the class; equal gains by
  #     variance across the samples, highest first, then by name) and keeps
  #     the top of that list (the largest of 500, 5 per sample and 1 % of
  #     the taxa left, at most 2,500). It ranks them once with a
  #     random forest, scores subsets of the top-ranked taxa, of shrinking
  #     size, by cross-validation (up to 5 folds; whole groups when
  #     dataset.group is set) on balanced accuracy (with
  #     evaluation.prior_correction on, the label is the class whose probability
  #     divided by its training frequency is largest), and keeps the smallest
  #     subset within one standard error of the best score (the one-SE rule).
  #     The prefilter's size and the smallest subset allowed (2 taxa, or 10
  #     from 99 taxa up) are counted from the taxa left after the constant
  #     ones, so empty or flat taxa in the table do not change the pick.
  #     Too few taxa left after the constant ones:
  #       - fewer than 2: nothing is selected, every taxon is kept (warning);
  #       - no more than the smallest subset allowed (so exactly 2): they are
  #         all kept without the ranking (note);
  #   - 10 or fewer: four learners (decision tree, random forest, linear SVM,
  #     xgboost; the SVM is left out on more than two classes) each run
  #     recursive elimination (drop 20 % of the taxa, re-rank, repeat) on 50
  #     random 80 % subsamples; a vote over the runs, weighted by their
  #     balanced accuracy, keeps as many taxa as the knee of the
  #     accuracy-versus-size curve (the size beyond which more taxa add
  #     almost no accuracy; when that curve has a single point, the median
  #     number of taxa the runs kept). It needs 5 or more groups with
  #     dataset.group, otherwise a class with 5 or more samples.
  # It stops when grouped data (dataset.group) keep a single group for
  # training: a fold that holds out that group leaves no sample to fit on.
  # Inputs: task_train_base and task_test_base are step 09's untouched copies
  # of the training and test tasks with every taxon (task_test_base is NULL
  # when evaluation.test_split is 0). select_features() drops taxa from the
  # very task objects it is given, so it gets deep (fully independent) copies:
  # task_train_base keeps every taxon for step 14, whose nested folds select
  # from all of them, and a rerun of this step starts from all taxa again. The
  # test task is only cut to the kept taxa; it plays no part in choosing them.
  # out_dir = metrics_dir, the run folder's metrics/: selected_features.csv
  # and, with 10 or fewer samples, feature_selection_stability.csv go there.
  # eval_prior_correction is evaluation.prior_correction (read in step 03).
fs_result <- select_features(
    task_train = task_train_base$clone(deep = TRUE),
    task_test = if (!is.null(task_test_base)) task_test_base$clone(deep = TRUE) else NULL,
    seed = seed,
    num_threads = num_threads,
    out_dir = metrics_dir,
    prior_correction = eval_prior_correction
  )
  # From here on task_train and task_test hold only the kept taxa (same
  # samples); selected_feats lists them for step 14.
  selected_feats <- fs_result$selected_feats
  task_train <- fs_result$task_train
  task_test <- fs_result$task_test
}
# ---- End of step code ----
