# =============================================================================
# Step 13 of 19: Train models
# =============================================================================
# Why this step
#   Learners and some preprocessing steps have settings not learned from the
#   data (number of trees, share of taxa a filter keeps, ...). For each picked
#   method this step joins step 10's preprocessing graph and the learner into
#   one pipeline, so filters and class balancing are refit in every fold and
#   never see the samples it holds out. It tunes the pipeline on inner folds
#   (splits of the training samples, used only to choose settings) and refits
#   the chosen setting on all training samples: the final model.
#
# Takes in
#   - step 02: methods (methods.pick)
#   - step 03: seed, num_threads, learner_fallback, term_min, tuning_selection,
#     eval_inner_folds, eval_inner_repeats, eval_prior_correction, save_dir
#   - step 06: tab, dataset_attr, train_measures
#   - step 09: task_train, inner_resampling; num_jobs and fast_tuning (step 03
#     settings, resolved in step 09)
#   - step 10: training_preprocessing_pipe, training_preproc_params
#   - step 11, when selecting: task_train, cut to the selected taxa
#   - files, on a rerun: <method>_tuned_instance.rds, <method>_tuned_learner.rds
# What it does
#   1. Builds the untuned learners and counts the training data.
#   2. Empties the run folder's record of majority-class stand-in answers.
#   3. train_methods() tunes each method on the inner folds by balanced
#      accuracy and log-loss, then refits the chosen setting and saves it.
# Produces
#   - <method>_tuned_learner, per method fitted in this run -> step 14 (looked
#     for before the .rds file), step 19 (a fallback)
#   - learners, tuning_workers, eval_metrics -> step 14 (nested outer folds);
#     learners_best -> none (step 14 builds its own)
#   - run folder: <method>_tuned_instance.rds (all settings tried, with scores)
#     -> this step on a rerun; <method>_tuned_learner.rds -> steps 14, 15, 19;
#     timings.csv -> step 14; stand_in.csv -> steps 14, 15, 18 and 19
#   - In the report: per method the search space, workers, Pareto-front summary
#     (its own tuning scores, not comparable between learners), refit and time;
#     for glmnet, a note counting its convergence warnings (tuning and refit)
# Random numbers
#   set.seed(seed + 200): the stage seed of the final models. Each learner then
#   restarts the generator from its own seed (learner_seed(), see set.seed()).
#   The MLP seeds torch with seed itself; TabPFN uses a fixed Python seed (0).
# Run by hand: run steps 01 to 12 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs all 19.
# Former notebook chunk: "classification" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# How train_methods() tunes each method (R/tabflux_training_helpers.R):
#   Tuner (get_tuner_for_method())  normal                  fast_tuning
#     glmnet, kknn, svm             grid search             successive halving
#     ranger                        Hyperband, run 3 times  Hyperband, run once
#     xgboost, mlp                  random, 80 settings     random, 40 settings
#     tabpfn                        grid search             grid search
#   Grid search tries every combination of up to 5 values from each range (3
#   for tabpfn). Hyperband and successive halving try many settings cheaply
#   (fewer trees, or a fraction of the rows) and give the best ones more trees
#   or rows; successive halving is run 3 times, like Hyperband in normal
#   mode. Random search tries that many random settings (the count is set in
#   get_terminator_for_method()). The svm search also ends after term_min
#   minutes (below). fast_tuning is preprocessing.fast_tuning; step 09 turns
#   it off below 25 taxa or 500 training samples.
#   Inner folds for evaluation.inner "auto" (choose_tuning_resampling()):
#     group column: leave-one-group-out (each fold holds out one group) up to
#       max(inner_folds, 10) groups, k-fold over the groups above that;
#     no group column: as many folds as the rarest class has samples (at
#       least 2) when that is inner_folds or fewer; else plain k-fold from
#       500 samples or for mlp, tabpfn and xgboost; else repeated k-fold
#       (inner_folds folds, drawn anew inner_repeats times).
#   An explicit evaluation.inner (cv, repeated_cv, loo) is step 09's
#   inner_resampling, the same for every method and for step 14's nested
#   folds. With a group column its folds hold out whole groups (loo: one
#   group per fold); step 09 caps the cv / repeated_cv fold count at the
#   number of groups, or without groups at the rarest class's samples (at
#   least 2). Either way train_methods() draws a method's folds right after
#   setting that method's seed.
#   TabPFN's own setting is fixed (it depends on TABPFN_MODEL_VERSION, set in
#   step 02). With no preprocessing ranges (step 10: filter fractions, SMOTE
#   settings) its grid is that one setting, fitted once on the training rows
#   without inner folds, only to check that it runs; with them, its grid is
#   scored on the inner folds like the other learners' settings.

# Run R's parallel back end (the future package) without worker processes:
# train_methods() starts the workers for each method itself and stops them
# when it ends, also after an error or an interrupt.
future::plan(sequential)

# One untuned learner per method, all predicting class probabilities
# (log-loss and AUC need them): glmnet, kknn, ranger, svm and xgboost always,
# mlp or tabpfn when picked; train_methods() takes those in `methods`. The
# num_jobs and force_sequential the helper also returns are read by no step.
learner_setup <- build_classification_learners(
  methods = methods,
  seed = seed,
  num_jobs = num_jobs
)
learners <- learner_setup$learners
# Worker R processes that tune each R learner, one inner-fold fit each
# (execution.num_jobs, resolved in step 09); TabPFN gets no workers: its fits
# run one at a time. A worker may be sent at most future.globals.maxSize of
# data (step 03, from execution.future_globals_max_gb); more stops the run
# with an error.
tuning_workers <- num_jobs

# Metrics xgboost watches on its held-back validation rows to stop adding
# trees (early stopping): error and logloss for a binary target, merror and
# mlogloss for multi-class.
eval_metrics <- get_eval_metrics(dataset_attr)

# Sizes of the training data, used for limits inside train_methods():
#   min_count - samples of the rarest class: can lower the "auto" inner fold
#               count (above) and caps kknn's k (the neighbours that vote);
#   num_obs   - samples: caps kknn's k; from 500, plain k-fold instead of
#               repeated k-fold ("auto" only);
#   num_feat  - taxa: handed on, sets no range.
# The cap on SMOTE's K (neighbours used to make synthetic samples of a rare
# class) comes from step 10's class counts.
training_stats <- get_training_task_stats(task_train)
min_count <- training_stats$min_count
num_feat <- training_stats$num_feat
num_obs <- training_stats$num_obs

# Start the run folder's record of the majority-class stand-in afresh
# (stand_in.csv, header only). The stand-in is mlr3's featureless learner: it
# ignores the taxa and predicts the class proportions of its training samples
# ("The majority-class stand-in", R/tabflux_training_helpers.R). With
# learner_fallback it answers for a fit or prediction that fails. Every result
# recorded here is checked again in this run (the tuning here, also when read
# back from disk; the final models, test sets and importance in steps 14, 15,
# 18 and 19), so rows left by an earlier run must go. Steps 14, 15, 18 and 19
# add their rows and gather them into metrics/stand_in_log.csv. The outer
# folds keep their own records, read back with their saved predictions.
start_stand_in_record(save_dir)
# Stage seed of the final models. train_methods() restarts the generator from
# each learner's own seed before that learner's draws: the inner folds, the
# settings tried and each fit's randomness (trees, SMOTE, the mlp and xgboost
# validation rows). learner_seed() gives seed + 200 + 10 x a number tied to
# the learner's name (not to its place in methods.pick), + 1 for the refit,
# so other learners do not change its results. The MLP seeds torch with seed
# itself; TabPFN uses a fixed seed of its own in Python (tabpfn's default
# random_state, 0).
set.seed(seed + 200L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")   # own seed AND generator kind, independent of what ran before
# Tune, refit and save one model per method (rules at the top of the step
# code). Settings are scored by train_measures (step 06): balanced accuracy
# and log-loss (a penalty for confident wrong probabilities). The refit
# setting comes from the Pareto front (the settings no other beats on both),
# picked by selection_rule (below). assign_env = .GlobalEnv leaves each refit
# model in the global environment as <method>_tuned_learner, where step 14
# looks first; steps 14, 15 and 19 read the saved <method>_tuned_learner.rds
# when the model is not in memory. The returned learners_best holds only the
# models fitted in this call. timings.csv in the run folder gets the seconds
# of tuning and refit of each method fitted in this call; step 14 gathers it
# into metrics/timings.csv.
# On a rerun into the same run folder, each picked method's saved tuning
# (<method>_tuned_instance.rds) is read back before anything is skipped.
# One scored on other inner folds than this run would draw (another scheme,
# fold count, repeats or grouping) stops the run (check_saved_inner_folds());
# the samples it was tuned on are not checked. Its warnings (inner folds
# that lack a class, answers of the majority-class stand-in) are given
# again. Then a method with a finished tuning and a saved model is skipped:
# its model stays on disk for step 14. A method with only its tuning
# archive has its best saved setting refit without a new search. A run
# stopped during a method's tuning leaves no archive for it, so the rerun
# tunes that method from the start. Only a saved TabPFN model is read here,
# to check it: one saved by TabFlux 1.6.0 or earlier (a stand-in inside its
# pipeline could answer unrecorded) or one that cannot be read is refit from
# the archive (saved_learner_is_current()).
# Arguments:
#   preprocessing_pipe, preproc_params - step 10's preprocessing graph and
#                      the ranges of its settings (filter fractions, SMOTE
#                      settings), searched together with the learner's own.
#   tab              - read only for its group column ("auto" rules above).
#   num_threads      - cores to use (execution.num_threads); each ranger or
#                      xgboost fit gets num_threads / workers threads, rounded
#                      up.
#   term_min         - wall-clock tuning cap in minutes, SVM only.
#   learner_fallback - puts the majority-class stand-in behind every learner,
#                      TabPFN included: one failed setting does not stop hours
#                      of tuning, and each answer is warned about and recorded
#                      (stand_in.csv). A failed refit gets a warning; step 14
#                      fits the model again and records it if that fails too.
#   prior_correction - with evaluation.prior_correction, balanced accuracy is
#                      scored on the label whose probability, divided by its
#                      class's share of the training rows, is largest.
#   selection_rule   - "one_se": the lowest log-loss among the settings within
#                      one standard error of the best balanced accuracy,
#                      compared fold by fold; "max_bacc": the highest balanced
#                      accuracy (log-loss breaks ties).
learners_best <- train_methods(
  methods = methods,
  learners = learners,
  preprocessing_pipe = training_preprocessing_pipe,
  task_train = task_train,
  tab = tab,
  preproc_params = training_preproc_params,
  save_dir = save_dir,
  train_measures = train_measures,
  fast_tuning = fast_tuning,
  learner_fallback = learner_fallback,
  num_threads = num_threads,
  tuning_workers = tuning_workers,     # parallel workers for the R learners (TabPFN stays sequential)
  inner_folds = eval_inner_folds,      # k of the "auto" inner k-fold (evaluation.inner_folds)
  inner_repeats = eval_inner_repeats,
  inner_resampling = inner_resampling, # explicit evaluation.inner (step 09), or NULL = "auto"
  term_min = term_min,
  selection_rule = tuning_selection,   # which Pareto-front setting to refit (execution.tuning_selection)
  prior_correction = eval_prior_correction,   # tune on the corrected balanced accuracy
  eval_metrics = eval_metrics,
  min_count = min_count,
  num_feat = num_feat,
  num_obs = num_obs,
  assign_env = .GlobalEnv,
  seed = seed + 200L                   # stage seed of the final models; each learner derives its own from it
)
# ---- End of step code ----
