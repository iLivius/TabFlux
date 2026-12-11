# =============================================================================
# Step 13 of 19: Train models
# =============================================================================
# Report section "Train models". This code was the chunk "classification" of
# the former notebook analysis/tabflux.qmd; it is copied below unchanged, apart
# from three comments, which now say "stage seed" instead of "step seed" or
# "this step's seed", and "rerun" instead of "re-render"; the comment on
# learner_fallback; one line, with the comment above it, that starts the
# run folder's record of the majority-class stand-in afresh
# (start_stand_in_record()); and one argument of the train_methods() call,
# inner_resampling, with the comments on the inner resampling: an explicit
# evaluation.inner (step 09's inner_resampling) now tunes the final models
# too, as it already tuned the nested outer folds of step 14. Also, the step
# no longer starts num_jobs worker processes of its own (it started none with
# TabPFN in the run), and the line that set num_jobs to 1 for TabPFN, which only
# served them, is gone; the comments above future::plan(sequential) and
# tuning_workers <- num_jobs now say so, and the comment on the helper's TabPFN
# setting is gone. Nothing ran on those workers: train_methods() starts the
# workers each method tunes with (and now stops them however it ends). When the
# steps were run by hand, a stop before train_methods() replaced them left them
# running in the R session.
#
# What it is for
#   Tunes and fits the final model of every picked method on all training samples.
#   Each learner gets step 10's preprocessing graph in front of it, and both are
#   tuned together on inner resampling (splits inside the training data, used only
#   to choose settings). Step 14 reloads these final models; steps 15 and 18 score
#   them on the test sets and step 19 explains them.
#
# Takes in
#   - task_train (made by step 09 Define Task; only the selected taxa when step 11
#     ran) and training_preprocessing_pipe, training_preproc_params (step 10).
#   - methods (step 02: methods.pick); dataset_attr (binary or multi-class) and
#     train_measures (balanced accuracy, log-loss) from step 06; tab (step 06,
#     normalized by step 08), read only for its group column.
#   - num_jobs and fast_tuning (step 03, resolved in step 09); also from step 03:
#     seed, num_threads, learner_fallback, term_min, tuning_selection,
#     eval_inner_folds, eval_inner_repeats, eval_prior_correction, save_dir.
#   - inner_resampling (step 09 Define Task): NULL for evaluation.inner "auto",
#     else the scheme it names (cv, repeated_cv or loo; whole groups with a
#     group column), its fold count capped by task_train's rarest class or
#     number of groups. Not yet split into folds: train_methods() does that for
#     each method, after setting the method's seed.
#   - helpers from R/tabflux_training_helpers.R (sourced in step 02).
#   - session settings made earlier: step 02's TabPFN Python setup (its
#     TABPFN_MODEL_VERSION environment variable picks TabPFN's one fixed
#     setting) and step 03's future.globals.maxSize (how much data a parallel
#     worker may be sent).
#   - files: <method>_tuned_instance.rds / _tuned_learner.rds from an earlier run in
#     the same folder: a method with a finished search and a saved model is
#     skipped (nothing is loaded), except TabPFN: its saved model is read to check
#     it, and one saved by TabFlux 1.6.0 or earlier (with a stand-in inside the
#     pipeline that could answer for it unrecorded) or one that cannot be read is
#     refit from the archive (saved_learner_is_current(),
#     R/tabflux_training_helpers.R); one with only the archive, or an unfinished
#     one, has its best saved setting refit without a new search. Neither file is
#     checked against the current data. A saved archive is read for answers of
#     the majority-class stand-in, as after a new search.
#
# What it does
#   1. Builds the untuned learners, all predicting class probabilities;
#      tuning_workers = num_jobs, the R processes that tune each R learner in
#      parallel (train_methods() keeps TabPFN in one process).
#   2. Sets R's parallel back end (future) to sequential (no worker processes),
#      picks xgboost's early-stopping metrics and counts the training data
#      (smallest class, taxa, samples).
#   3. Starts the run folder's record of the majority-class stand-in afresh
#      (stand_in.csv, header only).
#   4. train_methods(), method by method: joins graph and learner, builds one search
#      space (preprocessing ranges + the learner's own settings), takes the inner
#      resampling (step 09's inner_resampling when evaluation.inner names a
#      scheme, the same for every method; with "auto", picked per method, whole
#      groups when there is a group column)
#      and the tuner (grid search, Hyperband = many settings cheaply, the best with
#      more budget, or random search; TabPFN has one fixed setting and, unless the
#      preprocessing adds ranges, is fitted once on the training rows only to
#      check that it runs), tunes on balanced accuracy (class-prior corrected
#      when evaluation.prior_correction is on) and log-loss, takes one setting
#      from the Pareto front (settings no other beats on both) by
#      execution.tuning_selection, refits it on all of task_train, saves it.
#      With learner_fallback every learner has the majority-class stand-in
#      behind it: its answers during tuning are warned about and recorded
#      (stand_in.csv), and so is a refit it answers for (a warning; step 14
#      records it).
#
# Produces
#   - <method>_tuned_learner, for each method fitted in this run -> step 14 (looked
#     for before the .rds file) and step 19 (a fallback).
#   - learners_best (the learners fitted now) -> none: step 14 builds its own.
#   - learners, tuning_workers, eval_metrics -> step 14 (nested folds).
#   - files in the run folder: <method>_tuned_instance.rds (every setting tried, with
#     scores) -> this step on a later run; <method>_tuned_learner.rds (the refit
#     model) -> steps 14, 15, 19 when not in memory; timings.csv (time per learner
#     fitted now) -> step 14, into metrics/timings.csv; stand_in.csv (started
#     afresh, then the rows "tuning": answers of the majority-class stand-in
#     during tuning, with learner_fallback) -> steps 14, 15, 18 and 19 add
#     their rows and gather them into metrics/stand_in_log.csv.
#   - in the report: per method the search space, workers, Pareto-front summary (its
#     own tuning scores, not comparable between learners), refit and time.
#
# Random numbers
#   set.seed(seed + 200), generator type named, before train_methods(). Inside, each
#   learner restarts the generator from its own seed (seed + 200 + 10 x a number
#   tied to the method's name, not to its place in methods.pick; learner_seed())
#   before tuning and from that seed + 1 before its refit, so other learners do not
#   change its results. Tuning draws the inner folds, the settings tried and each
#   fit's randomness (trees, SMOTE, xgboost / mlp validation rows).
#   The MLP seeds torch with seed itself; TabPFN draws in Python, outside these seeds.
#
# To run it by hand: run steps 01 to 12 first in the same R session;
# normally scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md).
# =============================================================================

# ---- Step code (moved from the notebook chunk "classification") ----
# Tune and fit one model per selected method (config `methods`: random forest,
# xgboost, TabPFN, ...).
#
# Input:  task_train (reduced by feature selection if it ran),
#         training_preprocessing_pipe + training_preproc_params from the
#         "Prepare Modeling Inputs" chunk, and the execution settings.
# Per method, train_methods() (R/tabflux_training_helpers.R) joins the
# preprocessing graph and the learner into one graph learner and searches its
# hyperparameters — filter fractions, SMOTE K, the learner's own. The tuner
# comes from get_tuner_for_method(): grid search for glmnet, kknn and svm;
# Hyperband (many configurations get a small budget, the promising ones get
# more) for ranger; random search (80 settings) for xgboost and mlp; a grid of
# one fixed setting for tabpfn. fast_tuning switches glmnet/kknn/svm to
# successive halving (one Hyperband round), ranger to 1 Hyperband repetition
# instead of 3, and xgboost/mlp to 40 settings. The Define Task chunk already
# turned it off below 25 features or 500 samples.
# Inner resampling per configuration (choose_tuning_resampling()), for
# evaluation.inner "auto":
# with a grouping column, leave-one-group-out up to max(inner_folds, 10)
# groups and k-fold over the groups above that; otherwise CV with as many folds
# as the rarest class has samples (at least 2) when that class is no bigger
# than inner_folds; plain k-fold for >= 500 samples or for mlp / tabpfn /
# xgboost; repeated k-fold (inner_repeats x inner_folds) otherwise. When
# evaluation.inner names a scheme (cv, repeated_cv, loo), every method tunes
# with step 09's inner_resampling instead, as in the nested outer folds of
# step 14. Either way TabPFN, with its one fixed setting, is fitted once on the
# training rows without inner folds, unless the preprocessing adds ranges to
# tune. Measures: balanced accuracy and log-loss (train_measures; log-loss
# penalises confident wrong probabilities).
# Output: <method>_tuned_learner.rds in save_dir, a <method>_tuned_learner
#         object in the global environment, and the list learners_best, which
#         the benchmark chunk reloads so a rerun skips finished methods.

# future = R's parallel backend. Set to sequential (no worker processes):
# train_methods() below starts the worker processes each method tunes with,
# and stops them when it ends, also when it stops with an error or is
# interrupted. Before, this step also started num_jobs worker processes of
# its own here (none with TabPFN in the run), which nothing used:
# train_methods() replaced them before its first fit.
future::plan(sequential)

# Base learner objects for every method (untuned, predict_type = "prob").
learner_setup <- build_classification_learners(
  methods = methods,
  seed = seed,
  num_jobs = num_jobs
)
learners <- learner_setup$learners
# Workers for tuning the R learners inside train_methods(): the value asked
# for in the config (train_methods() keeps TabPFN in one process). The
# helper's own num_jobs, 1 with TabPFN in the run, set the plan of this step
# and of step 14, which no longer start workers of their own.
tuning_workers <- num_jobs

# Metrics xgboost watches for early stopping: error/logloss for binary,
# merror/mlogloss for multi-class.
eval_metrics <- get_eval_metrics(dataset_attr)

# Training-set numbers the helpers use. min_count (smallest class size) decides
# the inner CV fold count in choose_tuning_resampling(). num_feat and num_obs
# size the hyperparameter ranges, and num_obs >= 500 also picks plain k-fold
# over repeated k-fold (the fold choices only for evaluation.inner "auto",
# see below). The SMOTE K cap came from class_counts in the
# preprocess chunk.
training_stats <- get_training_task_stats(task_train)
min_count <- training_stats$min_count
num_feat <- training_stats$num_feat
num_obs <- training_stats$num_obs

# Run the tuning loop. assign_env = .GlobalEnv puts each <method>_tuned_learner
# into the workspace for the benchmark chunk to find.
# Arguments not covered above:
#   tab              – read only to check for a "group" column and switch the
#                      inner resampling to whole groups (leave-one-group-out,
#                      or k-fold over the groups when there are many). Only for
#                      evaluation.inner "auto": an explicit scheme arrives as
#                      inner_resampling (below), and mlr3 keeps the groups
#                      whole through the task's group column.
#   term_min         – wall-clock tuning cap in minutes, SVM only; the random
#                      searches stop after a fixed number of settings, the
#                      others when their grid or Hyperband schedule is done.
#   inner_folds / inner_repeats – the (repeated) k-fold inner resampling used
#                      when tuning is not leave-one-group-out
#                      (evaluation.inner_folds / inner_repeats). Only for
#                      evaluation.inner "auto": for an explicit scheme step 09
#                      already used them to build inner_resampling.
#   inner_resampling – step 09's tuning resampling for an explicit
#                      evaluation.inner (cv, repeated_cv, loo), or NULL for
#                      "auto", which leaves the choice to train_methods(), per
#                      method, by the rules above. Step 14 hands the same
#                      object to the tuning in its nested outer folds, so the
#                      folds and the final models tune the same way. Before,
#                      it was not passed here, and the final models always
#                      tuned by the "auto" rules.
#   learner_fallback – put the majority-class stand-in behind every learner,
#                      TabPFN included: a fit or prediction that fails is
#                      answered by it, so one bad setting does not abort hours
#                      of tuning. Every answer is warned about and recorded
#                      (stand_in.csv, then metrics/stand_in_log.csv).
#   seed             – seed + 200, the stage seed of the final models. Every
#                      learner tunes and refits from its own seed derived from
#                      it and its name (learner_seed(),
#                      R/tabflux_training_helpers.R), so a learner's final
#                      model does not depend on which other learners are
#                      picked, in which order, or on whether a finished
#                      learner was skipped on a rerun.
# The run folder's record of the majority-class stand-in (stand_in.csv, see
# "The majority-class stand-in" in R/tabflux_training_helpers.R) starts afresh:
# every result recorded there is checked again in this run (tuning here, also
# when read back from disk; the final models, test sets and importance in
# steps 14, 15, 18 and 19), so rows left by an earlier run in this folder must
# go. The outer folds keep their own records, which a resumed run reads back
# with the fold's saved predictions.
start_stand_in_record(save_dir)
set.seed(seed + 200L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")   # own seed AND generator kind, independent of what ran before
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
  inner_folds = eval_inner_folds,      # tuning folds when the inner resampling is k-fold (settings chunk)
  inner_repeats = eval_inner_repeats,
  inner_resampling = inner_resampling, # explicit evaluation.inner (step 09), or NULL = "auto"
  term_min = term_min,
  selection_rule = tuning_selection,   # which Pareto-front setting to refit (settings chunk)
  prior_correction = eval_prior_correction,   # tune on the corrected balanced accuracy
  eval_metrics = eval_metrics,
  min_count = min_count,
  num_feat = num_feat,
  num_obs = num_obs,
  assign_env = .GlobalEnv,
  seed = seed + 200L                   # stage seed of the final models; each learner derives its own from it
)
# ---- End of step code ----
