# =============================================================================
# Tests for the outer evaluation loop (R/tabflux_evaluation_helpers.R)
# =============================================================================
# Why: step 14 picks the best method on the benchmark scores, and these come
#   from the outer folds: step 09 builds the folds, run_outer_evaluation()
#   fits every learner on each fold's training part (with evaluation.nested:
#   true, tuned there first) and predicts the fold's test part, and step 14
#   scores those predictions. Mistakes here give a wrong estimate without
#   any error: a group on both sides of a fold, or a rerun that reuses saved
#   results made for other samples, other inner folds or the other
#   evaluation.nested setting. Tested here: the fold builders, the loop, and
#   the safeguards of a rerun into a run folder.
# Run from the repository root, in the tabflux-r conda environment (built as
# in conda/README.md) or in the image with the repository mounted on /work:
#   Rscript tests/test_evaluation_helpers.R
#   docker run --rm -v "$PWD:/work" ghcr.io/ilivius/tabflux:1.7.0 \
#     Rscript tests/test_evaluation_helpers.R
# Takes about 3 minutes, most of it in part 3: Hyperband tunes ranger over
# its whole schedule (3 repetitions) in every outer fold.
# Output: one "PASS: <check>" line per check, then "All evaluation-helper
#   tests passed.". The first failed check stops the script with an R error
#   (stopifnot()), so the last PASS line shows where it stopped. No check is
#   skipped. Every file is written under R's temporary folder (tempdir()).
#
# Parts, numbered as the banners below:
#   1. build_test_split(), build_outer_resampling(): whole groups or class
#      strata, fold counts and their caps, refused settings.
#   2. The principle of the outer loop (tune on the fold's training part,
#      refit, score its test part), written out in this file, scores exactly
#      what mlr3's own nested resampling (AutoTuner inside resample()) scores.
#   3. run_outer_evaluation() end to end, nested and not, and its resume:
#      saved folds are reused, folds moved to other samples stop the run,
#      folds cut off halfway resume, leftover temporary files are not read.
#   4. call_by_name(): the call it records holds names, not values.
#   5. choose_tuning_resampling(), inner_resampling_for_method(): the inner
#      (tuning) resampling each learner gets.
#   6. fit_inner_folds_to_groups(): never more inner folds than groups;
#      repeated_cv left with one group per fold becomes cv.
#   7. A rerun whose saved tuning used other inner folds stops.
#   8. A rerun with the other evaluation.nested stops on saved predictions.
#   9. The loop keeps every feature of the task it is handed.
#  10. A class missing from an outer fold's training part: recorded, warned.
#  11. An outer fold that keeps a single sample of a class: warned (glmnet).
#  12. An outer fold whose refit lowers K of SMOTE (the number of nearest
#      neighbours in the smaller class it places new samples between): a note.
#  13. The class-prior correction uses each fold's own class frequencies.
#  14. The majority-class stand-in (preprocessing.learner_fallback): its
#      answers are flagged, recorded in stand_in.csv and warned about, also
#      in a resumed and in a nested run.
#  15. The warnings and notes about inner folds (a class missing; ADASYN;
#      the K of SMOTE) come again when a rerun skips the saved folds.
#  16. build_test_split() stops on a draw that reserves nothing or a whole
#      class; describe_test_split() warns on a lopsided grouped draw.
#  17. check_outer_fold_groups(): one-group training parts stop in step 09.
#  18. outer_fold_class_warnings(): folds that test or train without a class.
#  19. certain_inner_fold_stop_text(): a tuning certain to stop, caught in
#      step 10 (glmnet, svm, adasyn; saved results of a rerun left out).
#  20. tuning_worker_stop_text(): more tuning workers than allowed per core.
#  21. Grouped outer repeated_cv with one group per fold becomes cv.
#  22. untested_outer_samples(): the samples, and whole groups, that no
#      outer fold tests (subsampling), for the notes of steps 09 and 14.
#  23. A rerun whose saved tuning or fold predictions were made on other
#      data, or with another class order (dataset.positive_class), stops.
# =============================================================================

# Packages the helpers use. mlr3's and bbotk's own log lines are switched
# off, so that the output stays readable.
suppressMessages({
  library(mlr3); library(mlr3learners); library(mlr3tuning); library(mlr3pipelines)
  library(mlr3hyperband)   # train_methods() tunes ranger with tnr("hyperband")
  library(paradox); library(data.table); library(dplyr)
})
lgr::get_logger("mlr3")$set_threshold("off"); lgr::get_logger("bbotk")$set_threshold("off")
# The helpers under test and those they call: config (report_note(),
# report_warning(), write_complete_file()), training (the learners,
# train_methods(), the class balancing, the stand-in, the learner seeds) and
# selection (select_features(), which the loop calls only with selecting =
# TRUE, never in this file).
source(file.path("R", "tabflux_config_helpers.R"))
source(file.path("R", "tabflux_evaluation_helpers.R"))
source(file.path("R", "tabflux_training_helpers.R"))
source(file.path("R", "tabflux_selection_helpers.R"))
# One check: stop with an R error unless cond is TRUE, else print a PASS line.
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

# ── toy data: 4 sites of unequal size, binary target ─────────────────────────
# 84 samples from 4 sites (30, 24, 18, 12), three random features, and the
# classes "case" / "control" drawn at random; x1 is shifted for "case", so a
# learner has something to find. The site column must be called `group`:
# step 05 copies the column named in dataset.group into tab_raw$group, which
# step 06 carries into tab, and the helpers look for that name.
set.seed(1)
n_per <- c(siteA = 30, siteB = 24, siteC = 18, siteD = 12)
dt <- data.table(
  x1 = rnorm(sum(n_per)), x2 = rnorm(sum(n_per)), x3 = rnorm(sum(n_per)),
  target = factor(sample(c("case", "control"), sum(n_per), TRUE)),
  group = factor(rep(names(n_per), times = n_per))
)
dt$x1 <- dt$x1 + ifelse(dt$target == "case", 1.2, 0)   # some signal
# The toy as an mlr3 task. grouped = TRUE gives the site column the "group"
# role, as step 09 does with dataset.group: every fold then keeps whole sites
# together. Either way the site column is not a feature.
make_task <- function(grouped) {
  backend <- as_data_backend(dt, primary_key = seq_len(nrow(dt)))
  t <- as_task_classif(backend, target = "target", id = "toy")
  if (grouped) t$set_col_roles("group", "group")
  t$col_roles$feature <- setdiff(t$col_roles$feature, "group")
  t
}
# task_g: grouped by site; task_p: plain. min_count: the number of samples
# in the rarest class; it caps the fold count of a task without groups.
task_g <- make_task(TRUE); task_p <- make_task(FALSE)
min_count <- min(table(dt$target))

# ── 1. fold builders: build_test_split(), build_outer_resampling() ───────────
# Step 09 builds the folds with them. The internal test set
# (evaluation.test_split) keeps whole sites on one side when grouped, keeps
# the class ratio when not, repeats with the same seed, and refuses 0.5 or
# more.
ok("test_split = 0 reserves nothing", is.null(build_test_split(task_g, 0, seed = 1)))
sp <- build_test_split(task_g, 0.25, seed = 1)
ok("grouped test split reserves whole sites, none shared with training",
   length(intersect(unique(dt$group[sp$train_ids]), unique(dt$group[sp$test_ids]))) == 0 &&
     setequal(c(sp$train_ids, sp$test_ids), seq_len(nrow(dt))))
# Without groups the target also gets the "stratum" role, as in step 09, so
# both sides keep the class ratio.
task_s <- make_task(FALSE); task_s$set_col_roles("target", c("target", "stratum"))
sp <- build_test_split(task_s, 0.2, seed = 1)
ok("stratified test split keeps both classes on both sides, ~20 % reserved",
   length(unique(dt$target[sp$test_ids])) == 2 && length(unique(dt$target[sp$train_ids])) == 2 &&
     abs(length(sp$test_ids) / nrow(dt) - 0.2) < 0.05)
ok("test split repeatable with the same seed",
   identical(build_test_split(task_s, 0.2, seed = 1)$test_ids, sp$test_ids))
ok("test_split >= 0.5 refused", inherits(try(build_test_split(task_g, 0.5, seed = 1), silent = TRUE), "try-error"))
# "holdout" is refused as evaluation.outer: a held-out test set is
# evaluation.test_split, reserved before the outer folds are drawn.
ok("'holdout' is no longer an outer strategy",
   inherits(try(build_outer_resampling("holdout", 10, 3, min_count, task_g), silent = TRUE), "try-error"))

# The outer folds (evaluation.outer): the number of folds each strategy gives
# on the toy, the caps (never more folds than sites when grouped, or than
# samples of the rarest class when plain), and lodo refused without groups.
r <- build_outer_resampling("lodo", 10, 3, min_count, task_g)
ok("lodo = one fold per site", r$iters == 4)
ok("lodo folds hold whole sites", all(sapply(1:4, function(i) length(unique(dt$group[r$test_set(i)])) == 1)))
r <- build_outer_resampling("cv", 10, 3, min_count, task_g)
ok("grouped cv capped at number of sites", r$iters == 4)
r <- build_outer_resampling("cv", 10, 3, min_count, task_p)
ok("plain cv keeps 10 folds when classes allow", r$iters == 10)
r <- build_outer_resampling("cv", 10, 3, 3, task_p)
ok("cv folds capped by rarest class", r$iters == 3)
r <- build_outer_resampling("repeated_cv", 5, 2, min_count, task_p)
ok("repeated cv = folds x repeats", r$iters == 10)
r <- build_outer_resampling("subsampling", 5, 4, min_count, task_p)
ok("subsampling = repeats splits, each testing 1/folds of the samples",
   r$iters == 4 && abs(length(r$test_set(1)) / nrow(dt) - 0.2) < 0.05)
r <- build_outer_resampling("loo", 5, 4, min_count, task_p)
ok("loo = one fold per sample", r$iters == nrow(dt))
ok("lodo without groups refused",
   inherits(try(build_outer_resampling("lodo", 5, 1, min_count, task_p), silent = TRUE), "try-error"))

# ── 2. equivalence with mlr3's nested resampling (AutoTuner in resample) ─────
# run_outer_evaluation() does nested resampling by hand: in each outer fold,
# tune on the training part, refit the chosen setting there, predict the
# test part (step 14 scores the predictions). Those steps, written out below,
# are checked against mlr3's own nested resampling (per-fold scores equal)
# with the same outer folds, inner scheme, list of k and measure, and a
# deterministic learner (kknn: no randomness once k is fixed). The loop is
# written here, not run_outer_evaluation(): this checks the principle, not
# TabFlux's own loop (part 3 runs that one).
# Nothing random may be left in the tuning, or the check would pass or fail
# by chance: resample() gives each outer fold its own random-number stream,
# so randomly drawn inner folds, or a grid tried in random order, would
# differ from the loop's. Hence:
#   - leave-one-out inner folds (each sample is the test part once), the
#     same set of folds whatever the random state;
#   - a fixed list of k (the 4 values grid_search with resolution 4 gives
#     between 3 and 15), tried in this order (design_points does not shuffle
#     it), so when two k tie on the inner score both paths keep the same
#     one, the first.
outer <- rsmp("cv", folds = 3); outer$instantiate(task_p)
inner <- rsmp("loo")
grid <- tnr("design_points", design = data.table(k = c(3L, 7L, 11L, 15L)))
lrn_k <- lrn("classif.kknn", predict_type = "prob", k = to_tune(3, 15))

at <- auto_tuner(tuner = grid, learner = lrn_k$clone(deep = TRUE), resampling = inner$clone(),
                 measure = msr("classif.bacc"), terminator = trm("none"))
set.seed(7); rr <- resample(task_p, at, outer, store_models = TRUE)
mlr3_scores <- rr$score(msr("classif.bacc"))$classif.bacc

# The same, written out: per outer fold, tune k on the training part (same
# inner scheme and list of k, set.seed(7) first), refit the chosen k, score
# the test part.
loop_scores <- sapply(seq_len(outer$iters), function(i) {
  tr <- task_p$clone(deep = TRUE)$filter(outer$train_set(i))
  te <- task_p$clone(deep = TRUE)$filter(outer$test_set(i))
  set.seed(7)
  inst <- ti(tr, lrn_k$clone(deep = TRUE), inner$clone(), msr("classif.bacc"), trm("none"))
  grid$optimize(inst)
  l <- lrn_k$clone(deep = TRUE); l$param_set$values <- inst$result_learner_param_vals
  l$train(tr)$predict(te)$score(msr("classif.bacc"))
})
cat("  mlr3 nested:", round(mlr3_scores, 4), "| loop:", round(loop_scores, 4), "\n")
ok("hand-written loop == AutoTuner-in-resample (per-fold scores identical)",
   isTRUE(all.equal(unname(loop_scores), unname(mlr3_scores))))

# ── 3. run_outer_evaluation() end to end on the toy task ─────────────────────
# The loop of step 14: in each outer fold, refit (nested = FALSE) or tune and
# refit (nested = TRUE) every learner on the training part, predict the test
# part, and save the predictions in <save_dir>/outer_fold_NN/. A rerun skips
# the folds whose predictions are saved. Here: ranger behind a scaling step,
# on the 4 leave-one-site-out folds.
tmp <- file.path(tempdir(), "outer_eval_test"); unlink(tmp, recursive = TRUE); dir.create(tmp)
methods <- list(ranger = "Random Forest")
setup <- build_classification_learners(methods, seed = 1, num_jobs = 1)
pipe <- po("scale", center = TRUE)
outer_g <- build_outer_resampling("lodo", 10, 3, min_count, task_g)

# nested = FALSE: the final model (here ranger with 20 trees, fitted on all
# samples) is refit on each fold's training part.
fixed <- as_learner(pipe %>>% setup$learners$ranger$clone(deep = TRUE)); fixed$id <- "ranger"
fixed$param_set$values$classif.ranger.num.trees <- 20L
fixed$train(task_g)
res_fixed <- run_outer_evaluation(
  task = task_g, outer_resampling = outer_g, methods = methods, nested = FALSE, selecting = FALSE,
  learners_best = list(ranger = fixed), selected_feats = NULL,
  train_args = list(), fs_args = list(seed = 1, num_threads = 1), save_dir = file.path(tmp, "fixed")
)
ok("nested=FALSE: one row per learner x fold", nrow(res_fixed$results) == 4)
ok("results carry the resampling for group lookup",
   inherits(res_fixed$results$resampling[[1]], "Resampling"))
ok("predictions cover exactly the fold's test rows",
   all(sapply(1:4, function(i) setequal(res_fixed$results$prediction[[i]]$row_ids, outer_g$test_set(i)))))
ok("per-fold prediction files written for resume",
   all(file.exists(file.path(tmp, "fixed", sprintf("outer_fold_%02d", 1:4), "predictions_ranger.rds"))))

# nested = TRUE: train_methods() tunes ranger inside every fold (Hyperband
# over its whole schedule: the slow part of this file). train_args holds the
# arguments step 14 hands to train_methods() for each fold.
tab <- as.data.frame(dt)   # train_methods() reads only its "group" column: inner folds leave one site out
train_args <- list(
  methods = methods, learners = setup$learners, preprocessing_pipe = pipe, preproc_params = list(),
  tab = tab, train_measures = c("classif.bacc", "classif.logloss"), fast_tuning = FALSE,
  learner_fallback = FALSE, num_threads = 2, tuning_workers = 2L, inner_folds = 2L, inner_repeats = 1L,   # 2 workers: parallel path
  term_min = 0.05, selection_rule = "one_se", eval_metrics = c("error", "logloss"),
  inner_resampling = NULL
)
res_nested <- run_outer_evaluation(
  task = task_g, outer_resampling = outer_g, methods = methods, nested = TRUE, selecting = FALSE,
  train_args = train_args, fs_args = list(seed = 1, num_threads = 1), save_dir = file.path(tmp, "nested")
)
ok("nested=TRUE: one row per learner x fold", nrow(res_nested$results) == 4)
ok("each fold tuned separately (tuning instance per fold on disk)",
   all(file.exists(file.path(tmp, "nested", sprintf("outer_fold_%02d", 1:4), "ranger_tuned_instance.rds"))))
# Resume: a second call finds every fold's predictions on disk and must not
# tune again (under 10 seconds, and fold 1's predictions cover the same
# samples).
t0 <- Sys.time()
res_again <- run_outer_evaluation(
  task = task_g, outer_resampling = outer_g, methods = methods, nested = TRUE, selecting = FALSE,
  train_args = train_args, fs_args = list(seed = 1, num_threads = 1), save_dir = file.path(tmp, "nested")
)
ok("resume reuses saved predictions", as.numeric(Sys.time() - t0, units = "secs") < 10 &&
     identical(res_again$results$prediction[[1]]$row_ids, res_nested$results$prediction[[1]]$row_ids))
# A rerun into a folder whose saved folds hold other samples (a run folder of
# an earlier TabFlux version, or one written before a change that moves
# samples between the folds): here folds 1 and 2 swap places. The run must
# stop and point to a new run folder (dataset.version), not credit one
# site's predictions to another.
fold_order <- c(2L, 1L, 3L, 4L)
outer_swapped <- mlr3::rsmp("custom")
outer_swapped$instantiate(task_g,
                          train_sets = lapply(fold_order, outer_g$train_set),
                          test_sets  = lapply(fold_order, outer_g$test_set))
swap_message <- tryCatch({
  run_outer_evaluation(
    task = task_g, outer_resampling = outer_swapped, methods = methods, nested = TRUE, selecting = FALSE,
    train_args = train_args, fs_args = list(seed = 1, num_threads = 1), save_dir = file.path(tmp, "nested"))
  "no error"
}, error = function(e) conditionMessage(e))
ok("resume stops when a saved fold predicts other samples than the fold holds out now",
   grepl("Outer fold 1", swap_message) && grepl("outer_fold_", swap_message) &&
     grepl("dataset.version", swap_message))
# A fold cut off after its tuning was saved, before its predictions: the
# saved tuning must have been made on the samples the fold trains on now.
# Same swap as above, on a copy of the run folder without fold 1's
# predictions.
partial_dir <- file.path(tmp, "partial")
dir.create(partial_dir)
file.copy(file.path(tmp, "nested", sprintf("outer_fold_%02d", 1:4)), partial_dir, recursive = TRUE)
unlink(file.path(partial_dir, "outer_fold_01", "predictions_ranger.rds"))
partial_message <- tryCatch({
  run_outer_evaluation(
    task = task_g, outer_resampling = outer_swapped, methods = methods, nested = TRUE, selecting = FALSE,
    train_args = train_args, fs_args = list(seed = 1, num_threads = 1), save_dir = partial_dir)
  "no error"
}, error = function(e) conditionMessage(e))
ok("resume stops when a cut-off fold's saved tuning was made on other samples",
   grepl("Outer fold 1", partial_message) && grepl("tuning files", partial_message))
# ... and the same cut-off fold on the same samples resumes: train_methods()
# refits the saved tuning (the saved model is deleted too, as when a run
# stops between tuning and refit), and the fold predicts its own samples.
unlink(file.path(partial_dir, "outer_fold_01", "ranger_tuned_learner.rds"))
res_partial <- run_outer_evaluation(
  task = task_g, outer_resampling = outer_g, methods = methods, nested = TRUE, selecting = FALSE,
  train_args = train_args, fs_args = list(seed = 1, num_threads = 1), save_dir = partial_dir)
ok("a cut-off fold on the same samples resumes from its saved tuning",
   setequal(res_partial$results$prediction[[1]]$row_ids, outer_g$test_set(1)))
# ... and a fold cut off after its learner had finished (tuning and fitted
# model saved, predictions not yet): train_methods() skips that learner, and
# the fold loads the saved model and fits it again with the same refit seed.
# That gives the saved model again, so the predictions equal those just
# made. A refit from the saved tuning would give them too, so the printed
# output is checked as well: train_methods() must have skipped ranger.
unlink(file.path(partial_dir, "outer_fold_01", "predictions_ranger.rds"))
finished_output <- capture.output(
  res_finished <- run_outer_evaluation(
    task = task_g, outer_resampling = outer_g, methods = methods, nested = TRUE, selecting = FALSE,
    train_args = train_args, fs_args = list(seed = 1, num_threads = 1), save_dir = partial_dir)
)
cat(finished_output, sep = "\n")   # into the log, as the other calls print
ok("a fold cut off after a learner finished reuses its saved model, same predictions",
   !any(grepl("Refit from saved tuning archive: ranger", finished_output, fixed = TRUE)) &&
     isTRUE(all.equal(res_finished$results$prediction[[1]]$prob, res_partial$results$prediction[[1]]$prob)))
# A run killed while saving a file leaves the temporary file of
# write_complete_file() (R/tabflux_config_helpers.R) behind, cut short:
# "<file>.partial-<process id>-<random part>". Nothing may read it. Files
# are read back by their exact names, except by check_saved_fold_tuning(),
# which lists the files ending in "_tuned_instance.rds": a leftover
# "ranger_tuned_instance.rds.partial-4242-1a2b3c" must not be among them, or
# the check would stop the run on it.
leftover_dir <- file.path(tmp, "leftover")
dir.create(leftover_dir)
writeLines("cut short by a killed run", file.path(leftover_dir, "ranger_tuned_instance.rds.partial-4242-1a2b3c"))
leftover_result <- tryCatch({
  check_saved_fold_tuning(leftover_dir, outer_g$train_set(1), 1)
  "not read"
}, error = function(e) conditionMessage(e))
ok("a temporary file left in a fold folder by a killed run is not read by the check of saved tuning",
   identical(leftover_result, "not read"))

# ── 4. call_by_name(): the recorded call must carry names, not values ────────
# run_outer_evaluation() calls train_methods() with it. do.call() would copy
# every argument value into the call R records. When train_methods() starts
# its parallel workers, the future package converts the calls that led there
# to bytes (serialises them), that copy included; with a large fold task
# this can pass R's 2 GB limit for one vector. probe() returns the call it
# received; big_arg (a million numbers) plays the fold task.
probe <- function(task_train, k) list(call = sys.call(), n = k)
big_arg <- runif(1e6)
res <- call_by_name(probe, list(task_train = big_arg, k = 3L))
stopifnot(res$n == 3L); cat("PASS: call_by_name passes the arguments through\n")
stopifnot(is.name(res$call$task_train), object.size(res$call) < 1e5)
cat("PASS: call_by_name records symbols, not the argument values\n")
stopifnot(inherits(try(call_by_name(probe, list(big_arg, 3L)), silent = TRUE), "try-error"))
cat("PASS: call_by_name refuses unnamed arguments\n")

# ── 5. choose_tuning_resampling(): the inner loop must not scale with groups ─
# evaluation.inner: auto picks the inner (tuning) resampling with it. On
# grouped data: leave-one-group-out up to max(inner_folds, 10) groups,
# k-fold over the groups above that, so the tuning cost does not grow with
# the number of groups. mk(g): a table like tab, 120 samples of two classes
# in g groups.
mk <- function(g) data.frame(target = factor(rep(c("a", "b"), 60)),
                             group = rep(paste0("g", seq_len(g)), length.out = 120))
r10 <- choose_tuning_resampling(mk(10), min_count = 60, inner_folds = 5, inner_repeats = 3, num_obs = 120, method = "ranger")
stopifnot(inherits(r10, "ResamplingLOO"))
cat("PASS: few groups still get leave-one-group-out\n")
r57 <- choose_tuning_resampling(mk(57), min_count = 60, inner_folds = 5, inner_repeats = 3, num_obs = 120, method = "ranger")
stopifnot(inherits(r57, "ResamplingCV"), r57$param_set$values$folds == 5L)
cat("PASS: many groups fall back to k-fold at inner_folds, not one fold per group\n")
r_big <- choose_tuning_resampling(mk(57), min_count = 60, inner_folds = 8, inner_repeats = 3, num_obs = 120, method = "ranger")
stopifnot(r_big$param_set$values$folds == 8L)
cat("PASS: the fold count follows evaluation.inner_folds\n")
# Without a group column the rules for ungrouped data apply: k-fold here,
# as num_obs (600) is 500 or more.
stopifnot(inherits(choose_tuning_resampling(data.frame(target = factor(rep(c("a","b"), 60))),
          60, 5, 3, 600, "ranger"), "ResamplingCV"))
cat("PASS: an ungrouped task is unaffected\n")
# inner_resampling_for_method(): a copy of an explicit evaluation.inner (so
# that drawing its folds leaves the one handed in untouched), or the auto
# choice above when it is NULL.
explicit_inner <- rsmp("cv", folds = 3)
chosen <- inner_resampling_for_method("kknn", explicit_inner, mk(10), 60, 5, 3, 120)
stopifnot(inherits(chosen, "ResamplingCV"), chosen$param_set$values$folds == 3,
          !identical(chosen, explicit_inner))
stopifnot(inherits(inner_resampling_for_method("ranger", NULL, mk(10), 60, 5, 3, 120), "ResamplingLOO"))
cat("PASS: inner_resampling_for_method() copies an explicit evaluation.inner, else takes the auto choice\n")

# ── 6. fit_inner_folds_to_groups(): never more inner folds than groups ───────
# With dataset.group set, every inner fold holds out whole groups. The fold
# count of cv / repeated_cv is set on the whole training data (step 09) or
# from evaluation.inner_folds (auto), but the training part of a nested outer
# fold lacks the groups the fold holds out: under lodo it keeps 3 of the 4
# toy sites. With 4 folds over 3 groups one fold would be empty, and mlr3
# would stop the run on it.
lodo_toy <- build_outer_resampling("lodo", 10, 3, min_count, task_g)
three_sites <- task_g$clone(deep = TRUE)$filter(lodo_toy$train_set(1))   # training part of the first lodo fold
fold_dir_label <- file.path(tempdir(), "outer_fold_02")   # only its name is used, for the note
# notes_of(): evaluate expr and collect the notes (messages) it gives instead
# of printing them; returns list(value, notes).
notes_of <- function(expr) {
  notes <- character()
  value <- withCallingHandlers(expr, message = function(m) {
    notes <<- c(notes, conditionMessage(m)); invokeRestart("muffleMessage")
  })
  list(value = value, notes = notes)
}
# evaluation.inner: cv with 10 folds asked, built as step 09 builds it on the
# whole toy task.
inner_four <- build_inner_resampling("cv", inner_folds = 10, inner_repeats = 2, min_count = min_count, task = task_g)
stopifnot(inner_four$param_set$values$folds == 4)   # capped at the 4 sites of the whole task
# On the 3-site training part: lowered to 3 folds with one note, the
# resampling handed in unchanged; once drawn, each fold holds out one site.
fit <- notes_of(fit_inner_folds_to_groups(inner_four, three_sites, "kknn", fold_dir_label))
stopifnot(fit$value$param_set$values$folds == 3,
          inner_four$param_set$values$folds == 4,   # the resampling handed in is not changed
          length(fit$notes) == 1,
          grepl("kknn, outer fold 2, tuning: inner folds reduced from 4 to 3 (number of groups in the training part).",
                fit$notes, fixed = TRUE))
fit$value$instantiate(three_sites)
stopifnot(all(sapply(seq_len(fit$value$iters), function(i) length(fit$value$test_set(i)) > 0)),
          all(sapply(seq_len(fit$value$iters), function(i) length(unique(dt$group[fit$value$test_set(i)])) == 1)))
cat("PASS: grouped cv with more folds than the training part has groups is lowered to one fold per group, with a note\n")
# repeated_cv lowered to one group per fold can only split one way, so
# every repeat would hold out the same groups again: it becomes cv over the
# 3 groups (each setting scored once), with ONE note that says both what
# was lowered and why the repeats are dropped.
fit_rcv <- notes_of(fit_inner_folds_to_groups(rsmp("repeated_cv", folds = 4, repeats = 2), three_sites, "kknn", fold_dir_label))
stopifnot(fit_rcv$value$id == "cv", fit_rcv$value$param_set$values$folds == 3,
          length(fit_rcv$notes) == 1,
          grepl("kknn, outer fold 2, tuning: inner folds reduced from 4 to 3 (number of groups in the training part); with one group per fold every repeat holds out the same groups, and evaluation.inner_repeats has no effect",
                fit_rcv$notes, fixed = TRUE))
fit_rcv$value$instantiate(three_sites)
stopifnot(fit_rcv$value$iters == 3, all(sapply(1:3, function(i) length(fit_rcv$value$test_set(i)) > 0)))
cat("PASS: repeated_cv lowered to one group per fold becomes cv over the groups, with one note\n")
# The same with exactly as many folds as groups (nothing lowered): cv, and
# the note says only why the repeats are dropped.
fit_rcv_equal <- notes_of(fit_inner_folds_to_groups(rsmp("repeated_cv", folds = 3, repeats = 2), three_sites, "kknn", fold_dir_label))
stopifnot(fit_rcv_equal$value$id == "cv", fit_rcv_equal$value$param_set$values$folds == 3,
          length(fit_rcv_equal$notes) == 1,
          grepl("3 inner folds over 3 groups leave one group per fold", fit_rcv_equal$notes, fixed = TRUE))
cat("PASS: repeated_cv with as many folds as groups becomes cv, with a note\n")
# Fewer folds than groups: each fold holds out several groups and each
# repeat draws another split, so repeated_cv keeps its repeats, without a
# note (2 folds over the 3 sites, 2 repeats = 4 folds drawn).
fit_rcv_fewer <- notes_of(fit_inner_folds_to_groups(rsmp("repeated_cv", folds = 2, repeats = 2), three_sites, "kknn", fold_dir_label))
stopifnot(fit_rcv_fewer$value$id == "repeated_cv", fit_rcv_fewer$value$param_set$values$repeats == 2,
          length(fit_rcv_fewer$notes) == 0)
fit_rcv_fewer$value$instantiate(three_sites)
stopifnot(fit_rcv_fewer$value$iters == 4)
cat("PASS: repeated_cv with fewer folds than groups keeps its repeats\n")
# Unchanged, without a note: enough groups, loo (one fold per group), TabPFN's
# single fit, an ungrouped task, or folds already drawn.
enough <- rsmp("cv", folds = 3)
drawn <- rsmp("cv", folds = 4); drawn$instantiate(task_g)
unchanged <- list(
  enough   = notes_of(fit_inner_folds_to_groups(enough, three_sites, "kknn", fold_dir_label)),
  loo      = notes_of(fit_inner_folds_to_groups(rsmp("loo"), three_sites, "kknn", fold_dir_label)),
  insample = notes_of(fit_inner_folds_to_groups(rsmp("insample"), three_sites, "tabpfn", fold_dir_label)),
  plain    = notes_of(fit_inner_folds_to_groups(rsmp("cv", folds = 10), task_p, "kknn", fold_dir_label)),
  drawn    = notes_of(fit_inner_folds_to_groups(drawn, three_sites, "kknn", fold_dir_label))
)
stopifnot(identical(unchanged$enough$value, enough), identical(unchanged$drawn$value, drawn),
          inherits(unchanged$loo$value, "ResamplingLOO"), inherits(unchanged$insample$value, "ResamplingInsample"),
          unchanged$plain$value$param_set$values$folds == 10,
          all(lengths(lapply(unchanged, `[[`, "notes")) == 0))
cat("PASS: enough groups, loo, insample, an ungrouped task and drawn folds are left as they are\n")
# A training part with a single group: no inner fold can hold out a group and
# leave samples to fit on. The run stops with a message that names the cause
# and what to change: in an outer fold's folder, evaluation.nested; for the
# final models (run folder), the data themselves (a single group in all,
# with evaluation.test_split 0) or evaluation.test_split.
one_site <- task_g$clone(deep = TRUE)$filter(which(dt$group == "siteA"))
single_in_fold <- tryCatch(fit_inner_folds_to_groups(rsmp("loo"), one_site, "kknn", fold_dir_label),
                           error = function(e) conditionMessage(e))
single_final <- tryCatch(fit_inner_folds_to_groups(rsmp("cv", folds = 3), one_site, "kknn", file.path(tempdir(), "run")),
                         error = function(e) conditionMessage(e))
stopifnot(grepl("kknn, outer fold 2, tuning: the training part keeps a single group (dataset.group)", single_in_fold, fixed = TRUE),
          grepl("evaluation.nested: false", single_in_fold, fixed = TRUE),
          grepl("kknn, tuning: the training part keeps a single group", single_final, fixed = TRUE),
          grepl("The data hold a single group, or evaluation.test_split leaves a single group for training.",
                single_final, fixed = TRUE),
          !grepl("evaluation.nested", single_final, fixed = TRUE))
cat("PASS: a training part with a single group stops with a message naming what to change\n")
# End to end: a nested run of kknn under lodo over the 4 sites, with
# evaluation.inner: cv and 4 folds (inner_four, as step 09 builds it). Every
# fold's training part has 3 sites, where 4 inner folds would leave one
# empty and mlr3 would stop ("DataBackend did not return the queried rows
# correctly"). Each fold must tune on 3 inner folds, with one note per fold,
# and a rerun that skips the saved folds must give the notes again.
kknn_methods <- list(kknn = "k-nearest neighbours")
kknn_setup <- build_classification_learners(kknn_methods, seed = 1, num_jobs = 1)
cap_args <- list(
  methods = kknn_methods, learners = kknn_setup$learners, preprocessing_pipe = po("scale", center = TRUE),
  preproc_params = list(), tab = as.data.frame(dt), train_measures = c("classif.bacc", "classif.logloss"),
  fast_tuning = FALSE, learner_fallback = FALSE, num_threads = 1, tuning_workers = 1L, inner_folds = 10L,
  inner_repeats = 2L, term_min = 0.05, selection_rule = "one_se", eval_metrics = c("error", "logloss"),
  inner_resampling = inner_four
)
cap_dir <- file.path(tempdir(), "inner_cap"); unlink(cap_dir, recursive = TRUE)
# One nested run into cap_dir: the printed lines (value) and the notes.
run_cap <- function() notes_of(capture.output(run_outer_evaluation(
  task = task_g, outer_resampling = lodo_toy, methods = kknn_methods, nested = TRUE, selecting = FALSE,
  train_args = cap_args, fs_args = list(seed = 1, num_threads = 1), save_dir = cap_dir)))
cap_first <- run_cap()
cap_notes <- grep("inner folds reduced from 4 to 3", cap_first$notes, value = TRUE)
fold_inner_iters <- sapply(1:4, function(i)
  readRDS(file.path(cap_dir, sprintf("outer_fold_%02d", i), "kknn_tuned_instance.rds"))$objective$resampling$iters)
stopifnot(length(cap_notes) == 4, all(fold_inner_iters == 3),
          all(file.exists(file.path(cap_dir, sprintf("outer_fold_%02d", 1:4), "predictions_kknn.rds"))))
cat("PASS: a nested lodo run with more inner folds than each fold's training part has groups runs, 3 inner folds per fold\n")
cap_again <- run_cap()
stopifnot(sum(grepl("fold skipped", cap_again$value)) == 4,
          identical(grep("inner folds reduced from 4 to 3", cap_again$notes, value = TRUE), cap_notes))
cat("PASS: a rerun that skips the saved folds gives the notes on the lowered inner folds again\n")

# ── 7. a rerun whose saved tuning used other inner folds stops ───────────────
# A rerun reuses each learner's saved tuning (<method>_tuned_instance.rds).
# One saved before evaluation.inner, inner_folds or inner_repeats changed
# must not be reused: the run stops and says what to delete.
# inner_resampling_text() describes how a resampling draws its folds; two
# with the same text draw them the same way.
stopifnot(identical(inner_resampling_text(rsmp("cv", folds = 8), TRUE), "cv over groups, 8 folds"),
          identical(inner_resampling_text(rsmp("repeated_cv", folds = 5, repeats = 3), FALSE),
                    "repeated_cv, 5 folds x 3 repeats"),
          identical(inner_resampling_text(rsmp("loo"), TRUE), "loo over groups, one group per fold"),
          identical(inner_resampling_text(rsmp("loo"), FALSE), "loo, one sample per fold"),
          identical(inner_resampling_text(rsmp("insample"), FALSE), "a single fit on the training rows"))
cat("PASS: inner_resampling_text() names the scheme, the grouping, the folds and the repeats\n")
# check_saved_inner_folds() reads only the saved tuning's resampling and
# task, so saved_like() builds a saved tuning from just those two.
# check_message(): the check's stop message, or "no stop".
saved_like <- function(resampling, task) list(objective = list(resampling = resampling, task = task))
saved_file <- file.path(tempdir(), "outer_fold_03", "kknn_tuned_instance.rds")
check_message <- function(saved, now, task_now) tryCatch({
  check_saved_inner_folds(saved, now, task_now, "kknn", saved_file); "no stop"
}, error = function(e) conditionMessage(e))
drawn_cv3 <- rsmp("cv", folds = 3); drawn_cv3$instantiate(three_sites)   # saved tunings keep drawn folds
# The same inner folds, or a saved tuning that keeps no resampling: no stop.
# Another fold count, grouping or scheme: a stop that names the learner, the
# file, both resamplings and what to do.
stopifnot(identical(check_message(saved_like(drawn_cv3, three_sites), rsmp("cv", folds = 3), three_sites), "no stop"),
          identical(check_message(list(objective = list()), rsmp("cv", folds = 3), three_sites), "no stop"))
changed_folds <- check_message(saved_like(drawn_cv3, three_sites), rsmp("cv", folds = 2), three_sites)
stopifnot(grepl("kknn, outer fold 3, tuning: the saved tuning (outer_fold_03/kknn_tuned_instance.rds) scored its settings on other inner folds (cv over groups, 3 folds) than this run would use (cv over groups, 2 folds).",
                changed_folds, fixed = TRUE),
          grepl("evaluation.inner, evaluation.inner_folds", changed_folds, fixed = TRUE),
          grepl("change dataset.version", changed_folds, fixed = TRUE),
          grepl("outer_fold_*/ folders", changed_folds, fixed = TRUE))
changed_grouping <- check_message(saved_like(drawn_cv3, three_sites), rsmp("cv", folds = 3), task_p)
changed_scheme <- check_message(saved_like(drawn_cv3, three_sites), rsmp("loo"), three_sites)
stopifnot(grepl("(cv over groups, 3 folds) than this run would use (cv, 3 folds)", changed_grouping, fixed = TRUE),
          grepl("than this run would use (loo over groups, one group per fold)", changed_scheme, fixed = TRUE))
cat("PASS: check_saved_inner_folds() passes the same inner folds and stops on other folds, grouping or scheme\n")
# End to end, on the nested run folder of part 6 (inner cv lowered to 3
# folds in every fold). A rerun with evaluation.inner: cv and 2 folds, or
# auto (leave-one-group-out on 3 groups), must stop on the skipped folds, not
# report the old estimate. cap_rerun(): that rerun with another inner
# resampling; returns the stop message, or "no stop".
cap_rerun <- function(inner_resampling, save_dir = cap_dir) {
  args <- cap_args; args$inner_resampling <- inner_resampling
  tryCatch({
    capture.output(suppressMessages(run_outer_evaluation(
      task = task_g, outer_resampling = lodo_toy, methods = kknn_methods, nested = TRUE, selecting = FALSE,
      train_args = args, fs_args = list(seed = 1, num_threads = 1), save_dir = save_dir)))
    "no stop"
  }, error = function(e) conditionMessage(e))
}
skipped_cv2 <- cap_rerun(rsmp("cv", folds = 2))
skipped_auto <- cap_rerun(NULL)   # drops the list element: evaluation.inner auto
stopifnot(grepl("kknn, outer fold 1, tuning: the saved tuning (outer_fold_01/kknn_tuned_instance.rds)", skipped_cv2, fixed = TRUE),
          grepl("(cv over groups, 3 folds) than this run would use (cv over groups, 2 folds)", skipped_cv2, fixed = TRUE),
          grepl("than this run would use (loo over groups, one group per fold)", skipped_auto, fixed = TRUE))
cat("PASS: a rerun with other inner folds stops on a nested fold it would skip\n")
# A fold cut off after its tuning was saved (no predictions): train_methods()
# would reuse that tuning, and must stop instead.
cut_dir <- file.path(tempdir(), "inner_changed_cut"); unlink(cut_dir, recursive = TRUE); dir.create(cut_dir)
file.copy(file.path(cap_dir, sprintf("outer_fold_%02d", 1:4)), cut_dir, recursive = TRUE)
unlink(file.path(cut_dir, "outer_fold_01", "predictions_kknn.rds"))
cut_cv2 <- cap_rerun(rsmp("cv", folds = 2), save_dir = cut_dir)
stopifnot(grepl("kknn, outer fold 1, tuning: the saved tuning (outer_fold_01/kknn_tuned_instance.rds)", cut_cv2, fixed = TRUE))
cat("PASS: a rerun with other inner folds stops on a nested fold cut off after its tuning\n")
# A skipped fold whose saved tuning keeps no inner folds (a hand-made file
# holding only list(result = NULL), like the one in
# tests/test_training_helpers.R): nothing to compare, so the rerun goes on
# (the check for inner folds without a class notes that it could not run).
bare_dir <- file.path(tempdir(), "inner_bare_tuning"); unlink(bare_dir, recursive = TRUE); dir.create(bare_dir)
file.copy(file.path(cap_dir, sprintf("outer_fold_%02d", 1:4)), bare_dir, recursive = TRUE)
saveRDS(list(result = NULL), file.path(bare_dir, "outer_fold_01", "kknn_tuned_instance.rds"))
stopifnot(identical(cap_rerun(inner_four, save_dir = bare_dir), "no stop"))
cat("PASS: a skipped fold whose saved tuning keeps no inner folds does not stop the rerun\n")
# The final models (step 13): train_methods() into a run folder, then again
# with evaluation.inner changed (stops), and with it unchanged (skips the
# learner, whose tuning and model are saved).
final_dir <- file.path(tempdir(), "inner_changed_final"); unlink(final_dir, recursive = TRUE); dir.create(final_dir)
# train_final(): train_methods() on the whole toy task into final_dir;
# returns its result, or the stop message.
train_final <- function(inner_resampling) {
  args <- cap_args; args$inner_resampling <- inner_resampling
  tryCatch(suppressMessages(call_by_name(train_methods, c(
    list(task_train = task_g, save_dir = final_dir, assign_env = new.env(), min_count = min_count,
         num_feat = 3L, num_obs = task_g$nrow, seed = 242L), args))),
    error = function(e) conditionMessage(e))
}
invisible(capture.output(first_final <- train_final(rsmp("cv", folds = 4))))
invisible(capture.output(final_changed <- train_final(rsmp("cv", folds = 3))))
invisible(capture.output(final_same <- train_final(rsmp("cv", folds = 4))))
stopifnot(is.list(first_final), names(first_final) == "kknn",
          is.character(final_changed),
          grepl("kknn, tuning: the saved tuning (kknn_tuned_instance.rds) scored its settings on other inner folds (cv over groups, 4 folds) than this run would use (cv over groups, 3 folds).",
                final_changed, fixed = TRUE),
          is.list(final_same), length(final_same) == 0)
cat("PASS: the final models' saved tuning is reused with the same inner folds and stops the rerun with others\n")

# ── 8. a rerun with the other design (evaluation.nested) stops ───────────────
# A rerun reuses a fold's saved predictions by the fold's number. Predictions
# made with the other evaluation.nested setting must not be reported as this
# run's: the run stops. Each fold records its design in design.csv; a fold
# folder without that record is judged by its saved tunings, which only a
# nested run writes (saved_fold_design()).
design_dir <- file.path(tempdir(), "design_record"); unlink(design_dir, recursive = TRUE); dir.create(design_dir)
# write_design(): a design.csv with the given value, in design_dir.
write_design <- function(value) utils::write.csv(data.frame(setting = "evaluation.nested", value = value),
                                                 file.path(design_dir, "design.csv"), row.names = FALSE)
# saved_fold_design() on one folder in five states: record "true", record
# "false", an unreadable record, no record and no tuning, no record and a
# tuning.
write_design("true");  from_true <- saved_fold_design(design_dir, "kknn")
write_design("false"); from_false <- saved_fold_design(design_dir, "kknn")
writeLines("not a record", file.path(design_dir, "design.csv")); from_garbage <- saved_fold_design(design_dir, "kknn")
unlink(file.path(design_dir, "design.csv")); from_nothing <- saved_fold_design(design_dir, "kknn")
saveRDS("a tuning", file.path(design_dir, "kknn_tuned_instance.rds")); from_tuning <- saved_fold_design(design_dir, "kknn")
stopifnot(isTRUE(from_true$nested), identical(from_true$evidence, "its design.csv says so"),
          identical(from_false$nested, FALSE),
          identical(from_garbage$nested, FALSE), identical(from_nothing$nested, FALSE),
          identical(from_nothing$evidence, "the fold's folder holds no saved tuning"),
          isTRUE(from_tuning$nested),
          identical(from_tuning$evidence, "the fold's folder holds a saved tuning of every learner, which only a nested run writes"))
cat("PASS: saved_fold_design() reads design.csv, else judges by the saved tunings\n")
# Tunings of some learners only (a nested run cut off inside the fold, then
# refit by a rerun with evaluation.nested false): the design cannot be told
# (NA), so a rerun stops with either setting, with the same message.
from_some <- saved_fold_design(design_dir, c("kknn", "glmnet"))
some_message_nested <- other_design_message(2, file.path(design_dir, "outer_fold_02"), from_some, TRUE)
stopifnot(is.na(from_some$nested),
          identical(from_some$evidence, "the fold's folder holds the saved tuning of kknn but not of glmnet"),
          !identical(from_some$nested, TRUE), !identical(from_some$nested, FALSE),
          grepl("Outer fold 2: which evaluation.nested setting made the predictions saved in outer_fold_02/ cannot be told (the fold's folder holds the saved tuning of kknn but not of glmnet).",
                some_message_nested, fixed = TRUE),
          grepl("change dataset.version", some_message_nested, fixed = TRUE),
          identical(other_design_message(2, file.path(design_dir, "outer_fold_02"), from_some, FALSE),
                    some_message_nested))
cat("PASS: a fold with the saved tunings of only some learners cannot be told, and stops a rerun with either setting\n")
# Runs on the 4-site toy task with kknn: nested (cap_dir, the run folder of
# part 6) and not nested (a fitted kknn refit per fold).
fixed_kknn <- as_learner(po("scale", center = TRUE) %>>% kknn_setup$learners$kknn$clone(deep = TRUE))
fixed_kknn$id <- "kknn"; fixed_kknn$train(task_g)
# design_run(): one run into save_dir; returns the result and the number of
# folds skipped, or the stop message.
design_run <- function(save_dir, nested) tryCatch({
  output <- capture.output(result <- suppressMessages(run_outer_evaluation(
    task = task_g, outer_resampling = lodo_toy, methods = kknn_methods, nested = nested, selecting = FALSE,
    learners_best = list(kknn = fixed_kknn), train_args = cap_args, fs_args = list(seed = 1, num_threads = 1),
    save_dir = save_dir)))
  list(result = result, skipped = sum(grepl("fold skipped", output)))
}, error = function(e) conditionMessage(e))
# record_of(): the design written in a fold's design.csv ("true" / "false"),
# its row "evaluation.nested" (the file also holds the data rows of part 23).
record_of <- function(save_dir, fold = 1) {
  record <- utils::read.csv(file.path(save_dir, sprintf("outer_fold_%02d", fold), "design.csv"), colClasses = "character")
  record$value[record$setting == "evaluation.nested"]
}
# A run with evaluation.nested false writes "false" in each fold's design.csv
# (the nested runs of part 6 wrote "true" in cap_dir); then each design
# reruns into the other's folder and must stop, naming both settings.
nn_dir <- file.path(tempdir(), "design_not_nested"); unlink(nn_dir, recursive = TRUE)
nn_first <- design_run(nn_dir, nested = FALSE)
stopifnot(is.list(nn_first), all(sapply(1:4, function(i) record_of(nn_dir, i)) == "false"),
          identical(record_of(cap_dir), "true"))
cat("PASS: each fold records the design its predictions were made with\n")
nested_into_nn <- design_run(nn_dir, nested = TRUE)
nn_into_nested <- design_run(cap_dir, nested = FALSE)
stopifnot(grepl("Outer fold 1: the predictions saved in outer_fold_01/ were made by a run with evaluation.nested: false (its design.csv says so), and this run has evaluation.nested: true.",
                nested_into_nn, fixed = TRUE),
          grepl("change dataset.version", nested_into_nn, fixed = TRUE),
          grepl("delete its outer_fold_*/ folders", nested_into_nn, fixed = TRUE),
          grepl("Outer fold 1: the predictions saved in outer_fold_01/ were made by a run with evaluation.nested: true (its design.csv says so), and this run has evaluation.nested: false.",
                nn_into_nested, fixed = TRUE))
cat("PASS: a rerun with the other evaluation.nested stops on saved fold predictions, both ways\n")
# Fold folders without design.csv (saved before these records existed): a
# rerun with the other design stops on the design, judged by the saved
# tunings; one with the same design passes that check and then stops on the
# missing record of the data the predictions were made on (part 23), with
# the advice to delete only the fold folders. copy_without_records(): the 4
# fold folders of `from`, copied into `to` without their design.csv.
copy_without_records <- function(from, to) {
  unlink(to, recursive = TRUE); dir.create(to)
  file.copy(file.path(from, sprintf("outer_fold_%02d", 1:4)), to, recursive = TRUE)
  unlink(file.path(to, sprintf("outer_fold_%02d", 1:4), "design.csv"))
  to
}
old_nn <- copy_without_records(nn_dir, file.path(tempdir(), "design_old_not_nested"))
old_nested <- copy_without_records(cap_dir, file.path(tempdir(), "design_old_nested"))
old_nn_nested <- design_run(old_nn, nested = TRUE)
old_nn_same <- design_run(old_nn, nested = FALSE)
old_nested_same <- design_run(old_nested, nested = TRUE)
no_record_text <- "the predictions saved in outer_fold_01/ have no record of the data they were made on"
stopifnot(grepl("evaluation.nested: false (the fold's folder holds no saved tuning), and this run has evaluation.nested: true",
                old_nn_nested, fixed = TRUE),
          is.character(old_nn_same), grepl(no_record_text, old_nn_same, fixed = TRUE),
          grepl("delete its outer_fold_*/ folders (the final models can stay)", old_nn_same, fixed = TRUE),
          is.character(old_nested_same), grepl(no_record_text, old_nested_same, fixed = TRUE))
cat("PASS: fold folders saved without design.csv stop with the other design, and with the same design on the missing data record\n")
# The record decides when a folder holds both: predictions refit by a run
# with nested: false next to the tunings of an earlier nested run. Judged by
# the tunings alone, a nested rerun would take those predictions as its own.
both_dir <- copy_without_records(cap_dir, file.path(tempdir(), "design_both"))
unlink(file.path(both_dir, sprintf("outer_fold_%02d", 1:4), "predictions_kknn.rds"))
both_refit <- design_run(both_dir, nested = FALSE)
both_nested <- design_run(both_dir, nested = TRUE)
stopifnot(is.list(both_refit), file.exists(file.path(both_dir, "outer_fold_01", "kknn_tuned_instance.rds")),
          grepl("evaluation.nested: false (its design.csv says so)", both_nested, fixed = TRUE))
cat("PASS: design.csv, not the leftover tunings, decides the design of refit predictions\n")

# ── 9. the outer loop keeps every feature of the task it is handed ───────────
# Step 14 hands run_outer_evaluation() the task with every candidate taxon
# (task_train_base), so that in a nested run each fold selects from all of
# them. Handed a task that feature selection had already reduced, each fold
# would choose from a shortlist drawn with its held-out samples in view.
# Here: 40 features and a featureless learner; every fold must report 40.
set.seed(1)
n <- 60; p_feat <- 40
dt_leak <- data.table::data.table(target = factor(rep(c("a","b"), n/2)),
                                  group = rep(paste0("g", 1:4), length.out = n))
for (j in seq_len(p_feat)) dt_leak[[paste0("f", j)]] <- rnorm(n)
tsk_full <- mlr3::as_task_classif(dt_leak, target = "target")
tsk_full$set_col_roles("group", "group")
rs <- mlr3::rsmp("cv", folds = 2); rs$instantiate(tsk_full)
res <- run_outer_evaluation(
  task = tsk_full, outer_resampling = rs, methods = c(featureless = "Featureless"),
  nested = FALSE, selecting = FALSE, learners_best = list(featureless = mlr3::lrn("classif.featureless", predict_type = "prob")),
  selected_feats = NULL, train_args = list(), fs_args = list(seed = 1, num_threads = 1),
  save_dir = file.path(tempdir(), "leaktest"))
stopifnot(all(res$fold_info$n_features == p_feat))
cat("PASS: the outer loop sees every feature of the task it is handed\n")

# ── 10. a class held out with the only group that carries it is reported ─────
# Group g4 is the only group with class "c": leave-one-group-out has one fold
# whose test part holds a class its training part never saw. Every such
# sample is scored wrong there, so the loop must report it: fold_info
# records the class (classes_untrainable), and a warning says so (expected
# here, and muted).
dt_u <- data.table::data.table(
  target = factor(c(rep("a", 20), rep("b", 20), rep("c", 10))),
  group  = c(rep(c("g1", "g2", "g3"), length.out = 40), rep("g4", 10)))
for (j in 1:5) dt_u[[paste0("f", j)]] <- rnorm(50)
tsk_u <- mlr3::as_task_classif(dt_u, target = "target"); tsk_u$set_col_roles("group", "group")
rs_u <- mlr3::rsmp("loo"); rs_u$instantiate(tsk_u)
res_u <- withCallingHandlers(
  run_outer_evaluation(task = tsk_u, outer_resampling = rs_u, methods = c(featureless = "Featureless"),
    nested = FALSE, selecting = FALSE,
    learners_best = list(featureless = mlr3::lrn("classif.featureless", predict_type = "prob")),
    selected_feats = NULL, train_args = list(), fs_args = list(seed = 1, num_threads = 1),
    save_dir = file.path(tempdir(), "untrainable")),
  warning = function(w) { if (grepl("not in the training part", conditionMessage(w))) invokeRestart("muffleWarning") })
stopifnot(sum(res_u$fold_info$classes_untrainable == "c") == 1,
          sum(res_u$fold_info$classes_untrainable == "") == 3)
cat("PASS: a test class absent from training is recorded per fold\n")

# The same folds with glmnet, which cannot be fitted on a training part that
# lacks a class: the refit in the fold that holds out g4 stops the run with
# glmnet's own error. The warning before it must name glmnet, quote that
# error and offer preprocessing.learner_fallback
# (outer_fold_class_warning_text(), R/tabflux_training_helpers.R).
glmnet_u_warnings <- character()
glmnet_u_error <- tryCatch(withCallingHandlers(
  run_outer_evaluation(task = tsk_u, outer_resampling = rs_u, methods = c(glmnet = "GLM elastic net"),
    nested = FALSE, selecting = FALSE,
    learners_best = list(glmnet = mlr3::lrn("classif.glmnet", predict_type = "prob")),
    selected_feats = NULL, train_args = list(), fs_args = list(seed = 1, num_threads = 1),
    save_dir = file.path(tempdir(), "untrainable_glmnet")),
  warning = function(w) {
    glmnet_u_warnings <<- c(glmnet_u_warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }),
  error = function(e) conditionMessage(e))
outer_u_warning <- grep("^Outer fold [0-9]+: class\\(es\\) c occur", glmnet_u_warnings, value = TRUE)
ok("an outer fold without a class: the warning names glmnet, its error and preprocessing.learner_fallback, before glmnet stops the run there",
   length(outer_u_warning) == 1 &&
     grepl("glmnet cannot be fitted on this training part", outer_u_warning, fixed = TRUE) &&
     grepl("1 or 0 observations", outer_u_warning, fixed = TRUE) &&
     grepl("or set preprocessing.learner_fallback: true", outer_u_warning, fixed = TRUE) &&
     is.character(glmnet_u_error) && grepl("1 or 0 observations", glmnet_u_error, fixed = TRUE))
# run_outer_evaluation() hands the warning the run's setting: the folds hold
# out whole groups here, so the warning names the groups as the cause; with
# train_args$learner_fallback TRUE it says the stand-in answers instead of
# advising to turn it on. (The plain glmnet learner here has no stand-in, so
# the refit still stops; only the warning's text is checked.)
fallback_u_warnings <- character()
invisible(tryCatch(withCallingHandlers(
  run_outer_evaluation(task = tsk_u, outer_resampling = rs_u, methods = c(glmnet = "GLM elastic net"),
    nested = FALSE, selecting = FALSE,
    learners_best = list(glmnet = mlr3::lrn("classif.glmnet", predict_type = "prob")),
    selected_feats = NULL, train_args = list(learner_fallback = TRUE), fs_args = list(seed = 1, num_threads = 1),
    save_dir = file.path(tempdir(), "untrainable_glmnet_fallback")),
  warning = function(w) {
    fallback_u_warnings <<- c(fallback_u_warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }),
  error = function(e) conditionMessage(e)))
fallback_u_warning <- grep("^Outer fold [0-9]+: class\\(es\\) c occur", fallback_u_warnings, value = TRUE)
ok("run_outer_evaluation() passes the grouping and learner_fallback to the outer-fold warning",
   grepl("The outer folds hold out whole groups (dataset.group)", outer_u_warning, fixed = TRUE) &&
     length(fallback_u_warning) == 1 &&
     grepl("the majority-class stand-in answers for those fits", fallback_u_warning, fixed = TRUE) &&
     !grepl("set preprocessing.learner_fallback: true", fallback_u_warning, fixed = TRUE))

# ── 11. an outer fold whose training part keeps a single sample of a class ───
# glmnet needs at least two samples of each class. Here class c has one
# sample in g3 and nine in g4: the leave-one-group-out fold that holds out g4
# keeps one, and the refit of glmnet there stops the run with glmnet's own
# error. The warning before it must say why
# (outer_fold_single_sample_warning_text(), R/tabflux_training_helpers.R).
dt_s <- data.table::data.table(
  target = factor(c(rep("a", 20), rep("b", 20), rep("c", 10))),
  group  = c(rep(c("g1", "g2", "g3"), length.out = 40), "g3", rep("g4", 9)))
for (j in 1:5) dt_s[[paste0("f", j)]] <- rnorm(50)
tsk_s <- mlr3::as_task_classif(dt_s, target = "target"); tsk_s$set_col_roles("group", "group")
rs_s <- mlr3::rsmp("loo"); rs_s$instantiate(tsk_s)
single_warnings <- character()
single_error <- tryCatch(withCallingHandlers(
  invisible(capture.output(run_outer_evaluation(task = tsk_s, outer_resampling = rs_s, methods = c(glmnet = "GLM elastic net"),
    nested = FALSE, selecting = FALSE,
    learners_best = list(glmnet = mlr3::lrn("classif.glmnet", predict_type = "prob")),
    selected_feats = NULL, train_args = list(), fs_args = list(seed = 1, num_threads = 1),
    save_dir = file.path(tempdir(), "single_sample_glmnet")))),
  warning = function(w) {
    single_warnings <<- c(single_warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }),
  error = function(e) conditionMessage(e))
single_warning <- grep("^Outer fold [0-9]+: the training part keeps a single sample of class\\(es\\) c\\.", single_warnings, value = TRUE)
ok("an outer fold that keeps a single sample of a class: the warning names glmnet and its error, before glmnet stops the run there",
   length(single_warning) == 1 &&
     grepl("glmnet needs at least two samples of each class", single_warning, fixed = TRUE) &&
     is.character(single_error) && grepl("1 or 0 observations", single_error, fixed = TRUE))

# ── 12. an outer fold whose refit lowers the chosen K of the class balancing ─
# With evaluation.nested false, each outer fold refits the settings chosen on
# the whole training data. SMOTE needs K + 1 samples of the smaller class;
# where the fold's training part keeps fewer, PipeOpSmoteCapped
# (R/tabflux_training_helpers.R) lowers K for that fit, and
# run_outer_evaluation() gives a note per learner and fold
# (outer_fold_k_note_text()). Here pos has 4 samples in g1 and 2 in g2, and
# the chosen K is 4: the fold that holds out g1 keeps 2 (K lowered to 1), the
# one that holds out g2 keeps 4 (K lowered to 3), the other two keep all 6.
# Plain po("smote") can make rows of missing values in such a fit, on which
# kknn stops.
set.seed(12)
dt_k <- data.table::data.table(
  target = factor(c(rep("neg", 40), rep("pos", 6)), levels = c("neg", "pos")),
  group  = c(rep(c("g1", "g2", "g3", "g4"), each = 10), rep("g1", 4), rep("g2", 2)))
for (j in 1:3) dt_k[[paste0("f", j)]] <- rnorm(46)
tsk_k <- mlr3::as_task_classif(dt_k, target = "target"); tsk_k$set_col_roles("group", "group")
rs_k <- mlr3::rsmp("loo"); rs_k$instantiate(tsk_k)
# kknn behind the end of step 10's graph on a grouped task (the group role
# dropped, then the class balancing), with K chosen as 4.
kknn_capped <- mlr3::as_learner(mlr3pipelines::po("colroles", new_role = list(group = character(0))) %>>%
                                  PipeOpSmoteCapped$new() %>>% mlr3::lrn("classif.kknn", predict_type = "prob"))
kknn_capped$param_set$values$smote.K <- 4L
k_notes <- character()
k_result <- withCallingHandlers(
  {
    k_run <- NULL
    invisible(capture.output(k_run <- run_outer_evaluation(task = tsk_k, outer_resampling = rs_k, methods = c(kknn = "k-nearest neighbours"),
      nested = FALSE, selecting = FALSE, learners_best = list(kknn = kknn_capped),
      selected_feats = NULL, train_args = list(), fs_args = list(seed = 1, num_threads = 1),
      save_dir = file.path(tempdir(), "lowered_k"))))
    k_run
  },
  message = function(m) {
    k_notes <<- c(k_notes, sub("\n$", "", conditionMessage(m)))   # message() ends the text with a newline
    invokeRestart("muffleMessage")
  })
k_note_lines <- grep("^kknn, outer fold [0-9]+: the training part keeps only", k_notes, value = TRUE)
ok("an outer fold whose refit needs more samples than it keeps: K is lowered, the fold is predicted, and a note says so",
   length(k_note_lines) == 2 &&
     sum(grepl("keeps only 2 samples of its smaller class, too few for the class balancing of preprocessing.smote: smote with the chosen K of 4, which needs K + 1 of them; for this fit K is lowered to 1.",
               k_note_lines, fixed = TRUE)) == 1 &&
     sum(grepl("keeps only 4 samples of its smaller class", k_note_lines, fixed = TRUE) &
           endsWith(k_note_lines, "K is lowered to 3.")) == 1 &&
     nrow(k_result$results) == 4)
# A rerun into the same folder skips the four folds, as their predictions are
# saved. The two notes must come again, so that the report of a resumed run
# says what the first run said: run_outer_evaluation() gives them before it
# looks for saved predictions.
k_rerun_notes <- character()
withCallingHandlers(
  invisible(capture.output(run_outer_evaluation(task = tsk_k, outer_resampling = rs_k, methods = c(kknn = "k-nearest neighbours"),
    nested = FALSE, selecting = FALSE, learners_best = list(kknn = kknn_capped),
    selected_feats = NULL, train_args = list(), fs_args = list(seed = 1, num_threads = 1),
    save_dir = file.path(tempdir(), "lowered_k")))),
  message = function(m) {
    k_rerun_notes <<- c(k_rerun_notes, sub("\n$", "", conditionMessage(m)))
    invokeRestart("muffleMessage")
  })
ok("a rerun that skips those folds gives the same notes again",
   identical(sort(grep("^kknn, outer fold [0-9]+: the training part keeps only", k_rerun_notes, value = TRUE)),
             sort(k_note_lines)))

# ── 13. outer folds: the prior correction uses each fold's OWN frequencies ───
# With evaluation.prior_correction: true, step 14 passes prior_correction =
# TRUE: each predicted class is the one whose probability, divided by the
# class's frequency in the fold's training part, is largest
# (apply_prior_correction(), R/tabflux_training_helpers.R). Three classes of
# 60, 20 and 10 samples, two informative features, grouped 3-fold cv. The
# loop below recomputes the rule by hand for every fold; as in
# apply_prior_correction(), a class absent from the training part is
# divided by 1 and a tie goes to the first class.
set.seed(11)
dt_p <- data.table::data.table(target = factor(c(rep("a", 60), rep("b", 20), rep("c", 10))),
                               group = rep(paste0("g", 1:6), length.out = 90))
for (j in 1:6) dt_p[[paste0("f", j)]] <- rnorm(90) + ifelse(j <= 2, as.integer(dt_p$target), 0)
tsk_p <- mlr3::as_task_classif(dt_p, target = "target"); tsk_p$set_col_roles("group", "group")
rs_p <- mlr3::rsmp("cv", folds = 3); rs_p$instantiate(tsk_p)
rf <- mlr3::lrn("classif.ranger", predict_type = "prob", num.trees = 100)
res_p <- run_outer_evaluation(task = tsk_p, outer_resampling = rs_p, methods = c(ranger = "RF"),
  nested = FALSE, selecting = FALSE, learners_best = list(ranger = rf), selected_feats = NULL,
  train_args = list(), fs_args = list(seed = 1, num_threads = 1),
  save_dir = file.path(tempdir(), "priorcorr"), prior_correction = TRUE)
for (i in seq_len(rs_p$iters)) {
  pr <- res_p$results$prediction[[i]]
  pri <- prop.table(table(factor(tsk_p$truth(rs_p$train_set(i)), levels = colnames(pr$prob))))
  pri[pri == 0] <- 1
  want <- colnames(pr$prob)[max.col(sweep(pr$prob, 2, as.numeric(pri), "/"), ties.method = "first")]
  stopifnot(identical(as.character(pr$response), want))
}
cat("PASS: outer-fold labels use each fold's training class frequencies\n")

# ── 14. the folds the majority-class stand-in answered for ───────────────────
# With preprocessing.learner_fallback, the majority-class stand-in (mlr3's
# featureless learner: it ignores the taxa and answers with the class
# proportions of its training samples) answers for a learner whose fit or
# prediction failed. Each fold must flag, record and warn about those
# answers, and a resumed run must read the record back and warn again.
# This part has a task of its own: 4 groups of 15 samples, each group holding
# both classes, so a 2-fold split by groups always trains on both. No fold
# then warns about a class missing from training, and the exact warning
# counts below count the stand-in's warnings only.
set.seed(1)
dt_si <- data.table::data.table(target = factor(rep(c("a", "b"), 30)),
                                group = rep(paste0("g", 1:4), each = 15))
for (j in 1:5) dt_si[[paste0("f", j)]] <- rnorm(60)
task_si <- mlr3::as_task_classif(dt_si, target = "target")
task_si$set_col_roles("group", "group")
rs_si <- mlr3::rsmp("cv", folds = 2); rs_si$instantiate(task_si)
# Two learners on this task: a working one and one that always fails in
# training (classif.debug, error_train = 1), both behind a one-step graph with
# the stand-in that preprocessing.learner_fallback gives them (set_stand_in(),
# training helpers). The failing learner's folds must be flagged "all
# samples", with a warning per fold, and recorded in each fold's
# stand_in.csv; the working learner's folds "none". The learners are named
# glmnet and kknn only because every learner needs a seed number
# (learner_seed()); they are not those learners.
stand_in_dir <- file.path(tempdir(), "stand_in_folds")
unlink(stand_in_dir, recursive = TRUE)
stand_in_learners <- list(
  glmnet = set_stand_in(as_learner(po("nop") %>>% lrn("classif.debug", predict_type = "prob")), TRUE),
  kknn = set_stand_in(as_learner(po("nop") %>>% lrn("classif.debug", predict_type = "prob", error_train = 1)), TRUE)
)
# One run (nested = FALSE) into stand_in_dir: its result and its warnings.
run_with_stand_in <- function() {
  fold_warnings <- character()
  result <- withCallingHandlers(
    run_outer_evaluation(task = task_si, outer_resampling = rs_si, methods = c(glmnet = "works", kknn = "fails"),
      nested = FALSE, selecting = FALSE, learners_best = stand_in_learners, selected_feats = NULL,
      train_args = list(), fs_args = list(seed = 1, num_threads = 1), save_dir = stand_in_dir),
    warning = function(w) { fold_warnings <<- c(fold_warnings, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(result = result, warnings = fold_warnings)
}
first_run <- run_with_stand_in()
flags <- first_run$result$stand_in
ok("every learner x fold gets a stand-in flag",
   nrow(flags) == 4 && identical(sort(unique(flags$iteration)), 1:2))
ok("the folds of the failing learner are flagged 'all samples', the working one's 'none'",
   all(flags$stand_in[flags$learner_id == "kknn"] == "all samples") &&
     all(flags$stand_in[flags$learner_id == "glmnet"] == "none"))
# One warning per answered fold, in fold order, and no other warning.
ok("each answered fold gets a warning naming the learner and the fold",
   length(first_run$warnings) == 2 &&
     startsWith(first_run$warnings[1], "kknn, outer fold 1, test part: the majority-class stand-in answered for all ") &&
     startsWith(first_run$warnings[2], "kknn, outer fold 2, test part: the majority-class stand-in answered for all "))
fold_record <- read.csv(file.path(stand_in_dir, "outer_fold_01", "stand_in.csv"), colClasses = "character")
kknn_row <- fold_record[fold_record$method == "kknn", ]
glmnet_row <- fold_record[fold_record$method == "glmnet", ]
ok("the fold's stand_in.csv, next to its predictions, has a row per learner: the answer, or 'none'",
   nrow(fold_record) == 2 && all(fold_record$where == "test part") &&
     startsWith(kknn_row$answered, "all ") && startsWith(kknn_row$cause, "the fit failed: ") &&
     glmnet_row$answered == "none")
# A resumed run reads the saved predictions back and must keep the flags (the
# record was saved with them) and warn again about the recorded answers, as
# the first run did, and about nothing else.
resumed_run <- run_with_stand_in()
ok("a resumed run reads the flags back with the saved predictions",
   identical(resumed_run$result$stand_in, flags))
ok("a resumed run warns again about each recorded answer, and about nothing else",
   length(resumed_run$warnings) == 2 &&
     all(grepl("(read back with the fold's saved results)", resumed_run$warnings, fixed = TRUE)) &&
     startsWith(resumed_run$warnings[1], "kknn, outer fold 1, test part: the majority-class stand-in answered for all ") &&
     startsWith(resumed_run$warnings[2], "kknn, outer fold 2, test part: "))
# Predictions without a stand_in.csv (saved before these records existed;
# here fold 2's record is deleted): their flags must say so ("not
# recorded", with a warning), never "none".
invisible(file.remove(file.path(stand_in_dir, "outer_fold_02", "stand_in.csv")))
unrecorded_run <- run_with_stand_in()
fold2 <- unrecorded_run$result$stand_in[unrecorded_run$result$stand_in$iteration == 2, ]
# The warning reaches the report, so it names the fold's folder from the run
# folder ("outer_fold_02/"), not by its full path.
ok("a fold without a record is flagged 'not recorded', with a warning that names the fold's folder",
   all(fold2$stand_in == "not recorded") &&
     any(startsWith(unrecorded_run$warnings,
                    "Outer fold 2: the saved predictions of glmnet, kknn in outer_fold_02/ have no record")) &&
     !any(grepl(stand_in_dir, unrecorded_run$warnings, fixed = TRUE)))
# saved_fold_stand_in() reads one flag per learner from the rows "test part":
# a learner without a row is "not recorded" even when another learner has
# one, and an answer that does not start with "all" is for the samples
# returned without probabilities.
flag_dir <- file.path(tempdir(), "stand_in_flags")
unlink(flag_dir, recursive = TRUE); dir.create(flag_dir)
record_stand_in(flag_dir, "glmnet", "test part", "none")
record_stand_in(flag_dir, "kknn", "test part", "the samples returned without probabilities (some or all of the 12)",
                "the learner returned samples without probabilities")
record_stand_in(flag_dir, "ranger", "tuning", "2 of 6 fits", "the fit failed: x")   # not a test part
ok("saved flags: 'none', 'samples without probabilities', and 'not recorded' for a learner without a row",
   identical(saved_fold_stand_in(flag_dir, c("glmnet", "kknn", "ranger")),
             c(glmnet = "none", kknn = "samples without probabilities", ranger = "not recorded")))

# A nested run with learner_fallback on: train_methods() tunes kknn inside
# each fold. A preprocessing step that always fails (po("colapply") with a
# function that stops) makes every fit fail, so the stand-in answers for
# every fit of the tuning, for the refit and for the fold's test part. Each
# fold's stand_in.csv must hold a row "tuning" and a row "test part",
# metrics/stand_in_log.csv must name them "outer fold <i>, tuning" and
# "outer fold <i>, test part", and a resumed run must warn again about both.
# Two inner folds (inner_resampling) keep it quick.
nested_dir <- file.path(tempdir(), "stand_in_nested")
unlink(nested_dir, recursive = TRUE)
dir.create(file.path(nested_dir, "metrics"), recursive = TRUE)
nested_methods <- c(kknn = "K-Nearest Neighbor")
nested_args <- list(
  methods = nested_methods,
  learners = build_classification_learners(nested_methods, seed = 1, num_jobs = 1)$learners,
  preprocessing_pipe = po("colapply", id = "always_fails", applicator = function(x) stop("this step always fails")),
  preproc_params = list(), tab = as.data.frame(dt_si),
  train_measures = c("classif.bacc", "classif.logloss"), fast_tuning = FALSE,
  learner_fallback = TRUE, num_threads = 1, tuning_workers = 1L, inner_folds = 2L, inner_repeats = 1L,
  term_min = 0.05, selection_rule = "one_se", eval_metrics = c("error", "logloss"),
  inner_resampling = rsmp("cv", folds = 2)
)
# One nested run into nested_dir: its result and its warnings.
run_nested_with_stand_in <- function() {
  nested_warnings <- character()
  invisible(capture.output(result <- withCallingHandlers(
    run_outer_evaluation(task = task_si, outer_resampling = rs_si, methods = nested_methods,
      nested = TRUE, selecting = FALSE, train_args = nested_args,
      fs_args = list(seed = 1, num_threads = 1), save_dir = nested_dir),
    warning = function(w) { nested_warnings <<- c(nested_warnings, conditionMessage(w)); invokeRestart("muffleWarning") })))
  list(result = result, warnings = nested_warnings)
}
nested_first <- run_nested_with_stand_in()
nested_record <- read.csv(file.path(nested_dir, "outer_fold_01", "stand_in.csv"), colClasses = "character")
ok("nested: a fold's stand_in.csv records the answers during its tuning and on its test part",
   identical(sort(nested_record$where), c("test part", "tuning")) &&
     grepl("^[0-9]+ of [0-9]+ fits$", nested_record$answered[nested_record$where == "tuning"]) &&
     all(nested_first$result$stand_in$stand_in == "all samples"))
ok("nested: the warnings name the fold's tuning, refit and test part",
   any(startsWith(nested_first$warnings, "kknn, outer fold 1, tuning: the majority-class stand-in answered for ")) &&
     any(startsWith(nested_first$warnings, "kknn, outer fold 2, refit: the fit of the chosen setting failed")) &&
     any(startsWith(nested_first$warnings, "kknn, outer fold 2, test part: the majority-class stand-in answered for all ")))
nested_log <- gather_stand_in_log(nested_dir, file.path(nested_dir, "metrics"), names(nested_methods))
ok("nested: metrics/stand_in_log.csv names each fold's tuning and test part",
   identical(nested_log$where, c("outer fold 1, tuning", "outer fold 1, test part",
                                 "outer fold 2, tuning", "outer fold 2, test part")))
nested_resumed <- run_nested_with_stand_in()
ok("nested: a resumed run warns again about the fold's tuning and test part, and about nothing else",
   length(nested_resumed$warnings) == 4 &&
     all(grepl("(read back with the fold's saved results)", nested_resumed$warnings, fixed = TRUE)) &&
     any(startsWith(nested_resumed$warnings, "kknn, outer fold 1, tuning: ")) &&
     any(startsWith(nested_resumed$warnings, "kknn, outer fold 2, test part: ")))

# ── 15. inner folds without a class, warned about again on a rerun ───────────
# A toy with 4 sites, class c (5 samples) in site 4 only, and a nested run of
# kknn. Each outer fold that trains on site 4 has 3 sites in its training
# part, so its inner folds are leave-one-site-out, and the one that holds out
# site 4 trains without c: train_methods() warns about that fold's tuning
# (report_inner_folds_without_class(), R/tabflux_training_helpers.R). The
# outer fold that holds out site 4 has no c in its training part at all:
# run_outer_evaluation() warns about that fold, and its inner folds are not
# reported. A rerun into the same folder skips every fold, as their
# predictions are saved, so train_methods() is not called; the warnings must
# come again all the same, from the folds' saved tunings, so that the report
# of a resumed run says what the report of the first run said.
set.seed(3)
n_site <- c(site1 = 12, site2 = 12, site3 = 12, site4 = 12)
dt_rare <- data.table(x1 = rnorm(sum(n_site)), x2 = rnorm(sum(n_site)), x3 = rnorm(sum(n_site)),
                      group = factor(rep(names(n_site), times = n_site)))
dt_rare$target <- factor(rep(c("a", "b"), length.out = nrow(dt_rare)), levels = c("a", "b", "c"))
dt_rare$target[dt_rare$group == "site4"][1:5] <- "c"   # class c is found in site 4 only
dt_rare$x1 <- dt_rare$x1 + ifelse(dt_rare$target == "b", 1.2, 0)
task_rare <- as_task_classif(as_data_backend(dt_rare, primary_key = seq_len(nrow(dt_rare))),
                             target = "target", id = "rare")
task_rare$set_col_roles("group", "group")
task_rare$col_roles$feature <- setdiff(task_rare$col_roles$feature, "group")
rare_methods <- list(kknn = "K-Nearest Neighbor")
rare_args <- list(
  methods = rare_methods,
  learners = build_classification_learners(rare_methods, seed = 1, num_jobs = 1)$learners,
  preprocessing_pipe = po("nop"), preproc_params = list(), tab = as.data.frame(dt_rare),   # its "group" column: leave-one-site-out inner folds
  train_measures = c("classif.bacc", "classif.logloss"), fast_tuning = FALSE,
  learner_fallback = FALSE, num_threads = 1, tuning_workers = 1L, inner_folds = 2L, inner_repeats = 1L,
  term_min = 0.05, selection_rule = "one_se", eval_metrics = get_eval_metrics("multi-class"),
  inner_resampling = NULL
)
rare_outer <- build_outer_resampling("lodo", 10, 3, min(table(dt_rare$target)), task_rare)
rare_nested_dir <- file.path(tempdir(), "rare_nested")
unlink(rare_nested_dir, recursive = TRUE)
# One nested run of kknn into `dir`; returns the warnings and the notes
# (messages) it gave.
run_rare_nested <- function(task, outer, args, dir) {
  run_warnings <- character()
  run_notes <- character()
  invisible(capture.output(withCallingHandlers(
    run_outer_evaluation(task = task, outer_resampling = outer, methods = rare_methods,
      nested = TRUE, selecting = FALSE, train_args = args,
      fs_args = list(seed = 1, num_threads = 1), save_dir = dir),
    warning = function(w) { run_warnings <<- c(run_warnings, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) { run_notes <<- c(run_notes, conditionMessage(m)); invokeRestart("muffleMessage") })))
  list(warnings = run_warnings, notes = run_notes)
}
rare_first <- run_rare_nested(task_rare, rare_outer, rare_args, rare_nested_dir)
rare_inner_first <- rare_first$warnings[grepl("inner folds the training part has no sample of class c", rare_first$warnings, fixed = TRUE)]
ok("nested: the tuning of each outer fold that trains on class c's only site is warned about",
   length(rare_inner_first) == 3 &&
     all(grepl("^kknn, outer fold [0-9], tuning: in 1 of 3 inner folds", rare_inner_first)) &&
     sum(startsWith(rare_first$warnings, "Outer fold ")) == 1)
rare_resumed <- run_rare_nested(task_rare, rare_outer, rare_args, rare_nested_dir)
ok("nested: a rerun that skips the saved folds gives the same warnings again",
   identical(sort(rare_resumed$warnings), sort(rare_first$warnings)))

# A skipped fold whose saved tuning is missing cannot be checked. A nested run
# always saves it, so the file was deleted (predictions saved by a run with
# evaluation.nested false stop the rerun before this check, part 8). A note
# must then say so for that fold, instead of its warning dropping out of the
# report without a word. Here the saved tuning of the first fold warned about
# is deleted before a third run.
first_warned_fold <- as.integer(sub("^kknn, outer fold ([0-9]+), tuning: .*$", "\\1", sort(rare_inner_first)[1]))
missing_tuning_file <- file.path(rare_nested_dir, sprintf("outer_fold_%02d", first_warned_fold), "kknn_tuned_instance.rds")
stopifnot(file.exists(missing_tuning_file))
invisible(file.remove(missing_tuning_file))
rare_without_tuning <- run_rare_nested(task_rare, rare_outer, rare_args, rare_nested_dir)
missing_tuning_note <- sprintf("kknn, outer fold %d, tuning: the check for inner folds without a class could not run (no saved tuning, kknn_tuned_instance.rds).",
                               first_warned_fold)
ok("nested: a skipped fold whose saved tuning is missing gets a note instead of its warning",
   sum(grepl("inner folds the training part has no sample of class c", rare_without_tuning$warnings, fixed = TRUE)) == 2 &&
     sum(startsWith(rare_without_tuning$notes, missing_tuning_note)) == 1)

# The same two runs with preprocessing.smote: adasyn on a binary target: class
# pos (class c above, 5 samples, site 4 only) against neg. The graph ends as
# step 10's does on a grouped task: the group role dropped, then ADASYN, its
# neighbour count K fixed at 2. Here plain po("adas"); step 10 uses
# PipeOpADASCapped, with the same id "adas", which is what the check looks
# for. With preprocessing.learner_fallback on, the majority-class stand-in
# answers for the fits ADASYN cannot make, so the run finishes. The warnings
# repeated by the rerun must give the adasyn text: that needs the learner
# kept in each saved tuning, which run_outer_evaluation() hands to the check
# (train_methods() hands it over in its two calls of the check, tested in
# tests/test_training_helpers.R).
dt_pos <- copy(dt_rare)
dt_pos$target <- factor(ifelse(dt_rare$target == "c", "pos", "neg"), levels = c("neg", "pos"))
task_pos <- as_task_classif(as_data_backend(dt_pos, primary_key = seq_len(nrow(dt_pos))),
                            target = "target", id = "rare_pos")
task_pos$set_col_roles("group", "group")
task_pos$col_roles$feature <- setdiff(task_pos$col_roles$feature, "group")
pos_args <- rare_args
pos_args$learners <- build_classification_learners(rare_methods, seed = 1, num_jobs = 1)$learners
pos_args$preprocessing_pipe <- po("colroles", new_role = list(group = character(0))) %>>% po("adas")
pos_args$preproc_params <- list(adas.K = p_int(2L, 2L))
pos_args$tab <- as.data.frame(dt_pos)
pos_args$learner_fallback <- TRUE
pos_args$eval_metrics <- get_eval_metrics("binary")
pos_outer <- build_outer_resampling("lodo", 10, 3, min(table(dt_pos$target)), task_pos)
pos_nested_dir <- file.path(tempdir(), "rare_nested_adasyn")
unlink(pos_nested_dir, recursive = TRUE)
pos_first <- run_rare_nested(task_pos, pos_outer, pos_args, pos_nested_dir)
pos_resumed <- run_rare_nested(task_pos, pos_outer, pos_args, pos_nested_dir)
adasyn_text <- "The class balancing of preprocessing.smote: adasyn cannot run on such a fold"
pos_inner_first <- grep("inner folds the training part", pos_first$warnings, value = TRUE, fixed = TRUE)
pos_inner_resumed <- grep("inner folds the training part", pos_resumed$warnings, value = TRUE, fixed = TRUE)
ok("nested, adasyn: a rerun that skips the saved folds repeats the warnings, with the adasyn text",
   length(pos_inner_first) == 3 &&
     all(grepl(adasyn_text, pos_inner_resumed, fixed = TRUE)) &&
     identical(sort(pos_inner_resumed), sort(pos_inner_first)))

# The same nested runs with preprocessing.smote: smote on a binary target, for
# the note on the K of the class balancing (inner_folds_k_note_text(),
# R/tabflux_training_helpers.R). pos has 3 samples in site 1 and 2 in site 2,
# against neg. The inner folds of each outer fold hold out one of its three
# sites, and in every outer fold two of them keep 2 or 3 samples of pos, too
# few for K up to 4: PipeOpSmoteCapped lowers K there, and the tuning of each
# outer fold gets a note. A rerun skips every fold, as their predictions are
# saved: the notes must come again, from the search space kept in each saved
# tuning, which run_outer_evaluation() hands to the check.
dt_k4 <- copy(dt_rare)
dt_k4$target <- factor(rep("neg", nrow(dt_k4)), levels = c("neg", "pos"))
dt_k4$target[dt_k4$group == "site1"][1:3] <- "pos"
dt_k4$target[dt_k4$group == "site2"][1:2] <- "pos"
task_k4 <- as_task_classif(as_data_backend(dt_k4, primary_key = seq_len(nrow(dt_k4))),
                           target = "target", id = "rare_k4")
task_k4$set_col_roles("group", "group")
task_k4$col_roles$feature <- setdiff(task_k4$col_roles$feature, "group")
k4_args <- rare_args
k4_args$learners <- build_classification_learners(rare_methods, seed = 1, num_jobs = 1)$learners
# dup_size (new samples per real one) fixed at 1: with its default, 0, SMOTE
# stops on the inner fold left without pos (as po("smote") does).
k4_args$preprocessing_pipe <- po("colroles", new_role = list(group = character(0))) %>>%
  PipeOpSmoteCapped$new(param_vals = list(dup_size = 1L))
k4_args$preproc_params <- list(smote.K = p_int(2L, 4L))
k4_args$tab <- as.data.frame(dt_k4)
k4_args$eval_metrics <- get_eval_metrics("binary")
k4_outer <- build_outer_resampling("lodo", 10, 3, min(table(dt_k4$target)), task_k4)
k4_nested_dir <- file.path(tempdir(), "rare_nested_smote_k")
unlink(k4_nested_dir, recursive = TRUE)
k4_first <- run_rare_nested(task_k4, k4_outer, k4_args, k4_nested_dir)
k4_resumed <- run_rare_nested(task_k4, k4_outer, k4_args, k4_nested_dir)
k_note_start <- "^kknn, outer fold [0-9], tuning: in 2 of 3 inner folds the training part keeps only .* with K up to 4"
k4_notes_first <- sub("\n$", "", grep(k_note_start, k4_first$notes, value = TRUE))
k4_notes_resumed <- sub("\n$", "", grep(k_note_start, k4_resumed$notes, value = TRUE))
ok("nested, smote: the tuning of each outer fold gets the note on K, and a rerun that skips the saved folds gives it again",
   length(k4_notes_first) == 4 && identical(sort(k4_notes_resumed), sort(k4_notes_first)))

# ── 16. build_test_split(): a draw that reserves nothing, or a whole class ──
# With dataset.group, evaluation.test_split reserves whole groups: mlr3 keeps
# round(groups x (1 - test_split)) groups for training, so few groups and a
# small test_split reserve nothing, and a class found only in the reserved
# groups vanishes from training. Both used to pass unnoticed and stop the
# run only in step 15 (or mislead it). build_test_split() must stop with a
# message naming the setting; describe_test_split() must give the share of
# samples a grouped draw reserved and warn when it is half or more.
# toy_task(): a small task from a group and a class vector; grouped = TRUE
# gives the group column the group role (as dataset.group in step 09),
# otherwise the class is the stratum.
toy_task <- function(group, target, grouped = TRUE) {
  d <- data.table(x1 = rnorm(length(target)), target = factor(target), group = factor(group))
  t <- as_task_classif(as_data_backend(d, primary_key = seq_len(nrow(d))), target = "target", id = "toy_small")
  if (grouped) {
    t$set_col_roles("group", "group")
  } else {
    t$set_col_roles("target", c("target", "stratum"))
  }
  t$col_roles$feature <- setdiff(t$col_roles$feature, "group")
  t
}
# error_of(): the error message of expr, or "no stop".
error_of <- function(expr) tryCatch({ expr; "no stop" }, error = function(e) conditionMessage(e))
set.seed(11)
three_groups <- toy_task(rep(c("g1", "g2", "g3"), each = 10), rep(c("a", "b"), 15))
empty_grouped <- error_of(build_test_split(three_groups, 0.1, seed = 1))
ok("grouped: test_split 0.1 over 3 groups reserves nothing and stops, naming the group count and a share that works",
   grepl("evaluation.test_split = 0.1 reserves no sample", empty_grouped, fixed = TRUE) &&
     grepl("0.1 of 3 groups rounds to none", empty_grouped, fixed = TRUE) &&
     grepl("at least 0.17", empty_grouped, fixed = TRUE))
# 10 groups: 0.05 sits exactly on the limit (10 x 0.95 = 9.5 rounds to 10
# groups kept), so it reserves nothing. The advice must give 0.06, and 0.06
# must reserve a group.
ten_groups <- toy_task(rep(paste0("g", 1:10), each = 4), rep(c("a", "b"), 20))
empty_ten <- error_of(build_test_split(ten_groups, 0.05, seed = 1))
ten_split_ok <- build_test_split(ten_groups, 0.06, seed = 1)
ok("grouped: on the limit (10 groups at 0.05) the advice gives 0.06, which reserves a group",
   grepl("at least 0.06", empty_ten, fixed = TRUE) && length(ten_split_ok$test_ids) > 0)
two_groups <- toy_task(rep(c("g1", "g2"), each = 10), rep(c("a", "b"), 10))
ok("grouped: with 2 groups the advice is test_split 0",
   grepl("Set evaluation.test_split: 0.", error_of(build_test_split(two_groups, 0.2, seed = 1)), fixed = TRUE))
# Without groups the share is taken within each class: 0.005 of 72 rounds to
# none. The message must not mention dataset.group.
plain_144 <- toy_task(rep("g1", 144), rep(c("a", "b"), 72), grouped = FALSE)
empty_plain <- error_of(build_test_split(plain_144, 0.005, seed = 1))
ok("ungrouped: a share that rounds to no sample stops, without mentioning groups",
   grepl("reserves no sample", empty_plain, fixed = TRUE) && grepl("within each class", empty_plain, fixed = TRUE) &&
     !grepl("dataset.group", empty_plain, fixed = TRUE))
# Six groups of 6; class c only in g6. test_split 0.2 reserves one group, so
# some seeds reserve g6 and lose class c: those must stop naming c and g6;
# every other seed must keep all three classes in training.
six_groups <- toy_task(rep(paste0("g", 1:6), each = 6),
                       c(rep(c("a", "b"), 15), rep("c", 6)))
lost_messages <- character(0)
kept_all_classes <- TRUE
for (s in 1:20) {
  outcome <- tryCatch(build_test_split(six_groups, 0.2, seed = s), error = function(e) conditionMessage(e))
  if (is.character(outcome)) {
    lost_messages <- c(lost_messages, outcome)
  } else {
    train_classes <- unique(as.character(six_groups$truth(outcome$train_ids)))
    if (!setequal(train_classes, c("a", "b", "c"))) kept_all_classes <- FALSE
  }
}
ok("a draw that reserves every sample of a class stops, naming the class and its group; the other draws keep every class",
   length(lost_messages) > 0 && kept_all_classes &&
     all(grepl("reserved every sample of class c (found only in the reserved group g6)", lost_messages, fixed = TRUE)) &&
     all(grepl("execution.seed", lost_messages, fixed = TRUE)))
# describe_test_split(): 5 groups, one of 60 of 100 samples. Reserving the
# large group draws 60 % of the samples (warning); reserving a small one 10 %
# (no warning). The line gives the share and the group count.
uneven <- toy_task(c(rep("big", 60), rep(paste0("s", 1:4), each = 10)), rep(c("a", "b"), 50))
big_rows <- which(c(rep("big", 60), rep(paste0("s", 1:4), each = 10)) == "big")
small_rows <- 61:70
lopsided <- describe_test_split(uneven, big_rows, 0.2)
balanced <- describe_test_split(uneven, small_rows, 0.2)
ok("describe_test_split(): share and groups in the line; a warning when half the samples or more are reserved",
   grepl("60 of 100 samples (60 %), 1 of 5 groups reserved", lopsided$line, fixed = TRUE) &&
     grepl("drew 60 % of the samples", lopsided$warning, fixed = TRUE) &&
     grepl("10 of 100 samples (10 %), 1 of 5 groups reserved", balanced$line, fixed = TRUE) &&
     is.null(balanced$warning))

# ── 17. check_outer_fold_groups(): one-group training parts stop in step 09 ──
# One group in the training data: every outer fold trains on 0 samples. Two
# groups in a nested run: every outer training part keeps one group, and
# the fold's own selection and tuning cannot hold out a group. Both used to
# stop only in step 11, 13 or 14, after the long work.
site_a <- task_g$clone(deep = TRUE)$filter(which(dt$group == "siteA"))
set.seed(1)
one_group_folds <- build_outer_resampling("lodo", 10, 3, min(table(site_a$truth())), site_a)
one_group_stop <- error_of(check_outer_fold_groups(one_group_folds, site_a, nested = TRUE, outer = "lodo",
                                                   group_col = "site", test_split = 0))
ok("one group in the training data stops, suggesting dataset.group \"\" and outer cv; test_split 0 is not named",
   grepl("dataset.group 'site' holds a single group in the training data", one_group_stop, fixed = TRUE) &&
     grepl("set dataset.group: \"\" and evaluation.outer: cv", one_group_stop, fixed = TRUE) &&
     !grepl("test_split", one_group_stop, fixed = TRUE))
sites_ab <- task_g$clone(deep = TRUE)$filter(which(dt$group %in% c("siteA", "siteB")))
two_site_folds <- build_outer_resampling("lodo", 10, 3, min(table(sites_ab$truth())), sites_ab)
two_site_stop <- error_of(check_outer_fold_groups(two_site_folds, sites_ab, nested = TRUE, outer = "lodo",
                                                  group_col = "site", test_split = 0))
ok("nested over two groups stops, naming the fold and evaluation.nested: false",
   grepl("Outer fold 1 of a nested run trains on a single group of dataset.group 'site' (2 groups", two_site_stop, fixed = TRUE) &&
     grepl("with 2 groups set evaluation.nested: false", two_site_stop, fixed = TRUE))
ok("the same two groups are fine when not nested",
   identical(error_of(check_outer_fold_groups(two_site_folds, sites_ab, nested = FALSE, outer = "lodo",
                                              group_col = "site", test_split = 0)), "no stop"))
# Three groups, outer cv with 2 folds: one training part keeps a single group.
sites_abc <- task_g$clone(deep = TRUE)$filter(which(dt$group %in% c("siteA", "siteB", "siteC")))
set.seed(1)
cv2_folds <- build_outer_resampling("cv", 2, 3, min(table(sites_abc$truth())), sites_abc)
cv2_stop <- error_of(check_outer_fold_groups(cv2_folds, sites_abc, nested = TRUE, outer = "cv",
                                             group_col = "site", test_split = 0))
ok("nested cv with fewer folds than groups and a one-group training part stops, suggesting lodo or more folds",
   grepl("evaluation.outer: lodo or evaluation.outer_folds equal to the number of groups", cv2_stop, fixed = TRUE))
four_site_folds <- build_outer_resampling("lodo", 10, 3, min_count, task_g)
ok("nested lodo over 4 sites (3 per training part) passes",
   identical(error_of(check_outer_fold_groups(four_site_folds, task_g, nested = TRUE, outer = "lodo",
                                              group_col = "site", test_split = 0)), "no stop"))

# ── 18. outer_fold_class_warnings(): what each outer fold can measure ────────
# Folds that test a single class give no AUC or PR-AUC (binary), and their
# balanced accuracy is that class's recall; folds that train without a
# class score its samples wrong. Step 09 warns about both before training.
# One class per group (grouping by plant or patient): 6 groups, 3 of each class.
per_plant <- toy_task(rep(paste0("p", 1:6), each = 4), rep(c("a", "b"), each = 12))
plant_folds <- build_outer_resampling("lodo", 10, 3, 12, per_plant)
plant_warnings <- outer_fold_class_warnings(plant_folds, per_plant, is_binary = TRUE, outer = "lodo", group_col = "plant")
ok("one class per group: one warning, with the AUC text and the advice to pool groups with cv",
   length(plant_warnings) == 1 &&
     grepl("6 of 6 outer folds test samples of a single class: AUC and PR-AUC cannot be computed there", plant_warnings, fixed = TRUE) &&
     grepl("evaluation.outer: cv with a few folds", plant_warnings, fixed = TRUE))
# A class found in one group only: the fold that holds it out trains without
# it, and cv cannot help, so that advice is left out.
one_field <- toy_task(rep(paste0("f", 1:4), each = 6), c(rep("healthy", 18), rep(c("healthy", "diseased"), 3)))
field_folds <- build_outer_resampling("lodo", 10, 3, 3, one_field)
field_warnings <- outer_fold_class_warnings(field_folds, one_field, is_binary = TRUE, outer = "lodo", group_col = "field")
ok("a class in a single group: a warning on single-class test parts (no cv advice) and one on training parts without it",
   length(field_warnings) == 2 &&
     grepl("3 of 4 outer folds test samples of a single class", field_warnings[1], fixed = TRUE) &&
     !grepl("evaluation.outer: cv", field_warnings[1], fixed = TRUE) &&
     grepl("In 1 of 4 outer folds the training part has no sample of class(es) diseased", field_warnings[2], fixed = TRUE))
# Two classes: merging or dropping one would leave a single class (step 06
# then stops), so the advice is the shared one of steps 13 and 14
# (class_change_advice()): add groups, or remove dataset.group.
ok("a class in a single group of a two-class target: advice to add groups or remove dataset.group, not to merge or drop",
   grepl("Add groups that carry it, or remove dataset.group", field_warnings[2], fixed = TRUE) &&
     !grepl("merge or drop", field_warnings[2], ignore.case = TRUE))
# Ungrouped loo: each fold tests one sample. Multi-class: no AUC text.
plain_three <- toy_task(rep("g1", 12), rep(c("a", "b", "c"), 4), grouped = FALSE)
loo_folds <- build_outer_resampling("loo", 10, 3, 4, plain_three)
loo_warnings <- outer_fold_class_warnings(loo_folds, plain_three, is_binary = FALSE, outer = "loo", group_col = "")
ok("ungrouped loo: the warning explains loo and, on three classes, leaves AUC out",
   length(loo_warnings) == 1 && grepl("evaluation.outer: loo tests a single sample", loo_warnings, fixed = TRUE) &&
     !grepl("AUC", loo_warnings, fixed = TRUE) && !grepl("dataset.group", loo_warnings, fixed = TRUE))
ok("the 4-site toy under lodo (both classes in every site) gives no warning",
   length(outer_fold_class_warnings(four_site_folds, task_g, TRUE, "lodo", "site")) == 0)

# ── 19. certain_inner_fold_stop_text(): a tuning certain to stop ─────────────
# Every grouped inner scheme holds each group out once, so a class found in
# a single group of a training part is missing from one inner training
# part. glmnet then stops the run, svm when one class is left, and adasyn
# for every learner. Step 10 stops with this text before feature selection
# and tuning; a part whose tuning a rerun reuses is left out.
set.seed(2)
c_in_g4 <- toy_task(rep(paste0("g", 1:4), each = 8), c(rep(c("a", "b"), 12), rep(c("a", "b", "c", "c"), 2)))
c_folds <- build_outer_resampling("lodo", 10, 3, 4, c_in_g4)
empty_run <- file.path(tempdir(), "certain_stop_run"); unlink(empty_run, recursive = TRUE)
glmnet_text <- certain_inner_fold_stop_text(c_in_g4, c_folds, c("ranger", "glmnet"), NULL, nested = TRUE, save_dir = empty_run)
ok("glmnet with a class in one group: stop text naming the training parts, class, group and glmnet's error",
   !is.null(glmnet_text) &&
     grepl("the final models (step 13), class c in group g4 (glmnet)", glmnet_text, fixed = TRUE) &&
     grepl("one multinomial or binomial class has 1 or 0 observations", glmnet_text, fixed = TRUE) &&
     grepl("preprocessing.learner_fallback: true", glmnet_text, fixed = TRUE) &&
     !grepl("evaluation.nested: false", glmnet_text, fixed = TRUE))
ok("ranger alone is fitted without the class: no stop",
   is.null(certain_inner_fold_stop_text(c_in_g4, c_folds, "ranger", NULL, nested = TRUE, save_dir = empty_run)))
plain_c <- toy_task(rep("g1", 32), c(rep(c("a", "b"), 12), rep(c("a", "b", "c", "c"), 2)), grouped = FALSE)
ok("without groups (stratified inner folds): no stop",
   is.null(certain_inner_fold_stop_text(plain_c, c_folds, "glmnet", NULL, nested = TRUE, save_dir = empty_run)))
# A rerun into a folder that holds glmnet's saved tuning (run folder) and
# fold predictions (every outer fold) fits no inner fold again: no stop.
saved_run <- file.path(tempdir(), "certain_stop_saved"); unlink(saved_run, recursive = TRUE)
dir.create(saved_run)
saveRDS(1, file.path(saved_run, "glmnet_tuned_instance.rds"))
for (i in seq_len(c_folds$iters)) {
  dir.create(file.path(saved_run, sprintf("outer_fold_%02d", i)))
  saveRDS(1, file.path(saved_run, sprintf("outer_fold_%02d", i), "predictions_glmnet.rds"))
}
ok("training parts whose glmnet results are saved are left out on a rerun",
   is.null(certain_inner_fold_stop_text(c_in_g4, c_folds, "glmnet", NULL, nested = TRUE, save_dir = saved_run)))
# Class c in two groups (g3, g4): the final models are fine, but the outer
# fold holding out g3 leaves c in g4 alone. Every outer training part keeps
# 2 or more samples of each class, so evaluation.nested: false is offered.
c_in_two <- toy_task(rep(paste0("g", 1:4), each = 8),
                     c(rep(c("a", "b"), 8), rep(c("a", "b", "c", "c"), 4)))
two_folds <- build_outer_resampling("lodo", 10, 3, 8, c_in_two)
two_text <- certain_inner_fold_stop_text(c_in_two, two_folds, "glmnet", NULL, nested = TRUE, save_dir = empty_run)
ok("a class in two groups: only outer folds are named, and evaluation.nested: false is offered",
   !is.null(two_text) && !grepl("final models", two_text, fixed = TRUE) &&
     grepl("outer fold", two_text, fixed = TRUE) && grepl("or set evaluation.nested: false", two_text, fixed = TRUE))
ok("not nested: only the final models are checked, and they are fine here",
   is.null(certain_inner_fold_stop_text(c_in_two, two_folds, "glmnet", NULL, nested = FALSE, save_dir = empty_run)))
# svm on a binary target: removing the group that alone carries b leaves a
# single class. adasyn (po("adas") in step 10's graph): every learner stops.
b_in_g4 <- toy_task(rep(paste0("g", 1:4), each = 6), c(rep("a", 18), rep(c("a", "b"), 3)))
b_folds <- build_outer_resampling("lodo", 10, 3, 3, b_in_g4)
svm_text <- certain_inner_fold_stop_text(b_in_g4, b_folds, "svm", NULL, nested = TRUE, save_dir = empty_run)
adas_graph <- as_graph(PipeOpADASCapped$new())
adas_text <- certain_inner_fold_stop_text(b_in_g4, b_folds, "ranger", adas_graph, nested = TRUE, save_dir = empty_run)
ok("svm left with one class, and adasyn with any learner, stop too",
   grepl("Model is empty!", svm_text, fixed = TRUE) &&
     grepl("(ranger)", adas_text, fixed = TRUE) && grepl("preprocessing.smote: adasyn", adas_text, fixed = TRUE))
# The advice follows the number of classes, as in steps 13 and 14
# (class_change_advice()): on two classes add groups (merging or dropping
# one would leave a single class), on three merge or drop; the stand-in
# advice follows in both.
ok("the advice: add groups on a two-class target, merge or drop on three, then the stand-in",
   grepl("Add groups that carry it, or set preprocessing.learner_fallback: true", svm_text, fixed = TRUE) &&
     !grepl("merge or drop", svm_text, ignore.case = TRUE) &&
     grepl("Merge or drop classes found in only one or two groups, or set preprocessing.learner_fallback: true", glmnet_text, fixed = TRUE))
# TabPFN with adasyn: it has inner folds only when the preprocessing ranges
# give more than one setting. With a single setting (tabpfn_has_inner_folds
# FALSE) it is fitted once on the whole training part and is not flagged;
# alongside ranger, only ranger is named.
tabpfn_fixed_text <- certain_inner_fold_stop_text(b_in_g4, b_folds, "tabpfn", adas_graph, nested = TRUE,
                                                  save_dir = empty_run, tabpfn_has_inner_folds = FALSE)
tabpfn_tuned_text <- certain_inner_fold_stop_text(b_in_g4, b_folds, "tabpfn", adas_graph, nested = TRUE,
                                                  save_dir = empty_run, tabpfn_has_inner_folds = TRUE)
mixed_text <- certain_inner_fold_stop_text(b_in_g4, b_folds, c("ranger", "tabpfn"), adas_graph, nested = TRUE,
                                           save_dir = empty_run, tabpfn_has_inner_folds = FALSE)
ok("adasyn: TabPFN with a single setting is not flagged, TabPFN with inner folds is",
   is.null(tabpfn_fixed_text) &&
     grepl("(tabpfn)", tabpfn_tuned_text, fixed = TRUE) &&
     grepl("(ranger)", mixed_text, fixed = TRUE) && !grepl("tabpfn", mixed_text, fixed = TRUE))

# ── 20. tuning_worker_stop_text(): more tuning workers than allowed ──────────
# parallelly refuses more than limits[2] workers per core (3 by default)
# when step 13 starts the tuning workers, with a message naming no TabFlux
# setting. Step 09 stops first, naming execution.num_jobs and num_threads.
worker_text <- tuning_worker_stop_text(32, 8, c(1, 3), TRUE)
ok("32 workers on 8 cores (limit 3 per core) stops, naming the settings and the most workers allowed",
   grepl("execution.num_jobs comes to 32 tuning workers, but this run may use 8 cores", worker_text, fixed = TRUE) &&
     grepl("at most 24 workers", worker_text, fixed = TRUE) && grepl("execution.num_threads", worker_text, fixed = TRUE))
ok("within the limit, with only a soft limit set, with no limit set, or with TabPFN alone: no stop",
   is.null(tuning_worker_stop_text(24, 8, c(1, 3), TRUE)) &&
     is.null(tuning_worker_stop_text(32, 8, 2, TRUE)) &&
     is.null(tuning_worker_stop_text(32, 8, NULL, TRUE)) &&
     is.null(tuning_worker_stop_text(32, 8, c(1, 3), FALSE)))

# ── 21. outer repeated_cv with one group per fold becomes cv ─────────────────
# With dataset.group, repeated_cv with as many folds as groups can split only
# one way: every repeat would test the same groups again (and list each
# group several times in lodo_metrics.csv). build_outer_resampling() gives
# cv over the groups instead, with one note. With fewer folds than groups,
# or without groups, the repeats draw new splits and stay.
outer_rcv <- notes_of(build_outer_resampling("repeated_cv", 10, 3, min_count, task_g))
ok("grouped repeated_cv capped at the 4 sites becomes cv with 4 folds and one note",
   outer_rcv$value$id == "cv" && outer_rcv$value$iters == 4 && length(outer_rcv$notes) == 1 &&
     grepl("Outer folds reduced from 10 to 4 (number of groups); with one group per fold every repeat holds out the same groups, so evaluation.outer_repeats has no effect",
           outer_rcv$notes, fixed = TRUE))
outer_rcv_equal <- notes_of(build_outer_resampling("repeated_cv", 4, 3, min_count, task_g))
ok("grouped repeated_cv with exactly as many folds as sites becomes cv, with a note",
   outer_rcv_equal$value$id == "cv" && length(outer_rcv_equal$notes) == 1 &&
     grepl("Outer folds: 4 folds over 4 groups", outer_rcv_equal$notes, fixed = TRUE))
outer_rcv_fewer <- notes_of(build_outer_resampling("repeated_cv", 2, 3, min_count, task_g))
ok("grouped repeated_cv with fewer folds than sites keeps its repeats (2 x 3 folds), without a note",
   outer_rcv_fewer$value$id == "repeated_cv" && outer_rcv_fewer$value$iters == 6 && length(outer_rcv_fewer$notes) == 0)

# ── 22. untested_outer_samples(): samples no outer fold tests ────────────────
# Under subsampling each split draws its test part at random, so some
# samples, or whole sites when grouped, can be in no test part at all: they
# get no out-of-fold prediction. Steps 09 and 14 print a note naming how many
# and which groups; under cv every sample is tested and nothing is printed.
# The site of each toy row, keyed by row id, as step 09's group_lookup.
toy_group_lookup <- stats::setNames(as.character(dt$group), as.character(seq_len(nrow(dt))))
# Every row id that is in at least one test part of a drawn resampling.
tested_rows <- function(resampling) {
  tested <- integer(0)
  for (fold_i in seq_len(resampling$iters)) {
    tested <- c(tested, resampling$test_set(fold_i))
  }
  tested
}
cv_folds <- build_outer_resampling("cv", 4, 1, min_count, task_g)
cv_untested <- untested_outer_samples(task_g$row_ids, tested_rows(cv_folds), toy_group_lookup)
ok("cv tests every sample: nothing untested, no group named",
   length(cv_untested$row_ids) == 0 && length(cv_untested$groups) == 0)
# Grouped subsampling with outer_folds 4 and one repeat: one split that tests
# one of the four sites, so the other three sites are never tested.
set.seed(16)
sub_folds <- build_outer_resampling("subsampling", 4, 1, min_count, task_g)
sub_tested <- tested_rows(sub_folds)
sub_untested <- untested_outer_samples(task_g$row_ids, sub_tested, toy_group_lookup)
tested_site <- unique(dt$group[sub_tested])
ok("grouped subsampling: every sample of the three untested sites is listed",
   length(tested_site) == 1 &&
     setequal(sub_untested$row_ids, which(dt$group != tested_site)))
ok("grouped subsampling: the untested sites are named, sorted, the tested one is not",
   identical(sub_untested$groups, sort(setdiff(names(n_per), as.character(tested_site)))))
# Without group_lookup (no dataset.group) only the samples are returned.
plain_untested <- untested_outer_samples(task_g$row_ids, sub_tested, NULL)
ok("without a group column: the same samples, no group names",
   setequal(plain_untested$row_ids, sub_untested$row_ids) && length(plain_untested$groups) == 0)
# A site with some samples tested is not "never tested": only the samples
# that were left out are listed, not the site.
part_tested <- c(which(dt$group != "siteD"), which(dt$group == "siteD")[1:3])
part_untested <- untested_outer_samples(task_g$row_ids, part_tested, toy_group_lookup)
ok("a site tested in part: its untested samples listed, the site not named",
   length(part_untested$row_ids) == n_per[["siteD"]] - 3 && length(part_untested$groups) == 0)

# ── 23. a rerun on other data or with another class order stops ──────────────
# A rerun into an existing run folder reuses the saved tunings
# (train_methods()) and the outer folds' saved predictions
# (run_outer_evaluation()). After a change of the input files or of the
# preprocessing (feat_to_keep, normalization, ...) the held-out samples can
# be the same while every value differs, and after a change of
# dataset.positive_class the saved predictions keep the old class order:
# both would report another run's scores as this run's (for the positive
# class: the other class's recall, precision, F1 and PR-AUC) without a word.
# Both must stop, each naming its own cause.
# make_toy_task(): the toy task of the top of this file, rebuilt from a copy
# of its data (data.table changes tables in place, so dt itself is never
# touched), grouped by site; change(): what to do to the copy first.
make_toy_task <- function(change = function(d) d) {
  d <- change(data.table::copy(dt))
  backend <- as_data_backend(d, primary_key = seq_len(nrow(d)))
  t <- as_task_classif(backend, target = "target", id = "toy")
  t$set_col_roles("group", "group")
  t$col_roles$feature <- setdiff(t$col_roles$feature, "group")
  t
}
task_same <- make_toy_task()
task_value <- make_toy_task(function(d) { d$x2[5] <- d$x2[5] + 1; d })   # one taxon value changed
task_group <- make_toy_task(function(d) { d$group[1] <- "siteD"; d })   # one sample in another group
task_flipped <- make_toy_task(); task_flipped$positive <- "control"      # dataset.positive_class changed
task_reordered <- task_same$clone(deep = TRUE)
task_reordered$col_roles$feature <- rev(task_reordered$col_roles$feature)   # same taxa, other column order
stopifnot(identical(task_data_fingerprint(task_same), task_data_fingerprint(task_g)),
          identical(task_data_fingerprint(task_reordered), task_data_fingerprint(task_g)),
          !identical(task_data_fingerprint(task_value), task_data_fingerprint(task_g)),
          !identical(task_data_fingerprint(task_group), task_data_fingerprint(task_g)),
          identical(task_data_fingerprint(task_flipped), task_data_fingerprint(task_g)),
          identical(task_class_order(task_g), "case;control"),
          identical(task_class_order(task_flipped), "control;case"))
cat("PASS: task_data_fingerprint() is the same for the same data, differs after one value or group changed, and leaves the class order to task_class_order()\n")

# check_saved_tuning_data() on a saved tuning that keeps only its task
# (saved_like() of part 7); tuning_check(): its stop message, or "no stop".
tuning_check <- function(saved_task, task_now) tryCatch({
  check_saved_tuning_data(saved_like(NULL, saved_task), task_now, "kknn", saved_file); "no stop"
}, error = function(e) conditionMessage(e))
tuning_value <- tuning_check(task_g, task_value)
tuning_flipped <- tuning_check(task_g, task_flipped)
stopifnot(identical(tuning_check(task_g, task_same), "no stop"),
          identical(tuning_check(NULL, task_value), "no stop"),   # a saved tuning without its task: left alone
          grepl("kknn, outer fold 3, tuning: the saved tuning (outer_fold_03/kknn_tuned_instance.rds) was made on other data (84 samples, 3 taxa) than this run uses (84 samples, 3 taxa), or on the same samples and taxa with other values, classes or groups.",
                tuning_value, fixed = TRUE),
          grepl(new_run_folder_advice(), tuning_value, fixed = TRUE),
          grepl("was made with the classes in another order (case, control) than this run uses (control, case): dataset.positive_class changed",
                tuning_flipped, fixed = TRUE),
          grepl(new_run_folder_advice(), tuning_flipped, fixed = TRUE))
cat("PASS: check_saved_tuning_data() passes the same data and stops on other values or another class order, naming the cause\n")

# End to end, the final models (step 13): final_dir of part 7 holds kknn's
# tuning on task_g with 4 inner folds. A rerun on other values, or with the
# positive class changed, must stop before the saved tuning is reused.
train_final_on <- function(task_now) {
  args <- cap_args; args$inner_resampling <- rsmp("cv", folds = 4)
  tryCatch(suppressMessages(call_by_name(train_methods, c(
    list(task_train = task_now, save_dir = final_dir, assign_env = new.env(), min_count = min_count,
         num_feat = 3L, num_obs = task_now$nrow, seed = 242L), args))),
    error = function(e) conditionMessage(e))
}
invisible(capture.output(final_value <- train_final_on(task_value)))
invisible(capture.output(final_flipped <- train_final_on(task_flipped)))
invisible(capture.output(final_again <- train_final_on(task_same)))
stopifnot(is.character(final_value),
          grepl("kknn, tuning: the saved tuning (kknn_tuned_instance.rds) was made on other data", final_value, fixed = TRUE),
          is.character(final_flipped),
          grepl("kknn, tuning: the saved tuning (kknn_tuned_instance.rds) was made with the classes in another order", final_flipped, fixed = TRUE),
          is.list(final_again), length(final_again) == 0)   # same data: skipped as before
cat("PASS: train_methods() stops a rerun on other data or with another class order, and reuses the tuning on the same data\n")

# End to end, the outer folds (step 14): nn_dir of part 8 holds the folds of
# a run with evaluation.nested false, each design.csv with its data rows. A
# rerun on the same data (a task rebuilt from the same table) skips every
# fold; on other values, or with the positive class changed, it stops.
folds_rerun <- function(task_now) tryCatch({
  output <- capture.output(suppressMessages(run_outer_evaluation(
    task = task_now, outer_resampling = lodo_toy, methods = kknn_methods, nested = FALSE, selecting = FALSE,
    learners_best = list(kknn = fixed_kknn), train_args = cap_args, fs_args = list(seed = 1, num_threads = 1),
    save_dir = nn_dir)))
  sum(grepl("fold skipped", output))
}, error = function(e) conditionMessage(e))
nn_record <- utils::read.csv(file.path(nn_dir, "outer_fold_01", "design.csv"), colClasses = "character")
folds_value <- folds_rerun(task_value)
folds_flipped <- folds_rerun(task_flipped)
stopifnot(identical(nn_record$setting, c("evaluation.nested", "data_fingerprint", "class_order")),
          identical(nn_record$value[3], "case;control"),
          identical(folds_rerun(task_same), 4L),
          grepl("Outer fold 1: the predictions saved in outer_fold_01/ were made on other data than this run uses",
                folds_value, fixed = TRUE),
          grepl(new_run_folder_advice(), folds_value, fixed = TRUE),
          grepl("Outer fold 1: the predictions saved in outer_fold_01/ were made with the classes in another order (case, control) than this run uses (control, case): dataset.positive_class changed",
                folds_flipped, fixed = TRUE))
cat("PASS: run_outer_evaluation() skips saved folds on the same data and stops on other values or another class order\n")

cat("\nAll evaluation-helper tests passed.\n")
