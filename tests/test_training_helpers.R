# =============================================================================
# Tests for the training helpers (R/tabflux_training_helpers.R)
# =============================================================================
# What it protects and why: the helpers that build, tune, refit and save the
#   learners (steps 10, 13 and 14), and the checks of the majority-class
#   stand-in (preprocessing.learner_fallback: a dummy model that ignores the
#   taxa and answers with the class frequencies when a learner's fit or
#   prediction fails; checked in steps 13 to 15, 18 and 19). A fault here is
#   hard to spot: it gives numbers that look normal but are wrong (an
#   untuned learner, a dummy's chance-level scores under a learner's name,
#   results that change with the other learners picked), or it stops a run
#   without saying why. The sections:
#   1. tuning set-up: the MLP's search space, tuner and stopping rule; the
#      class-prior correction; the SVM leaves the scaling to TabFlux;
#      TabPFN's single setting;
#   2. no silent errors: a tuning with no scored setting and a failed TabPFN
#      fit stop the run; a TabPFN model saved by TabFlux 1.6.0 or earlier is
#      fitted again instead of reused;
#   3. the stand-in: its answers found in the learners' logs (also in the
#      worker processes of permutation importance and SHAP), counted, warned
#      about and recorded (stand_in.csv, metrics/stand_in_log.csv); a tuning
#      made without it is counted without reading its fits;
#   4. one random stream per learner (learner_seed()); under Hyperband the
#      final setting is picked among the scores at the highest budget, and
#      the printed scores name that budget;
#   5. warnings about inner and outer folds whose training part lacks a
#      class or keeps a single sample of it (glmnet, svm, adasyn), with
#      advice that fits the run (grouped or not, two classes,
#      learner_fallback already on);
#   6. class balancing: the settings step 10 tunes, its stop for blsmote, and
#      PipeOpSmoteCapped / PipeOpADASCapped, which lower K, with their notes;
#   7. packages that add column roles (mlr3 sorts the columns of a task into
#      roles such as feature, target and group): mlr3fselect and
#      mlr3fairness, behind the stand-in and in parallel workers;
#   8. step 09's early check of the saved tunings: other inner folds stop
#      the rerun there; TabPFN's single fit is skipped; inner folds fitted
#      to the groups (fewer folds, repeated_cv turned into cv) give no note;
#   9. glmnet's convergence warnings ("Convergence for 100th lambda value
#      not reached ..."), counted and printed as one line instead of one
#      raw warning per fit, also from worker processes; every other
#      warning still shows.
#   TabPFN is never fitted: classif.debug, a test learner of mlr3 that fails
#   on request, plays it.
# Run from the repository root, with the R packages of the TabFlux image:
#   Rscript tests/test_training_helpers.R
# or in the image (CI builds one from the checkout and runs each test file
#   in it). The image's working folder /work holds its own copy of R/,
#   scripts/ and tests/; to test this checkout instead, mount it there:
#   docker run --rm -v "$PWD:/work" ghcr.io/ilivius/tabflux:1.7.0 \
#     Rscript tests/test_training_helpers.R
# Result: one "PASS: <check>" line per check, then "All training-helper tests
#   passed." No check is skipped. The first failed check stops the script
#   with the error of stopifnot() (exit status 1); the last PASS line shows
#   how far it got. Some sections start two worker processes. Every file the
#   tests write goes to R's temporary folder.
# =============================================================================

# The mlr3 packages the helpers call (step 02 attaches them in a run;
# mlr3torch, for the MLP, only when mlp is picked).
suppressMessages({library(mlr3); library(mlr3tuning); library(mlr3torch); library(mlr3pipelines)
                  library(mlr3learners); library(mlr3hyperband); library(paradox); library(data.table)})
source(file.path("R", "tabflux_config_helpers.R"))   # report_note() / report_warning(), used by the helpers below
source(file.path("R", "tabflux_training_helpers.R"))   # the helpers under test
source(file.path("R", "tabflux_prediction_helpers.R"))   # build_predict_probabilities(), collect_stand_in_rows(), build_explain_sample()
source(file.path("R", "tabflux_evaluation_helpers.R"))   # fit_inner_folds_to_groups(), check_saved_inner_folds(), called by train_methods()

# Call helper f with only those of the named arguments it declares (the
# others are dropped), so a check keeps working when a helper's argument
# list changes.
call_declared <- function(f, ...) { a <- list(...); do.call(f, a[intersect(names(a), names(formals(f)))]) }

# ── the MLP: one search space in both modes, no Hyperband budget ─────────────
# The MLP is tuned by random search over one family of networks (constant
# width: the same number of units in every layer; one dropout rate: the
# share of units switched off at random in training), not by Hyperband.
# Hyperband first scores many settings at a low "budget" (a cheap version
# of the fit, e.g. a forest with few trees) and spends more on the best;
# width and batch size do not work as such a budget, so no parameter may
# carry the "budget" tag. The learning rate is capped at 1e-2, weight decay
# (a penalty on large weights) is fixed on the learner (not searched), and
# the number of epochs (passes over the training rows) is found by early
# stopping.
sp_fast <- call_declared(get_learner_search_params, method = "mlp", fast_tuning = TRUE,  num_feat = 100, num_obs = 900)
sp_full <- call_declared(get_learner_search_params, method = "mlp", fast_tuning = FALSE, num_feat = 100, num_obs = 900)
stopifnot(identical(names(sp_fast), names(sp_full)))
cat("PASS: the MLP search space is the same in fast and full mode\n")
ss_fast <- do.call(ps, sp_fast)            # tags live on the ParamSet, not on the domains
stopifnot(length(ss_fast$ids(tags = "budget")) == 0)
cat("PASS: no parameter is tagged as a Hyperband budget\n")
stopifnot(sp_fast$classif.mlp.opt.lr$upper <= log(1e-2) + 1e-9)     # logscale ranges are stored as logs
stopifnot(is.null(sp_fast$classif.mlp.opt.weight_decay))
# one family, two boxes: fast searches a smaller width x depth box than normal
stopifnot(sp_fast$classif.mlp.n_layers$upper == 2L, sp_full$classif.mlp.n_layers$upper == 3L)
stopifnot(sp_fast$classif.mlp.neurons$upper < sp_full$classif.mlp.neurons$upper)
cat("PASS: fast mode searches width 32-256 x depth 1-2, normal 32-512 x depth 1-3\n")
cat("PASS: learning rate capped at 1e-2, no weight-decay dimension\n")
stopifnot(identical(ss_fast$ids(tags = "internal_tuning"), "classif.mlp.epochs"))
cat("PASS: epochs stay internally tuned\n")

# ── random search with a fixed evaluation count ──────────────────────────────
# Random search has no schedule of its own: a fixed number of settings stops
# it (get_terminator_for_method()).
for (fm in c(TRUE, FALSE)) {
  tn <- get_tuner_for_method(method = "mlp", fast_tuning = fm, num_threads = 4L, num_jobs = 4L)
  stopifnot(inherits(tn, "TunerBatchRandomSearch") || grepl("RandomSearch", class(tn)[1]))
  tm <- call_declared(get_terminator_for_method, method = "mlp", term_min = 20, fast_tuning = fm)
  stopifnot(inherits(tm, "TerminatorEvals"), tm$param_set$values$n_evals == if (fm) 40L else 80L)
}
cat("PASS: random search, 40 settings in fast mode and 80 in full mode\n")

# ── the learner stops on log-loss, checks every epoch, one torch thread ──────
# The MLP learner as build_classification_learners() makes it: the weight
# decay of its optimiser (AdamW) set explicitly (0.01); early stopping on the
# validation measure listed first, which must be log-loss (defined per
# sample; balanced accuracy misleads on a validation slice that lacks a
# class), checked every epoch, stopping after 10 epochs without any
# improvement; one torch thread per fit, as the tuning already runs fits in
# parallel.
lr <- build_classification_learners(methods = c(mlp = "MLP"), num_jobs = 8L, seed = 1L)$learners[["mlp"]]
stopifnot(identical(lr$param_set$values$opt.weight_decay, 0.01))
cat("PASS: weight decay is set explicitly on the learner\n")
pv <- lr$param_set$values
stopifnot(pv$measures_valid[[1]]$id == "classif.logloss", pv$eval_freq == 1, pv$patience == 10, pv$min_delta == 0, pv$num_threads == 1L)
cat("PASS: early stopping watches log-loss first; one torch thread per fit\n")


# ── the class-prior correction ───────────────────────────────────────────────
# With evaluation.prior_correction, the predicted class is the one with the
# largest probability divided by the class's frequency in the training rows:
# for calibrated probabilities, the decision that maximises balanced
# accuracy. It must change the labels only, never the probabilities, and
# never boost a class absent from training (its threshold is 1).
th <- class_prior_threshold(c("a", "a", "a", "b"), c("a", "b", "c"))
stopifnot(isTRUE(all.equal(unname(th), c(0.75, 0.25, 1))), identical(names(th), c("a", "b", "c")))
cat("PASS: thresholds are the training frequencies, 1 for an unseen class\n")

# On an unbalanced subset of iris, the corrected labels must equal
# argmax(probability / training frequency), computed by hand.
set.seed(3)
tk <- mlr3::tsk("iris")$filter(c(1:50, 51:66, 101:106))          # 50 / 16 / 6: unbalanced
lr <- mlr3::lrn("classif.ranger", predict_type = "prob", num.trees = 150); lr$train(tk)
pr <- lr$predict(tk); before <- pr$prob
pr2 <- apply_prior_correction(pr$clone(deep = TRUE), tk$truth())
prior <- prop.table(table(tk$truth()))[colnames(before)]
manual <- colnames(before)[max.col(sweep(before, 2, as.numeric(prior), "/"), ties.method = "first")]
stopifnot(identical(as.character(pr2$response), manual), isTRUE(all.equal(pr2$prob, before)))
cat("PASS: apply_prior_correction() = argmax(prob / prior), probabilities untouched\n")

# The tuning measure scores the corrected decision, with the class
# frequencies of the rows the model was trained on. It keeps the id
# "classif.bacc", the column name the tuning archive and its readers use.
m <- MeasureClassifBaccPrior$new()
stopifnot(identical(m$id, "classif.bacc"))
rr <- mlr3::resample(tk, lr, mlr3::rsmp("holdout", ratio = 0.7))
got <- rr$aggregate(m)[["classif.bacc"]]
pred <- rr$predictions()[[1]]; tr <- rr$resampling$train_set(1)
want <- mlr3measures::bacc(pred$truth, apply_prior_correction(pred$clone(deep = TRUE), tk$truth(tr))$response)
stopifnot(isTRUE(all.equal(unname(got), want)))
cat("PASS: the tuning measure scores the corrected decision with the training rows' frequencies\n")

# tuning_measures() uses that measure only with prior_correction on.
ms <- tuning_measures(c("classif.bacc", "classif.logloss"), prior_correction = TRUE)
stopifnot(inherits(ms[[1]], "MeasureClassifBaccPrior"), identical(ms[[2]]$id, "classif.logloss"))
ms0 <- tuning_measures(c("classif.bacc", "classif.logloss"), prior_correction = FALSE)
stopifnot(!inherits(ms0[[1]], "MeasureClassifBaccPrior"))
cat("PASS: tuning_measures() swaps in the corrected balanced accuracy only when asked\n")

# TabPFN's balance_probabilities divides its probabilities by the training
# class frequencies, a correction no other learner gets: it must be off.
suppressMessages(library(mlr3extralearners))   # registers classif.tabpfn; Python is not started
tp <- build_classification_learners(methods = c(tabpfn = "TabPFN"), num_jobs = 1L, seed = 1L)$learners$tabpfn
stopifnot(isFALSE(tp$param_set$values$balance_probabilities))
cat("PASS: TabPFN does not correct its own probabilities (balance_probabilities off)\n")

# The SVM must not scale the taxa itself (scale = FALSE). e1071's own scaling
# switches off for every taxon as soon as one is constant in the training
# part, with a "Cannot scale data" warning: the tuning and outer-fold fits
# (where such taxa are common) then ran unscaled, the final model on all
# samples scaled. TabFlux's scaling step (step 10) does the scaling instead.
# Checked on the learner and on a fit with a constant column: no warning, and
# the fitted model reports no scaled column.
svm_learner <- build_classification_learners(methods = c(svm = "SVM"), num_jobs = 1L, seed = 1L)$learners$svm
stopifnot(isFALSE(svm_learner$param_set$values$scale))
svm_data <- data.frame(a = c(1, 2, 3, 4, 5, 6), b = c(2, 1, 4, 3, 6, 5), constant = 1,
                       y = factor(c("u", "u", "u", "v", "v", "v")))
svm_task <- as_task_classif(svm_data, target = "y")
svm_warnings <- character()
withCallingHandlers(svm_learner$train(svm_task),
                    warning = function(w) { svm_warnings <<- c(svm_warnings, conditionMessage(w)); invokeRestart("muffleWarning") })
stopifnot(!any(grepl("Cannot scale data", svm_warnings)), !any(svm_learner$model$scaled))
cat("PASS: the SVM leaves the scaling to TabFlux (scale = FALSE): no 'Cannot scale data' warning with a constant taxon\n")


# ── a tuning run in which every evaluation failed stops the run ──────────────
# When tuning produces no scored setting, train_methods() must stop and name
# the method. Going on would publish an untuned learner (in memory and on
# disk), which step 14 (scripts/steps/14_benchmark.R) would then fit with its
# default settings. A saved tuning archive with no scored setting (an empty
# Pareto front) takes the place of such a tuning: train_methods() finds it
# on disk (archive present, model missing), goes straight to the refit and
# must stop there. glmnet on iris keeps it cheap; nothing is tuned. (Failed
# fits do not lead here: with learner_fallback off the first failure stops
# the tuning before the archive is saved; with it on, the majority-class
# stand-in scores every failed fit. The stop guards against a saved archive
# that holds no scored setting.) This fake archive keeps no task and no
# inner folds, so the check for inner folds without a class cannot run on it
# and says so in a note ("could not run").
failed_dir <- file.path(tempdir(), "failed_tuning")
dir.create(failed_dir, showWarnings = FALSE)
empty_archive <- list(
  result = NULL,                                            # tuner never finished
  archive = list(best = function() data.table::data.table())  # no scored setting
)
saveRDS(empty_archive, file.path(failed_dir, "glmnet_tuned_instance.rds"))

# train_methods() on that folder: tuning_error is NULL if it returns, else
# its error text.
iris_task <- mlr3::tsk("iris")
iris_stats <- get_training_task_stats(iris_task, target_col = "Species")
published <- new.env()
tuning_error <- tryCatch({
  capture.output(train_methods(
    methods = c(glmnet = "glmnet"),
    learners = build_classification_learners(methods = c(glmnet = "glmnet"), seed = 1L, num_jobs = 1L)$learners,
    preprocessing_pipe = mlr3pipelines::po("nop"),
    task_train = iris_task,
    tab = data.frame(target = iris_task$truth()),
    preproc_params = list(),
    save_dir = failed_dir,
    train_measures = c("classif.bacc", "classif.logloss"),
    fast_tuning = FALSE, learner_fallback = FALSE,
    num_threads = 1L, tuning_workers = 1L,
    inner_folds = 3L, inner_repeats = 1L, term_min = 1L,
    eval_metrics = get_eval_metrics("multi-class"),
    min_count = iris_stats$min_count, num_feat = iris_stats$num_feat, num_obs = iris_stats$num_obs,
    assign_env = published
  ))
  NULL
}, error = function(e) conditionMessage(e))
stopifnot(!is.null(tuning_error))
cat("PASS: an archive with no scored setting stops train_methods()\n")
stopifnot(startsWith(tuning_error, "glmnet:"), grepl("every tuning evaluation failed", tuning_error))
cat("PASS: the error names the method and says every tuning evaluation failed\n")
stopifnot(!exists("glmnet_tuned_learner", envir = published, inherits = FALSE),
          !file.exists(file.path(failed_dir, "glmnet_tuned_learner.rds")))
cat("PASS: no untuned learner is published or saved\n")
# The same stop with two tuning workers, which train_methods() has started
# for glmnet (future's multisession plan; it prints "Parallel workers for
# glmnet : 2"). However it ends, train_methods() must set the plan back to
# sequential, which stops the workers (on.exit()). Otherwise, with the steps
# run by hand, a stop would leave them running in the R session, and the
# plan set for whatever runs next.
future::plan(future::sequential)
printed <- capture.output(parallel_stop <- tryCatch(train_methods(
  methods = c(glmnet = "glmnet"),
  learners = build_classification_learners(methods = c(glmnet = "glmnet"), seed = 1L, num_jobs = 1L)$learners,
  preprocessing_pipe = mlr3pipelines::po("nop"),
  task_train = iris_task,
  tab = data.frame(target = iris_task$truth()),
  preproc_params = list(),
  save_dir = failed_dir,
  train_measures = c("classif.bacc", "classif.logloss"),
  fast_tuning = FALSE, learner_fallback = FALSE,
  num_threads = 2L, tuning_workers = 2L,
  inner_folds = 3L, inner_repeats = 1L, term_min = 1L,
  eval_metrics = get_eval_metrics("multi-class"),
  min_count = iris_stats$min_count, num_feat = iris_stats$num_feat, num_obs = iris_stats$num_obs,
  assign_env = published
), error = function(e) e))
stopifnot(inherits(parallel_stop, "error"), startsWith(conditionMessage(parallel_stop), "glmnet:"),
          any(grepl("Parallel workers for glmnet : 2", printed, fixed = TRUE)),
          inherits(future::plan(), "sequential"))
cat("PASS: when train_methods() stops with an error, the plan is back to sequential, which stops its workers\n")

# ── one-setting search spaces (TabPFN is fitted once instead of per fold) ─────
# When the joint search space holds a single setting, train_methods() fits
# TabPFN once on the training rows instead of once per inner fold.
# search_space_has_one_setting() decides that: it must say yes for both
# TabPFN generations (v3.5, v2.5) and no as soon as any parameter has a real
# range; otherwise the preprocessing settings would silently stop being
# tuned for TabPFN.
stopifnot(search_space_has_one_setting(do.call(ps, tabpfn_search_params("v3.5"))))
stopifnot(search_space_has_one_setting(do.call(ps, tabpfn_search_params("v2.5"))))
cat("PASS: both TabPFN search spaces hold exactly one setting\n")
stopifnot(!search_space_has_one_setting(ps(n = p_int(8, 8), frac = p_dbl(0.1, 0.9))),
          !search_space_has_one_setting(ps(n = p_int(8, 8), k = p_int(3, 5))),
          !search_space_has_one_setting(ps(use = p_lgl())))
cat("PASS: a real range (number, integer or yes/no) makes it more than one setting\n")

# ── a failed TabPFN fit stops the run; no dummy inside the pipeline answers ──
# TabPFN runs in a separate R process (prepare_method_learner()), and mlr3
# runs a learner there only with a fallback model, which answers when the
# learner fails. A majority-class dummy in that place, inside the pipeline,
# would answer unrecorded, and the run would report its chance-level scores
# as TabPFN's. So TabPFN's fallback (LearnerClassifNoStandIn) never answers:
# every failure raises an error.
# classif.debug plays TabPFN here: error_train = 1 makes it fail in training,
# error_predict = 1 in prediction (where TabPFN does most of its work),
# predict_missing = 0.5 returns no probabilities for half the samples. Each
# fit runs in a separate R process, so this takes a few seconds.
#
# tune_like_tabpfn(): tune a test learner the way train_methods() tunes
# TabPFN: TabPFN's settings (prepare_method_learner()), behind a one-step
# graph, with the stand-in of learner_fallback or none (set_stand_in()), its
# one setting fitted once on the training rows ("insample"). The learner's
# parameter x does nothing; it gives the tuner one setting to try. Returns
# the tuning instance; a failure stops with its error.
tune_like_tabpfn <- function(debug_learner, learner_fallback = FALSE) {
  debug_learner <- prepare_method_learner("tabpfn", debug_learner, eval_metrics = NULL)
  debug_graph <- as_learner(po("scale") %>>% debug_learner)
  set_stand_in(debug_graph, learner_fallback)
  debug_tuning <- ti(tsk("iris"), debug_graph, rsmp("insample"),
                     msrs(c("classif.bacc", "classif.logloss")), trm("evals", n_evals = 1),
                     search_space = ps(classif.debug.x = p_dbl(0, 1)),
                     store_benchmark_result = TRUE, store_models = FALSE)
  # Drop the tuner's progress lines and the warning "Canceling all
  # iterations" (from future.apply, which runs mlr3's fits); an error still
  # comes through.
  invisible(capture.output(suppressWarnings(tnr("grid_search", resolution = 1)$optimize(debug_tuning))))
  debug_tuning
}
# A failure in training, then one in prediction: each must stop the tuning.
for (stage in c("train", "predict")) {
  failing_learner <- lrn("classif.debug", predict_type = "prob")
  failing_learner$param_set$set_values(.values = stats::setNames(list(1), paste0("error_", stage)))
  # NULL if the tuning finished, which it must not; otherwise the error text
  tuning_error <- tryCatch({ tune_like_tabpfn(failing_learner); NULL }, error = function(e) conditionMessage(e))
  # the error must come from the `when` function of prepare_method_learner(),
  # which names TabPFN and the stage, and keep the learner's own message
  stopifnot(!is.null(tuning_error),
            startsWith(tuning_error, sprintf("TabPFN failed (%s): ", stage)),
            grepl("Error from classif.debug", tuning_error, fixed = TRUE))
}
cat("PASS: a TabPFN-style learner that fails in training or in prediction stops the tuning, and the error says so\n")
# predict_missing = 0.5: half the samples come back without probabilities
# (NaN) and without an error. mlr3 then asks the fallback model for them, and
# TabPFN's fallback (LearnerClassifNoStandIn) must stop instead of answering.
missing_error <- tryCatch({
  tune_like_tabpfn(lrn("classif.debug", predict_type = "prob", predict_missing = 0.5))
  NULL
}, error = function(e) conditionMessage(e))
stopifnot(!is.null(missing_error), startsWith(missing_error, "TabPFN returned no probabilities"))
cat("PASS: samples returned without probabilities stop the tuning; no dummy inside the pipeline answers for them\n")
# Without errors the same learner is tuned as usual.
working_tuning <- tune_like_tabpfn(lrn("classif.debug", predict_type = "prob"))
stopifnot(nrow(working_tuning$archive$data) == 1, sum(working_tuning$archive$data$errors) == 0)
cat("PASS: the same learner without errors is tuned as usual\n")

# With learner_fallback on, TabPFN gets the same majority-class stand-in as
# every learner, behind its whole pipeline (set_stand_in(): "evaluate", in this
# R session). The same three failures then do not stop the tuning: the
# stand-in answers for every sample of the failed fit or prediction, and
# tuning_stand_in_fits() counts it, with TabPFN's error as the cause.
expected_cause <- c(train = "the fit failed: TabPFN failed (train): ",
                    predict = "the prediction failed: TabPFN failed (predict): ")
for (stage in c("train", "predict")) {
  failing_learner <- lrn("classif.debug", predict_type = "prob")
  failing_learner$param_set$set_values(.values = stats::setNames(list(1), paste0("error_", stage)))
  stand_in_tuning <- tune_like_tabpfn(failing_learner, learner_fallback = TRUE)
  fits <- tuning_stand_in_fits(stand_in_tuning)
  stopifnot(fits$n_answered == 1, fits$n_fits == 1, fits$n_evaluations == 1, fits$n_folds == 1,
            startsWith(fits$cause, expected_cause[[stage]]),
            grepl("Error from classif.debug", fits$cause, fixed = TRUE),
            !grepl("This happened in PipeOp", fits$cause, fixed = TRUE), !grepl("\n", fits$cause))
  # A tuning of one fit gets the short warning: there is no setting to compare.
  stopifnot(startsWith(tuning_stand_in_message("tabpfn", fits),
                       paste0("tabpfn, tuning: the majority-class stand-in answered for the only fit of the tuning, because ",
                              expected_cause[[stage]])))
}
cat("PASS: with learner_fallback, a TabPFN-style learner that fails in training or in prediction is answered for by the stand-in, and counted with its cause\n")
# The same for samples returned without probabilities.
stand_in_tuning <- tune_like_tabpfn(lrn("classif.debug", predict_type = "prob", predict_missing = 0.5),
                                    learner_fallback = TRUE)
fits <- tuning_stand_in_fits(stand_in_tuning)
stopifnot(fits$n_answered == 1,
          fits$cause == "the prediction failed: TabPFN returned no probabilities for some samples (NaN)")
cat("PASS: with learner_fallback, samples TabPFN returns without probabilities are answered for by the stand-in, and counted\n")
# Without errors the stand-in gives no answer. working_stand_in_tuning is
# used again further down, as a tuning with the stand-in but no answer.
working_stand_in_tuning <- tune_like_tabpfn(lrn("classif.debug", predict_type = "prob"), learner_fallback = TRUE)
stopifnot(tuning_stand_in_fits(working_stand_in_tuning)$n_answered == 0)
cat("PASS: with learner_fallback, a TabPFN-style learner without errors has no stand-in answer\n")
# The same in a fitted pipeline, as in steps 14, 15, 18 and 19: for samples
# returned without probabilities TabPFN's own fallback raises an error, so
# the whole prediction fails and the stand-in answers for all samples, not
# only for those without probabilities.
nan_learner <- prepare_method_learner("tabpfn", lrn("classif.debug", predict_type = "prob", predict_missing = 0.5),
                                      eval_metrics = NULL)
nan_pipeline <- set_stand_in(as_learner(po("scale") %>>% nan_learner), TRUE)
nan_pipeline$train(tsk("iris"))
invisible(nan_pipeline$predict(tsk("iris")))
nan_answer <- stand_in_answer(nan_pipeline)
stopifnot(identical(nan_answer$samples, "all"),
          nan_answer$cause == "the prediction failed: TabPFN returned no probabilities for some samples (NaN)")
cat("PASS: with learner_fallback, a fitted TabPFN-style pipeline that returns samples without probabilities is answered for by the stand-in for all samples\n")

# ── a saved TabPFN model from 1.6.0 or earlier is not reused ─────────────────
# A TabPFN model saved by TabFlux 1.6.0 or earlier carries a majority-class
# stand-in (classif.featureless) as TabPFN's fallback model, inside the
# pipeline, where it could answer unrecorded. train_methods() must fit
# TabPFN again rather than reuse such a file, or one that cannot be read; a
# model saved with LearnerClassifNoStandIn is reused.
# saved_learner_is_current() decides. classif.debug plays TabPFN again;
# nothing is trained, because the fallback model is set before training.
saved_dir <- file.path(tempdir(), "saved_tabpfn")
dir.create(saved_dir, showWarnings = FALSE)
current_file <- file.path(saved_dir, "current_tuned_learner.rds")
current_inner <- prepare_method_learner("tabpfn", lrn("classif.debug", predict_type = "prob"), eval_metrics = NULL)
saveRDS(as_learner(po("scale") %>>% current_inner), current_file)
old_file <- file.path(saved_dir, "old_tuned_learner.rds")
old_inner <- lrn("classif.debug", predict_type = "prob")
old_inner$encapsulate("callr", fallback = lrn("classif.featureless", predict_type = "prob"))   # as TabFlux 1.6.0 saved it
saveRDS(as_learner(po("scale") %>>% old_inner), old_file)
broken_file <- file.path(saved_dir, "broken_tuned_learner.rds")
writeLines("a file cut short", broken_file)
# A model saved with learner_fallback on, as train_methods() saves it:
# TabPFN keeps its own fallback, which never answers, and the recorded
# stand-in sits behind the whole pipeline. It is reused.
fallback_file <- file.path(saved_dir, "fallback_tuned_learner.rds")
fallback_inner <- prepare_method_learner("tabpfn", lrn("classif.debug", predict_type = "prob"), eval_metrics = NULL)
saveRDS(set_stand_in(as_learner(po("scale") %>>% fallback_inner), TRUE), fallback_file)
refusal_lines <- capture.output({   # the function prints why it refuses a file
  current_ok <- saved_learner_is_current(current_file, "tabpfn")
  old_ok <- saved_learner_is_current(old_file, "tabpfn")
  broken_ok <- saved_learner_is_current(broken_file, "tabpfn")
  fallback_ok <- saved_learner_is_current(fallback_file, "tabpfn")
})
stopifnot(isTRUE(current_ok), isFALSE(old_ok), isFALSE(broken_ok), isTRUE(fallback_ok))
cat("PASS: a saved TabPFN model is reused only if it can be read and no stand-in inside the pipeline can answer for it\n")
# The printed reasons reach the report, so they name the file from the run
# folder (here saved_dir stands for it): the file name, never the full path.
stopifnot(any(endsWith(trimws(refusal_lines), "cannot be read; TabPFN is fitted again: broken_tuned_learner.rds")),
          any(endsWith(trimws(refusal_lines), "TabPFN is fitted again: old_tuned_learner.rds")),
          !any(grepl(saved_dir, refusal_lines, fixed = TRUE)))
cat("PASS: the printed reason names the saved file by its name, not by its full path\n")
# A file in an outer fold's folder (nested runs) keeps that folder in front.
stopifnot(identical(run_folder_file_label(file.path(saved_dir, "outer_fold_03", "tabpfn_tuned_learner.rds")),
                    "outer_fold_03/tabpfn_tuned_learner.rds"),
          identical(run_folder_file_label(file.path(saved_dir, "tabpfn_tuned_learner.rds")),
                    "tabpfn_tuned_learner.rds"))
cat("PASS: a file in an outer fold's folder is named outer_fold_NN/<file>, one in the run folder by its name\n")
# Only TabPFN's saved model is checked: another learner's file is reused
# without being read, even a broken one.
stopifnot(isTRUE(saved_learner_is_current(broken_file, "ranger")))
cat("PASS: the saved models of the other learners are not checked here\n")

# ── the tuning warning counts the stand-in's fits out of all fits ────────────
# With preprocessing.learner_fallback, the majority-class stand-in scores a
# failed fit and train_methods() warns. Each setting is fitted once per
# inner fold, so the warning counts fits, not settings. Here classif.debug
# fails in training with probability 0, 0.5 or 1 (3 settings x 4 folds = 12
# fits; the setting at 1 fails all 4): the count must be out of 12 and agree
# with the archive's own count of failed fits.
fallback_debug <- lrn("classif.debug", predict_type = "prob", error_train = to_tune(c(0, 0.5, 1)))
fallback_debug$encapsulate("evaluate", fallback = lrn("classif.featureless", predict_type = "prob"))
fallback_tuning <- ti(tsk("sonar"), fallback_debug, rsmp("cv", folds = 4), msr("classif.bacc"),
                      trm("none"), store_benchmark_result = TRUE)
set.seed(3)
invisible(capture.output(suppressWarnings(tnr("grid_search")$optimize(fallback_tuning))))
n_failed <- sum(fallback_tuning$archive$data$errors)
fits <- tuning_stand_in_fits(fallback_tuning)
fits_message <- tuning_stand_in_message("debug", fits)
stopifnot(n_failed >= 4, n_failed <= 8, fits$n_answered == n_failed, fits$n_fits == 12,
          startsWith(fits_message, sprintf("debug, tuning: the majority-class stand-in answered for %d of 12 fits (3 evaluations, each fitted on 4 inner folds); the first time because the fit failed: ", n_failed)))
cat("PASS: the tuning warning counts the stand-in's fits out of evaluations x inner folds\n")
# No warning for a tuning in which the stand-in answered for no fit.
stopifnot(is.null(tuning_stand_in_message("debug", tuning_stand_in_fits(working_stand_in_tuning))))
cat("PASS: no warning when the stand-in answered for no fit\n")
# A tuning made without the stand-in (learner_fallback false) cannot hold an
# answer of it, so tuning_stand_in_fits() must give the counts without
# reading the fits' logs: reading them makes mlr3 rebuild every inner-fold
# learner, which costs seconds to tens of seconds per learner on every rerun.
# A real tuning without the stand-in first: zero answers, and evaluations x
# inner folds as the number of fits.
plain_debug <- lrn("classif.debug", predict_type = "prob", x = to_tune(c(0.2, 0.5, 0.8)))
plain_tuning <- ti(tsk("sonar"), plain_debug, rsmp("cv", folds = 3), msr("classif.bacc"),
                   trm("none"), store_benchmark_result = TRUE)
invisible(capture.output(suppressWarnings(tnr("grid_search")$optimize(plain_tuning))))
plain_fits <- tuning_stand_in_fits(plain_tuning)
stopifnot(is.null(plain_tuning$objective$learner$fallback),
          plain_fits$n_answered == 0, plain_fits$n_fits == 9,
          plain_fits$n_evaluations == 3, plain_fits$n_folds == 3, is.null(plain_fits$cause))
# Then a stand-in for such a tuning whose stored fits stop with an error when
# read (an active binding: a value computed each time it is read). Reading
# them would fail; the shortcut never reads them.
no_stand_in_archive <- new.env()
no_stand_in_archive$data <- data.table::data.table(x = c(0.2, 0.5, 0.8))
makeActiveBinding("benchmark_result", function() stop("the fits were read"), no_stand_in_archive)
no_stand_in_instance <- list(archive = no_stand_in_archive,
                             objective = list(learner = list(fallback = NULL), resampling = list(iters = 4L)))
shortcut_fits <- tuning_stand_in_fits(no_stand_in_instance)
stopifnot(shortcut_fits$n_answered == 0, shortcut_fits$n_fits == 12)
cat("PASS: a tuning without the stand-in is counted without reading its fits (0 answered, evaluations x inner folds)\n")
# A saved tuning, read back as train_methods() reads it on a resumed run,
# still holds the log of every fit: the count is the same.
saved_tuning_file <- file.path(tempdir(), "fallback_tuning.rds")
saveRDS(fallback_tuning, saved_tuning_file)
stopifnot(identical(tuning_stand_in_fits(readRDS(saved_tuning_file)), fits))
cat("PASS: a tuning read back from its .rds file gives the same count\n")
# Samples returned without probabilities raise no error: the archive's
# errors column stays at 0, but the stand-in answered for them, and the
# count must say so (predict_missing = 0.5: half the samples of every fit).
missing_debug <- lrn("classif.debug", predict_type = "prob", predict_missing = 0.5, x = to_tune(c(0.2, 0.8)))
missing_debug$encapsulate("evaluate", fallback = lrn("classif.featureless", predict_type = "prob"))
missing_tuning <- ti(tsk("sonar"), missing_debug, rsmp("cv", folds = 3), msr("classif.bacc"),
                     trm("none"), store_benchmark_result = TRUE)
invisible(capture.output(suppressWarnings(tnr("grid_search")$optimize(missing_tuning))))
missing_fits <- tuning_stand_in_fits(missing_tuning)
stopifnot(sum(missing_tuning$archive$data$errors) == 0, missing_fits$n_answered == 6, missing_fits$n_fits == 6,
          missing_fits$cause == "the learner returned samples without probabilities")
cat("PASS: fits with samples returned without probabilities are counted, which the archive's errors column misses\n")

# ── reading the stand-in's answers from a learner's log ──────────────────────
# The stand-in checks of steps 13 to 15, 18 and 19 read the log of a fitted
# pipeline learner (stand_in_answer(), fit_failed(), stand_in_calls()). Here
# classif.debug sits behind a one-step graph, with the stand-in that
# set_stand_in() gives every learner (safety net "evaluate", run in this
# R session). mlr3's printing of each failure to the console is switched
# off; the learners' logs are written all the same.
lgr::get_logger("mlr3")$set_threshold("off")
# debug_pipeline(): classif.debug with the settings given (error_train,
# predict_missing, ...) behind a one-step graph (scaling), a pipeline
# learner like TabFlux's.
debug_pipeline <- function(...) {
  as_learner(po("scale") %>>% lrn("classif.debug", predict_type = "prob", ...))
}
iris_task <- tsk("iris")
# A failed fit: no model of the learner, and every prediction is the
# stand-in's, for all samples, with the fit's error as the cause.
failed_fit <- set_stand_in(debug_pipeline(error_train = 1), TRUE)
stopifnot(identical(failed_fit$encapsulation[["train"]], "evaluate"),
          identical(failed_fit$encapsulation[["predict"]], "evaluate"))
failed_fit$train(iris_task)
stopifnot(fit_failed(failed_fit), is.null(failed_fit$model),
          grepl("Error from classif.debug", fit_failure_message(failed_fit), fixed = TRUE))
rows_before <- log_rows(failed_fit)
p1 <- failed_fit$predict(iris_task)
answer <- stand_in_answer(failed_fit, rows_before)
stopifnot(identical(answer$samples, "all"), startsWith(answer$cause, "the fit failed: "),
          !grepl("This happened in PipeOp", answer$cause, fixed = TRUE), !grepl("\n", answer$cause),
          nchar(answer$cause) <= 316,   # "the fit failed: " + at most 300 characters
          all(p1$prob[, "setosa"] == p1$prob[1, "setosa"]))   # the class frequencies, the same for every sample
rows_second <- log_rows(failed_fit)
invisible(failed_fit$predict(iris_task))
stopifnot(log_rows(failed_fit) == rows_second + 1,          # one row per prediction
          identical(stand_in_answer(failed_fit, rows_second)$samples, "all"),   # the failed fit counts for later predictions
          stand_in_calls(failed_fit, rows_before) == 2)
cat("PASS: a failed fit: no model, every prediction answered by the stand-in, with the fit's error as the cause\n")
# A failed prediction of a fitted model: all samples, the prediction's error.
failed_predict <- set_stand_in(debug_pipeline(error_predict = 1), TRUE)
failed_predict$train(iris_task)
stopifnot(!fit_failed(failed_predict))
rows_before <- log_rows(failed_predict)
invisible(failed_predict$predict(iris_task))
answer <- stand_in_answer(failed_predict, rows_before)
stopifnot(identical(answer$samples, "all"), startsWith(answer$cause, "the prediction failed: "))
cat("PASS: a failed prediction is answered by the stand-in for all samples, with the prediction's error as the cause\n")
# Samples returned without probabilities: only those are the stand-in's.
# mlr3's log does not say how many, so neither does the answer ("missing").
some_missing <- set_stand_in(debug_pipeline(predict_missing = 0.5), TRUE)
some_missing$train(iris_task)
rows_before <- log_rows(some_missing)
invisible(some_missing$predict(iris_task))
answer <- stand_in_answer(some_missing, rows_before)
stopifnot(identical(answer$samples, "missing"),
          answer$cause == "the learner returned samples without probabilities",
          answered_samples_text(answer$samples, 150) == "the samples returned without probabilities (some or all of the 150)")
cat("PASS: samples without probabilities are answered by the stand-in, recorded as the samples returned without probabilities\n")
# The order of a prediction's rows. When the stand-in answers for the
# samples returned without probabilities, mlr3 puts its rows after the
# learner's own, so the rows are no longer in the order of the samples.
# Step 18 (predict_newdata()) and step 19 (build_predict_probabilities())
# match them back by row id. The reference is the same learner without the
# stand-in: it keeps the samples in order and leaves NaN where it returned
# no probabilities. classif.debug draws its probabilities, and the samples
# it leaves without, at random, so the same seed before both predictions
# gives both the same draws. Matched by row id, each sample must hold the
# learner's own answer, or the stand-in's (the iris class frequencies, 1/3
# each) where the learner returned none. Taken by position instead, the
# check fails.
no_stand_in <- debug_pipeline(predict_missing = 0.5)
no_stand_in$train(iris_task)
iris_features <- iris_task$data(cols = iris_task$feature_names)
set.seed(5); own_newdata <- no_stand_in$predict_newdata(iris_features, task = iris_task)
set.seed(5); newdata_prediction <- some_missing$predict_newdata(iris_features, task = iris_task)
set.seed(6); own_task <- no_stand_in$predict(iris_task)
set.seed(6); task_prediction <- some_missing$predict(iris_task)
for (pair in list(list(own = own_newdata, prediction = newdata_prediction),
                  list(own = own_task, prediction = task_prediction))) {
  stopifnot(!identical(pair$prediction$row_ids, seq_len(150)))   # the stand-in's rows came last
  sample_order <- match(seq_len(150), pair$prediction$row_ids)
  matched <- pair$prediction$prob[sample_order, , drop = FALSE]
  learner_rows <- !is.na(pair$own$prob[, "setosa"])              # the samples the learner answered itself
  stopifnot(!anyNA(sample_order),
            isTRUE(all.equal(unname(matched[learner_rows, ]), unname(pair$own$prob[learner_rows, ]))),
            all(abs(matched[!learner_rows, ] - 1/3) < 1e-12))
}
cat("PASS: matched by row id, as in steps 18 and 19, each sample gets the learner's own prediction, or the stand-in's where the learner returned none\n")
# A prediction without trouble: nothing, also when the learner prints a
# message of its own (the log then has rows that are no stand-in answer).
working_fit <- set_stand_in(debug_pipeline(message_predict = 1), TRUE)
working_fit$train(iris_task)
rows_before <- log_rows(working_fit)
invisible(working_fit$predict(iris_task))
stopifnot(!fit_failed(working_fit), log_rows(working_fit) > rows_before,
          is.null(stand_in_answer(working_fit, rows_before)), stand_in_calls(working_fit, rows_before) == 0)
cat("PASS: a learner's own messages in the log are not taken for stand-in answers\n")
# A warning whose message has several strings (mlr3misc's warningf() with
# several values) stays in the log as it is: the checks must read it, and
# find no stand-in answer in it. two_line_warning() is the function
# po("colapply") runs on each column: it raises such a warning and returns
# the column unchanged.
two_line_warning <- function(x) {
  warning(structure(class = c("warning", "condition"),
                    list(message = c("line one", "line two"), call = NULL)))
  x
}
two_line_fit <- as_learner(po("colapply", applicator = two_line_warning) %>>%
                             lrn("classif.debug", predict_type = "prob"))
two_line_fit$encapsulate("evaluate", fallback = stand_in_learner())
two_line_fit$train(iris_task)
invisible(two_line_fit$predict(iris_task))
stopifnot(log_rows(two_line_fit) > 0, is.null(stand_in_answer(two_line_fit)),
          stand_in_calls(two_line_fit) == 0)
cat("PASS: a warning with a message of several strings is read from the log, and not taken for a stand-in answer\n")
# learner_fallback off for a model read back from a file that was saved with
# the stand-in: set_stand_in() takes it away, so a failed fit stops the run.
saved_with_stand_in <- file.path(tempdir(), "saved_with_stand_in.rds")
saveRDS(set_stand_in(debug_pipeline(error_train = 1), TRUE), saved_with_stand_in)
read_back <- set_stand_in(readRDS(saved_with_stand_in), FALSE)
stopifnot(identical(read_back$encapsulation[["train"]], "none"), is.null(read_back$fallback))
refit_error <- tryCatch({ read_back$train(iris_task); NULL }, error = function(e) conditionMessage(e))
stopifnot(!is.null(refit_error), grepl("Error from classif.debug", refit_error, fixed = TRUE))
cat("PASS: with learner_fallback off, a model saved with the stand-in loses it, and a failed fit stops\n")

# ── the records: stand_in.csv and metrics/stand_in_log.csv ───────────────────
# record_stand_in() keeps one row per learner and result in a folder's
# stand_in.csv: a new record replaces the row, a result the stand-in did not
# answer for removes it, and the file stays, with its header only when
# empty. gather_stand_in_log() collects the rows of the run folder, then
# those of the outer folds (named "outer fold <i>, ..."), keeps only the
# run's methods, leaves out the rows "none", and always writes
# metrics/stand_in_log.csv. Below: a run folder with two outer folds.
record_run <- file.path(tempdir(), "stand_in_record_run")
unlink(record_run, recursive = TRUE)
dir.create(file.path(record_run, "metrics"), recursive = TRUE)
dir.create(file.path(record_run, "outer_fold_01"))
dir.create(file.path(record_run, "outer_fold_02"))
start_stand_in_record(record_run)
stopifnot(file.exists(file.path(record_run, "stand_in.csv")),
          nrow(read.csv(file.path(record_run, "stand_in.csv"))) == 0)
record_stand_in(record_run, "glmnet", "tuning", "2 of 12 fits", "the fit failed: x")
record_stand_in(record_run, "glmnet", "tuning", "3 of 12 fits", "the fit failed: y")   # replaces the row above
record_stand_in(record_run, "ranger", "final model", "every prediction of the model", "the fit failed: z")
record_stand_in(record_run, "ranger", "final model", answered = NULL)                  # removes it
record_stand_in(file.path(record_run, "outer_fold_02"), "glmnet", "test part", "all 12 samples", "the fit failed: x")
record_stand_in(file.path(record_run, "outer_fold_02"), "kknn", "test part",
                "the samples returned without probabilities (some or all of the 12)", "w")
record_stand_in(file.path(record_run, "outer_fold_01"), "glmnet", "test part", "none")   # checked, no answer
run_rows <- read.csv(file.path(record_run, "stand_in.csv"), colClasses = "character")
stopifnot(nrow(run_rows) == 1, run_rows$answered == "3 of 12 fits")
cat("PASS: record_stand_in() replaces a learner's row for a result, and removes it when nothing was answered\n")
log_table <- gather_stand_in_log(record_run, file.path(record_run, "metrics"), c("glmnet", "ranger"))
log_file <- read.csv(file.path(record_run, "metrics", "stand_in_log.csv"), colClasses = "character")
stopifnot(identical(names(log_file), c("method", "where", "answered", "cause")),
          # kknn is not in the run; glmnet's "none" in fold 1 is no answer
          identical(log_file$where, c("tuning", "outer fold 2, test part")),
          identical(log_table$where, log_file$where))
cat("PASS: gather_stand_in_log() lists the run folder's rows, then the folds', named, for the run's methods only, without the rows 'none'\n")
# A run folder in which the stand-in never answered.
empty_run <- file.path(tempdir(), "stand_in_record_empty")
unlink(empty_run, recursive = TRUE)
dir.create(file.path(empty_run, "metrics"), recursive = TRUE)
invisible(gather_stand_in_log(empty_run, file.path(empty_run, "metrics"), "glmnet"))
empty_log <- read.csv(file.path(empty_run, "metrics", "stand_in_log.csv"))
stopifnot(nrow(empty_log) == 0, identical(names(empty_log), c("method", "where", "answered", "cause")))
cat("PASS: without any answer, metrics/stand_in_log.csv is written with its header only\n")
# report_stand_in_answer(): a warning naming the learner, the result and the
# samples, and a record; nothing and no record when the stand-in did not answer.
answer_dir <- file.path(tempdir(), "stand_in_answer_dir")
unlink(answer_dir, recursive = TRUE); dir.create(answer_dir)
rows_before <- log_rows(failed_fit)
invisible(failed_fit$predict(iris_task))
warning_text <- NULL
withCallingHandlers(
  report_stand_in_answer(failed_fit, rows_before, "glmnet", "test set", iris_task$nrow, answer_dir),
  warning = function(w) { warning_text <<- conditionMessage(w); invokeRestart("muffleWarning") })
answer_rows <- read.csv(file.path(answer_dir, "stand_in.csv"), colClasses = "character")
stopifnot(startsWith(warning_text, "glmnet, test set: the majority-class stand-in answered for all 150 samples, because the fit failed: "),
          nrow(answer_rows) == 1, answer_rows$answered == "all 150 samples")
rows_before <- log_rows(working_fit)
invisible(working_fit$predict(iris_task))
stopifnot(is.null(report_stand_in_answer(working_fit, rows_before, "glmnet", "test set", iris_task$nrow, answer_dir)),
          nrow(read.csv(file.path(answer_dir, "stand_in.csv"))) == 0)
cat("PASS: report_stand_in_answer() warns and records an answer, and clears the record when there is none\n")

# The other reports, one per kind of result. Each must warn, naming the
# learner and the result, and write its row in stand_in.csv; when the
# stand-in did not answer, it gives no warning and clears the row:
#   report_tuning_stand_in()      - after tuning ("tuning"); in a fold's
#                                   folder the warning names the fold;
#   report_final_model_stand_in() - after the final fit ("final model");
#   report_importance_skip()      - no importance for a failed fit (step 19
#                                   calls it only then: it always warns);
#   report_importance_stand_in()  - stand-in answers during the importance.
# The learners and tunings are those of the sections above.
# catch_warnings(): run expr; return its value and the texts of the warnings
# it gave (muffled, so not printed).
catch_warnings <- function(expr) {
  texts <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    texts <<- c(texts, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = texts)
}
# read_record(): the rows of <dir>/stand_in.csv, every column read as text.
# reports_dir: a run folder with one outer fold's folder, outer_fold_03.
read_record <- function(dir) read.csv(file.path(dir, "stand_in.csv"), colClasses = "character")
reports_dir <- file.path(tempdir(), "stand_in_reports")
unlink(reports_dir, recursive = TRUE)
dir.create(file.path(reports_dir, "outer_fold_03"), recursive = TRUE)

# report_tuning_stand_in(): in the run folder, in a fold's folder, and for a
# tuning without answers.
tuning_report <- catch_warnings(report_tuning_stand_in("debug", fallback_tuning, reports_dir))
tuning_row <- read_record(reports_dir)
stopifnot(length(tuning_report$warnings) == 1,
          startsWith(tuning_report$warnings, sprintf("debug, tuning: the majority-class stand-in answered for %d of 12 fits", n_failed)),
          nrow(tuning_row) == 1, tuning_row$where == "tuning",
          tuning_row$answered == sprintf("%d of 12 fits", n_failed), startsWith(tuning_row$cause, "the fit failed: "))
fold_report <- catch_warnings(report_tuning_stand_in("debug", fallback_tuning, file.path(reports_dir, "outer_fold_03")))
stopifnot(length(fold_report$warnings) == 1, startsWith(fold_report$warnings, "debug, outer fold 3, tuning: "),
          read_record(file.path(reports_dir, "outer_fold_03"))$where == "tuning")
quiet_tuning <- catch_warnings(report_tuning_stand_in("debug", working_stand_in_tuning, reports_dir))
stopifnot(length(quiet_tuning$warnings) == 0, nrow(read_record(reports_dir)) == 0)
cat("PASS: report_tuning_stand_in() warns and records the tuning's answers, names a fold's tuning, and clears the record when there are none\n")

# report_final_model_stand_in(): a failed final fit, then a good one.
final_report <- catch_warnings(report_final_model_stand_in(failed_fit, "glmnet", reports_dir))
final_row <- read_record(reports_dir)
stopifnot(isTRUE(final_report$value), length(final_report$warnings) == 1,
          startsWith(final_report$warnings, "glmnet, final model: the fit failed: "),
          nrow(final_row) == 1, final_row$where == "final model",
          final_row$answered == "every prediction of the model")
good_final <- catch_warnings(report_final_model_stand_in(working_fit, "glmnet", reports_dir))
stopifnot(isFALSE(good_final$value), length(good_final$warnings) == 0, nrow(read_record(reports_dir)) == 0)
cat("PASS: report_final_model_stand_in() warns and records a failed final fit, and clears the record after a good one\n")

# report_importance_skip(); then report_importance_stand_in() on two failed
# predictions, and on a good one.
skip_report <- catch_warnings(report_importance_skip(failed_fit, "glmnet", reports_dir))
skip_row <- read_record(reports_dir)
stopifnot(length(skip_report$warnings) == 1,
          startsWith(skip_report$warnings, "glmnet, importance: not computed, because the model to explain is the majority-class stand-in (the fit failed: "),
          nrow(skip_row) == 1, skip_row$where == "importance",
          skip_row$answered == "every prediction; importance not computed")
rows_before <- log_rows(failed_predict)
invisible(failed_predict$predict(iris_task))
invisible(failed_predict$predict(iris_task))
importance_report <- catch_warnings(report_importance_stand_in(failed_predict$state$log, rows_before, "glmnet", reports_dir, "SHAP"))
importance_row <- read_record(reports_dir)
stopifnot(importance_report$value == 2, length(importance_report$warnings) == 1,
          startsWith(importance_report$warnings, "glmnet, importance: the majority-class stand-in answered 2 of the model's predictions for the SHAP, because the prediction failed: "),
          nrow(importance_row) == 1, importance_row$answered == "2 predictions (SHAP)")
rows_before <- log_rows(working_fit)
invisible(working_fit$predict(iris_task))
quiet_importance <- catch_warnings(report_importance_stand_in(working_fit$state$log, rows_before, "glmnet", reports_dir, "SHAP"))
stopifnot(quiet_importance$value == 0, length(quiet_importance$warnings) == 0, nrow(read_record(reports_dir)) == 0)
cat("PASS: report_importance_skip() and report_importance_stand_in() warn and record, and the record is cleared when the stand-in did not answer\n")

# ── permutation importance: the stand-in's answers in worker processes ───────
# iml's permutation importance (FeatureImp, step 19) makes most of its
# predictions in worker processes, with copies of the model; the logs of
# those copies, where mlr3 notes each answer of the stand-in, stay in the
# workers. So the prediction function of build_predict_probabilities() sends
# the log rows of each answer back as a signal, and collect_stand_in_rows()
# gathers them in this R process (both R/tabflux_prediction_helpers.R).
# Set-up: a pipeline whose learner fails 30% of its predictions at random
# (classif.debug, error_predict = 0.3) behind the stand-in, on iris with the
# target renamed "target" as in TabFlux's tasks. Claims:
#   1. in two worker processes, the rows sent back count the stand-in's
#      answers, while the model's own log in this R process misses those
#      made in the workers;
#   2. the count equals that of a run in this R process alone, where the
#      model's own log sees every prediction: nothing is lost on the way
#      back (iml gives each feature, a taxon in a run, its own random
#      stream, so the same predictions fail wherever it is shuffled);
#   3. report_importance_stand_in() warns and records them from those rows;
#   4. the workers print no mlr3 log lines when this R process prints none
#      (mlr3's log is switched off above): the prediction function takes
#      this R session's log threshold into them.
suppressMessages(library(iml))
# The task, the model behind the stand-in, and iml's Predictor with the
# prediction function of build_predict_probabilities(), as in step 19, but
# without step 19's cache (cache_reference_predictions(); the SHAP section
# below uses it).
perm_data <- as.data.table(iris)
setnames(perm_data, "Species", "target")
perm_task <- as_task_classif(perm_data, target = "target", id = "iris_perm")
perm_model <- set_stand_in(debug_pipeline(error_predict = 0.3), TRUE)
perm_model$train(perm_task)
perm_template <- as.data.frame(perm_task$data()[1, , drop = FALSE])
perm_template$target <- factor(perm_template$target, levels = perm_task$class_names)
perm_predict <- build_predict_probabilities(perm_task$feature_names, perm_template, perm_task$class_names,
                                            perm_task$col_roles, stand_in_log_messages)
perm_x <- as.data.frame(perm_task$data(cols = perm_task$feature_names))
perm_predictor <- Predictor$new(model = perm_model, data = perm_x, y = perm_task$truth(),
                                predict.function = perm_predict, type = "prob")
# One permutation importance, as step 19 runs it (seed set right before
# FeatureImp). Returns the stand-in's answers counted in the rows sent back
# (sent_back) and in the model's own log in this R process (own_log), and
# the rows themselves (log). With seed 4, the first prediction, which
# FeatureImp makes in this R process before the workers start, gets no
# answer, so the workers are the first to read the stand-in messages: they
# have them only because build_predict_probabilities() takes them with
# force() (without it, they would look for stand_in_log_messages, which a
# worker does not have).
permutation_with_stand_in <- function() {
  set.seed(4L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  rows_before <- log_rows(perm_model)
  run <- collect_stand_in_rows(FeatureImp$new(perm_predictor, loss = "ce", n.repetitions = 5,
                                              compare = "difference"))
  list(sent_back = stand_in_calls_in_log(run$log), own_log = stand_in_calls(perm_model, rows_before),
       log = run$log)
}
future::plan(future::multisession, workers = 2)
# What the workers print comes back to this R process (future passes it on);
# keep it to check claim 4.
worker_output <- capture.output(perm_in_workers <- permutation_with_stand_in())
future::plan(future::sequential)
# Run in this R process, FeatureImp has future attach every package loaded
# so far (see the comment above future::plan(sequential) in step 19). One of
# them, ps (tools to list processes), has a function ps() that would then
# hide paradox's ps(), with which train_methods() builds the search spaces
# in the sections below. So take the packages this run attaches off the
# search path again.
attached_before <- search()
perm_in_session <- permutation_with_stand_in()
for (attached in setdiff(search(), attached_before)) detach(attached, character.only = TRUE)
# Claim 1.
stopifnot(perm_in_workers$sent_back > 0, perm_in_workers$own_log == 0)
cat(sprintf("PASS: in two worker processes, %d answers of the stand-in come back; the model's own log saw %d of them\n",
            perm_in_workers$sent_back, perm_in_workers$own_log))
# Claim 4.
stopifnot(!any(grepl("[mlr3]", worker_output, fixed = TRUE)))
cat("PASS: the workers print no mlr3 log lines, like this R process\n")
# Claim 2.
stopifnot(perm_in_session$sent_back == perm_in_session$own_log,
          perm_in_workers$sent_back == perm_in_session$sent_back)
cat("PASS: the same count as in this R process alone, where the model's own log sees every prediction\n")
# Claim 3.
perm_report <- catch_warnings(report_importance_stand_in(perm_in_workers$log, 0L, "debug", reports_dir,
                                                         "permutation importance"))
perm_row <- read_record(reports_dir)
stopifnot(perm_report$value == perm_in_workers$sent_back, length(perm_report$warnings) == 1,
          startsWith(perm_report$warnings, sprintf("debug, importance: the majority-class stand-in answered %d of the model's predictions for the permutation importance, because the prediction failed: ",
                                                   perm_in_workers$sent_back)),
          nrow(perm_row) == 1, perm_row$where == "importance",
          perm_row$answered == sprintf("%d predictions (permutation importance)", perm_in_workers$sent_back))
cat("PASS: report_importance_stand_in() warns and records the answers sent back\n")

# ── SHAP: the stand-in's answers in worker processes ─────────────────────────
# For the R learners with execution.num_threads above 1, step 19 shares the
# samples SHAP explains out to worker processes (build_explain_sample(),
# R/tabflux_prediction_helpers.R); as for permutation importance, the logs
# of the model copies stay there. Step 19 therefore runs the stored
# prediction of the whole table, then the samples, inside
# collect_stand_in_rows(), on both paths. With the pipeline above (30% of
# its predictions fail at random), claims:
#   1. in two worker processes, the rows sent back count the stand-in's
#      answers, while the model's own log in this R process sees only the
#      answer to the stored prediction, which is made here;
#   2. the count equals that of a run in this R process alone, where the
#      model's own log sees every prediction (each sample starts from its
#      own seed, so the same predictions fail wherever it runs);
#   3. report_importance_stand_in() warns and records them from those rows.
# With seed 1 the stored prediction fails, and of the six samples below,
# those at rows 2, 59 and 120 do (found by trying): 4 answers in all.
shap_positions <- c(2L, 30L, 59L, 81L, 120L, 133L)   # rows of perm_x to explain, like step 19's shap_row_ids
# SHAP of the samples at shap_positions, as step 19 computes it: the stored
# prediction first, then the samples, in worker processes (in_workers TRUE,
# under the plan the caller set) or one after another in this R process.
# Returns the stand-in's answers counted in the rows sent back (sent_back),
# in the model's own log (own_log) and for the stored prediction alone
# (reference_answers), and the rows (log).
shap_with_stand_in <- function(in_workers) {
  cached <- cache_reference_predictions(perm_predict, perm_x)
  predictor <- Predictor$new(model = perm_model, data = perm_x, y = perm_task$truth(),
                             predict.function = cached, type = "prob")
  explain_sample <- build_explain_sample(predictor, perm_x, perm_task$row_ids, 5L, 42L, cached)
  rows_before <- log_rows(perm_model)
  # The stored prediction draws its failure from here, on both paths.
  set.seed(1L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  reference_run <- collect_stand_in_rows(stored_reference_prediction(cached, perm_model))
  if (in_workers) {
    samples_run <- collect_stand_in_rows(future.apply::future_lapply(
      shap_positions, explain_sample, future.seed = TRUE, future.globals = FALSE,
      future.packages = loadedNamespaces()))
  } else {
    samples_run <- collect_stand_in_rows(lapply(shap_positions, explain_sample))
  }
  sent_back <- data.table::rbindlist(list(reference_run$log, samples_run$log))
  list(sent_back = stand_in_calls_in_log(sent_back), own_log = stand_in_calls(perm_model, rows_before),
       reference_answers = stand_in_calls_in_log(reference_run$log), log = sent_back)
}
# Once in two worker processes, once in this R process alone.
future::plan(future::multisession, workers = 2)
shap_in_workers <- shap_with_stand_in(in_workers = TRUE)
future::plan(future::sequential)
shap_in_session <- shap_with_stand_in(in_workers = FALSE)
# Claim 1.
stopifnot(shap_in_workers$reference_answers == 1, shap_in_workers$sent_back == 4,
          shap_in_workers$own_log == shap_in_workers$reference_answers)
cat(sprintf("PASS: SHAP in two worker processes: %d answers of the stand-in come back; the model's own log saw %d of them (the stored prediction's)\n",
            shap_in_workers$sent_back, shap_in_workers$own_log))
# Claim 2.
stopifnot(shap_in_session$sent_back == shap_in_session$own_log,
          shap_in_workers$sent_back == shap_in_session$sent_back)
cat("PASS: the same count as for SHAP in this R process alone, where the model's own log sees every prediction\n")
# Claim 3.
shap_report <- catch_warnings(report_importance_stand_in(shap_in_workers$log, 0L, "debug", reports_dir, "SHAP"))
shap_row <- read_record(reports_dir)
stopifnot(shap_report$value == shap_in_workers$sent_back, length(shap_report$warnings) == 1,
          startsWith(shap_report$warnings, sprintf("debug, importance: the majority-class stand-in answered %d of the model's predictions for the SHAP, because the prediction failed: ",
                                                   shap_in_workers$sent_back)),
          nrow(shap_row) == 1, shap_row$answered == sprintf("%d predictions (SHAP)", shap_in_workers$sent_back))
cat("PASS: report_importance_stand_in() warns and records the SHAP answers sent back\n")

# The small helpers of the warnings: how a result is named (a fold's folder
# puts the fold in front), counts with their noun, and the failure message,
# which loses the graph step's name and its full stop and is cut at 300
# characters.
stopifnot(stand_in_label(file.path("run", "outer_fold_02"), "tuning") == "outer fold 2, tuning",
          stand_in_label(file.path("run", "outer_fold_12"), "test part") == "outer fold 12, test part",
          stand_in_label("run", "tuning") == "tuning",
          count_text(1, "inner fold", "inner folds") == "1 inner fold",
          count_text(4, "inner fold", "inner folds") == "4 inner folds")
framed_error <- simpleError("Error from the learner.\nThis happened in PipeOp classif.debug's $train()")
long_error <- simpleError(paste(rep("word", 100), collapse = " "))   # 499 characters
cut_message <- short_failure_message(long_error)
stopifnot(short_failure_message(framed_error) == "Error from the learner",
          nchar(cut_message) == 300, endsWith(cut_message, " [...]"))
cat("PASS: the warnings name a fold's results, count with the right noun, and shorten failure messages\n")

# ── one random stream per learner ────────────────────────────────────────────
# Every learner tunes and refits from its own seed (learner_seed()), derived
# from the stage seed and the learner's name, so its results do not depend
# on the other learners picked or on their order. Checked: the seeds are
# distinct and fixed, every learner TabFlux offers has one, the generator
# kind is pinned, and a learner's tuning and refit are identical whether or
# not another learner was tuned before it in the same stage, and whether its
# tuning ran in this call or was read back from disk.
# First the seeds of every learner in the table, from stage seed 242.
all_seeds <- unlist(lapply(names(learner_seed_numbers), function(m)
  c(learner_seed(242L, m, "tune"), learner_seed(242L, m, "refit"))))
stopifnot(!anyDuplicated(all_seeds), all(all_seeds > 242L), all(all_seeds - 242L < 100L))
cat("PASS: every learner gets two distinct seeds, all within 100 of the stage seed\n")
# A learner's seed = stage seed + 10 x its number in learner_seed_numbers
# (+ 1 for the refit); ranger is number 4: 242 + 40 = 282, refit 283.
stopifnot(identical(learner_seed(242L, "ranger", "tune"), 282L),
          identical(learner_seed(242L, "ranger", "refit"), 283L))
cat("PASS: a learner's seed is fixed by its name (ranger: stage + 40, refit stage + 41)\n")
# The learners TabFlux offers (all_methods) are listed in step 02
# (scripts/steps/02_methods_and_libraries.R): read the list from there.
step_lines <- readLines(file.path("scripts", "steps", "02_methods_and_libraries.R"))
list_start <- grep("^all_methods <- list\\(", step_lines)
list_end <- list_start + which(grepl("^\\)", step_lines[(list_start + 1):length(step_lines)]))[1]
offered_methods <- sub("^\\s*([a-z0-9_]+)\\s*=.*$", "\\1", step_lines[(list_start + 1):(list_end - 1)])
# Every offered learner needs a number. The table may hold more: featureless
# (the dummy model the tests use) and any retired learner, whose number is
# never handed out again.
stopifnot(length(offered_methods) > 0, all(offered_methods %in% names(learner_seed_numbers)))
cat("PASS: every learner step 02 offers (all_methods) has a seed number\n")
# A learner missing from the table stops, with a pointer to the table.
unknown_learner <- tryCatch(learner_seed(1L, "catboost"), error = function(e) conditionMessage(e))
stopifnot(is.character(unknown_learner), grepl("learner_seed_numbers", unknown_learner))
cat("PASS: a learner without a number stops with a pointer to the table\n")
# set_learner_seed() sets the generator kind as well as the seed: started
# from another kind (L'Ecuyer-CMRG), it gives the same draws twice and
# leaves Mersenne-Twister set.
RNGkind("L'Ecuyer-CMRG")
set_learner_seed(242L, "kknn", "tune"); draws_1 <- runif(5); kind_after <- RNGkind()[1]
set_learner_seed(242L, "kknn", "tune"); draws_2 <- runif(5)
stopifnot(identical(draws_1, draws_2), identical(kind_after, "Mersenne-Twister"))
cat("PASS: set_learner_seed() repeats the same draws and pins the generator kind\n")

# A small grouped table: 6 groups (fields) x 10 samples, two classes, 12
# taxa of which 2 carry the class signal. With 6 groups the inner folds are
# leave-one-group-out, as in the amplicon demo. kknn and ranger keep it
# quick.
set.seed(7)
n_toy <- 60
toy <- as.data.frame(matrix(rnorm(n_toy * 12), n_toy, 12))
names(toy) <- sprintf("taxon%02d", 1:12)
toy$target <- factor(rep(c("healthy", "diseased"), length.out = n_toy))
toy$taxon01 <- toy$taxon01 + 1.5 * (toy$target == "diseased")
toy$taxon02 <- toy$taxon02 - 1.0 * (toy$target == "diseased")
toy$group <- rep(sprintf("field%d", 1:6), each = 10)
toy_task <- mlr3::as_task_classif(toy, target = "target", id = "toy")
toy_task$set_col_roles("group", "group")
toy_stats <- get_training_task_stats(toy_task)
# tune_toy(): tune `methods` on the toy task with train_methods() into
# folder `dir`, as step 13 does (here with fast tuning, the prior correction
# on and stage seed 242). The printed output is not shown; it is returned
# invisibly, for the budget check further down.
tune_toy <- function(methods, dir) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  printed <- capture.output(train_methods(
    methods = methods,
    learners = build_classification_learners(methods = methods, seed = 1L, num_jobs = 1L)$learners,
    preprocessing_pipe = mlr3pipelines::po("nop"),
    task_train = toy_task, tab = toy, preproc_params = list(),
    save_dir = dir, train_measures = c("classif.bacc", "classif.logloss"),
    fast_tuning = TRUE, learner_fallback = FALSE, num_threads = 1L, tuning_workers = 1L,
    inner_folds = 3L, inner_repeats = 1L, term_min = 1L,
    eval_metrics = get_eval_metrics("binary"),
    min_count = toy_stats$min_count, num_feat = toy_stats$num_feat, num_obs = toy_stats$num_obs,
    assign_env = new.env(), prior_correction = TRUE, seed = 242L
  ))
  invisible(printed)
}
# ranger_scores(), ranger_probs(): read back from `dir` the balanced
# accuracy of every setting in ranger's tuning archive, and the
# probabilities of its saved model on the toy task.
ranger_scores <- function(dir) readRDS(file.path(dir, "ranger_tuned_instance.rds"))$archive$data$classif.bacc
ranger_probs <- function(dir) readRDS(file.path(dir, "ranger_tuned_learner.rds"))$predict(toy_task)$prob
# ranger tuned after kknn in one folder, and alone in another, from
# different random states before the call.
dir_both  <- file.path(tempdir(), "seeds_kknn_then_ranger")
dir_alone <- file.path(tempdir(), "seeds_ranger_alone")
unlink(c(dir_both, dir_alone), recursive = TRUE)
set.seed(1)
tune_toy(c(kknn = "K-Nearest Neighbor", ranger = "Random Forest"), dir_both)
set.seed(99)   # a different state before the call, on purpose: it must not matter
tune_toy(c(ranger = "Random Forest"), dir_alone)
stopifnot(identical(ranger_scores(dir_both), ranger_scores(dir_alone)))
cat("PASS: ranger's tuning is the same with or without kknn tuned before it\n")
probs_alone <- ranger_probs(dir_alone)
stopifnot(identical(ranger_probs(dir_both), probs_alone))
cat("PASS: ranger's refit model is the same with or without kknn tuned before it\n")
# A rerun with the archive kept and the model deleted: train_methods()
# refits from the saved archive without tuning, and must give the same
# model.
invisible(file.remove(file.path(dir_alone, "ranger_tuned_learner.rds")))
set.seed(5)
tune_toy(c(ranger = "Random Forest"), dir_alone)
stopifnot(identical(ranger_probs(dir_alone), probs_alone))
cat("PASS: a refit from the saved tuning archive gives the same model as the first run\n")

# ── the final setting is picked among scores at the highest budget ───────────
# Hyperband and successive halving keep one archive row per setting per
# budget (trees for ranger, the share of rows under fast tuning). A lucky
# score at a low budget must not compete with full-budget scores, so
# tuning_front() builds the Pareto front from the rows at the highest budget
# reached only. A hand-made archive with a known answer: at 20 % of the rows
# setting x = 0.1 scores best on both measures, so the front over all rows
# holds that row alone; at the full budget two settings trade balanced
# accuracy against log-loss, and only those two may be on the front.
budget_space <- ps(x = p_dbl(0, 1), subsample.frac = p_dbl(0.1, 1, tags = "budget"))
budget_archive <- ArchiveBatchTuning$new(
  search_space = budget_space,
  codomain = ps(classif.bacc = p_dbl(tags = "maximize"), classif.logloss = p_dbl(tags = "minimize"))
)
add_scores <- function(x, frac, bacc, logloss) {
  settings <- data.table::data.table(x = x, subsample.frac = frac)
  budget_archive$add_evals(settings, bbotk::transform_xdt_to_xss(settings, budget_space),
                           data.table::data.table(classif.bacc = bacc, classif.logloss = logloss))
}
add_scores(c(0.1, 0.5), 0.2, bacc = c(0.95, 0.70), logloss = c(0.2, 0.6))   # batch 1: a lucky low-budget score
add_scores(c(0.1, 0.5), 1.0, bacc = c(0.80, 0.85), logloss = c(0.4, 0.5))   # batch 2: the full budget
budget_front <- tuning_front(list(search_space = budget_space, archive = budget_archive))
stopifnot(nrow(as.data.frame(budget_archive$best())) == 1,              # the mixed front: the lucky row alone
          nrow(budget_front) == 2, all(budget_front$subsample.frac == 1),
          setequal(budget_front$classif.bacc, c(0.80, 0.85)))
cat("PASS: the front is built from the highest budget's rows only; a lucky low-budget score is left out\n")
# Without a budget parameter the front is over every row.
plain_space <- ps(x = p_dbl(0, 1))
plain_archive <- ArchiveBatchTuning$new(
  search_space = plain_space,
  codomain = ps(classif.bacc = p_dbl(tags = "maximize"), classif.logloss = p_dbl(tags = "minimize"))
)
plain_settings <- data.table::data.table(x = c(0.1, 0.5))
plain_archive$add_evals(plain_settings, bbotk::transform_xdt_to_xss(plain_settings, plain_space),
                        data.table::data.table(classif.bacc = c(0.9, 0.8), classif.logloss = c(0.5, 0.3)))
stopifnot(nrow(tuning_front(list(search_space = plain_space, archive = plain_archive))) == 2)
cat("PASS: without a budget parameter the front is taken over all rows\n")
# In a real tuning (ranger, Hyperband over 100 to 1000 trees, from the toy
# run above): the saved model's setting comes from the 1000-tree rows, and
# the printed scores name that budget. The saved model is deleted, so
# train_methods() refits it from the saved tuning and prints its choice.
ranger_instance <- readRDS(file.path(dir_alone, "ranger_tuned_instance.rds"))
ranger_front <- tuning_front(ranger_instance)
stopifnot(min(ranger_instance$archive$data$classif.ranger.num.trees) < 1000,
          all(ranger_front$classif.ranger.num.trees == 1000))
invisible(file.remove(file.path(dir_alone, "ranger_tuned_learner.rds")))
refit_lines <- tune_toy(c(ranger = "Random Forest"), dir_alone)
front_line <- grep("Pareto front", refit_lines, value = TRUE)
saved_values <- readRDS(file.path(dir_alone, "ranger_tuned_learner.rds"))$param_set$values
on_front <- abs(ranger_front$classif.ranger.mtry.ratio - saved_values$classif.ranger.mtry.ratio) < 1e-12 &
  abs(ranger_front$classif.ranger.sample.fraction - saved_values$classif.ranger.sample.fraction) < 1e-12
stopifnot(length(front_line) == 1, grepl("(at classif.ranger.num.trees = 1000)", front_line, fixed = TRUE),
          any(on_front), !any(grepl("Refit at the top budget", refit_lines)))
cat("PASS: ranger's chosen setting comes from the 1000-tree rows, and the printed scores name that budget\n")

# ── an inner fold whose training part lacks a class is reported ──────────────
# With dataset.group set, the inner (tuning) folds hold out whole groups and
# are not stratified by class, so a class found in one group only is missing
# from the training part of the fold that holds that group out.
# train_methods() draws the inner folds, checks them
# (report_inner_folds_without_class()) and only then tunes; checked before
# the folds are drawn, the check could not run and the first test below
# would fail.
# The toy table: 6 groups (fields) x 6 samples, classes a and b in every
# field, class c (4 samples) in field 6 only. With 6 groups the inner folds
# are leave-one-group-out, so 1 of the 6 trains without c. The same table
# without the grouping column, stratified by class as step 09 sets it up,
# must give no warning. kknn with the full grid (at most 5 values of k)
# keeps each tuning to a few seconds.
set.seed(11)
n_rare <- 36
rare <- as.data.frame(matrix(rnorm(n_rare * 4), n_rare, 4))
names(rare) <- sprintf("taxon%02d", 1:4)
rare$group <- rep(sprintf("field%d", 1:6), each = 6)
rare$target <- factor(rep(c("a", "b"), length.out = n_rare), levels = c("a", "b", "c"))
rare$target[rare$group == "field6"][1:4] <- "c"   # class c is found in field 6 only
rare$taxon01 <- rare$taxon01 + 1.5 * (rare$target == "b")
rare_grouped_task <- mlr3::as_task_classif(rare, target = "target", id = "rare_grouped")
rare_grouped_task$set_col_roles("group", "group")
rare_plain_table <- rare[, setdiff(names(rare), "group")]
rare_plain_task <- mlr3::as_task_classif(rare_plain_table, target = "target", id = "rare_plain")
rare_plain_task$set_col_roles("target", c("target", "stratum"))

# Tune one learner on one of these tasks with train_methods(), into folder
# `dir`, and collect, without printing them, the warnings and the notes
# (messages) it gives. An error ends the tuning (glmnet cannot be fitted on
# a fold without a class); what was collected until then is kept, with the
# error text. The last five arguments are for the class-balancing checks
# further down; their defaults give a plain multi-class tuning: no
# preprocessing, no stand-in, the class-prior correction on.
# Returns list(warnings, notes, error).
tune_rare <- function(method, task, table, dir,
                      preprocessing_pipe = mlr3pipelines::po("nop"), preproc_params = list(),
                      learner_fallback = FALSE, target_type = "multi-class", prior_correction = TRUE) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  methods <- setNames(method, method)
  stats <- get_training_task_stats(task)
  warning_texts <- character()
  note_texts <- character()
  error_text <- NULL
  tryCatch(
    withCallingHandlers(
      invisible(capture.output(train_methods(
        methods = methods,
        learners = build_classification_learners(methods = methods, seed = 1L, num_jobs = 1L)$learners,
        preprocessing_pipe = preprocessing_pipe,
        task_train = task, tab = table, preproc_params = preproc_params,
        save_dir = dir, train_measures = c("classif.bacc", "classif.logloss"),
        fast_tuning = FALSE, learner_fallback = learner_fallback, num_threads = 1L, tuning_workers = 1L,
        inner_folds = 3L, inner_repeats = 1L, term_min = 1L,
        eval_metrics = get_eval_metrics(target_type),
        min_count = stats$min_count, num_feat = stats$num_feat, num_obs = stats$num_obs,
        assign_env = new.env(), prior_correction = prior_correction, seed = 242L
      ))),
      warning = function(w) {
        warning_texts <<- c(warning_texts, conditionMessage(w))
        invokeRestart("muffleWarning")
      },
      message = function(m) {
        note_texts <<- c(note_texts, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    ),
    error = function(e) error_text <<- conditionMessage(e)
  )
  list(warnings = warning_texts, notes = note_texts, error = error_text)
}
# The expected start of the warning: 1 of the 6 leave-one-group-out folds
# trains without c.
rare_found_text <- "kknn, tuning: in 1 of 6 inner folds the training part has no sample of class c."
rare_dir <- file.path(tempdir(), "inner_fold_classes")
unlink(rare_dir, recursive = TRUE)

# Grouped: exactly one such warning, with the advice to merge or drop such
# classes, and no "could not run" note.
grouped_run <- tune_rare("kknn", rare_grouped_task, rare, file.path(rare_dir, "grouped"))
stopifnot(sum(startsWith(grouped_run$warnings, rare_found_text)) == 1,
          any(grepl("Merge or drop classes found in only one or two groups.", grouped_run$warnings, fixed = TRUE)),
          !any(grepl("could not run", grouped_run$notes, fixed = TRUE)),
          is.null(grouped_run$error))
cat("PASS: a class found in one group only: the warning names it and counts the inner folds that train without it\n")

# A rerun into the same folder reads the saved tuning back (nothing is tuned
# again) and must give the same warning, from the task and folds kept in the
# saved tuning, without drawing random numbers or changing the saved file.
rare_instance_file <- file.path(rare_dir, "grouped", "kknn_tuned_instance.rds")
saved_file_before <- unname(tools::md5sum(rare_instance_file))
set.seed(5)
random_state_before <- .Random.seed
resumed_rare_run <- tune_rare("kknn", rare_grouped_task, rare, file.path(rare_dir, "grouped"))
stopifnot(identical(resumed_rare_run$warnings, grouped_run$warnings),
          identical(.Random.seed, random_state_before),
          identical(unname(tools::md5sum(rare_instance_file)), saved_file_before))
cat("PASS: a rerun that reads the saved tuning back gives the same warning, draws no random numbers and leaves the file as it was\n")

# Without groups, stratified by class: no warning.
plain_run <- tune_rare("kknn", rare_plain_task, rare_plain_table, file.path(rare_dir, "plain"))
stopifnot(!any(grepl("the training part has no sample of", plain_run$warnings, fixed = TRUE)),
          !any(grepl("could not run", plain_run$notes, fixed = TRUE)),
          is.null(plain_run$error))
cat("PASS: the same table without groups, stratified by class: every inner fold trains on every class, no warning\n")

# glmnet cannot be fitted on such a fold. The warning comes before the first
# fit and gives glmnet's own advice; the tuning then stops with glmnet's error
# (tune_rare() keeps it; not checked, it is glmnet's behaviour).
glmnet_rare_run <- tune_rare("glmnet", rare_grouped_task, rare, file.path(rare_dir, "glmnet"))
stopifnot(sum(startsWith(glmnet_rare_run$warnings, sub("^kknn", "glmnet", rare_found_text))) == 1,
          any(grepl("or set preprocessing.learner_fallback: true", glmnet_rare_run$warnings, fixed = TRUE)))
cat("PASS: glmnet is warned before its first fit, with the advice to turn on preprocessing.learner_fallback\n")

# The check on its own. In an outer fold's folder the warning names the
# fold, and the check draws no random numbers. A check that cannot run
# (here: the folds are not drawn yet) gives a note with the reason and no
# warning.
drawn_folds <- mlr3::rsmp("loo")$instantiate(rare_grouped_task)
set.seed(6)
random_state_before <- .Random.seed
fold_check <- catch_warnings(report_inner_folds_without_class("ranger", rare_grouped_task, drawn_folds,
                                                             file.path(rare_dir, "outer_fold_02")))
stopifnot(identical(fold_check$value, 1L), length(fold_check$warnings) == 1,
          startsWith(fold_check$warnings, "ranger, outer fold 2, tuning: in 1 of 6 inner folds the training part has no sample of class c."),
          identical(.Random.seed, random_state_before))
cat("PASS: in an outer fold the warning names the fold; the check draws no random numbers\n")
undrawn_notes <- character()
undrawn_check <- withCallingHandlers(
  catch_warnings(report_inner_folds_without_class("kknn", rare_grouped_task, mlr3::rsmp("cv", folds = 3), rare_dir)),
  message = function(m) {
    undrawn_notes <<- c(undrawn_notes, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
stopifnot(is.na(undrawn_check$value), length(undrawn_check$warnings) == 0, length(undrawn_notes) == 1,
          startsWith(undrawn_notes, "kknn, tuning: the check for inner folds without a class could not run ("))
cat("PASS: a check that cannot run says so in a note, with the reason, and gives no warning\n")

# The classes compared are those found in the task's rows, not the task's
# list of class names: after a filter, mlr3 keeps empty classes in that list.
# Here the task loses field 6, the only group with class c (as in an outer
# fold that holds field 6 out; run_outer_evaluation() already warns about
# that fold). Compared with the list of class names, every inner fold would
# be reported as lacking c.
task_without_c <- rare_grouped_task$clone()$filter(which(rare$group != "field6"))
stopifnot("c" %in% task_without_c$class_names)   # still listed, with no sample
folds_without_c <- mlr3::rsmp("loo")$instantiate(task_without_c)
check_without_c <- catch_warnings(report_inner_folds_without_class("kknn", task_without_c, folds_without_c, rare_dir))
stopifnot(identical(check_without_c$value, 0L), length(check_without_c$warnings) == 0)
cat("PASS: a class missing from the whole task is not reported for every inner fold\n")

# svm cannot be fitted on a training part left with a single class (e1071
# stops with "Model is empty!"), which is always the case on a binary target;
# the warning then says the run stops, as for glmnet. With two classes left
# (the three-class toy) svm is fitted, and the warning says so.
# The binary toy, used again further down: pos = the 4 samples of class c
# (field 6 only), neg = all others.
rare_binary <- rare
rare_binary$target <- factor(ifelse(rare$target == "c", "pos", "neg"), levels = c("neg", "pos"))
rare_binary_task <- mlr3::as_task_classif(rare_binary, target = "target", id = "rare_binary")
rare_binary_task$set_col_roles("group", "group")
binary_folds <- mlr3::rsmp("loo")$instantiate(rare_binary_task)
svm_binary_check <- catch_warnings(report_inner_folds_without_class("svm", rare_binary_task, binary_folds, rare_dir))
svm_three_class_check <- catch_warnings(report_inner_folds_without_class("svm", rare_grouped_task, drawn_folds, rare_dir))
stopifnot(identical(svm_binary_check$value, 1L),
          grepl("svm cannot be fitted on a fold whose training part is left with a single class", svm_binary_check$warnings, fixed = TRUE),
          grepl("(\"Model is empty!\")", svm_binary_check$warnings, fixed = TRUE),
          grepl("or set preprocessing.learner_fallback: true", svm_binary_check$warnings, fixed = TRUE),
          grepl("svm is fitted on such a fold without that class", svm_three_class_check$warnings, fixed = TRUE))
cat("PASS: svm on a fold left with a single class: the warning says the run stops; with two classes left it says svm is fitted\n")

# With preprocessing.smote: adasyn, step 10 puts ADASYN into the learner's
# graph (PipeOpADASCapped, id "adas"; here po("adas"), which the check finds
# by the same id). ADASYN cannot balance a training part that lacks one of
# the two classes and stops there, before the learner is fitted, whatever
# the learner (or, with preprocessing.learner_fallback, the stand-in
# answers). The warning must say so, with the learner_fallback advice, also
# for kknn, which on its own is fitted without the class. The rest of the
# advice depends on the learner: kknn is fitted on such a fold under another
# balancing method, so the warning offers preprocessing.smote none, smote or
# balance; glmnet stops there whatever balancing runs before it, so the
# warning says so and leaves preprocessing.smote out of the advice.
adasyn_text <- "The class balancing of preprocessing.smote: adasyn cannot run on such a fold"
adasyn_learner <- as_learner(po("adas") %>>% lrn("classif.kknn"))
adasyn_check <- catch_warnings(report_inner_folds_without_class("kknn", rare_binary_task, binary_folds, rare_dir,
                                                                learner = adasyn_learner))
stopifnot(identical(adasyn_check$value, 1L),
          grepl(adasyn_text, adasyn_check$warnings, fixed = TRUE),
          grepl("set preprocessing.smote to none, smote or balance", adasyn_check$warnings, fixed = TRUE),
          grepl("or set preprocessing.learner_fallback: true", adasyn_check$warnings, fixed = TRUE),
          !grepl("kknn is fitted on such a fold", adasyn_check$warnings, fixed = TRUE))
cat("PASS: with preprocessing.smote: adasyn the warning says the class balancing stops the run, whatever the learner, and offers another preprocessing.smote\n")
adasyn_glmnet_learner <- as_learner(po("adas") %>>% lrn("classif.glmnet"))
adasyn_glmnet_check <- catch_warnings(report_inner_folds_without_class("glmnet", rare_binary_task, binary_folds, rare_dir,
                                                                       learner = adasyn_glmnet_learner))
stopifnot(identical(adasyn_glmnet_check$value, 1L),
          grepl(adasyn_text, adasyn_glmnet_check$warnings, fixed = TRUE),
          grepl("Without it, glmnet would stop there too.", adasyn_glmnet_check$warnings, fixed = TRUE),
          !grepl("preprocessing.smote to", adasyn_glmnet_check$warnings, fixed = TRUE),
          grepl("or set preprocessing.learner_fallback: true", adasyn_glmnet_check$warnings, fixed = TRUE))
cat("PASS: with adasyn and glmnet the warning says glmnet would stop there too, and leaves preprocessing.smote out of the advice\n")

# The checks above hand the learner to report_inner_folds_without_class()
# directly. In a run, train_methods() hands it over from two places: before
# a new tuning, and for a tuning read back from disk. If either passed no
# learner, or the bare graph instead of the GraphLearner (the graph wrapped
# as one learner), the warning would lose the adasyn text and every check
# above would still pass. So tune kknn on the binary toy with the graph
# step 10 builds for adasyn on a grouped binary target: the group role
# dropped, then ADASYN (here po("adas"), as above), its neighbour count
# fixed at 2.
#   - With preprocessing.learner_fallback false, the check warns before the
#     first fit; ADASYN then stops the tuning on the fold without pos (its
#     own behaviour, not checked).
#   - With learner_fallback true, the stand-in answers for that fold and the
#     tuning is saved; a rerun into the same folder reads it back and must
#     warn the same way.
# adasyn_pipe() and adasyn_params: the graph of that run and its only tuned
# setting, K, fixed at 2.
adasyn_pipe <- function() {
  po("colroles", new_role = list(group = character(0))) %>>% po("adas")
}
adasyn_params <- list(adas.K = p_int(2L, 2L))
# tune_rare() for kknn on the binary toy with that graph, into `dir`.
tune_rare_adasyn <- function(dir, learner_fallback) {
  tune_rare("kknn", rare_binary_task, rare_binary, dir,
            preprocessing_pipe = adasyn_pipe(), preproc_params = adasyn_params,
            learner_fallback = learner_fallback, target_type = "binary", prior_correction = FALSE)
}
# Keep only the warning of the check (the stand-in has warnings of its own).
class_check_warnings <- function(run) {
  grep("inner folds the training part", run$warnings, value = TRUE, fixed = TRUE)
}
adasyn_new_run <- tune_rare_adasyn(file.path(rare_dir, "adasyn_new"), learner_fallback = FALSE)
stopifnot(length(class_check_warnings(adasyn_new_run)) == 1,
          grepl(adasyn_text, class_check_warnings(adasyn_new_run), fixed = TRUE))
cat("PASS: train_methods() hands the learner to the check before a new tuning: the warning gives the adasyn text\n")
adasyn_saved_dir <- file.path(rare_dir, "adasyn_saved")
adasyn_first_run <- tune_rare_adasyn(adasyn_saved_dir, learner_fallback = TRUE)
adasyn_rerun <- tune_rare_adasyn(adasyn_saved_dir, learner_fallback = TRUE)
stopifnot(is.null(adasyn_first_run$error),
          file.exists(file.path(adasyn_saved_dir, "kknn_tuned_instance.rds")),
          length(class_check_warnings(adasyn_rerun)) == 1,
          grepl(adasyn_text, class_check_warnings(adasyn_rerun), fixed = TRUE))
cat("PASS: train_methods() hands the learner to the check for a tuning read back from disk: the warning gives the adasyn text\n")

# Two classes, each in one group: class d (3 samples) in field 3 as well as
# class c in field 6. Each of the two counted folds lacks only one of them,
# so the warning says "at least one of", and lists the classes sorted. The
# two folds are set by hand, the one that holds out field 3 (no d) first, so
# the check meets d before c, and only sorting gives "c, d". Drawn folds come
# in a random order, which can give "c, d" without any sorting.
rare_two <- rare
rare_two$target <- factor(as.character(rare$target), levels = c("a", "b", "c", "d"))
rare_two$target[rare_two$group == "field3"][1:3] <- "d"
rare_two_task <- mlr3::as_task_classif(rare_two, target = "target", id = "rare_two")
rare_two_task$set_col_roles("group", "group")
held_out_fields <- c("field3", "field6")
two_class_folds <- mlr3::rsmp("custom")$instantiate(
  rare_two_task,
  train_sets = lapply(held_out_fields, function(field) which(rare_two$group != field)),
  test_sets = lapply(held_out_fields, function(field) which(rare_two$group == field))
)
two_class_check <- catch_warnings(report_inner_folds_without_class("kknn", rare_two_task, two_class_folds, rare_dir))
stopifnot(identical(two_class_check$value, 2L),
          startsWith(two_class_check$warnings, "kknn, tuning: in 2 of 2 inner folds the training part lacks at least one of the classes c, d."))
cat("PASS: two missing classes: the warning counts the folds that lack at least one of them and lists them sorted\n")

# A fold whose training part keeps a single sample of a class: glmnet needs
# at least two samples of each class and stops there ("1 or 0
# observations"), which a count of missing classes alone would not catch;
# svm, kknn, ranger, xgboost and mlp are fitted. Here class c has its 4
# samples in field 6 and one more in field 5: the leave-one-group-out fold
# that holds out field 6 keeps that one sample, and no fold lacks c (the
# returned number stays 0). With po("classbalancing") (preprocessing.smote:
# balance) in front, the sample is copied and glmnet is fitted, so there is
# no warning.
one_left <- rare
one_left$target[one_left$group == "field5"][1] <- "c"
one_left_task <- mlr3::as_task_classif(one_left, target = "target", id = "one_left")
one_left_task$set_col_roles("group", "group")
one_left_folds <- mlr3::rsmp("loo")$instantiate(one_left_task)
one_left_text <- "glmnet, tuning: in 1 of 6 inner folds the training part keeps a single sample of class c. The inner folds hold out whole groups (dataset.group), so a class found in one or a few groups can be left with a single sample. glmnet needs at least two samples of each class, so it cannot be fitted on such a fold and, with preprocessing.learner_fallback false, stops the run with its own error (\"one multinomial or binomial class has 1 or 0 observations\"). Merge or drop classes found in only one or two groups, or set preprocessing.learner_fallback: true to let the majority-class stand-in answer for those fits."
glmnet_one_left <- catch_warnings(report_inner_folds_without_class("glmnet", one_left_task, one_left_folds, rare_dir))
kknn_one_left <- catch_warnings(report_inner_folds_without_class("kknn", one_left_task, one_left_folds, rare_dir))
balanced_glmnet <- mlr3::as_learner(po("classbalancing", adjust = "all", reference = "major", shuffle = FALSE) %>>%
                                      mlr3::lrn("classif.glmnet", predict_type = "prob"))
balanced_one_left <- catch_warnings(report_inner_folds_without_class("glmnet", one_left_task, one_left_folds, rare_dir,
                                                                     learner = balanced_glmnet))
stopifnot(identical(glmnet_one_left$warnings, one_left_text), identical(glmnet_one_left$value, 0L),
          length(kknn_one_left$warnings) == 0, identical(kknn_one_left$value, 0L),
          length(balanced_one_left$warnings) == 0)
cat("PASS: a fold that keeps a single sample of a class: glmnet is warned, with its error and advice; kknn, and glmnet behind classbalancing, are not\n")
# In a tuning, the warning comes before glmnet stops with its own error.
glmnet_one_left_run <- tune_rare("glmnet", one_left_task, one_left, file.path(rare_dir, "glmnet_one_left"))
stopifnot(sum(glmnet_one_left_run$warnings == one_left_text) == 1,
          is.character(glmnet_one_left_run$error),
          grepl("1 or 0 observations", glmnet_one_left_run$error, fixed = TRUE))
cat("PASS: in a tuning, glmnet is warned about the single sample before it stops with its own error\n")

# ── the warning about an outer fold whose training part lacks a class ────────
# run_outer_evaluation() (R/tabflux_evaluation_helpers.R) gives it with the
# text of outer_fold_class_warning_text(). On such a training part glmnet,
# svm left with a single class and every learner with preprocessing.smote:
# adasyn stop the run, and the inner-fold check says nothing there (the
# class is missing from the whole training part). So the warning names
# them and quotes their errors. With no learner that stops, it keeps its
# short form: what was found, why (grouped folds) and what to change. The
# advice for each kind of run is checked in the next section.
text_before_outer_advice <- "Outer fold 2: class(es) c occur in the held-out part but not in the training part; every such sample will be scored wrong. The outer folds hold out whole groups (dataset.group), so a class found in one or a few groups can be held out entirely. Merge or drop classes found in only one or two groups, or add groups that carry it."
outer_kknn_ranger <- outer_fold_class_warning_text(2L, "c", 2L, c("kknn", "ranger"), has_groups = TRUE)
outer_three_classes <- outer_fold_class_warning_text(2L, "c", 2L, c("glmnet", "kknn", "svm"))
outer_binary <- outer_fold_class_warning_text(3L, "pos", 1L, c("glmnet", "svm", "ranger"))
outer_adasyn_graph <- po("colroles", new_role = list(group = character(0))) %>>% po("adas")
outer_adasyn_kknn <- outer_fold_class_warning_text(1L, "pos", 1L, "kknn", outer_adasyn_graph)
outer_adasyn_glmnet <- outer_fold_class_warning_text(1L, "pos", 1L, c("kknn", "glmnet"), outer_adasyn_graph)
stopifnot(identical(outer_kknn_ranger, text_before_outer_advice),
          grepl("glmnet cannot be fitted on this training part and, with preprocessing.learner_fallback false, stops the run with its own error (\"one multinomial or binomial class has 1 or 0 observations\").",
                outer_three_classes, fixed = TRUE),
          !grepl("svm", outer_three_classes, fixed = TRUE),   # two classes left: svm is fitted
          grepl("or set preprocessing.learner_fallback: true to let the majority-class stand-in answer for those fits.",
                outer_three_classes, fixed = TRUE),
          grepl("glmnet and svm cannot be fitted on this training part", outer_binary, fixed = TRUE),
          grepl("svm: \"Model is empty!\"", outer_binary, fixed = TRUE),
          !grepl("ranger", outer_binary, fixed = TRUE))
cat("PASS: the outer-fold warning names glmnet, and svm left with a single class, with their errors and the learner_fallback advice; without them it gives its short form\n")
stopifnot(grepl("The class balancing of preprocessing.smote: adasyn cannot run on this training part", outer_adasyn_kknn, fixed = TRUE),
          grepl("set preprocessing.smote to none, smote or balance, or set preprocessing.learner_fallback: true",
                outer_adasyn_kknn, fixed = TRUE),
          grepl("Without it, glmnet would stop there too.", outer_adasyn_glmnet, fixed = TRUE),
          !grepl("preprocessing.smote to", outer_adasyn_glmnet, fixed = TRUE))
cat("PASS: with adasyn the outer-fold warning says the balancing stops the run, and offers another preprocessing.smote only when no learner stops anyway\n")
# An outer fold whose training part keeps a single sample of a class gets a
# warning of its own when the run has glmnet
# (outer_fold_single_sample_warning_text()); not without glmnet, not behind
# po("classbalancing"), and not with two samples.
one_left_truth <- factor(c(rep("a", 10), rep("b", 10), "c"), levels = c("a", "b", "c"))
balancing_graph <- po("nop") %>>% po("classbalancing", adjust = "all", reference = "major", shuffle = FALSE)
stopifnot(identical(outer_fold_single_sample_warning_text(3L, one_left_truth, c("kknn", "glmnet"), has_groups = TRUE),
                    "Outer fold 3: the training part keeps a single sample of class(es) c. The outer folds hold out whole groups (dataset.group), so a class found in one or a few groups can be left with a single sample. glmnet needs at least two samples of each class, so it cannot be fitted there and, with preprocessing.learner_fallback false, stops the run with its own error (\"one multinomial or binomial class has 1 or 0 observations\"). Merge or drop classes found in only one or two groups, add groups that carry it, or set preprocessing.learner_fallback: true to let the majority-class stand-in answer for those fits."),
          is.null(outer_fold_single_sample_warning_text(3L, one_left_truth, c("kknn", "ranger"))),
          is.null(outer_fold_single_sample_warning_text(3L, one_left_truth, "glmnet", balancing_graph)),
          is.null(outer_fold_single_sample_warning_text(3L, factor(c(rep("a", 10), rep("c", 2))), "glmnet")))
cat("PASS: the outer-fold warning about a single sample names glmnet; without glmnet, behind classbalancing, or with two samples there is none\n")

# ── the advice in these warnings follows the run ─────────────────────────────
# The advice must fit the run it is given in, or it costs a pointless rerun:
#   - grouped folds (dataset.group): a class is lost because it sits in one or
#     a few groups, whatever its size, so the outer warning says so and does
#     not offer preprocessing.min_samples_per_class; without groups it does,
#     and does not offer to add groups;
#   - two classes: merging or dropping one, or a larger
#     min_samples_per_class, leaves a single class (step 06 stops), so only
#     more groups or samples of the class are offered;
#   - preprocessing.learner_fallback already on: the text says the stand-in
#     answers for those fits and does not advise turning it on.
outer_grouped <- outer_fold_class_warning_text(2L, "c", 2L, c("glmnet", "kknn"), has_groups = TRUE)
outer_ungrouped <- outer_fold_class_warning_text(2L, "c", 2L, c("glmnet", "kknn"), has_groups = FALSE)
stopifnot(grepl("The outer folds hold out whole groups (dataset.group)", outer_grouped, fixed = TRUE),
          grepl("Merge or drop classes found in only one or two groups, add groups that carry it, or set preprocessing.learner_fallback: true", outer_grouped, fixed = TRUE),
          !grepl("min_samples_per_class", outer_grouped, fixed = TRUE),
          !grepl("hold out whole groups", outer_ungrouped, fixed = TRUE),
          !grepl("add groups", outer_ungrouped, ignore.case = TRUE),
          grepl("Merge or drop classes with very few samples (preprocessing.min_samples_per_class), or set preprocessing.learner_fallback: true", outer_ungrouped, fixed = TRUE))
cat("PASS: outer fold, grouped: the groups are named as the cause and min_samples_per_class is not offered; ungrouped: no groups offered\n")
outer_two_classes <- outer_fold_class_warning_text(7L, "Diseased", 1L, "glmnet", has_groups = TRUE)
inner_two_classes <- catch_warnings(report_inner_folds_without_class("glmnet", rare_binary_task, binary_folds, rare_dir))
stopifnot(grepl("Add groups that carry it, or set preprocessing.learner_fallback: true", outer_two_classes, fixed = TRUE),
          !grepl("Merge or drop", outer_two_classes, fixed = TRUE),
          !grepl("min_samples_per_class", outer_two_classes, fixed = TRUE),
          grepl("Add groups that carry it, or set preprocessing.learner_fallback: true", inner_two_classes$warnings, fixed = TRUE),
          !grepl("Merge or drop", inner_two_classes$warnings, fixed = TRUE))
cat("PASS: two classes: only groups that carry the class are offered, not merging, dropping or min_samples_per_class\n")
fallback_on_outer <- outer_fold_class_warning_text(2L, "c", 2L, c("glmnet", "kknn"), has_groups = TRUE,
                                                   learner_fallback = TRUE)
fallback_on_single <- outer_fold_single_sample_warning_text(3L, one_left_truth, "glmnet", has_groups = TRUE,
                                                            learner_fallback = TRUE)
fallback_on_inner <- catch_warnings(report_inner_folds_without_class("glmnet", rare_grouped_task, drawn_folds, rare_dir,
                                                                     learner_fallback = TRUE))
fallback_on_inner_single <- catch_warnings(report_inner_folds_without_class("glmnet", one_left_task, one_left_folds, rare_dir,
                                                                            learner_fallback = TRUE))
fallback_on_adasyn <- outer_fold_class_warning_text(1L, "pos", 1L, c("kknn", "glmnet"), outer_adasyn_graph,
                                                    has_groups = TRUE, learner_fallback = TRUE)
fallback_on_texts <- c(fallback_on_outer, fallback_on_single, fallback_on_inner$warnings,
                       fallback_on_inner_single$warnings, fallback_on_adasyn)
stopifnot(length(fallback_on_texts) == 5,
          all(grepl("the majority-class stand-in answers for those fits (preprocessing.learner_fallback: true).",
                    fallback_on_texts, fixed = TRUE)),
          !any(grepl("learner_fallback false", fallback_on_texts, fixed = TRUE)),
          !any(grepl("set preprocessing.learner_fallback: true", fallback_on_texts, fixed = TRUE)),
          grepl("Without it, glmnet would fail there too.", fallback_on_adasyn, fixed = TRUE))
cat("PASS: with learner_fallback on, every warning says the stand-in answers and none advises turning it on\n")

# ── step 10: the balancing settings it tunes, and the stop for blsmote ───────
# Step 10 (scripts/steps/10_prepare_modeling_inputs.R) builds the class
# balancing and the search ranges of its settings, named
# "<pipeop id>.<parameter>". A name the pipeop does not have is not an error
# in a tuning: mlr3tuning sets it without checking and the pipeop never sees
# it, so the tuning would search a setting with no effect (po("blsmote"),
# for one, calls its new-sample count dupSize, not dup_size). The names are
# read from the step file itself (every argument name that starts with
# smote., blsmote. or adas.), so a new or renamed setting is checked too.
step10_file <- file.path("scripts", "steps", "10_prepare_modeling_inputs.R")
step10_tokens <- utils::getParseData(parse(step10_file, keep.source = TRUE))
balancing_setting_names <- unique(step10_tokens$text[step10_tokens$token == "SYMBOL_SUB" &
                                                       grepl("^(smote|blsmote|adas)[.]", step10_tokens$text)])
balancing_pipeops <- list(smote = po("smote"), blsmote = po("blsmote"), adas = po("adas"))
unknown_settings <- character()
for (setting_name in balancing_setting_names) {
  pipeop_id <- sub("[.].*$", "", setting_name)
  parameter <- sub("^[^.]*[.]", "", setting_name)
  if (!parameter %in% balancing_pipeops[[pipeop_id]]$param_set$ids()) {
    unknown_settings <- c(unknown_settings, setting_name)
  }
}
stopifnot(length(balancing_setting_names) >= 6, length(unknown_settings) == 0)
cat("PASS: every balancing setting step 10 tunes (smote.K, blsmote.dupSize, adas.K, ...) is a setting of its pipeop\n")

# Borderline-SMOTE (preprocessing.smote: blsmote, smotefamily) stops
# whenever a training part has K or fewer minority samples near the class
# border, which the tuning cannot avoid; so step 10 stops a run in which
# blsmote would balance, and names the methods that work. Where it would
# not balance, the run goes on: on three classes blsmote becomes "balance",
# on even classes "none". Step 10 runs here with sys.source(), in a new
# environment that holds what the earlier steps would have made (task_train,
# dataset_attr and tab: a small table with two taxa) and the settings of
# step 03.
suppressMessages(library(ggplot2))   # step 10 draws the class bar chart with ggplot2
# run_step10(): run step 10 for one preprocessing.smote value and one
# target. Returns the environment after the step, or the error that stopped
# it.
run_step10 <- function(smote_setting, target_values, prior_correction = FALSE) {
  set.seed(4)
  step_table <- data.frame(taxon01 = rnorm(length(target_values)), taxon02 = rnorm(length(target_values)),
                           target = factor(target_values))
  step_env <- new.env(parent = globalenv())
  step_env$task_train <- mlr3::as_task_classif(step_table, target = "target", id = "step10")
  step_env$dataset_attr <- if (nlevels(step_table$target) == 2) "binary" else "multi-class"
  step_env$tab <- step_table
  step_env$smote <- smote_setting
  step_env$filtering <- "minimal"
  step_env$selecting <- FALSE
  step_env$smote_imbalance_threshold <- 1.5
  step_env$smote_min_samples_per_class <- 5L
  step_env$eval_prior_correction <- prior_correction
  # What step 10's last check (a tuning certain to stop on an inner fold
  # without a class) reads: the learners (step 02), the outer folds (step
  # 09) and three settings of step 03. The task here has no group column,
  # so that check finds nothing to stop.
  step_env$methods <- list(ranger = "random forest")
  step_env$outer_resampling <- NULL
  step_env$eval_nested <- TRUE
  step_env$learner_fallback <- FALSE
  step_env$save_dir <- tempdir()
  # The environment after the step, or the error that stopped it.
  tryCatch({
    suppressMessages(invisible(capture.output(sys.source(step10_file, envir = step_env))))
    step_env
  }, error = function(e) e)
}
# blsmote where it would balance (binary, 40 : 10): the run stops.
blsmote_uneven <- run_step10("blsmote", c(rep("neg", 40), rep("pos", 10)))
stopifnot(inherits(blsmote_uneven, "error"),
          startsWith(conditionMessage(blsmote_uneven), "preprocessing.smote = 'blsmote' cannot be used"),
          grepl("Set preprocessing.smote to smote, adasyn or balance.", conditionMessage(blsmote_uneven), fixed = TRUE))
cat("PASS: step 10 stops a run in which blsmote would balance, and names smote, adasyn and balance\n")
# blsmote where it would not balance (three classes, even classes), and
# smote on the uneven target: the run goes on.
blsmote_three_classes <- run_step10("blsmote", c(rep("a", 40), rep("b", 10), rep("c", 10)))
blsmote_even <- run_step10("blsmote", c(rep("neg", 25), rep("pos", 25)))
smote_uneven <- run_step10("smote", c(rep("neg", 40), rep("pos", 10)))
stopifnot(is.environment(blsmote_three_classes), identical(blsmote_three_classes$smote, "balance"),
          is.environment(blsmote_even), identical(blsmote_even$smote, "none"),
          is.environment(smote_uneven), identical(smote_uneven$smote, "smote"))
cat("PASS: blsmote on three classes still becomes balance and on even classes none, and smote still runs\n")

# ── class balancing that lowers K where a training part keeps few samples ───
# SMOTE and ADASYN (smotefamily, inside po("smote") and po("adas")) make
# each new sample between a sample of the smaller class and one of its K
# nearest neighbours in that class, so they need K + 1 such samples. With K
# or fewer they can make rows of missing values, on which glmnet, kknn, svm
# and mlp stop and ranger and xgboost are fitted without a word. Step 10
# tunes K from 2 up to at most 5, but the training part of a fold can keep
# fewer samples. So step 10 uses PipeOpSmoteCapped and PipeOpADASCapped
# (R/tabflux_training_helpers.R), which lower K to the samples minus one in
# such a fit, or leave the part unbalanced when there are too few even for
# the smallest K (SMOTE 1, ADASYN 2). The toy tasks: 40 samples "neg" and a
# few "pos" (balancing_task()).
# balancing_task(): two taxa, 40 samples "neg" and n_pos samples "pos"
# (fixed seed).
balancing_task <- function(n_pos) {
  set.seed(21)
  balancing_table <- data.frame(taxon01 = rnorm(40 + n_pos), taxon02 = rnorm(40 + n_pos),
                                target = factor(c(rep("neg", 40), rep("pos", n_pos)), levels = c("neg", "pos")))
  mlr3::as_task_classif(balancing_table, target = "target", id = "balancing")
}
# The rows a balancing pipeop makes from a task, under a fixed seed.
balanced_rows <- function(pipeop, task) {
  set.seed(8)
  pipeop$train(list(task$clone(deep = TRUE)))[[1]]$data()
}
# With enough samples (10 "pos", K = 5) the rows are exactly those of
# po("smote") and po("adas"): where K fits, the capped pipeops change
# nothing.
task_pos10 <- balancing_task(10)
stopifnot(identical(balanced_rows(PipeOpSmoteCapped$new(param_vals = list(K = 5, dup_size = 2)), task_pos10),
                    balanced_rows(po("smote", K = 5, dup_size = 2), task_pos10)),
          identical(balanced_rows(PipeOpADASCapped$new(param_vals = list(K = 5)), task_pos10),
                    balanced_rows(po("adas", K = 5), task_pos10)))
cat("PASS: with enough samples of the smaller class, the balancing gives exactly the rows of po('smote') and po('adas')\n")
# 3 "pos" and K = 5: the rows of K = 2, without missing values; the value
# tried (5) is set again afterwards, as the tuning archive shows it.
task_pos3 <- balancing_task(3)
smote_capped <- PipeOpSmoteCapped$new(param_vals = list(K = 5, dup_size = 2))
smote_capped_rows <- balanced_rows(smote_capped, task_pos3)
adas_capped_rows <- balanced_rows(PipeOpADASCapped$new(param_vals = list(K = 5)), task_pos3)
stopifnot(identical(smote_capped_rows, balanced_rows(po("smote", K = 2, dup_size = 2), task_pos3)),
          nrow(smote_capped_rows) > task_pos3$nrow, !anyNA(smote_capped_rows),
          smote_capped$param_set$values$K == 5,
          identical(adas_capped_rows, balanced_rows(po("adas", K = 2), task_pos3)),
          nrow(adas_capped_rows) > task_pos3$nrow, !anyNA(adas_capped_rows))
cat("PASS: with 3 samples of the smaller class and K = 5, both lower K to 2 for the fit, make no missing values, and keep K = 5 as set\n")
# 2 "pos": SMOTE with K = 1, ADASYN (which needs K = 2) leaves the task as it
# is; 1 "pos": both leave it as it is.
task_pos2 <- balancing_task(2)
task_pos1 <- balancing_task(1)
stopifnot(identical(balanced_rows(PipeOpSmoteCapped$new(param_vals = list(K = 3)), task_pos2),
                    balanced_rows(po("smote", K = 1), task_pos2)),
          nrow(balanced_rows(PipeOpADASCapped$new(param_vals = list(K = 3)), task_pos2)) == task_pos2$nrow,
          nrow(balanced_rows(PipeOpSmoteCapped$new(param_vals = list(K = 3)), task_pos1)) == task_pos1$nrow,
          nrow(balanced_rows(PipeOpADASCapped$new(param_vals = list(K = 3)), task_pos1)) == task_pos1$nrow)
cat("PASS: with 2 samples SMOTE uses K = 1 and ADASYN balances nothing; with 1 sample neither does\n")
# Step 10 puts them in the graph, under the ids the search space and step 14
# use.
adasyn_uneven <- run_step10("adasyn", c(rep("neg", 40), rep("pos", 10)))
stopifnot(inherits(smote_uneven$training_preprocessing_pipe$pipeops[["smote"]], "PipeOpSmoteCapped"),
          inherits(adasyn_uneven$training_preprocessing_pipe$pipeops[["adas"]], "PipeOpADASCapped"))
cat("PASS: step 10 builds the graph with PipeOpSmoteCapped and PipeOpADASCapped, ids smote and adas\n")
# The fits of a tuning run in worker processes, where these helpers are not
# sourced: the pipeop must work there from what the learner carries.
# capped_learner(k): kknn behind PipeOpSmoteCapped with smote.K = k, as one
# pipeline learner (used again by the notes below).
capped_learner <- function(k) {
  graph_learner <- mlr3::as_learner(PipeOpSmoteCapped$new() %>>% mlr3::lrn("classif.kknn", predict_type = "prob"))
  graph_learner$param_set$values$smote.K <- k
  graph_learner
}
future::plan(future::multisession, workers = 2)
worker_result <- mlr3::resample(task_pos3, capped_learner(5L), mlr3::rsmp("holdout", ratio = 1))
future::plan(future::sequential)
stopifnot(nrow(worker_result$errors) == 0)
cat("PASS: a learner holding PipeOpSmoteCapped is fitted in a worker process with K lowered there\n")

# The notes. The fits run in worker processes, so the notes come from the
# main R process: report_inner_folds_without_class() gives one per tuning
# when some inner folds keep too few samples for the largest K tried
# (inner_folds_k_note_text()), and run_outer_evaluation() one per learner
# and outer fold whose refit lowers the chosen K (outer_fold_k_note_text()).
# On the binary toy above (pos: 4 samples, all in field 6, 6 fields), the 5
# leave-one-group-out folds that keep pos keep 4 samples of it, too few for
# K = 5; the fold without pos is the missing-class warning's case.
# catch_notes(): the notes an expression gives, as texts (report_note()
# outside a report is an R message, whose text ends with a newline, dropped
# here); its warnings are muffled.
catch_notes <- function(expr) {
  texts <- character()
  value <- withCallingHandlers(suppressWarnings(expr), message = function(m) {
    texts <<- c(texts, sub("\n$", "", conditionMessage(m)))
    invokeRestart("muffleMessage")
  })
  texts
}
# A search space with smote.K only, from 2 to largest_k.
k_search_space <- function(largest_k) paradox::ps(smote.K = paradox::p_int(2L, largest_k))
# The note comes for the capped learner with K up to 5; none without a
# search space, with K up to 3 (4 samples are enough), or with po("smote"),
# which does not lower K.
binary_k_notes <- catch_notes(report_inner_folds_without_class("kknn", rare_binary_task, binary_folds, rare_dir,
                                                                learner = capped_learner(2L), search_space = k_search_space(5L)))
binary_k_text <- "kknn, tuning: in 5 of 6 inner folds the training part keeps only 4 samples of its smaller class, too few for the class balancing of preprocessing.smote: smote with K up to 5, which needs K + 1 of them. In those folds a larger K is lowered to the number of samples minus one."
uncapped_learner <- mlr3::as_learner(po("smote") %>>% mlr3::lrn("classif.kknn", predict_type = "prob"))
stopifnot(identical(binary_k_notes, binary_k_text),
          length(catch_notes(report_inner_folds_without_class("kknn", rare_binary_task, binary_folds, rare_dir,
                                                              learner = capped_learner(2L)))) == 0,
          length(catch_notes(report_inner_folds_without_class("kknn", rare_binary_task, binary_folds, rare_dir,
                                                              learner = capped_learner(2L), search_space = k_search_space(3L)))) == 0,
          length(catch_notes(report_inner_folds_without_class("kknn", rare_binary_task, binary_folds, rare_dir,
                                                              learner = uncapped_learner, search_space = k_search_space(5L)))) == 0)
cat("PASS: the note on K counts the inner folds with too few samples for the largest K tried; no search space, a K that fits or po('smote') give none\n")
# pos with 1 sample in field 5 and 2 in field 6: the fold that holds out
# field 6 keeps a single sample, so the note adds that such a part is left
# unbalanced (ADASYN: two samples or fewer). adas_learner: kknn behind
# PipeOpADASCapped.
few_pos <- rare_binary
few_pos$target <- factor(rep("neg", nrow(few_pos)), levels = c("neg", "pos"))
few_pos$target[few_pos$group == "field5"][1] <- "pos"
few_pos$target[few_pos$group == "field6"][1:2] <- "pos"
few_pos_task <- mlr3::as_task_classif(few_pos, target = "target", id = "few_pos")
few_pos_task$set_col_roles("group", "group")
few_pos_folds <- mlr3::rsmp("loo")$instantiate(few_pos_task)
adas_learner <- mlr3::as_learner(PipeOpADASCapped$new() %>>% mlr3::lrn("classif.kknn", predict_type = "prob"))
few_pos_smote_note <- catch_notes(report_inner_folds_without_class("kknn", few_pos_task, few_pos_folds, rare_dir,
                                                                    learner = capped_learner(2L), search_space = k_search_space(5L)))
few_pos_adas_note <- catch_notes(report_inner_folds_without_class("kknn", few_pos_task, few_pos_folds, rare_dir,
                                                                   learner = adas_learner,
                                                                   search_space = paradox::ps(adas.K = paradox::p_int(2L, 5L))))
stopifnot(startsWith(few_pos_smote_note, "kknn, tuning: in 6 of 6 inner folds the training part keeps only 1 to 3 samples of its smaller class"),
          endsWith(few_pos_smote_note, "and a training part with a single sample of that class is left unbalanced."),
          grepl("preprocessing.smote: adasyn with K up to 5", few_pos_adas_note, fixed = TRUE),
          endsWith(few_pos_adas_note, "and a training part with two samples or fewer of that class is left unbalanced."))
cat("PASS: where a fold keeps too few samples even for the smallest K, the note says that part is left unbalanced\n")
# The outer-fold note, for the refit of the chosen settings in a run with
# evaluation.nested false: chosen K = 4 on a training part with 3 samples of
# pos lowers K to 2; with 1 sample the fit is left unbalanced; K = 2 fits.
stopifnot(identical(outer_fold_k_note_text(2L, "kknn", capped_learner(4L), task_pos3),
                    "kknn, outer fold 2: the training part keeps only 3 samples of its smaller class, too few for the class balancing of preprocessing.smote: smote with the chosen K of 4, which needs K + 1 of them; for this fit K is lowered to 2."),
          endsWith(outer_fold_k_note_text(2L, "kknn", capped_learner(4L), task_pos1), "; this fit is left unbalanced."),
          grepl("keeps only 1 sample of its smaller class", outer_fold_k_note_text(2L, "kknn", capped_learner(4L), task_pos1),
                fixed = TRUE),
          is.null(outer_fold_k_note_text(2L, "kknn", capped_learner(2L), task_pos3)),
          is.null(outer_fold_k_note_text(2L, "kknn", mlr3::lrn("classif.kknn"), task_pos3)))
cat("PASS: the outer-fold note names the fold, the chosen K and the K used, and is left out where K fits\n")
# In a tuning: train_methods() hands the search space to the check before a
# new tuning and for a tuning read back from disk. Tuned with K from 2 to 5
# on the binary toy, kknn is fitted on every fold (with po("smote") instead,
# rows of missing values could stop it). dup_size (new samples per real one)
# is fixed at 1, the lowest value step 10 tunes: with its default, 0
# ("enough to balance the classes"), SMOTE stops with "invalid arguments" on
# the fold left with a single class (the missing-class warning's case),
# which PipeOpSmoteCapped hands to po("smote") unchanged.
# capped_smote_pipe(): the graph step 10 builds for smote on a grouped task,
# with dup_size fixed at 1.
capped_smote_pipe <- function() {
  po("colroles", new_role = list(group = character(0))) %>>% PipeOpSmoteCapped$new(param_vals = list(dup_size = 1L))
}
# tune_rare() for kknn on the binary toy with that graph, K from 2 to 5,
# into `dir`.
tune_rare_capped <- function(dir) {
  tune_rare("kknn", rare_binary_task, rare_binary, dir,
            preprocessing_pipe = capped_smote_pipe(), preproc_params = list(smote.K = p_int(2L, 5L)),
            learner_fallback = FALSE, target_type = "binary", prior_correction = FALSE)
}
capped_dir <- file.path(rare_dir, "smote_capped")
capped_first_run <- tune_rare_capped(capped_dir)
capped_rerun <- tune_rare_capped(capped_dir)
stopifnot(is.null(capped_first_run$error),
          sum(sub("\n$", "", capped_first_run$notes) == binary_k_text) == 1,
          sum(sub("\n$", "", capped_rerun$notes) == binary_k_text) == 1)
cat("PASS: a tuning with K up to 5 on folds with 4 samples runs through, with the note before the tuning and again when read back\n")

# ── with learner_fallback, the packages of a run do not trip the stand-in ────
# A run loads mlr3fselect (step 02), which adds a column role
# ("always_included") to every task. set_stand_in() runs the pipeline in
# this R session (safety net "evaluate"), where mlr3fselect is loaded. Run
# in a new R process instead ("callr"), a prediction does not load
# mlr3fselect, the role is unknown there, and the first steps of the
# preprocessing pipeline (ppl("robustify") and po("colapply"), as step 10
# builds them) fail at every prediction, so the stand-in answers all of
# them. Here the pipeline must fit and predict on its own. Loaded at the end
# of the file: the role is then on every task made after this line.
suppressMessages(library(mlr3fselect))
role_task <- tsk("sonar")
stopifnot("always_included" %in% names(role_task$col_roles))
robust_pipeline <- as_learner(
  ppl("robustify") %>>%
    po("colapply", applicator = as.numeric, affect_columns = selector_type(c("integer", "logical", "numeric"))) %>>%
    po("scale", center = TRUE) %>>%
    lrn("classif.rpart", predict_type = "prob")
)
set_stand_in(robust_pipeline, TRUE)
robust_pipeline$train(role_task, row_ids = 1:150)
invisible(robust_pipeline$predict(role_task, row_ids = 151:208))
stopifnot(!fit_failed(robust_pipeline), is.null(stand_in_answer(robust_pipeline)))
cat("PASS: with mlr3fselect loaded, the preprocessing pipeline behind the stand-in fits and predicts without it\n")

# ── with dataset.pta, parallel workers know mlr3fairness's column role ───────
# A run with dataset.pta loads mlr3fairness (step 02), which adds the column
# role "pta" to every task. Before each fit in a parallel worker, mlr3 has
# the worker load the packages on mlr_reflections$loaded_packages, and
# mlr3fairness does not put itself there. Without it, the workers do not
# know the role, the steps of ppl("robustify") reject the task (they rewrite
# its column roles), and every parallel fit of such a graph fails; so
# step 02 calls add_mlr3_worker_package("mlr3fairness"). resample() runs its
# folds in the workers the way tuning does (both go through mlr3's benchmark
# machinery, on the future plan set here: 2 worker processes). First the
# failure without the helper, which shows that the folds really run in
# workers that lack the package; then the same folds with it, plain and
# behind the stand-in, which must not answer. Loaded at the end of the file,
# after mlr3fselect: the role is then on every task made after this line.
suppressMessages(library(mlr3fairness))
pta_task <- tsk("sonar")
stopifnot("pta" %in% names(pta_task$col_roles))
pta_pipeline <- as_learner(ppl("robustify") %>>% lrn("classif.rpart", predict_type = "prob"))
pta_folds <- rsmp("cv", folds = 2)$instantiate(pta_task)   # the same two folds for all three runs below
future::plan(future::multisession, workers = 2)
# The expected failure. future.apply also warns "Caught simpleError. Canceling
# all iterations ..."; muffled, so that the test's output shows no warning.
without_helper <- suppressWarnings(tryCatch(resample(pta_task, pta_pipeline, pta_folds),
                                            error = function(e) e))
stopifnot(inherits(without_helper, "error"),
          grepl("extra elements {'pta'}", conditionMessage(without_helper), fixed = TRUE))
cat("PASS: without mlr3fairness on mlr3's list, parallel workers reject a task with the 'pta' role\n")
# With the helper: the same folds, plain and behind the stand-in.
add_mlr3_worker_package("mlr3fairness")
stopifnot("mlr3fairness" %in% mlr_reflections$loaded_packages)
with_helper <- resample(pta_task, pta_pipeline, pta_folds)
stopifnot(all(is.finite(with_helper$score(msr("classif.ce"))$classif.ce)))
pta_behind_stand_in <- set_stand_in(pta_pipeline$clone(deep = TRUE), TRUE)
with_stand_in <- resample(pta_task, pta_behind_stand_in, pta_folds)
stopifnot(nrow(with_stand_in$errors) == 0)
cat("PASS: with add_mlr3_worker_package(), the same folds run in the workers, also behind the stand-in, which does not answer\n")
# Back to no worker processes.
future::plan(future::sequential)

# ── step 09's early check of the saved tunings ───────────────────────────────
# A rerun after a change of evaluation.inner, inner_folds or inner_repeats
# must stop in step 09, before feature selection and before an earlier
# learner of methods.pick is tuned in full, with the message step 13 would
# give (check_saved_tunings_early()). TabPFN's single fit ("insample") must
# be skipped: whether TabPFN gets it is decided only in step 13, so
# comparing it with the inner folds would stop every rerun with tabpfn
# picked. The check reads only the saved resampling and task, so the saved
# tunings here are lists holding just those two.
set.seed(3)
early_dt <- data.table(x1 = rnorm(40), x2 = rnorm(40), x3 = rnorm(40),
                       target = factor(rep(c("a", "b"), 20)),
                       group = factor(rep(paste0("site", 1:4), each = 10)))
early_task <- as_task_classif(as_data_backend(early_dt, primary_key = seq_len(40)), target = "target", id = "early")
early_task$set_col_roles("group", "group")
early_task$col_roles$feature <- setdiff(early_task$col_roles$feature, "group")
early_dir <- file.path(tempdir(), "early_check"); unlink(early_dir, recursive = TRUE); dir.create(early_dir)
early_methods <- list(kknn = "k-nearest neighbours", tabpfn = "TabPFN")
# save_tuning(): a saved tuning of `method` whose inner folds were drawn
# with `resampling` on the toy task.
save_tuning <- function(method, resampling) {
  resampling$instantiate(early_task)
  saveRDS(list(objective = list(resampling = resampling, task = early_task)),
          file.path(early_dir, paste0(method, "_tuned_instance.rds")))
}
# early_check(): the check as step 09 calls it; returns the stop message,
# or "no stop", and the notes it gave (report_note() raises a message
# outside the step runner).
early_check <- function(inner_resampling) {
  notes <- character(0)
  result <- withCallingHandlers(
    tryCatch({
      check_saved_tunings_early(methods = early_methods, save_dir = early_dir, task_train = early_task,
                                tab = as.data.frame(early_dt), inner_resampling = inner_resampling,
                                inner_folds = 5L, inner_repeats = 2L)
      "no stop"
    }, error = function(e) conditionMessage(e)),
    message = function(m) { notes <<- c(notes, conditionMessage(m)); invokeRestart("muffleMessage") }
  )
  list(result = result, notes = notes)
}
stopifnot(identical(early_check(rsmp("cv", folds = 3)), list(result = "no stop", notes = character(0))))
cat("PASS: a run folder without saved tunings: no stop, nothing printed\n")
save_tuning("tabpfn", rsmp("insample"))
save_tuning("kknn", rsmp("cv", folds = 3))
stopifnot(identical(early_check(rsmp("cv", folds = 3))$result, "no stop"))
cat("PASS: the same inner folds: no stop; TabPFN's single fit is skipped, not compared\n")
early_changed <- early_check(rsmp("cv", folds = 2))$result
# The stop ends with the advice every rerun stop gives (dataset.version in
# quotes, or which files to delete): new_run_folder_advice().
stopifnot(grepl("kknn, tuning: the saved tuning (kknn_tuned_instance.rds) scored its settings on other inner folds (cv over groups, 3 folds) than this run would use (cv over groups, 2 folds).",
         early_changed, fixed = TRUE),
          endsWith(early_changed, new_run_folder_advice()))
cat("PASS: other inner folds: the stop step 13 would give, naming the learner, the file and both resamplings, with the shared advice\n")
# evaluation.inner "auto" (NULL): with 4 groups, leave-one-group-out, which
# the saved 3-fold tuning did not use.
stopifnot(grepl("than this run would use (loo over groups, one group per fold)", early_check(NULL)$result, fixed = TRUE))
cat("PASS: evaluation.inner auto is worked out as step 13 would (here leave-one-group-out)\n")
# 10 inner folds on 4 groups are lowered to 4: the check compares with 4,
# and gives no note (step 13 gives it when it tunes).
save_tuning("kknn", rsmp("cv", folds = 4))
early_lowered <- early_check(rsmp("cv", folds = 10))
stopifnot(identical(early_lowered$result, "no stop") && length(early_lowered$notes) == 0)
cat("PASS: inner folds lowered to the number of groups are compared as lowered, without a note\n")
# repeated_cv with 10 folds on 4 groups leaves one group per fold, so step 13
# turns it into cv over the 4 groups (fit_inner_folds_to_groups()). The early
# check must compare that cv with the saved one (the same: no stop) and give
# neither the "fewer folds" nor the "repeated_cv becomes cv" note: quiet =
# TRUE silences both, and step 13 gives them when it tunes.
early_repeated <- early_check(rsmp("repeated_cv", folds = 10, repeats = 2))
stopifnot(identical(early_repeated$result, "no stop") && length(early_repeated$notes) == 0)
cat("PASS: repeated_cv turned into cv over the groups is compared as cv, without a note\n")
unlink(early_dir, recursive = TRUE)

# ── glmnet's convergence warnings: counted, not printed one by one ───────────
# glmnet warns once per fit when the fit for its weakest penalty values does
# not converge; a tuning can raise it in many fits, which filled the log and
# the report with raw lines. count_glmnet_convergence_warnings() counts and
# silences these warnings only, and report_glmnet_convergence() prints one
# line for them (R/tabflux_training_helpers.R).
# First with warnings raised by hand: the exact text glmnet and
# mlr3pipelines give, next to another warning, which must still come through.
glmnet_text <- paste0("from glmnet C++ code (error code -100); Convergence for 100th lambda value not reached after maxit=100000 iterations; solutions for larger lambdas returned",
                      "\nThis happened in PipeOp classif.glmnet's $train()")
by_hand <- catch_warnings(count_glmnet_convergence_warnings({
  warning(glmnet_text, call. = FALSE)
  warning("another warning", call. = FALSE)
  warning(glmnet_text, call. = FALSE)
  "the value of the work"
}))
stopifnot(by_hand$value$count == 2,
          identical(by_hand$value$value, "the value of the work"),
          identical(by_hand$warnings, "another warning"))
cat("PASS: glmnet's convergence warnings are counted and silenced, another warning comes through, the value is returned\n")

# Then real glmnet fits, in two worker processes as in step 13's tuning: 30
# samples, 40 random taxa, classes set by two of them, so the classes can be
# told apart perfectly and a weak penalty does not converge within the low
# iteration limit (maxit = 50) set here. Each worker's warnings are raised
# again in this R process when future collects the result, where the
# listener sees them. No penalty (s) is set, so glmnet's own warning
# "Multiple lambdas have been fit" comes too, and must still come through.
set.seed(7)
glmnet_x <- matrix(stats::rnorm(30 * 40), nrow = 30)
glmnet_y <- factor(ifelse(glmnet_x[, 1] + glmnet_x[, 2] > 0, "a", "b"))
glmnet_task <- as_task_classif(data.frame(glmnet_x, y = glmnet_y), target = "y")
glmnet_pipe <- as_learner(po("scale") %>>% lrn("classif.glmnet", predict_type = "prob", alpha = 0, maxit = 50L))
future::plan(future::multisession, workers = 2)
real_fits <- catch_warnings(count_glmnet_convergence_warnings(
  resample(glmnet_task, glmnet_pipe, rsmp("cv", folds = 3))
))
future::plan(future::sequential)
stopifnot(real_fits$value$count >= 1,
          inherits(real_fits$value$value, "ResampleResult"),
          !any(grepl("solutions for larger lambdas returned", real_fits$warnings, fixed = TRUE)),
          any(grepl("Multiple lambdas have been fit", real_fits$warnings, fixed = TRUE)))
cat("PASS: real glmnet fits in worker processes: convergence warnings counted, none printed raw; glmnet's other warning still shows\n")

# The one line: names the method, the place and the count, says the fits
# are usable; nothing at all for a count of 0. Outside a run (no knitr),
# report_note() raises it as a message, caught here.
note_text <- NULL
withCallingHandlers(
  report_glmnet_convergence("glmnet", "outer fold 2, tuning and refit", 12L),
  message = function(m) { note_text <<- conditionMessage(m); invokeRestart("muffleMessage") })
no_note <- NULL
withCallingHandlers(
  report_glmnet_convergence("glmnet", "tuning and refit", 0L),
  message = function(m) { no_note <<- conditionMessage(m); invokeRestart("muffleMessage") })
stopifnot(startsWith(note_text, "glmnet, outer fold 2, tuning and refit: in 12 fits glmnet stopped before the weakest penalty values"),
          grepl("This is usually harmless", note_text, fixed = TRUE),
          is.null(no_note))
cat("PASS: report_glmnet_convergence() prints one counted line naming the method and place, and nothing for 0\n")

cat("\nAll training-helper tests passed.\n")
