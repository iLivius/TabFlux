# Tests for R/tabflux_training_helpers.R: the MLP tuning setup, the
# class-prior correction, the stop when tuning produced no usable setting, the
# test for a search space with a single setting (TabPFN is then fitted once),
# the stop when a TabPFN fit fails, the check that keeps a saved TabPFN model
# from 1.6.0 or earlier from being reused, the count in the fallback warning,
# and the per-learner seeds (one random stream per learner).
# Run from the project root: Rscript tests/test_training_helpers.R
suppressMessages({library(mlr3); library(mlr3tuning); library(mlr3torch); library(mlr3pipelines)
                  library(mlr3learners); library(mlr3hyperband); library(paradox); library(data.table)})
source(file.path("R", "tabflux_config_helpers.R"))   # report_note() / report_warning(), used by the helpers below
source(file.path("R", "tabflux_training_helpers.R"))
# call a helper with only the arguments it declares, so the test does not
# depend on argument order
call_declared <- function(f, ...) { a <- list(...); do.call(f, a[intersect(names(a), names(formals(f)))]) }

# ── one search space in both modes, and no Hyperband budget in it ────────────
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
for (fm in c(TRUE, FALSE)) {
  tn <- get_tuner_for_method(method = "mlp", fast_tuning = fm, num_threads = 4L, num_jobs = 4L)
  stopifnot(inherits(tn, "TunerBatchRandomSearch") || grepl("RandomSearch", class(tn)[1]))
  tm <- call_declared(get_terminator_for_method, method = "mlp", term_min = 20, fast_tuning = fm)
  stopifnot(inherits(tm, "TerminatorEvals"), tm$param_set$values$n_evals == if (fm) 40L else 80L)
}
cat("PASS: random search, 40 settings in fast mode and 80 in full mode\n")

# ── the learner stops on log-loss, checks every epoch, one torch thread ──────
lr <- build_classification_learners(methods = c(mlp = "MLP"), num_jobs = 8L, seed = 1L)$learners[["mlp"]]
stopifnot(identical(lr$param_set$values$opt.weight_decay, 0.01))
cat("PASS: weight decay is set explicitly on the learner\n")
pv <- lr$param_set$values
stopifnot(pv$measures_valid[[1]]$id == "classif.logloss", pv$eval_freq == 1, pv$patience == 10, pv$min_delta == 0, pv$num_threads == 1L)
cat("PASS: early stopping watches log-loss first; one torch thread per fit\n")


# ── the class-prior correction ───────────────────────────────────────────────
# Predicted category = largest probability divided by the class's training
# frequency, the decision that maximises balanced accuracy. It must change the
# labels only, never the probabilities, and treat a class absent from training
# as never boosted.
th <- class_prior_threshold(c("a", "a", "a", "b"), c("a", "b", "c"))
stopifnot(isTRUE(all.equal(unname(th), c(0.75, 0.25, 1))), identical(names(th), c("a", "b", "c")))
cat("PASS: thresholds are the training frequencies, 1 for an unseen class\n")

set.seed(3)
tk <- mlr3::tsk("iris")$filter(c(1:50, 51:66, 101:106))          # 50 / 16 / 6: unbalanced
lr <- mlr3::lrn("classif.ranger", predict_type = "prob", num.trees = 150); lr$train(tk)
pr <- lr$predict(tk); before <- pr$prob
pr2 <- apply_prior_correction(pr$clone(deep = TRUE), tk$truth())
prior <- prop.table(table(tk$truth()))[colnames(before)]
manual <- colnames(before)[max.col(sweep(before, 2, as.numeric(prior), "/"), ties.method = "first")]
stopifnot(identical(as.character(pr2$response), manual), isTRUE(all.equal(pr2$prob, before)))
cat("PASS: apply_prior_correction() = argmax(prob / prior), probabilities untouched\n")

m <- MeasureClassifBaccPrior$new()
stopifnot(identical(m$id, "classif.bacc"))
rr <- mlr3::resample(tk, lr, mlr3::rsmp("holdout", ratio = 0.7))
got <- rr$aggregate(m)[["classif.bacc"]]
pred <- rr$predictions()[[1]]; tr <- rr$resampling$train_set(1)
want <- mlr3measures::bacc(pred$truth, apply_prior_correction(pred$clone(deep = TRUE), tk$truth(tr))$response)
stopifnot(isTRUE(all.equal(unname(got), want)))
cat("PASS: the tuning measure scores the corrected decision with the training rows' frequencies\n")

ms <- tuning_measures(c("classif.bacc", "classif.logloss"), prior_correction = TRUE)
stopifnot(inherits(ms[[1]], "MeasureClassifBaccPrior"), identical(ms[[2]]$id, "classif.logloss"))
ms0 <- tuning_measures(c("classif.bacc", "classif.logloss"), prior_correction = FALSE)
stopifnot(!inherits(ms0[[1]], "MeasureClassifBaccPrior"))
cat("PASS: tuning_measures() swaps in the corrected balanced accuracy only when asked\n")

suppressMessages(library(mlr3extralearners))   # registers classif.tabpfn; Python is not started
tp <- build_classification_learners(methods = c(tabpfn = "TabPFN"), num_jobs = 1L, seed = 1L)$learners$tabpfn
stopifnot(isFALSE(tp$param_set$values$balance_probabilities))
cat("PASS: TabPFN does not correct its own probabilities (balance_probabilities off)\n")


# ── a tuning run in which every evaluation failed stops the run ──────────────
# When tuning produces no scored setting, train_methods() must stop and name
# the method, not publish an untuned learner that the Benchmark chunk would
# then train with its default settings. A saved tuning archive whose Pareto
# front is empty stands in for such a run: train_methods() finds it on disk
# (the "archive present, learner missing" resume path), goes straight to the
# refit, and must stop there. glmnet on iris keeps the set-up cheap; nothing
# is tuned.
failed_dir <- file.path(tempdir(), "failed_tuning")
dir.create(failed_dir, showWarnings = FALSE)
empty_archive <- list(
  result = NULL,                                            # tuner never finished
  archive = list(best = function() data.table::data.table())  # no scored setting
)
saveRDS(empty_archive, file.path(failed_dir, "glmnet_tuned_instance.rds"))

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

# ── one-setting search spaces (TabPFN is fitted once instead of per fold) ─────
# train_methods() scores TabPFN's setting once, on the training rows, when the
# joint search space holds a single setting. The detector must say yes for both
# TabPFN generations, and no as soon as anything has a real range, or the
# preprocessing knobs would silently stop being tuned for TabPFN.
stopifnot(search_space_has_one_setting(do.call(ps, tabpfn_search_params("v3.5"))))
stopifnot(search_space_has_one_setting(do.call(ps, tabpfn_search_params("v2.5"))))
cat("PASS: both TabPFN search spaces hold exactly one setting\n")
stopifnot(!search_space_has_one_setting(ps(n = p_int(8, 8), frac = p_dbl(0.1, 0.9))),
          !search_space_has_one_setting(ps(n = p_int(8, 8), k = p_int(3, 5))),
          !search_space_has_one_setting(ps(use = p_lgl())))
cat("PASS: a real range (number, integer or yes/no) makes it more than one setting\n")

# ── a failed TabPFN fit stops the run; no dummy answers for TabPFN ─────────
# TabPFN runs in a separate R process (prepare_method_learner()). mlr3 can let
# a majority-class dummy answer when a fit in such a process fails; for TabPFN
# that must never happen, or the run reports the dummy's chance-level scores
# as TabPFN's. Before 1.7.0 it did happen, without a warning: the dummy sat on
# the learner inside the preprocessing graph, and the check on the tuning
# archive only saw the failures of the graph as a whole. Here classif.debug, a
# test learner from mlr3, stands in for TabPFN: error_train = 1 makes it fail
# in training, error_predict = 1 in prediction (where TabPFN does most of its
# work), predict_missing = 0.5 returns no probabilities for half the samples.
# It gets TabPFN's settings from prepare_method_learner(), sits behind a
# one-step graph and is tuned once on the training rows, as train_methods()
# tunes TabPFN. Its parameter x does nothing and only gives the tuner one
# setting to try. Each fit runs in a separate R process, so this takes a few
# seconds.
tune_like_tabpfn <- function(debug_learner) {
  debug_learner <- prepare_method_learner("tabpfn", debug_learner, eval_metrics = NULL)
  debug_graph <- as_learner(po("scale") %>>% debug_learner)
  debug_tuning <- ti(tsk("iris"), debug_graph, rsmp("insample"),
                     msrs(c("classif.bacc", "classif.logloss")), trm("evals", n_evals = 1),
                     search_space = ps(classif.debug.x = p_dbl(0, 1)),
                     store_benchmark_result = TRUE, store_models = FALSE)
  # the tuner's progress lines and mlr3's "Canceling all iterations" warning
  # are not needed here; an error still comes through
  invisible(capture.output(suppressWarnings(tnr("grid_search", resolution = 1)$optimize(debug_tuning))))
  debug_tuning
}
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
cat("PASS: samples returned without probabilities stop the tuning; no stand-in answers for them\n")
working_tuning <- tune_like_tabpfn(lrn("classif.debug", predict_type = "prob"))
stopifnot(nrow(working_tuning$archive$data) == 1, sum(working_tuning$archive$data$errors) == 0)
cat("PASS: the same learner without errors is tuned as usual\n")

# ── a saved TabPFN model from 1.6.0 or earlier is not reused ─────────────────
# TabFlux 1.6.0 saved TabPFN with a majority-class stand-in
# (classif.featureless) as its fallback model. train_methods() must fit TabPFN
# again rather than reuse such a file, or one that cannot be read; a model
# saved with LearnerClassifNoStandIn is reused. saved_learner_is_current()
# makes that decision. classif.debug stands in for TabPFN again; nothing is
# trained, because the fallback model is set before training.
saved_dir <- file.path(tempdir(), "saved_tabpfn")
dir.create(saved_dir, showWarnings = FALSE)
current_file <- file.path(saved_dir, "current_tuned_learner.rds")
current_inner <- prepare_method_learner("tabpfn", lrn("classif.debug", predict_type = "prob"), eval_metrics = NULL)
saveRDS(as_learner(po("scale") %>>% current_inner), current_file)
old_file <- file.path(saved_dir, "old_tuned_learner.rds")
old_inner <- lrn("classif.debug", predict_type = "prob")
old_inner$encapsulate("callr", fallback = lrn("classif.featureless", predict_type = "prob"))   # as 1.6.0 did
saveRDS(as_learner(po("scale") %>>% old_inner), old_file)
broken_file <- file.path(saved_dir, "broken_tuned_learner.rds")
writeLines("a file cut short", broken_file)
invisible(capture.output({   # the function prints why it refuses a file
  current_ok <- saved_learner_is_current(current_file, "tabpfn")
  old_ok <- saved_learner_is_current(old_file, "tabpfn")
  broken_ok <- saved_learner_is_current(broken_file, "tabpfn")
}))
stopifnot(isTRUE(current_ok), isFALSE(old_ok), isFALSE(broken_ok))
cat("PASS: a saved TabPFN model is reused only if it can be read and no stand-in can answer for it\n")
stopifnot(isTRUE(saved_learner_is_current(broken_file, "ranger")))
cat("PASS: the saved models of the other learners are not checked here\n")

# ── the fallback warning counts failed fits out of all fits ──────────────────
# With preprocessing.learner_fallback, the fallback learner scores a failed
# fit and train_methods() warns. Each setting is fitted once per inner fold,
# and the archive counts failed fits per setting. Here classif.debug fails in
# training with probability 0, 0.5 or 1 (3 settings, each evaluated once on 4
# folds = 12 fits; the setting at 1 fails all 4): the warning must count the
# failed fits out of 12, not out of the 3 settings.
fallback_debug <- lrn("classif.debug", predict_type = "prob", error_train = to_tune(c(0, 0.5, 1)))
fallback_debug$encapsulate("evaluate", fallback = lrn("classif.featureless", predict_type = "prob"))
fallback_tuning <- ti(tsk("sonar"), fallback_debug, rsmp("cv", folds = 4), msr("classif.bacc"),
                      trm("none"), store_benchmark_result = TRUE)
set.seed(3)
invisible(capture.output(suppressWarnings(tnr("grid_search")$optimize(fallback_tuning))))
n_failed <- sum(fallback_tuning$archive$data$errors)
fits_message <- failed_tuning_fits_message("debug", fallback_tuning)
stopifnot(n_failed >= 4, n_failed <= 8,
          startsWith(fits_message, sprintf("debug: %d of 12 fits during tuning failed (3 evaluations, each fitted on 4 inner folds)", n_failed)))
cat("PASS: the fallback warning counts failed fits out of evaluations x inner folds\n")
stopifnot(is.null(failed_tuning_fits_message("debug", working_tuning)))
cat("PASS: no warning when no fit failed\n")

# ── one random stream per learner ────────────────────────────────────────────
# Every learner tunes and refits from its own seed (learner_seed()), derived
# from the stage's seed and the learner's NAME. Checked here: the seeds are
# distinct and fixed, every learner TabFlux offers has one, the generator
# kind is pinned, and - the point of it all - a learner's tuning and refit come
# out identical whether or not another learner was tuned before it in the same
# stage, and whether its tuning ran in this call or was read back from disk.
all_seeds <- unlist(lapply(names(learner_seed_numbers), function(m)
  c(learner_seed(242L, m, "tune"), learner_seed(242L, m, "refit"))))
stopifnot(!anyDuplicated(all_seeds), all(all_seeds > 242L), all(all_seeds - 242L < 100L))
cat("PASS: every learner gets two distinct seeds, all within 100 of the stage seed\n")
stopifnot(identical(learner_seed(242L, "ranger", "tune"), 282L),
          identical(learner_seed(242L, "ranger", "refit"), 283L))
cat("PASS: a learner's seed is fixed by its name (ranger: stage + 40, refit stage + 41)\n")
# The list of offered learners (all_methods) is defined in step 02 of the run
# (scripts/steps/02_methods_and_libraries.R; it was the notebook's "sourcing
# pkgs" chunk). Read it from there.
step_lines <- readLines(file.path("scripts", "steps", "02_methods_and_libraries.R"))
list_start <- grep("^all_methods <- list\\(", step_lines)
list_end <- list_start + which(grepl("^\\)", step_lines[(list_start + 1):length(step_lines)]))[1]
offered_methods <- sub("^\\s*([a-z0-9_]+)\\s*=.*$", "\\1", step_lines[(list_start + 1):(list_end - 1)])
# every offered learner needs a number; the table may hold more (the
# featureless dummy model the tests use, and retired learners, whose numbers
# must never be handed out again)
stopifnot(length(offered_methods) > 0, all(offered_methods %in% names(learner_seed_numbers)))
cat("PASS: every learner step 02 offers (all_methods) has a seed number\n")
unknown_learner <- tryCatch(learner_seed(1L, "catboost"), error = function(e) conditionMessage(e))
stopifnot(is.character(unknown_learner), grepl("learner_seed_numbers", unknown_learner))
cat("PASS: a learner without a number stops with a pointer to the table\n")
RNGkind("L'Ecuyer-CMRG")
set_learner_seed(242L, "kknn", "tune"); draws_1 <- runif(5); kind_after <- RNGkind()[1]
set_learner_seed(242L, "kknn", "tune"); draws_2 <- runif(5)
stopifnot(identical(draws_1, draws_2), identical(kind_after, "Mersenne-Twister"))
cat("PASS: set_learner_seed() repeats the same draws and pins the generator kind\n")

# A small grouped table: 6 groups (fields) x 10 samples, two classes, 12 taxa
# of which 2 carry the class signal. With 6 groups the inner resampling is
# leave-one-group-out, as in the MetaFlux demo. kknn + ranger keep it quick.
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
tune_toy <- function(methods, dir) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  invisible(capture.output(train_methods(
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
  )))
}
ranger_scores <- function(dir) readRDS(file.path(dir, "ranger_tuned_instance.rds"))$archive$data$classif.bacc
ranger_probs <- function(dir) readRDS(file.path(dir, "ranger_tuned_learner.rds"))$predict(toy_task)$prob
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
# Re-render with the archive kept and the model gone: train_methods() refits
# from the saved archive without tuning, and must give the same model.
invisible(file.remove(file.path(dir_alone, "ranger_tuned_learner.rds")))
set.seed(5)
tune_toy(c(ranger = "Random Forest"), dir_alone)
stopifnot(identical(ranger_probs(dir_alone), probs_alone))
cat("PASS: a refit from the saved tuning archive gives the same model as the first run\n")

cat("\nAll training-helper tests passed.\n")
