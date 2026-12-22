# End-to-end test of the six R learners (ranger, xgboost, glmnet, kknn, svm,
# mlp): each is built, tuned, refit and asked for predictions on a toy table
# through the helpers of steps 13 (Train models) and 14 (Benchmark), in
# R/tabflux_training_helpers.R. Plain script, no framework.
# Why: a learner that breaks in one of these helpers would otherwise show up
# only in a run. The checks also cover what the refit must get right: budget
# parameters (settings that make a tuning fit cheaper but rougher: number of
# trees, share of rows) at the top of their range, early-stopping values (the
# number of xgboost rounds or mlp epochs, i.e. training passes, reached before
# the score on held-back rows stopped improving) at the inner folds' value, the
# learner asked for and not a majority-class model, valid probabilities, and a
# class-prior correction (probability divided by class frequency) that changes
# the labels only.
# TabPFN is left out: it needs the Python environment, a licence token
# (TABPFN_TOKEN) and the model weights, none of which belong in a unit test.
# Kept small on purpose: 4 settings drawn at random on two fixed splits, not
# each learner's own tuner, stopping rule and inner folds; no filter, no
# class balancing, one thread.
#
# Run from the repository root with the R packages of the TabFlux image
# (torch included, for mlp), or inside the image as CI does
# (.github/workflows/ci.yml):
#   Rscript tests/test_all_learners.R
#   docker run --rm -v "$PWD:/work" ghcr.io/ilivius/tabflux:1.7.0 Rscript tests/test_all_learners.R
# Output: one PASS line for the fixed folds, one per learner and tuning mode
# (it stands for all of that learner's checks and adds its balanced accuracy
# on the training rows), and one for the row-subsample check. No SKIP: a
# failed check stops the script with an error (non-zero exit status).
# Learners run in the order of METHODS, fast tuning first, so the last PASS
# line shows how far the test got.

# The mlr3 packages the training helpers call (step 02 attaches them in a
# run). mlr3torch provides the MLP and, through torch, the %>% pipe that
# get_training_task_stats() uses. mlr3 and bbotk (the optimiser behind
# mlr3tuning) log only warnings and errors: tuning prints no line per fit.
suppressMessages({
  library(mlr3); library(mlr3learners); library(mlr3pipelines); library(mlr3tuning)
  library(mlr3hyperband); library(mlr3filters); library(mlr3torch); library(paradox); library(data.table)
})
lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("warn")
source(file.path("R", "tabflux_config_helpers.R"))   # report_note() / report_warning(), used by the helpers below
source(file.path("R", "tabflux_training_helpers.R"))

# Toy data: a grouped three-class task shaped like a small taxa table.
#   - 300 samples in 15 studies of 20. "group" gets mlr3's group role, as in
#     a run with dataset.group set: it is not a feature, and the 20 %
#     validation slice of xgboost and mlp holds whole studies. The inner
#     splits below keep studies whole because they are built from study
#     names; a custom split ignores the role.
#   - 60 taxa with values like log10 relative abundances: normal around -3
#     (sd 1), capped at 0. Taxa t01-t06 carry the signal: their mean rises by
#     0.9 per class (a -2.1, b -1.2, c -0.3); the other 54 are noise.
# set.seed(42): the same table on every run.
set.seed(42)
n_per_group <- 20L; n_groups <- 15L; n_feat <- 60L
n <- n_per_group * n_groups
group <- rep(sprintf("study%02d", seq_len(n_groups)), each = n_per_group)
# Each study holds one class; the classes are unbalanced and each spans
# several studies: studies 01-07 are class a, 08-11 b, 12-15 c (140 : 80 : 80
# samples).
class_of_study <- c(rep("a", 7), rep("b", 4), rep("c", 4))
target <- factor(class_of_study[as.integer(sub("study", "", group))], levels = c("a", "b", "c"))
tab <- data.table(target = target, group = group)
for (j in seq_len(n_feat)) {
  shift <- if (j <= 6) as.numeric(target) * 0.9 else 0          # signal in t01-t06 only
  tab[[sprintf("t%02d", j)]] <- round(pmin(0, rnorm(n, -3 + shift, 1)), 3)
}
task <- as_task_classif(tab, target = "target", id = "toy")
task$set_col_roles("group", "group")
# The preprocessing graph step 10 builds for preprocessing.filtering: minimal:
# robustify (impute, encode, drop constant columns), every column to decimals,
# then each taxon centred and scaled.
preproc <- ppl("robustify") %>>%
  po("colapply", applicator = as.numeric, affect_columns = selector_type(c("integer", "logical", "numeric"))) %>>%
  po("scale", center = TRUE)

# The learners under test: short id (as in methods.pick) = label. The helpers
# use only the ids.
METHODS <- c(ranger = "Random Forest", xgboost = "XGBoost", glmnet = "glmnet",
             kknn = "kknn", svm = "SVM", mlp = "MLP")
# Rarest class, taxa and sample counts, as a run hands them to
# get_learner_search_params(); it bounds kknn's k by the rarest class and the
# sample count.
stats <- get_training_task_stats(task)

# The inner folds: two fixed train/test splits over whole studies. Each holds
# out four studies (two of class a, one of b, one of c), so both training
# parts keep all three classes. A random grouped split can hold out every
# study of a class at once; that fold then cannot learn the class: ranger,
# kknn, svm and xgboost never predict it, glmnet stops with an error. That is
# a property of the split, not of the learner, so the split is fixed here; in
# a run, train_methods() warns about such folds
# (report_inner_folds_without_class(), tested in tests/test_training_helpers.R).
fold_test_studies <- list(c("study01", "study02", "study08", "study12"),
                          c("study03", "study04", "study09", "study13"))
# Row numbers of the samples from the given studies.
rows_of <- function(st) which(group %in% st)
# Training part of each split = every row outside its held-out studies.
inner <- rsmp("custom")
inner$instantiate(task,
                  train_sets = lapply(fold_test_studies, function(st) setdiff(seq_len(n), rows_of(st))),
                  test_sets  = lapply(fold_test_studies, rows_of))
# The premise of every check below: both training parts hold all three classes.
for (k in seq_len(inner$iters)) {
  seen <- unique(as.character(task$data(rows = inner$train_set(k), cols = "target")[[1]]))
  stopifnot(setequal(seen, task$class_names))
}
cat("PASS: both folds train on all three classes\n")

# Each learner, once with fast tuning and once with full tuning. Fast tuning
# gives glmnet, kknn and svm a row-subsample step in the graph, with its share
# of rows (subsample.frac) as a budget; ranger's number of trees is a budget in
# both modes. (A run turns fast tuning off below 500 samples or 25 taxa, step
# 09; both modes are tested here anyway.)
for (fast in c(TRUE, FALSE)) {
  for (m in names(METHODS)) {
    label <- sprintf("%s (%s tuning)", m, if (fast) "fast" else "full")
    # Build the learner as step 13 does, then go through the helpers that
    # train_methods() calls: prepare it (xgboost: early stopping on the
    # multi-class log-loss), put it behind the preprocessing graph, and
    # configure the whole pipeline (20 % validation slice for xgboost and mlp,
    # one thread, learner_fallback = FALSE: no majority-class stand-in, so a
    # failed fit stops the test).
    built <- build_classification_learners(methods = setNames(METHODS[m], m), num_jobs = 1L, seed = 1L)
    lrn_m <- prepare_method_learner(m, built$learners[[m]]$clone(deep = TRUE), c("mlogloss"))
    graph <- build_training_graph(m, lrn_m, preproc$clone(deep = TRUE), fast)
    gl <- configure_final_learner(as_learner(graph), m, num_threads = 1L, num_jobs = 1L, learner_fallback = FALSE)

    # The learner's search ranges in this mode.
    sp <- get_learner_search_params(m, fast_tuning = fast, num_feat = stats$num_feat, num_obs = stats$num_obs,
                                    min_count = stats$min_count)
    ss <- do.call(ps, sp)
    # Tune on the two measures a run uses: balanced accuracy under the
    # class-prior correction (evaluation.prior_correction: true) and log-loss.
    # Random search, 4 settings, one at a time. store_benchmark_result keeps
    # each setting's resampling results (its parameter values and its
    # predictions on the two inner folds, not the fitted models); the refit
    # below reads the chosen setting's full parameter list from them.
    inst <- ti(task, gl, inner$clone(deep = TRUE), tuning_measures(c("classif.bacc", "classif.logloss"), prior_correction = TRUE),
               trm("evals", n_evals = 4L), search_space = ss, store_benchmark_result = TRUE)
    tnr("random_search", batch_size = 1L)$optimize(inst)

    # No tuning fit may have failed. Without the stand-in a failure already
    # stops the test; the error count in the tuning archive is a second guard.
    n_err <- tryCatch(sum(inst$archive$data$errors, na.rm = TRUE), error = function(e) 0L)
    stopifnot(isTRUE(n_err == 0))

    # Refit as train_methods() does. The setting is the first on the Pareto
    # front (the settings that no other setting beats on one measure while
    # matching or beating it on the other); a run picks among them by
    # execution.tuning_selection. Each budget parameter goes to the top of its
    # range: the tuner may have scored the setting at a low budget (fewer
    # trees, a share of the rows), which the final model must not keep.
    front <- as.data.frame(inst$archive$best())
    pars <- inst$archive$learner_param_vals(uhash = front$uhash[1])
    for (b in intersect(ss$ids(tags = "budget"), names(pars))) {
      top <- ss$upper[[b]]
      if (identical(ss$class[[b]], "ParamInt")) top <- as.integer(top)
      pars[[b]] <- top
    }
    # An early-stopping value (xgboost's nrounds, mlp's epochs) is the inner
    # folds' mean, kept in the archive's internal_tuned_values: put it in.
    # mlp's early stopping is also switched off directly (patience 0, no
    # validation measures), as train_methods() does, so the refit trains
    # exactly the tuned number of epochs.
    tuned <- if ("internal_tuned_values" %in% names(front)) front$internal_tuned_values[[1]] else NULL
    if (length(tuned)) {
      pars[names(tuned)] <- tuned
      for (pn in c("patience", "measures_valid")) {
        id <- paste0("classif.", m, ".", pn)
        if (id %in% gl$param_set$ids()) pars[[id]] <- if (pn == "patience") 0L else list()
      }
    }
    gl$param_set$values <- pars
    # No validation slice and no early stopping in the refit: it uses every
    # row and trains exactly the tuned number of rounds or epochs.
    if (length(tuned)) {
      set_validate(gl, NULL)
      try(gl$param_set$disable_internal_tuning(names(tuned)), silent = TRUE)
    }
    gl$train(task)

    # Check: each early-stopping value reached the refit as the inner folds'
    # value, not as the cap it was searched under (nrounds 1,000, epochs 200).
    if (length(tuned)) {
      for (id in names(tuned)) stopifnot(isTRUE(all.equal(gl$param_set$values[[id]], tuned[[id]])))
    }

    # Check: every budget is at the top of its range, and subsample.frac is 1:
    # the final model is fitted on every row.
    for (b in intersect(ss$ids(tags = "budget"), names(gl$param_set$values))) {
      stopifnot(isTRUE(all.equal(gl$param_set$values[[b]], if (identical(ss$class[[b]], "ParamInt")) as.integer(ss$upper[[b]]) else ss$upper[[b]])))
    }
    if ("subsample.frac" %in% names(gl$param_set$values)) {
      stopifnot(isTRUE(all.equal(gl$param_set$values$subsample.frac, 1)))
    }

    # Check: the learner step of the fitted pipeline is the learner asked for
    # and holds a fitted model. Its type alone cannot tell: the step keeps the
    # learner's type even when the fit failed and the majority-class stand-in
    # answered, whether the stand-in sits behind the whole pipeline or is the
    # learner's own fallback. In both cases $model is NULL, so that is what is
    # checked. A wrong step id gives NULL for the whole step, checked first
    # so that it fails on its own. (With learner_fallback = FALSE, as here, a
    # failed fit already stops the test earlier.)
    fitted <- gl$graph_model$pipeops[[paste0("classif.", m)]]$learner_model
    stopifnot(!is.null(fitted),
              !is.null(fitted$model),
              !inherits(fitted, "LearnerClassifFeatureless"))

    # Predict the training rows. Check the class-prior correction: each label
    # is the class with the largest probability divided by its share of the
    # training rows (a tie goes to the first class), and the probabilities
    # stay unchanged.
    pred <- gl$predict(task)
    raw <- pred$prob
    pred <- apply_prior_correction(pred, task$truth())
    pri <- prop.table(table(task$truth()))[colnames(raw)]
    stopifnot(identical(as.character(pred$response),
                        colnames(raw)[max.col(sweep(raw, 2, as.numeric(pri), "/"), ties.method = "first")]),
              isTRUE(all.equal(pred$prob, raw)))
    # Check the probabilities: one row per sample, one column per class, all
    # finite, each row summing to 1.
    stopifnot(inherits(pred, "PredictionClassif"),
              !is.null(pred$prob), nrow(pred$prob) == task$nrow,
              all(is.finite(pred$prob)),
              all(abs(rowSums(pred$prob) - 1) < 1e-6),
              identical(sort(colnames(pred$prob)), sort(task$class_names)))
    # bacc on the training rows: a sign of life, not a score.
    cat(sprintf("PASS: %-26s bacc %.2f\n", label, pred$score(msr("classif.bacc"))))
  }
}

# The row-subsample budget. In a run with fast tuning, glmnet, kknn and svm
# are tuned by successive halving: many settings are fitted on 10 % of the
# training rows, the better half is kept and the share doubled, up to 80 %
# (only the refit uses all rows). That share must be drawn as rows,
# stratified by class. By default po("subsample") draws whole studies on a
# grouped task: a few studies, often of a single class, on which the
# low-budget scores cannot rank the settings. Checked on the subsample step
# build_training_graph() builds (use_groups = FALSE, stratify = TRUE), at 20 %
# of the rows. The step is taken from a glmnet graph with fast tuning, and its
# two settings are checked by name: a 20 % draw of this toy table keeps all
# three classes even without stratification, so the draw alone would not
# notice a lost stratify = TRUE. A copy (clone) is changed, not the graph.
subsample_graph <- build_training_graph("glmnet", lrn("classif.featureless"), po("nop"), fast_tuning = TRUE)
stopifnot("subsample" %in% subsample_graph$ids())
sub <- subsample_graph$pipeops$subsample$clone(deep = TRUE)
stopifnot(isFALSE(sub$param_set$values$use_groups),
          isTRUE(sub$param_set$values$stratify))
sub$param_set$values$frac <- 0.2
small <- sub$train(list(task))[[1]]
stopifnot(length(unique(small$data(cols = small$target_names)[[1]])) == length(task$class_names))
cat("PASS: the row-subsample budget keeps every class\n")

# Printed only when every check above passed.
cat("\nAll learner tests passed.\n")
