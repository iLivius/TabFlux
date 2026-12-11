# Tests for R/tabflux_prediction_helpers.R — plain script, no framework.
# Run from the repository root inside the tabflux-r environment:
#   Rscript tests/test_prediction_helpers.R
# Checks, on a toy grouped task with a deterministic learner:
#   1. pooling the outer folds gives one prediction per sample (cv/lodo) and
#      keeps repeats (repeated_cv);
#   2. the per-sample table carries names, groups and a correct match flag;
#   3. bootstrap intervals contain the point estimate and have the right shape;
#   4. summarise_prediction_set() returns benchmark-shaped metrics, a ci table,
#      per-group rows with n, and consistent sample counts;
#   5. fold_metric_spread(), ROC and calibration points, and both plots.
# Then the per-class recall table, and the helpers of the feature importance
# (step 19): the stored reference predictions, the seeds per SHAP sample, the
# reuse of saved SHAP values, the functions handed to iml and to the worker
# processes, and with_importance_workers(), which stops the importance's
# worker processes however their work ends (error and interrupt included)
# and starts each of them with one thread for data.table,
# importance_worker_count(), which keeps their number to the cores, and the
# size limit for what a worker may receive (shap_fits_in_workers() and the
# message with_importance_workers() gives when future refuses).
suppressMessages({
  library(mlr3); library(mlr3learners); library(mlr3pipelines); library(data.table); library(dplyr); library(tidyr)
})
lgr::get_logger("mlr3")$set_threshold("off")
source(file.path("R", "tabflux_config_helpers.R"))   # report_note() / report_warning(), used by the helpers below
source(file.path("R", "tabflux_scoring_helpers.R"))
source(file.path("R", "tabflux_evaluation_helpers.R"))
source(file.path("R", "tabflux_prediction_helpers.R"))
source(file.path("R", "tabflux_training_helpers.R"))   # stand_in_log_messages, for build_predict_probabilities()
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

# ── toy data: 4 sites, binary target with signal ─────────────────────────────
set.seed(3)
n_per <- c(siteA = 30, siteB = 24, siteC = 18, siteD = 12)
dt <- data.table(
  x1 = rnorm(sum(n_per)), x2 = rnorm(sum(n_per)),
  target = factor(sample(c("case", "control"), sum(n_per), TRUE), levels = c("case", "control")),
  lodo = factor(rep(names(n_per), times = n_per))
)
dt$x1 <- dt$x1 + ifelse(dt$target == "case", 1.5, 0)
backend <- as_data_backend(dt, primary_key = seq_len(nrow(dt)))
task <- as_task_classif(backend, target = "target", id = "toy")
task$set_col_roles("lodo", "group"); task$col_roles$feature <- setdiff(task$col_roles$feature, "lodo")
task$positive <- "case"
sample_lookup <- data.frame(row_id = seq_len(nrow(dt)), Sample = sprintf("s%03d", seq_len(nrow(dt))))
group_lookup <- setNames(as.character(dt$lodo), as.character(seq_len(nrow(dt))))
measures <- c("classif.acc", "classif.bacc", "classif.auc", "classif.logloss")

# outer results as run_outer_evaluation() produces them (nested = FALSE path)
learner <- lrn("classif.kknn", predict_type = "prob", k = 7)
make_results <- function(resampling) {
  resampling$instantiate(task)
  rows <- lapply(seq_len(resampling$iters), function(i) {
    l <- learner$clone(deep = TRUE)$train(task$clone(deep = TRUE)$filter(resampling$train_set(i)))
    data.table(learner_id = "kknn", task_id = "toy", resampling_id = resampling$id, iteration = i,
               prediction = list(l$predict(task$clone(deep = TRUE)$filter(resampling$test_set(i)))),
               resampling = list(resampling))   # the loop keeps it for the group lookup
  })
  rbindlist(rows)
}
res_lodo <- make_results(rsmp("loo"))
res_rep <- make_results(rsmp("repeated_cv", folds = 2, repeats = 3))

# ── 1. pooling ───────────────────────────────────────────────────────────────
pooled <- pool_outer_predictions(res_lodo, "kknn")
ok("pooled lodo prediction covers every sample once",
   inherits(pooled, "PredictionClassif") && setequal(pooled$row_ids, task$row_ids) && !anyDuplicated(pooled$row_ids))
pooled_rep <- pool_outer_predictions(res_rep, "kknn")
ok("pooled repeated_cv keeps one prediction per repeat", length(pooled_rep$row_ids) == 3 * task$nrow)
ok("unknown learner refused", inherits(try(pool_outer_predictions(res_lodo, "nope"), silent = TRUE), "try-error"))

# ── 2. per-sample table ──────────────────────────────────────────────────────
tab <- prediction_sample_table(pooled, "kknn", sample_lookup, group_lookup)
ok("sample table has names, groups, probabilities and match",
   all(c("method", "row_id", "Sample", "group", "truth", "response", "prob.case", "prob.control", "match") %in% names(tab)) &&
     all(tab$Sample == sample_lookup$Sample[tab$row_id]) && all(tab$group == group_lookup[as.character(tab$row_id)]) &&
     identical(tab$match, tab$truth == tab$response))

# ── 3. bootstrap ─────────────────────────────────────────────────────────────
ci <- bootstrap_prediction_metrics(pooled, measures, n_boot = 200, seed = 1)
ok("bootstrap: one row per measure, interval brackets the estimate",
   nrow(ci) == length(measures) && all(ci$ci_low <= ci$estimate + 1e-8) && all(ci$ci_high >= ci$estimate - 1e-8))
bounded <- ci$metric %in% c("classif.acc", "classif.bacc", "classif.auc")   # logloss is unbounded
ok("bootstrap: bounded metrics stay inside [0,1] with a non-trivial interval",
   all(ci$ci_low[bounded] >= 0 & ci$ci_high[bounded] <= 1) && all(ci$ci_high[bounded] - ci$ci_low[bounded] < 1))
ok("bootstrap: repeatable with the same seed",
   isTRUE(all.equal(ci, bootstrap_prediction_metrics(pooled, measures, n_boot = 200, seed = 1))))

# ── 4. summary of a prediction set ───────────────────────────────────────────
s <- summarise_prediction_set(list(kknn = pooled), measures, sample_lookup, group_lookup,
                              n_boot = 100, seed = 1, positive_class = "case")
ok("metrics table is benchmark-shaped with readable names and n",
   nrow(s$metrics) == 1 && all(c("method", "learner_id", "n", "accuracy", "balanced accuracy", "auc", "logloss") %in% names(s$metrics)) &&
     s$metrics$n == task$nrow && s$metrics$method == "K-Nearest Neighbor")
ok("ci table is long with readable metric names", nrow(s$ci) == length(measures) && "balanced accuracy" %in% s$ci$metric)
ok("per-group rows: one per site with its n",
   nrow(s$by_group) == 4 && setequal(s$by_group$group, names(n_per)) &&
     all(s$by_group$n[match(names(n_per), s$by_group$group)] == n_per))
ok("samples table stacked per method", nrow(s$samples) == task$nrow && all(s$samples$method == "kknn"))
s0 <- summarise_prediction_set(list(kknn = pooled), measures, n_boot = 0)
ok("n_boot = 0 skips the interval and groups", is.null(s0$ci) && is.null(s0$by_group))

# ── 5. spread, curves, plots ─────────────────────────────────────────────────
fold_metrics <- collect_benchmark_scores(res_lodo, lapply(measures, msr), task = task,
                                         positive_class = "case", group_lookup = group_lookup)
fold_metrics$method <- recode_method_labels(fold_metrics$learner_id)
fold_metrics <- dplyr::rename_with(fold_metrics, label_measure_name)
sp <- fold_metric_spread(fold_metrics)
ok("fold spread: one row per method x metric with n_folds = sites",
   nrow(sp) == length(measures) && all(sp$n_folds == 4) && all(c("mean", "sd") %in% names(sp)))
roc <- roc_curve_points(pooled, "case")
ok("ROC runs from (0,0) to (1,1) and is monotone",
   roc$fpr[1] == 0 && roc$tpr[1] == 0 && tail(roc$fpr, 1) == 1 && tail(roc$tpr, 1) == 1 && !is.unsorted(roc$tpr))
rf <- roc_curves_by_fold(res_lodo, "kknn", "case")
ok("ROC by fold: 4 folds + pooled", setequal(unique(rf$fold), c("1", "2", "3", "4", "pooled")))
cal <- calibration_curve_points(pooled, "case", bins = 5)
ok("calibration bins are within [0,1] and sum to n", all(cal$obs_frac >= 0 & cal$obs_frac <= 1) && sum(cal$n) == task$nrow)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  p <- plot_prediction_by_class(s$samples, class_levels = c("case", "control"), title = "toy")
  ok("right/wrong plot is a ggplot", inherits(p, "ggplot"))
  bench_df <- s$metrics   # any benchmark-shaped table works for the plot
  d <- plot_dumbbell(bench_df, sp, s$metrics, s$ci, test_label = "Internal test")
  ok("dumbbell returns two ggplots", inherits(d$by_method, "ggplot") && inherits(d$by_metric, "ggplot"))
  d0 <- plot_dumbbell(bench_df, sp, s$metrics, NULL, test_label = "External test")
  ok("dumbbell works without a ci table", inherits(d0$by_metric, "ggplot"))
}
# ── per_class_recall_table(): the benchmark number taken apart ───────────────
# Hand-built table with a known answer: method A gets every "case" and half the
# "control"s (recall 1.0 / 0.5); method B is the lazy majority-class predictor
# that never says "control" at all (1.0 / 0.0). Balanced accuracy is the mean
# of each recall column, which is what the last row must show.
pc <- data.frame(
  method = rep(c("ranger", "tabpfn"), each = 6),
  truth = rep(c(rep("case", 4), rep("control", 2)), 2),
  response = c("case", "case", "case", "case", "control", "case",
               "case", "case", "case", "case", "case", "case"),
  stringsAsFactors = FALSE
)
tab <- per_class_recall_table(pc)
stopifnot(nrow(tab) == 3, tab$class[nrow(tab)] == "mean (= balanced accuracy)")
cat("PASS: per_class_recall_table returns one row per class plus a mean row\n")
stopifnot(identical(tab$n[tab$class == "case"], 4L), identical(tab$n[tab$class == "control"], 2L))
cat("PASS: class sizes are counted once, not once per method\n")
rf <- tab[["Random Forest"]]; tp <- tab[["TabPFN"]]
stopifnot(rf[tab$class == "control"] == 0.5, tp[tab$class == "control"] == 0)
cat("PASS: recall per class and method is correct, including a never-predicted class\n")
stopifnot(abs(rf[nrow(tab)] - 0.75) < 1e-9, abs(tp[nrow(tab)] - 0.5) < 1e-9)
cat("PASS: the mean row equals balanced accuracy for each method\n")
# The reference method is the better one (ranger here), so the confusion column
# describes it: its one wrong "control" was called "case".
stopifnot(grepl("Random Forest", tab$confused_with[nrow(tab)]),
          tab$confused_with[tab$class == "control"] == "case",
          tab$confused_with[tab$class == "case"] == "-")
cat("PASS: confusions come from the best method, '-' when a class is never missed\n")
# Unlabelled rows (external controls) must not count as misses.
pc_na <- rbind(pc, data.frame(method = "ranger", truth = NA_character_, response = "case"))
stopifnot(identical(per_class_recall_table(pc_na)$n, per_class_recall_table(pc)$n))
cat("PASS: rows without a truth label are dropped\n")
stopifnot(is.null(per_class_recall_table(pc[0, ])), is.null(per_class_recall_table(NULL)))
cat("PASS: an empty or missing table gives NULL instead of failing\n")

# ── cache_reference_predictions(): fewer model calls, identical SHAP values ───
# The importance chunk wraps its prediction function so that iml's repeated
# requests (the explained sample, and the whole background table, asked again
# for every sample) come from one stored prediction. The claim to test: the
# Shapley values do not change, and the model is called once per explained
# sample plus once for the stored table, instead of three times per sample.
# A plain function stands in for the model: it counts its calls and returns
# probabilities that depend on the features, so wrong reuse would change phi.
suppressMessages(library(iml))
set.seed(11)
toy_x <- data.frame(a = rnorm(25), b = rnorm(25), c = rnorm(25))
toy_y <- factor(ifelse(toy_x$a + 0.5 * toy_x$b > 0, "yes", "no"))
model_calls <- 0L
toy_predict <- function(model, newdata) {
  model_calls <<- model_calls + 1L
  p_yes <- plogis(2 * newdata$a + newdata$b - 0.5 * newdata$c)
  data.frame(no = 1 - p_yes, yes = p_yes)
}
explain <- function(predict_fun, rows) {
  predictor <- Predictor$new(model = list(), data = toy_x, y = toy_y,
                             predict.function = predict_fun, type = "prob")
  set.seed(5)   # the same random feature combinations for both versions
  do.call(rbind, lapply(rows, function(i) {
    Shapley$new(predictor, x.interest = toy_x[i, , drop = FALSE], sample.size = 20)$results
  }))
}
explained_rows <- c(2, 9, 17)
model_calls <- 0L
phi_plain <- explain(toy_predict, explained_rows)
calls_plain <- model_calls
cached_predict <- cache_reference_predictions(toy_predict, toy_x)
model_calls <- 0L
phi_cached <- explain(cached_predict, explained_rows)
calls_cached <- model_calls
stopifnot(identical(phi_plain$phi, phi_cached$phi), identical(phi_plain$feature, phi_cached$feature))
cat("PASS: Shapley values are identical with and without the stored predictions\n")
counter <- attr(cached_predict, "counter")
stopifnot(calls_cached == counter$model_calls,
          calls_cached <= length(explained_rows) + 2L,   # one per sample, the stored table, at most one set-up call by iml
          calls_cached < calls_plain,
          counter$reused_calls >= 2L * length(explained_rows) - 1L)
cat(sprintf("PASS: %d model calls instead of %d for %d explained samples\n",
            calls_cached, calls_plain, length(explained_rows)))
# Data that is not the reference, or a row that is not one of its rows, must
# still reach the model.
model_calls <- 0L
shuffled <- toy_x[c(2, 1, 3:25), ]
invisible(cached_predict(list(), shuffled))
invisible(cached_predict(list(), data.frame(a = 9, b = 9, c = 9)))
stopifnot(model_calls == 2L)
cat("PASS: other data and unknown rows still go to the model\n")

# ── stored_reference_prediction(): the stored table, made before the loop ────
# The importance chunk asks for the stored predictions before the first
# explained sample, so they exist before any sample's seed is set, and uses
# them to recognise the model. That is one model call, counted as one; a
# later request for the whole table is then answered from the store.
expected_prob <- toy_predict(list(), toy_x)
fresh_cached <- cache_reference_predictions(toy_predict, toy_x)
model_calls <- 0L
stored <- stored_reference_prediction(fresh_cached, list())
again <- fresh_cached(list(), toy_x)
fresh_counter <- attr(fresh_cached, "counter")
stopifnot(model_calls == 1L, fresh_counter$model_calls == 1L, fresh_counter$reused_calls == 1L,
          identical(stored, again), identical(stored, expected_prob))
cat("PASS: stored_reference_prediction() predicts the reference once; later requests reuse it\n")

# ── one seed per explained sample ────────────────────────────────────────────
# The importance chunk restarts the generator before every explained sample
# (run seed + 400 + its row id), after making the stored table. The claim: a
# sample's Shapley values then depend on that sample only, not on which other
# samples are explained or in which order. The same steps as the chunk, on
# the toy model.
seeded_phi <- function(rows) {
  cached <- cache_reference_predictions(toy_predict, toy_x)
  predictor <- Predictor$new(model = list(), data = toy_x, y = toy_y,
                             predict.function = cached, type = "prob")
  invisible(stored_reference_prediction(cached, list()))
  do.call(rbind, lapply(rows, function(i) {
    set.seed(42L + 400L + i, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    res <- Shapley$new(predictor, x.interest = toy_x[i, , drop = FALSE], sample.size = 20)$results
    res$row <- i
    res
  }))
}
three_rows <- seeded_phi(c(2L, 9L, 17L))
row_17_alone <- seeded_phi(17L)
reordered <- seeded_phi(c(17L, 2L))
stopifnot(identical(three_rows$phi[three_rows$row == 17L], row_17_alone$phi),
          identical(three_rows$phi[three_rows$row == 2L], reordered$phi[reordered$row == 2L]))
cat("PASS: with one seed per sample, a sample's Shapley values do not depend on the other samples or their order\n")

# ── saved_shap_matches(): when saved SHAP values may be reused ───────────────
# Reuse only when every input is identical and the model predicts the same
# probabilities on the background table (up to rounding noise, 1e-6).
shap_inputs <- list(shap_code_version = 1L, method = "ranger", iml_version = "0.11.4",
                    background = matrix(c(1, 2, 3, 4), 2, dimnames = list(NULL, c("a", "b"))),
                    explained_rows = c(3L, 7L), sample_size = 25, seed = 42L)
ref_prob <- data.frame(Diseased = c(0.2, 0.7), Healthy = c(0.8, 0.3))
saved <- list(inputs = shap_inputs, reference_prob = ref_prob, shap_all = data.frame(phi = 1))
stopifnot(isTRUE(saved_shap_matches(saved, shap_inputs, ref_prob)))
cat("PASS: same inputs, same probabilities: reuse\n")
stopifnot(isTRUE(saved_shap_matches(saved, shap_inputs, ref_prob + 1e-9)))
cat("PASS: probabilities that differ by rounding noise (1e-9): reuse\n")
stopifnot(isFALSE(saved_shap_matches(saved, shap_inputs, ref_prob + 1e-3)))
cat("PASS: a model that predicts differently (1e-3): compute again\n")
changes <- list(list(sample_size = 50), list(seed = 43L), list(explained_rows = c(3L, 8L)),
                list(iml_version = "0.11.5"), list(shap_code_version = 2L), list(method = "tabpfn"))
for (change in changes) {
  stopifnot(isFALSE(saved_shap_matches(saved, utils::modifyList(shap_inputs, change), ref_prob)))
}
other_background <- shap_inputs
other_background$background[1, 1] <- 1.5
stopifnot(isFALSE(saved_shap_matches(saved, other_background, ref_prob)))
cat("PASS: any changed input (sample size, seed, rows, iml, code version, method, background): compute again\n")
swapped <- ref_prob[, c("Healthy", "Diseased")]
stopifnot(isFALSE(saved_shap_matches(NULL, shap_inputs, ref_prob)),
          isFALSE(saved_shap_matches(saved, shap_inputs, swapped)),
          isFALSE(saved_shap_matches(saved, shap_inputs, ref_prob[1, , drop = FALSE])))
cat("PASS: no saved file, other class columns or another number of rows: compute again\n")

# ── shap_model_identity(): models that predict their training samples alike ──
# Two kknn models, k = 1 and k = 5, on two classes that sit far apart: both
# predict every training sample with certainty, so their probabilities on the
# training samples are the same, yet they are different models with different
# SHAP values. Their settings tell them apart. Also checked: a model's identity
# is the same after saving and reading it back (or a plain re-render could
# never reuse saved values), and settings that are functions are left out.
set.seed(11)
far_apart <- data.table(
  x1 = c(rnorm(20, mean = 0), rnorm(20, mean = 20)),
  x2 = c(rnorm(20, mean = 0), rnorm(20, mean = 20)),
  target = factor(rep(c("case", "control"), each = 20))
)
task_far <- as_task_classif(far_apart, target = "target", id = "far")
# a pipeline like TabFlux's: a step with a function as a setting, then the learner
make_kknn <- function(k) {
  graph <- po("colapply", applicator = as.numeric) %>>% lrn("classif.kknn", predict_type = "prob", k = k)
  as_learner(graph)$train(task_far)
}
kknn_1 <- make_kknn(1L)
kknn_5 <- make_kknn(5L)
prob_1 <- as.data.frame(kknn_1$predict(task_far)$prob)
prob_5 <- as.data.frame(kknn_5$predict(task_far)$prob)
inputs_no_identity <- list(shap_code_version = 1L, method = "kknn", iml_version = "0.11.4",
                           background = as.matrix(far_apart[, c("x1", "x2")]),
                           training_classes = as.character(far_apart$target),
                           explained_rows = 1:5, sample_size = 25, seed = 42L)
saved_k1 <- list(inputs = inputs_no_identity, reference_prob = prob_1, shap_all = data.frame(phi = 1))
stopifnot(isTRUE(saved_shap_matches(saved_k1, inputs_no_identity, prob_5)))   # the gap: probabilities alone match
inputs_k1 <- c(inputs_no_identity, list(model_identity = shap_model_identity(kknn_1)))
inputs_k5 <- c(inputs_no_identity, list(model_identity = shap_model_identity(kknn_5)))
saved_k1 <- list(inputs = inputs_k1, reference_prob = prob_1, shap_all = data.frame(phi = 1))
stopifnot(isFALSE(saved_shap_matches(saved_k1, inputs_k5, prob_5)),
          isTRUE(saved_shap_matches(saved_k1, inputs_k1, prob_1)))
cat("PASS: kknn k = 1 and k = 5 predict their training samples alike; their settings tell them apart\n")
rds_file <- tempfile(fileext = ".rds")
saveRDS(kknn_1, rds_file)
identity_before <- shap_model_identity(kknn_1)
identity_after  <- shap_model_identity(readRDS(rds_file))
stopifnot(identical(identity_before, identity_after),
          identical(identity_before$settings$classif.kknn.k, 1L),
          !"colapply.applicator" %in% names(identity_before$settings),
          "kknn" %in% names(identity_before$packages),
          !anyNA(identity_before$packages))
cat("PASS: a model's identity is the same after saving and reading it back; function settings are left out\n")
# A filter step in front of the learner (preprocessing.filtering: infogain or
# varcor) lists only mlr3pipelines as its package, yet the filter package
# decides which taxa the model keeps: its version must be in the identity too.
# The variance filter stands in for both (mlr3filters, scored with stats).
filtered_kknn <- as_learner(
  po("filter", filter = mlr3filters::flt("variance"), filter.nfeat = 1) %>>%
    lrn("classif.kknn", predict_type = "prob", k = 1L)
)$train(task_far)
filtered_identity <- shap_model_identity(filtered_kknn)
stopifnot(!"mlr3filters" %in% filtered_kknn$packages,
          "mlr3filters" %in% names(filtered_identity$packages),
          !"mlr3filters" %in% names(identity_before$packages))
cat("PASS: the identity names the filter step's package, which mlr3 leaves out\n")

# ── build_predict_probabilities(): the function iml calls, in any R process ──
# Step 19 hands iml a function that turns iml's plain data frame into an mlr3
# task and returns the model's class probabilities. iml's permutation
# importance (FeatureImp) spreads its work over worker R processes (through
# the future package, which runs R code in parallel) and sends them that
# function, the model and the data, but none of the objects of the step's
# workspace, so a function that reads objects from there stops ("object
# 'feature_cols' not found"). The claims: (1) the built function gives the
# model's own
# probabilities, sample by sample; (2) it works in two worker processes, where
# a function that reads its objects from this R session's workspace fails,
# which shows that the check really runs in workers; (3) the importance it
# gives there is the same as in this R session, number for number (each taxon
# draws its shuffles from its own random stream, wherever it runs). On the toy
# grouped task above, with a kknn model, as step 19 builds the inputs.
pi_model <- lrn("classif.kknn", predict_type = "prob", k = 7)$train(task)
pi_feature_cols <- task$feature_names
pi_template <- as.data.frame(task$data()[1, , drop = FALSE])
pi_template$target <- factor(pi_template$target, levels = task$class_names)
pi_predict <- build_predict_probabilities(pi_feature_cols, pi_template, task$class_names, task$col_roles,
                                         stand_in_log_messages)
pi_x <- as.data.frame(task$data(cols = pi_feature_cols))
expected_prob <- as.data.frame(pi_model$predict(task)$prob)
built_prob <- pi_predict(pi_model, pi_x)
stopifnot(identical(names(built_prob), names(expected_prob)),
          isTRUE(all.equal(unname(as.matrix(built_prob)), unname(as.matrix(expected_prob)))))
cat("PASS: build_predict_probabilities() gives the model's own probabilities, sample by sample\n")
# With the stand-in answering for the samples a learner returned without
# probabilities (preprocessing.learner_fallback), mlr3 puts the stand-in's
# rows last; the built function must still give each sample its own row.
# classif.debug leaves half the samples without probabilities, at random: the
# same seed before both predictions gives both the same draws. The reference
# is the same learner without the stand-in, which keeps the samples in order.
debug_with_stand_in <- lrn("classif.debug", predict_type = "prob", predict_missing = 0.5)
debug_with_stand_in$encapsulate("evaluate", fallback = lrn("classif.featureless", predict_type = "prob"))
debug_with_stand_in$train(task)
debug_reference <- lrn("classif.debug", predict_type = "prob", predict_missing = 0.5)$train(task)
set.seed(8); reference_prob <- debug_reference$predict(task)$prob
set.seed(8); built_debug_prob <- as.matrix(pi_predict(debug_with_stand_in, pi_x))
answered <- !is.na(reference_prob[, "case"])
stopifnot(any(!answered),
          isTRUE(all.equal(unname(built_debug_prob[answered, ]), unname(reference_prob[answered, ]))),
          all(abs(built_debug_prob[!answered, "case"] - mean(task$truth() == "case")) < 1e-12))
cat("PASS: when the stand-in answers for samples without probabilities, each sample still gets its own row\n")
permutation_scores <- function(predict_fun) {
  predictor <- Predictor$new(model = pi_model, data = pi_x, y = task$truth(),
                             predict.function = predict_fun, type = "prob")
  set.seed(42L + 400L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  tryCatch(FeatureImp$new(predictor, loss = "ce", n.repetitions = 5, compare = "difference")$results,
           error = function(e) e)
}
# Written out here the way the notebook wrote its function in the importance
# chunk, shortened: it reads pi_feature_cols from this R session's workspace.
workspace_predict <- function(model, newdata) {
  newdata <- as.data.frame(newdata)[, pi_feature_cols, drop = FALSE]
  as.data.frame(model$predict_newdata(newdata)$prob)
}
future::plan(future::multisession, workers = 2)
from_workspace <- suppressWarnings(permutation_scores(workspace_predict))   # muffles future.apply's "Caught simpleError" warning
in_workers <- permutation_scores(pi_predict)
future::plan(future::sequential)
in_session <- permutation_scores(pi_predict)
stopifnot(inherits(from_workspace, "error"),
          grepl("pi_feature_cols", conditionMessage(from_workspace), fixed = TRUE))   # the object's name only: R translates the rest of the message
cat("PASS: in two worker processes, a prediction function that reads this R session's workspace fails\n")
stopifnot(is.data.frame(in_workers), identical(in_workers, in_session))
cat("PASS: the built function works there, and the permutation importance is the same as in this R session\n")

# ── build_explain_sample(): SHAP sample by sample, in any R process ──────────
# Step 19 explains the SHAP samples one after another in its own R session,
# or, for the R learners with more than one thread, shares them out to worker
# processes with future.apply::future_lapply(). Both call the function made by
# build_explain_sample(). The claims, on the toy grouped task above with a
# ranger model (ranger draws a random number from R's generator at every
# prediction, so the samples only match if each starts from its own seed):
#   1. in this R session the values are those of the loop step 19 had before,
#      number for number (the loop is written out below as step 19 wrote it);
#   2. in two worker processes, called as step 19 calls them (future.seed =
#      TRUE, future.globals = FALSE, future.packages = loadedNamespaces()),
#      the values are the same again;
#   3. the model calls and repeated requests the samples report, added to the
#      counter as it stood before the samples, give the numbers the old
#      printout gave (the counter after the old loop), on both paths; with
#      workers the counter in this R session does not move, which shows that
#      the samples ran elsewhere.
# The run above that fails in the worker processes on purpose leaves a
# connection to a worker unused; R closes it at its next memory clean-up
# (gc()) and warns "closing unused connection". The clean-up is started
# here, so that the warning comes before the results of this section, not
# among them. It cannot be silenced: R raises it while it cleans up memory,
# where suppressWarnings() does not reach.
invisible(gc())
shap_model <- lrn("classif.ranger", predict_type = "prob", num.trees = 50)
set.seed(21)
shap_model$train(task)
shap_rows <- c(4L, 15L, 33L, 60L, 71L)   # positions in pi_x, like step 19's shap_row_ids
shap_seed <- 42L
# What step 19 builds before its samples: the cached prediction function, the
# iml Predictor and the stored prediction of the whole table.
shap_setup <- function() {
  cached <- cache_reference_predictions(pi_predict, pi_x)
  predictor <- Predictor$new(model = shap_model, data = pi_x, y = task$truth(),
                             predict.function = cached, type = "prob")
  invisible(stored_reference_prediction(cached, shap_model))
  list(cached = cached, predictor = predictor)
}
# 1. The loop step 19 had before (purrr::map_dfr() stacks with dplyr::bind_rows()).
old_setup <- shap_setup()
old_values <- purrr::map_dfr(shap_rows, function(i) {
  set.seed(shap_seed + 400L + task$row_ids[i],
           kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  s <- Shapley$new(old_setup$predictor, x.interest = pi_x[i, , drop = FALSE], sample.size = 20)
  s$results %>% dplyr::mutate(sample_id = i)
})
old_counter <- attr(old_setup$cached, "counter")
# The new way, as step 19 runs it: one entry per sample, stacked, the counts
# added to the counter as it stood before the samples.
explain_with_helper <- function(in_workers) {
  setup <- shap_setup()
  explain_sample <- build_explain_sample(setup$predictor, pi_x, task$row_ids, 20L, shap_seed, setup$cached)
  counter <- attr(setup$cached, "counter")
  calls_before <- counter$model_calls
  reused_before <- counter$reused_calls
  if (in_workers) {
    # As step 19 calls it: future.globals = FALSE, explain_sample carries what
    # it needs.
    per_sample <- future.apply::future_lapply(shap_rows, explain_sample,
                                              future.seed = TRUE, future.globals = FALSE,
                                              future.packages = loadedNamespaces())
  } else {
    per_sample <- lapply(shap_rows, explain_sample)
  }
  results <- list()
  model_calls <- calls_before
  reused_calls <- reused_before
  for (one_sample in per_sample) {
    results[[length(results) + 1L]] <- one_sample$results
    model_calls <- model_calls + one_sample$model_calls
    reused_calls <- reused_calls + one_sample$reused_calls
  }
  list(values = dplyr::bind_rows(results), model_calls = model_calls, reused_calls = reused_calls,
       counter_moved = counter$model_calls != calls_before)
}
helper_in_session <- explain_with_helper(in_workers = FALSE)
future::plan(future::multisession, workers = 2)
helper_in_workers <- explain_with_helper(in_workers = TRUE)
future::plan(future::sequential)
stopifnot(nrow(old_values) == length(shap_rows) * length(pi_feature_cols) * 2L,   # samples x taxa x classes
          identical(helper_in_session$values, old_values))
cat("PASS: build_explain_sample() in this R session gives the values of step 19's former loop, number for number\n")
stopifnot(identical(helper_in_workers$values, helper_in_session$values))
cat("PASS: in two worker processes the SHAP values are the same, number for number\n")
stopifnot(helper_in_session$model_calls == old_counter$model_calls,
          helper_in_session$reused_calls == old_counter$reused_calls,
          helper_in_workers$model_calls == old_counter$model_calls,
          helper_in_workers$reused_calls == old_counter$reused_calls,
          helper_in_session$counter_moved, !helper_in_workers$counter_moved)
cat(sprintf("PASS: the model-call count is the same on both paths (%d calls, %d repeated requests for %d samples); with workers the samples counted elsewhere\n",
            helper_in_workers$model_calls, helper_in_workers$reused_calls, length(shap_rows)))

# ── with_importance_workers(): step 19's workers stop however the work ends ──
# Step 19 runs FeatureImp and the SHAP samples inside with_importance_workers(),
# which starts the worker processes, runs the work and sets future's plan
# back to sequential, which stops them. The claims: (1) the work runs in
# worker processes and its value comes back; afterwards the plan is
# sequential and those processes have ended; (2) the same when the work stops
# with an error, as when a step run by hand stops (before, the plan stayed on
# multisession and the workers kept running in the R session); (3) the same
# when the user interrupts the work (an interrupt signal, as Ctrl-C or the
# editor's stop button sends; future turns it into an error).
# A worker's process id is taken inside the work. On Linux, an ended process
# can linger as a "zombie" (an entry without a running program) until its
# parent collects it; in the container image the test itself is that parent,
# and it does not, so a zombie counts as ended.
process_running <- function(pid) {
  status_file <- file.path("/proc", pid, "status")
  if (dir.exists("/proc")) {
    if (!file.exists(status_file)) return(FALSE)
    state <- grep("^State:", readLines(status_file, warn = FALSE), value = TRUE)
    return(length(state) == 1 && !grepl("zombie", state))
  }
  tools::pskill(pid, 0L)   # signal 0 only asks whether the process exists (macOS)
}
worker_pids <- function() unlist(future.apply::future_lapply(1:2, function(i) Sys.getpid()))
future::plan(future::sequential)
seen <- new.env()
value_back <- with_importance_workers(2L, {
  seen$pids <- worker_pids()
  "done"
})
Sys.sleep(2)   # stopped workers take a moment to exit
stopifnot(identical(value_back, "done"), length(seen$pids) == 2, !any(seen$pids == Sys.getpid()),
          inherits(future::plan(), "sequential"), !any(vapply(seen$pids, process_running, logical(1))))
cat("PASS: with_importance_workers() runs the work in worker processes, returns its value, and stops them\n")
seen$pids <- NULL
stopped <- tryCatch(with_importance_workers(2L, {
  seen$pids <- worker_pids()
  stop("a forced error while the workers are up")
}), error = function(e) conditionMessage(e))
Sys.sleep(2)
stopifnot(identical(stopped, "a forced error while the workers are up"), length(seen$pids) == 2,
          inherits(future::plan(), "sequential"), !any(vapply(seen$pids, process_running, logical(1))))
cat("PASS: when the work stops with an error, the error comes through, the plan is sequential and the workers have stopped\n")
# The interrupt: a forked copy of this R process (parallel::mcparallel())
# waits 5 s, while the workers sleep for a minute, then sends the interrupt.
seen$pids <- NULL
main_pid <- Sys.getpid()
invisible(parallel::mcparallel({ Sys.sleep(5); tools::pskill(main_pid, tools::SIGINT); NULL }, detached = TRUE))
interrupted <- suppressWarnings(tryCatch(with_importance_workers(2L, {
  seen$pids <- worker_pids()
  future.apply::future_lapply(1:2, function(i) Sys.sleep(60))
  "not interrupted"
}), interrupt = function(i) "interrupted", error = function(e) "interrupted"))   # suppressWarnings(): future.apply's "Caught FutureInterruptError"
Sys.sleep(2)
stopifnot(identical(interrupted, "interrupted"), inherits(future::plan(), "sequential"),
          !any(vapply(seen$pids, process_running, logical(1))))
cat("PASS: when the work is interrupted, the plan is sequential and the workers have stopped\n")
# One thread per worker: with_importance_workers() starts each worker with
# OMP_NUM_THREADS and OPENBLAS_NUM_THREADS set to "1", so that data.table
# (which reads OMP_NUM_THREADS when it is loaded) uses one thread there;
# without them, every worker would use half the machine's cores. The claims:
# in a worker both variables are "1" and data.table uses one thread; in this
# R session the two variables and data.table's thread count are the same
# before and after. (On a machine with two cores, data.table uses one thread
# anyway, half the cores; the two variables are checked everywhere.)
threads_here_before <- data.table::getDTthreads()
variables_here_before <- Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"), unset = NA)
in_worker <- with_importance_workers(2L, future::value(future::future(list(
  pid = Sys.getpid(),
  omp = Sys.getenv("OMP_NUM_THREADS"),
  openblas = Sys.getenv("OPENBLAS_NUM_THREADS"),
  dt_threads = data.table::getDTthreads()
))))
stopifnot(in_worker$pid != Sys.getpid(),
          identical(in_worker$omp, "1"), identical(in_worker$openblas, "1"), in_worker$dt_threads == 1,
          data.table::getDTthreads() == threads_here_before,
          identical(Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"), unset = NA), variables_here_before),
          inherits(future::plan(), "sequential"))
cat(sprintf("PASS: the workers start with OMP_NUM_THREADS and OPENBLAS_NUM_THREADS at 1 and run data.table on one thread; this R session keeps its %d\n",
            threads_here_before))

# ── importance_worker_count(): no more worker processes than cores ──────────
# Step 19 takes the number of worker processes for permutation importance and
# for SHAP from importance_worker_count(): num_threads, but no more than the
# cores this R process may use and, for SHAP, no more than the samples to
# explain. Before, permutation importance started num_threads workers, and
# parallelly refuses more than three times as many as the cores, which
# stopped the run. The claims: 32 threads on 4 cores give 4 workers, fewer
# threads than cores are kept, SHAP with 3 samples gets 3 workers; and on a
# process allowed 2 cores (the R option mc.cores, one of the limits
# parallelly reads), num_threads 8 (refused as it is: more than 3 x 2) gives
# workers that start.
stopifnot(importance_worker_count(32, available_cores = 4) == 4L,
          importance_worker_count(2, available_cores = 4) == 2L,
          importance_worker_count(32, tasks = 3, available_cores = 4) == 3L,
          importance_worker_count(1, available_cores = 4) == 1L,
          is.integer(importance_worker_count(32, available_cores = 4)))
old_mc_cores <- options(mc.cores = 2)
two_core_workers <- importance_worker_count(8)
started_workers <- with_importance_workers(two_core_workers, future::nbrOfWorkers())
options(old_mc_cores)
stopifnot(two_core_workers == 2L, started_workers == 2, inherits(future::plan(), "sequential"))
cat("PASS: importance_worker_count() keeps the workers to the cores (and to the samples for SHAP); 8 threads on 2 cores start 2 workers\n")

# ── What a worker may receive: execution.future_globals_max_gb ──────────────
# future refuses to send a worker process more than the R option
# future.globals.maxSize allows (step 03 sets it from
# execution.future_globals_max_gb) and stops with an error that names only
# that option. It checks twice: when it collects what to send, and as it
# starts each worker's share, where it counts the function twice, plus a
# few KB of its own. Step 19 checks SHAP's function with
# shap_fits_in_workers() before the workers start (when future would refuse,
# SHAP explains the samples in this R session, with a note), and
# with_importance_workers() replaces future's refusal, which permutation
# importance can still meet, by an error that names the setting. The claims:
# (1) a function that carries about 3 MB fits under 1 GB, not under
# 0.001 GB, and then a note names the learner and the setting;
# (2) shap_fits_in_workers() agrees with future: with a limit of 1.99 times
# the function's size, or of twice its size plus 512 bytes, neither sends it
# (twice the size is not quite enough for future); with twice the size plus
# 1 MB (what shap_fits_in_workers() asks for) and 1 KB, both do (and the
# values come back); (3) inside with_importance_workers() both of future's
# refusals (limit 1.5 times the size: the second check; 0.99 times: the
# first) become an error that names the work and the setting and gives
# future's sizes, and the workers stop. (Other errors pass unchanged: the
# forced error above.)
make_big_function <- function() {
  payload <- runif(3 * 1024^2 / 8)   # about 3 MB of numbers, carried by the function below
  function(i) sum(payload[1:10]) + i
}
big_function <- make_big_function()
big_size <- parallelly::serializedSize(big_function)   # in bytes
size_notes <- character(0)
keep_note <- function(m) {
  size_notes <<- c(size_notes, conditionMessage(m))
  invokeRestart("muffleMessage")
}
fits_1_gb <- withCallingHandlers(shap_fits_in_workers(big_function, 1, "toy", 3L, 2L), message = keep_note)
fits_tiny <- withCallingHandlers(shap_fits_in_workers(big_function, 0.001, "toy", 3L, 2L), message = keep_note)
stopifnot(isTRUE(fits_1_gb), isFALSE(fits_tiny), length(size_notes) == 1,
          grepl("toy, SHAP", size_notes, fixed = TRUE),
          grepl("execution.future_globals_max_gb", size_notes, fixed = TRUE))
cat("PASS: shap_fits_in_workers() lets a 3 MB function through under 1 GB, not under 0.001 GB, with a note naming execution.future_globals_max_gb\n")
# Send big_function to two workers with the limit at `ratio` times its size,
# set before the workers start, as in step 19. Returns the values, or the
# error message.
send_with_limit <- function(ratio, what) {
  old_limit <- options(future.globals.maxSize = ratio * big_size)
  on.exit(options(old_limit))
  suppressWarnings(tryCatch(   # suppressWarnings(): future.apply's "Caught FutureError" before the second refusal
    with_importance_workers(2L, future.apply::future_lapply(1:2, big_function, future.globals = FALSE), what = what),
    error = function(e) conditionMessage(e)))
}
limit_just_above <- 2 * big_size + 512           # bytes: more than twice the size, less than future needs
limit_with_room <- 2 * big_size + 1024^2 + 1024  # bytes: a little more than shap_fits_in_workers() asks for
fits_1.99 <- withCallingHandlers(shap_fits_in_workers(big_function, 1.99 * big_size / 1024^3, "toy", 3L, 2L), message = keep_note)
fits_just_above <- withCallingHandlers(shap_fits_in_workers(big_function, limit_just_above / 1024^3, "toy", 3L, 2L), message = keep_note)
fits_with_room <- withCallingHandlers(shap_fits_in_workers(big_function, limit_with_room / 1024^3, "toy", 3L, 2L), message = keep_note)
refused_1.99 <- send_with_limit(1.99, "toy, SHAP")
refused_just_above <- send_with_limit(limit_just_above / big_size, "toy, SHAP")
sent_with_room <- send_with_limit(limit_with_room / big_size, "toy, SHAP")
stopifnot(isFALSE(fits_1.99), is.character(refused_1.99), startsWith(refused_1.99, "toy, SHAP: "),
          isFALSE(fits_just_above), is.character(refused_just_above), startsWith(refused_just_above, "toy, SHAP: "),
          isTRUE(fits_with_room), identical(sent_with_room, lapply(1:2, big_function)))
cat("PASS: shap_fits_in_workers() agrees with future: refused with a limit of 1.99 times the size and of twice the size plus 512 bytes, sent with twice the size plus 1 MB\n")
refused_second_check <- send_with_limit(1.5, "toy, permutation importance")
refused_first_check <- send_with_limit(0.99, "toy, permutation importance")
for (refusal in c(refused_second_check, refused_first_check)) {
  stopifnot(startsWith(refusal, "toy, permutation importance: the work could not be sent to the worker processes"),
            grepl("execution.future_globals_max_gb", refusal, fixed = TRUE),
            grepl("MiB", refusal, fixed = TRUE))
}
stopifnot(grepl("Will not launch future", refused_second_check, fixed = TRUE),
          grepl("The total size of", refused_first_check, fixed = TRUE),
          inherits(future::plan(), "sequential"))
cat("PASS: both of future's refusals become an error that names the work, execution.future_globals_max_gb and the sizes\n")

cat("\nAll prediction-helper tests passed.\n")
