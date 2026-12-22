# =============================================================================
# Tests for R/tabflux_prediction_helpers.R (tests/test_prediction_helpers.R)
# =============================================================================
# Why: these helpers score every prediction set, that is, each method's
#   predictions on samples its model did not learn from: the pooled outer
#   folds, the internal and the external test set (steps 14, 15, 16 and 18).
#   They also run step 19's feature importance with the iml package:
#   permutation importance (the rise in classification error when one
#   taxon's values are shuffled) and SHAP (each taxon's contribution to one
#   sample's predicted probability). Part of that work runs in worker
#   processes (background R processes started by the future package).
#   A fault in the scoring or importance code gives wrong tables or SHAP
#   values without an error, so those checks compare a result with a known
#   answer. A fault in the code that starts and stops the worker processes
#   makes step 19, the last step, fail or run slowly, or leaves workers
#   running in an R session run by hand (sections 14-16).
# Sections (numbered in the banners below):
#   1-5    prediction sets on a toy task (4 sites, kknn): pooling the outer
#          folds, per-sample table, bootstrap intervals, summary, fold
#          spread, ROC and calibration points, plots;
#   6      per_class_recall_table() on a table with a known answer, and the
#          note when pooled and per-fold balanced accuracy differ;
#   7-11   SHAP: stored reference predictions, one seed per explained sample,
#          when saved SHAP values may be reused;
#   12-13  the functions sent to worker processes give the same values there
#          as in this R session;
#   14-16  worker processes: stopped however the work ends, one thread each,
#          no more than the cores, the size limit on what they receive;
#   17     class labels that are not R names ("root rot") keep their names
#          in the SHAP results, the SHAP figure and permutation importance;
#   18     the benchmark-vs-test dumbbell figures keep bars and dots above 1;
#   19     the ROC figure draws no curve for a fold that holds one class;
#   20-22  benchmark scores (R/tabflux_scoring_helpers.R and step 14): F1 = 0
#          when no positive is found, fairness gaps from pooled predictions
#          and groups with enough samples, the warning or note on folds whose
#          fold means mislead;
#   23     majority_fold_label(): one label per sample under repeated
#          designs, a tie decided by the probabilities, not the alphabet.
# Run from the repository root (tabflux-r environment, or the image):
#   Rscript tests/test_prediction_helpers.R
#   docker run --rm -v "$PWD:/work" ghcr.io/ilivius/tabflux:1.7.0 Rscript tests/test_prediction_helpers.R
# About half a minute. Not on Windows: section 14 starts a copy of this R
# process with parallel::mcparallel(), which Windows does not have; use the
# image there. CI runs it in the image it builds (.github/workflows/ci.yml).
# Result: one "PASS: ..." line per check, then "All prediction-helper tests
#   passed." A failed check stops the script with stopifnot()'s error (exit
#   status 1). No check prints SKIP; without ggplot2 the plot checks of
#   section 5 are left out silently. One warning is expected, "closing unused
#   connection" (section 13 says why).
# =============================================================================

# Packages, mlr3's log messages off (so they do not mix with the PASS
# lines), and TabFlux's helper files from R/, the file under test among them.
suppressMessages({
  library(mlr3); library(mlr3learners); library(mlr3pipelines); library(data.table); library(dplyr); library(tidyr)
})
lgr::get_logger("mlr3")$set_threshold("off")
source(file.path("R", "tabflux_config_helpers.R"))   # report_note() / report_warning(), used by the helpers below
source(file.path("R", "tabflux_scoring_helpers.R"))
source(file.path("R", "tabflux_evaluation_helpers.R"))
source(file.path("R", "tabflux_prediction_helpers.R"))
source(file.path("R", "tabflux_training_helpers.R"))   # stand_in_log_messages, for build_predict_probabilities()
# ok(): stop the script when a check fails, else print "PASS: <label>".
# Sections 1-5 and 20-23 use it; the others call stopifnot() and cat() directly.
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

# ── toy data: 4 sites, binary target with signal ─────────────────────────────
# 84 samples from 4 sites of unequal size; class case or control drawn at
# random; x1 is 1.5 higher in cases (the signal), x2 is noise. The site
# column gets the task's "group" role, as the dataset.group column does in
# step 09, so the outer folds hold out whole sites. sample_lookup (row id ->
# sample name) and group_lookup (row id -> site) have the shape step 09
# builds.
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

# make_results(): outer-fold results shaped like the results table of
# run_outer_evaluation() (outer_results in step 14), without nested tuning:
# one row per learner x fold with learner_id, task_id, resampling_id,
# iteration, prediction and resampling (through which
# collect_benchmark_scores() finds each fold's site, section 5). Each fold
# trains a fresh kknn (k = 7, deterministic: same data, same result) on its
# training part and predicts its test part.
learner <- lrn("classif.kknn", predict_type = "prob", k = 7)
make_results <- function(resampling) {
  resampling$instantiate(task)
  rows <- lapply(seq_len(resampling$iters), function(i) {
    l <- learner$clone(deep = TRUE)$train(task$clone(deep = TRUE)$filter(resampling$train_set(i)))
    data.table(learner_id = "kknn", task_id = "toy", resampling_id = resampling$id, iteration = i,
               prediction = list(l$predict(task$clone(deep = TRUE)$filter(resampling$test_set(i)))),
               resampling = list(resampling))
  })
  rbindlist(rows)
}
# res_lodo: LODO (leave-one-dataset-out): rsmp("loo") on a grouped task
# leaves one whole site out per fold (4 folds), as TabFlux runs
# evaluation.outer: lodo. res_rep: 2 folds x 3 repeats, so every sample is
# predicted 3 times.
res_lodo <- make_results(rsmp("loo"))
res_rep <- make_results(rsmp("repeated_cv", folds = 2, repeats = 3))

# ── 1. pooling ───────────────────────────────────────────────────────────────
# pool_outer_predictions() (step 14) joins one method's fold predictions into
# a single prediction: under LODO each sample once; under repeated designs
# once per repeat (different models, so the duplicates are kept). An unknown
# method is an error, not an empty result.
pooled <- pool_outer_predictions(res_lodo, "kknn")
ok("pooled lodo prediction covers every sample once",
   inherits(pooled, "PredictionClassif") && setequal(pooled$row_ids, task$row_ids) && !anyDuplicated(pooled$row_ids))
pooled_rep <- pool_outer_predictions(res_rep, "kknn")
ok("pooled repeated_cv keeps one prediction per repeat", length(pooled_rep$row_ids) == 3 * task$nrow)
ok("unknown learner refused", inherits(try(pool_outer_predictions(res_lodo, "nope"), silent = TRUE), "try-error"))

# ── 2. per-sample table ──────────────────────────────────────────────────────
# prediction_sample_table() flattens a prediction into one row per sample:
# sample name and site come back through the two lookups (by row id), and
# match is TRUE where the predicted class is the true one.
tab <- prediction_sample_table(pooled, "kknn", sample_lookup, group_lookup)
ok("sample table has names, groups, probabilities and match",
   all(c("method", "row_id", "Sample", "group", "truth", "response", "prob.case", "prob.control", "match") %in% names(tab)) &&
     all(tab$Sample == sample_lookup$Sample[tab$row_id]) && all(tab$group == group_lookup[as.character(tab$row_id)]) &&
     identical(tab$match, tab$truth == tab$response))

# ── 3. bootstrap ─────────────────────────────────────────────────────────────
# bootstrap_prediction_metrics() (steps 15 and 18) draws the samples of one
# test set with replacement and scores each draw again (200 draws here). The
# 95 % interval must contain the estimate, stay within [0, 1] for the
# bounded metrics without spanning all of it, and repeat with the same seed.
ci <- bootstrap_prediction_metrics(pooled, measures, n_boot = 200, seed = 1)
ok("bootstrap: one row per measure, interval brackets the estimate",
   nrow(ci) == length(measures) && all(ci$ci_low <= ci$estimate + 1e-8) && all(ci$ci_high >= ci$estimate - 1e-8))
bounded <- ci$metric %in% c("classif.acc", "classif.bacc", "classif.auc")   # logloss is unbounded
ok("bootstrap: bounded metrics stay inside [0,1] with a non-trivial interval",
   all(ci$ci_low[bounded] >= 0 & ci$ci_high[bounded] <= 1) && all(ci$ci_high[bounded] - ci$ci_low[bounded] < 1))
ok("bootstrap: repeatable with the same seed",
   isTRUE(all.equal(ci, bootstrap_prediction_metrics(pooled, measures, n_boot = 200, seed = 1))))

# ── 4. summary of a prediction set ───────────────────────────────────────────
# summarise_prediction_set() (steps 14 and 15) gives the tables the report
# shows for a prediction set: metrics in the benchmark table's shape (method
# label, n, readable metric names), the bootstrap intervals, one row per
# site with its n, and the per-sample tables of all methods stacked.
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
# n_boot = 0 and no group_lookup: no interval table and no per-site table.
s0 <- summarise_prediction_set(list(kknn = pooled), measures, n_boot = 0)
ok("n_boot = 0 skips the interval and groups", is.null(s0$ci) && is.null(s0$by_group))

# ── 5. spread, curves, plots ─────────────────────────────────────────────────
# The per-fold scores, labelled as step 14 labels them, then
# fold_metric_spread(): mean and SD of each metric over the 4 site folds.
# Then the ROC and calibration points behind step 14's curves.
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
# The plots: right/wrong per class (steps 14 and 15) and the
# benchmark-vs-test dumbbell (steps 16 and 18), with and without bootstrap
# intervals. Checked only for being ggplot objects, and only when ggplot2 is
# installed (the image has it).
if (requireNamespace("ggplot2", quietly = TRUE)) {
  p <- plot_prediction_by_class(s$samples, class_levels = c("case", "control"), title = "toy")
  ok("right/wrong plot is a ggplot", inherits(p, "ggplot"))
  bench_df <- s$metrics   # any benchmark-shaped table works for the plot
  d <- plot_dumbbell(bench_df, sp, s$metrics, s$ci, test_label = "Internal test")
  ok("dumbbell returns two ggplots", inherits(d$by_method, "ggplot") && inherits(d$by_metric, "ggplot"))
  d0 <- plot_dumbbell(bench_df, sp, s$metrics, NULL, test_label = "External test")
  ok("dumbbell works without a ci table", inherits(d0$by_metric, "ggplot"))
}

# ── 6. per_class_recall_table(): balanced accuracy taken apart ───────────────
# Balanced accuracy is the mean of the per-class recalls, so one number can
# hide a class a model never gets right. per_class_recall_table() (through
# the summary of steps 14 and 15, and in step 18) shows each class's recall
# per method. A hand-built table with a known answer: ranger gets every
# "case" and half the "control"s (recall 1.0 / 0.5); tabpfn, like a
# majority-class predictor, never says "control" (1.0 / 0.0). The last row
# must show each column's mean (0.75 and 0.5), labelled as the balanced
# accuracy of the pooled predictions: on the out-of-fold set the benchmark
# table averages the folds instead, a different number.
pc <- data.frame(
  method = rep(c("ranger", "tabpfn"), each = 6),
  truth = rep(c(rep("case", 4), rep("control", 2)), 2),
  response = c("case", "case", "case", "case", "control", "case",
               "case", "case", "case", "case", "case", "case"),
  stringsAsFactors = FALSE
)
tab <- per_class_recall_table(pc)
stopifnot(nrow(tab) == 3, tab$class[nrow(tab)] == "mean (pooled balanced accuracy)")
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
# Rows without a true class (external samples given for prediction only)
# must not count as misses.
pc_na <- rbind(pc, data.frame(method = "ranger", truth = NA_character_, response = "case"))
stopifnot(identical(per_class_recall_table(pc_na)$n, per_class_recall_table(pc)$n))
cat("PASS: rows without a truth label are dropped\n")
stopifnot(is.null(per_class_recall_table(pc[0, ])), is.null(per_class_recall_table(NULL)))
cat("PASS: an empty or missing table gives NULL instead of failing\n")
# pooled_balanced_accuracy_note() (step 14): when the best model's pooled
# balanced accuracy (the mean row) and its benchmark value (the mean over
# folds) differ by more than 0.01, a note gives both numbers and the reason;
# when they agree, or the pooled value is missing, there is no note.
pooled_metrics <- data.frame(method = c("Random Forest", "TabPFN"), learner_id = c("ranger", "tabpfn"),
                             `balanced accuracy` = c(0.750, 0.700), check.names = FALSE)
differ_note <- pooled_balanced_accuracy_note(pooled_metrics, "ranger", "Random Forest", 0.800)
stopifnot(is.character(differ_note),
          grepl("Random Forest", differ_note, fixed = TRUE),
          grepl("0.750", differ_note, fixed = TRUE), grepl("0.800", differ_note, fixed = TRUE),
          grepl("classes present in its test part", differ_note, fixed = TRUE))
stopifnot(is.null(pooled_balanced_accuracy_note(pooled_metrics, "ranger", "Random Forest", 0.755)),
          is.null(pooled_balanced_accuracy_note(NULL, "ranger", "Random Forest", 0.800)),
          is.null(pooled_balanced_accuracy_note(pooled_metrics, "glmnet", "GLM", 0.800)))
cat("PASS: a note gives the pooled and the per-fold balanced accuracy when they differ by more than 0.01, none otherwise\n")

# ── 7. cache_reference_predictions(): fewer model calls, same SHAP values ────
# Step 19 wraps its prediction function in cache_reference_predictions(), so
# that iml's repeated requests are answered from one stored prediction: for
# every explained sample, iml asks again for that sample and for the whole
# background table (the samples it takes swapped-in taxon values from: the
# training samples in step 19, toy_x here). Claim: the Shapley values do not
# change, and the model is called once per explained sample plus once for
# the stored table, instead of three times per sample.
suppressMessages(library(iml))
# 25 toy samples, three features; class "yes" where a + 0.5 b > 0.
set.seed(11)
toy_x <- data.frame(a = rnorm(25), b = rnorm(25), c = rnorm(25))
toy_y <- factor(ifelse(toy_x$a + 0.5 * toy_x$b > 0, "yes", "no"))
# toy_predict() plays the model: it counts its calls in model_calls and
# returns probabilities that depend on the features, so a wrong reuse would
# change phi (the Shapley value).
model_calls <- 0L
toy_predict <- function(model, newdata) {
  model_calls <<- model_calls + 1L
  p_yes <- plogis(2 * newdata$a + newdata$b - 0.5 * newdata$c)
  data.frame(no = 1 - p_yes, yes = p_yes)
}
# explain(): the Shapley values of the given rows of toy_x, computed by iml
# through the given prediction function (plain or with the stored table).
explain <- function(predict_fun, rows) {
  predictor <- Predictor$new(model = list(), data = toy_x, y = toy_y,
                             predict.function = predict_fun, type = "prob")
  set.seed(5)   # the same random feature combinations for both versions
  do.call(rbind, lapply(rows, function(i) {
    Shapley$new(predictor, x.interest = toy_x[i, , drop = FALSE], sample.size = 20)$results
  }))
}
# The same three samples explained twice, counting the model's calls: once
# with the plain function, once through cache_reference_predictions().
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
# The reference rows in another order, or a row that is not one of them,
# must still reach the model.
model_calls <- 0L
shuffled <- toy_x[c(2, 1, 3:25), ]
invisible(cached_predict(list(), shuffled))
invisible(cached_predict(list(), data.frame(a = 9, b = 9, c = 9)))
stopifnot(model_calls == 2L)
cat("PASS: other data and unknown rows still go to the model\n")

# ── 8. stored_reference_prediction(): the stored table, made first ───────────
# Step 19 asks for the stored predictions before the first explained sample,
# so they exist before any sample's seed is set, and uses them to recognise
# the model (section 10). Claim: that is one model call, counted as one; a
# later request for the whole table is answered from the store.
expected_prob <- toy_predict(list(), toy_x)
fresh_cached <- cache_reference_predictions(toy_predict, toy_x)
model_calls <- 0L
stored <- stored_reference_prediction(fresh_cached, list())
again <- fresh_cached(list(), toy_x)
fresh_counter <- attr(fresh_cached, "counter")
# The store keeps a data frame; what iml gets is the same numbers as a
# matrix (section 17 says why).
stopifnot(model_calls == 1L, fresh_counter$model_calls == 1L, fresh_counter$reused_calls == 1L,
          identical(as.matrix(stored), again), identical(stored, expected_prob))
cat("PASS: stored_reference_prediction() predicts the reference once; later requests reuse it\n")

# ── 9. one seed per explained sample ─────────────────────────────────────────
# Step 19 (through build_explain_sample(), section 13) restarts R's random
# number generator before every explained sample, at the run seed + 400 +
# the sample's task row id, after making the stored table. Claim: a sample's
# Shapley values then depend on that sample only, not on which other samples
# are explained or in which order.
# seeded_phi(): those steps on the toy model for the given rows (42 plays
# the run seed); returns the Shapley values with the row of each.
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
# Compared: row 17 explained among three and alone; row 2 explained first
# among three and after row 17.
three_rows <- seeded_phi(c(2L, 9L, 17L))
row_17_alone <- seeded_phi(17L)
reordered <- seeded_phi(c(17L, 2L))
stopifnot(identical(three_rows$phi[three_rows$row == 17L], row_17_alone$phi),
          identical(three_rows$phi[three_rows$row == 2L], reordered$phi[reordered$row == 2L]))
cat("PASS: with one seed per sample, a sample's Shapley values do not depend on the other samples or their order\n")

# ── 10. saved_shap_matches(): when saved SHAP values may be reused ───────────
# Step 19 saves its SHAP values in the run folder (<method>_shap_values.rds)
# and, on a rerun, reuses them only when every input is identical and the
# model predicts the same probabilities on the background table (up to
# rounding noise, 1e-6). shap_inputs is a shorter version of the inputs step
# 19 saves; each check below changes one thing.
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

# ── 11. shap_model_identity(): models alike on their training samples ────────
# Two kknn models, k = 1 and k = 5, on two classes that sit far apart: both
# predict every training sample with certainty, so their probabilities on the
# training samples are the same, yet they are different models with different
# SHAP values. Their settings tell them apart. Also checked: a model's identity
# is the same after saving and reading it back (otherwise a rerun could never
# reuse saved values), and settings that are functions are left out.
# Two classes of 20 samples each, 20 standard deviations apart.
set.seed(11)
far_apart <- data.table(
  x1 = c(rnorm(20, mean = 0), rnorm(20, mean = 20)),
  x2 = c(rnorm(20, mean = 0), rnorm(20, mean = 20)),
  target = factor(rep(c("case", "control"), each = 20))
)
task_far <- as_task_classif(far_apart, target = "target", id = "far")
# make_kknn(k): a pipeline like TabFlux's (a step with a function as a
# setting, then the learner), trained on task_far.
make_kknn <- function(k) {
  graph <- po("colapply", applicator = as.numeric) %>>% lrn("classif.kknn", predict_type = "prob", k = k)
  as_learner(graph)$train(task_far)
}
kknn_1 <- make_kknn(1L)
kknn_5 <- make_kknn(5L)
prob_1 <- as.data.frame(kknn_1$predict(task_far)$prob)
prob_5 <- as.data.frame(kknn_5$predict(task_far)$prob)
# Without model_identity in the inputs, the values saved for k = 1 would be
# reused for k = 5; with it, they are not.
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
# The k = 1 model saved to a temporary .rds file and read back: same
# identity; k is kept, colapply's function setting is not.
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

# ── 12. build_predict_probabilities(): iml's function, in any R process ──────
# Step 19 gives iml a function that turns iml's plain data frame into an
# mlr3 task and returns the model's class probabilities. iml's permutation
# importance (FeatureImp) spreads its work over worker processes and sends them
# that function, the model and the data, but no other object of the step's
# workspace, so a function that reads objects from there stops ("object
# 'feature_cols' not found"). Claims: (1) the built function gives the
# model's own probabilities, sample by sample, also when the majority-class
# stand-in answers for some samples; (2) in two worker processes a function
# that reads this R session's workspace fails, which shows the check really
# runs in workers; (3) the built function works there, and the importance is
# the same as in this R session, number for number (each taxon draws its
# shuffles from its own random stream, wherever it runs). Toy task above,
# kknn model, inputs built as step 19 builds them.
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
# permutation_scores(): iml's permutation importance of pi_model through the
# given prediction function, with step 19's seed, loss and comparison (5
# shuffles per taxon instead of 100). Returns the results table, or the
# error.
permutation_scores <- function(predict_fun) {
  predictor <- Predictor$new(model = pi_model, data = pi_x, y = task$truth(),
                             predict.function = predict_fun, type = "prob")
  set.seed(42L + 400L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  tryCatch(FeatureImp$new(predictor, loss = "ce", n.repetitions = 5, compare = "difference")$results,
           error = function(e) e)
}
# workspace_predict(): a short prediction function defined in the workspace
# of this R session (R's global environment, where the step files run): it
# reads pi_feature_cols from there, which a worker process does not have.
workspace_predict <- function(model, newdata) {
  newdata <- as.data.frame(newdata)[, pi_feature_cols, drop = FALSE]
  as.data.frame(model$predict_newdata(newdata)$prob)
}
# future's plan (where future runs the work): two worker processes for both
# functions, then "sequential" (this R session alone) for the built one.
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

# ── 13. build_explain_sample(): SHAP sample by sample, in any R process ──────
# Step 19 explains the SHAP samples one after another in its own R session,
# or, with execution.num_threads above 1 (not for mlp and TabPFN), shares
# them out to worker processes with future.apply::future_lapply(). Both call
# the function made by build_explain_sample(). The model here is ranger,
# which draws a random number from R's generator at every prediction, so the
# samples only match if each starts from its own seed. Claims:
#   1. in this R session the values are those of step 19's former loop over
#      the samples (written out below, old_*), number for number;
#   2. in two worker processes, called as step 19 calls them (future.seed =
#      TRUE, future.globals = FALSE, future.packages = loadedNamespaces()),
#      the values are the same again;
#   3. the model calls and repeated requests the samples report, added to the
#      counter as it stood before them, equal the counter after the former
#      loop, on both paths; with workers the counter in this R session does
#      not move, which shows that the samples ran elsewhere.
# The run of section 12 that fails in the workers on purpose leaves a
# connection to a worker unused; R closes it at its next memory clean-up
# (gc()) and warns "closing unused connection". The clean-up is started
# here, so that the warning comes before this section's results, not among
# them. suppressWarnings() cannot hide it: R raises it while it cleans up
# memory, where that function does not reach.
invisible(gc())
# A small ranger model (50 trees), 5 samples to explain, 42 as the run seed.
shap_model <- lrn("classif.ranger", predict_type = "prob", num.trees = 50)
set.seed(21)
shap_model$train(task)
shap_rows <- c(4L, 15L, 33L, 60L, 71L)   # positions in pi_x, like step 19's shap_row_ids
shap_seed <- 42L
# shap_setup(): what step 19 builds before its samples: the cached
# prediction function, the iml Predictor and the stored prediction of the
# whole table.
shap_setup <- function() {
  cached <- cache_reference_predictions(pi_predict, pi_x)
  predictor <- Predictor$new(model = shap_model, data = pi_x, y = task$truth(),
                             predict.function = cached, type = "prob")
  invisible(stored_reference_prediction(cached, shap_model))
  list(cached = cached, predictor = predictor)
}
# The reference (old_*): step 19's former loop over the samples, written out.
# purrr::map_dfr() stacks the samples with dplyr::bind_rows(), as step 19
# stacks them.
old_setup <- shap_setup()
old_values <- purrr::map_dfr(shap_rows, function(i) {
  set.seed(shap_seed + 400L + task$row_ids[i],
           kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  s <- Shapley$new(old_setup$predictor, x.interest = pi_x[i, , drop = FALSE], sample.size = 20)
  s$results %>% dplyr::mutate(sample_id = i)
})
old_counter <- attr(old_setup$cached, "counter")
# explain_with_helper(): the same samples through build_explain_sample(), as
# step 19 runs them: lapply() in this R session, or future_lapply() in the
# workers. One entry per sample comes back; the results are stacked and each
# sample's counts added to the counter as it stood before the samples.
# counter_moved: did the counter in this R session change?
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
# The helper in this R session, then in two worker processes.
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

# ── 14. with_importance_workers(): workers stop however the work ends ────────
# Step 19 runs FeatureImp and the SHAP samples inside
# with_importance_workers(), which starts the worker processes, runs the work
# and sets future's plan back to sequential (no workers), which stops them.
# Claims: (1) the work runs in worker processes and its value comes back;
# afterwards the plan is sequential and those processes have ended; (2) the
# same when the work stops with an error, as when a step run by hand stops
# (the workers must not keep running in the R session); (3) the same when
# the user interrupts the work (an interrupt signal, as Ctrl-C or the
# editor's stop button sends; future turns it into an error).
# process_running(pid): is that process still running? A worker's process
# id is taken inside the work. On Linux, an ended process can linger as a
# "zombie" (an entry without a running program) until its parent collects
# it; in the container image the test itself is that parent, and it does
# not, so a zombie counts as ended.
process_running <- function(pid) {
  status_file <- file.path("/proc", pid, "status")
  if (dir.exists("/proc")) {
    if (!file.exists(status_file)) return(FALSE)
    state <- grep("^State:", readLines(status_file, warn = FALSE), value = TRUE)
    return(length(state) == 1 && !grepl("zombie", state))
  }
  tools::pskill(pid, 0L)   # signal 0 only asks whether the process exists (macOS)
}
# worker_pids(): the process ids of the workers that run two small pieces of
# work. seen keeps them, also when the work stops early.
worker_pids <- function() unlist(future.apply::future_lapply(1:2, function(i) Sys.getpid()))
future::plan(future::sequential)
seen <- new.env()
# (1) The work ends normally.
value_back <- with_importance_workers(2L, {
  seen$pids <- worker_pids()
  "done"
})
Sys.sleep(2)   # stopped workers take a moment to exit
stopifnot(identical(value_back, "done"), length(seen$pids) == 2, !any(seen$pids == Sys.getpid()),
          inherits(future::plan(), "sequential"), !any(vapply(seen$pids, process_running, logical(1))))
cat("PASS: with_importance_workers() runs the work in worker processes, returns its value, and stops them\n")
# (2) The work stops with an error while the workers are up.
seen$pids <- NULL
stopped <- tryCatch(with_importance_workers(2L, {
  seen$pids <- worker_pids()
  stop("a forced error while the workers are up")
}), error = function(e) conditionMessage(e))
Sys.sleep(2)
stopifnot(identical(stopped, "a forced error while the workers are up"), length(seen$pids) == 2,
          inherits(future::plan(), "sequential"), !any(vapply(seen$pids, process_running, logical(1))))
cat("PASS: when the work stops with an error, the error comes through, the plan is sequential and the workers have stopped\n")
# (3) The interrupt: a forked copy of this R process (parallel::mcparallel())
# waits 5 s, while the workers sleep for a minute, then sends the interrupt.
# The workers start well within those 5 s, so their ids are recorded first;
# length(seen$pids) == 2 checks this. Without it, an interrupt that came
# before the workers were up would leave seen$pids empty, and "no recorded
# worker still running" would pass without having looked at any worker.
seen$pids <- NULL
main_pid <- Sys.getpid()
invisible(parallel::mcparallel({ Sys.sleep(5); tools::pskill(main_pid, tools::SIGINT); NULL }, detached = TRUE))
interrupted <- suppressWarnings(tryCatch(with_importance_workers(2L, {
  seen$pids <- worker_pids()
  future.apply::future_lapply(1:2, function(i) Sys.sleep(60))
  "not interrupted"
}), interrupt = function(i) "interrupted", error = function(e) "interrupted"))   # suppressWarnings(): future.apply's "Caught FutureInterruptError"
Sys.sleep(2)
stopifnot(identical(interrupted, "interrupted"), length(seen$pids) == 2,
          inherits(future::plan(), "sequential"), !any(vapply(seen$pids, process_running, logical(1))))
cat("PASS: when the work is interrupted, the plan is sequential and the workers have stopped\n")
# One thread per worker: with_importance_workers() starts each worker with
# OMP_NUM_THREADS and OPENBLAS_NUM_THREADS set to "1", so that data.table
# (which reads OMP_NUM_THREADS when it is loaded) uses one thread there;
# without them, every worker would use half the machine's cores. Claims: in
# a worker both variables are "1" and data.table uses one thread; in this
# R session the two variables and data.table's thread count are unchanged.
# (With two cores, data.table uses one thread anyway, half the cores; the
# two variables are checked everywhere.)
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

# ── 15. importance_worker_count(): no more worker processes than cores ───────
# Step 19 takes the number of worker processes for permutation importance and
# for SHAP from importance_worker_count(): execution.num_threads, but no more
# than the cores this R process may use and, for SHAP, no more than the
# samples to explain. Why: parallelly (which future uses to start workers)
# refuses more than three times as many workers as cores, which would stop
# the run. Claims: 32 threads on 4 cores give 4 workers, fewer threads than
# cores are kept, SHAP with 3 samples gets 3 workers; and on a process
# allowed 2 cores (the R option mc.cores, one of the limits parallelly
# reads), num_threads 8 (refused as it is: more than 3 x 2) gives workers
# that start.
stopifnot(importance_worker_count(32, available_cores = 4) == 4L,
          importance_worker_count(2, available_cores = 4) == 2L,
          importance_worker_count(32, tasks = 3, available_cores = 4) == 3L,
          importance_worker_count(1, available_cores = 4) == 1L,
          is.integer(importance_worker_count(32, available_cores = 4)))
# A process allowed 2 cores: 8 threads become 2 workers, and they start.
old_mc_cores <- options(mc.cores = 2)
two_core_workers <- importance_worker_count(8)
started_workers <- with_importance_workers(two_core_workers, future::nbrOfWorkers())
options(old_mc_cores)
stopifnot(two_core_workers == 2L, started_workers == 2, inherits(future::plan(), "sequential"))
cat("PASS: importance_worker_count() keeps the workers to the cores (and to the samples for SHAP); 8 threads on 2 cores start 2 workers\n")

# ── 16. what a worker may receive: execution.future_globals_max_gb ───────────
# future refuses to send a worker process more than the R option
# future.globals.maxSize allows (step 03 sets it from
# execution.future_globals_max_gb) and stops with an error that names only
# that option. It checks twice: when it collects what to send, and as it
# starts each worker's share, where it counts the function twice, plus a few
# KB of its own. Step 19 checks SHAP's function with shap_fits_in_workers()
# before the workers start (if future would refuse, SHAP explains the
# samples in this R session, with a note); with_importance_workers() turns
# future's refusal, which permutation importance can still meet, into an
# error that names the setting. Claims:
#   1. a function that carries about 3 MB fits under 1 GB, not under
#      0.001 GB, and then a note names the learner and the setting;
#   2. shap_fits_in_workers() agrees with future: with a limit of 1.99 times
#      the function's size, or of twice its size plus 512 bytes, neither
#      sends it (twice the size is not quite enough for future); with twice
#      the size plus 1 MB (what shap_fits_in_workers() asks for) and 1 KB,
#      both do, and the values come back;
#   3. inside with_importance_workers() both of future's refusals (limit 1.5
#      times the size: the second check; 0.99 times: the first) become an
#      error that names the work and the setting and gives future's sizes,
#      and the workers stop. (Other errors pass unchanged: section 14.)
# make_big_function(): a function that carries about 3 MB of numbers, in
# place of SHAP's function, which carries the model and the training table.
make_big_function <- function() {
  payload <- runif(3 * 1024^2 / 8)   # about 3 MB of numbers, carried by the function below
  function(i) sum(payload[1:10]) + i
}
big_function <- make_big_function()
big_size <- parallelly::serializedSize(big_function)   # in bytes
# keep_note(): a message handler that keeps the text of the note from
# shap_fits_in_workers() in size_notes, off the screen.
size_notes <- character(0)
keep_note <- function(m) {
  size_notes <<- c(size_notes, conditionMessage(m))
  invokeRestart("muffleMessage")
}
# Claim 1: limits of 1 GB and 0.001 GB.
fits_1_gb <- withCallingHandlers(shap_fits_in_workers(big_function, 1, "toy", 3L, 2L), message = keep_note)
fits_tiny <- withCallingHandlers(shap_fits_in_workers(big_function, 0.001, "toy", 3L, 2L), message = keep_note)
stopifnot(isTRUE(fits_1_gb), isFALSE(fits_tiny), length(size_notes) == 1,
          grepl("toy, SHAP", size_notes, fixed = TRUE),
          grepl("execution.future_globals_max_gb", size_notes, fixed = TRUE))
cat("PASS: shap_fits_in_workers() lets a 3 MB function through under 1 GB, not under 0.001 GB, with a note naming execution.future_globals_max_gb\n")
# send_with_limit(): send big_function to two workers with the limit at
# `ratio` times its size, set before the workers start, as in step 19;
# `what` labels the work in the error. Returns the values, or the error
# message.
send_with_limit <- function(ratio, what) {
  old_limit <- options(future.globals.maxSize = ratio * big_size)
  on.exit(options(old_limit))
  suppressWarnings(tryCatch(   # suppressWarnings(): future.apply's "Caught FutureError" before the second refusal
    with_importance_workers(2L, future.apply::future_lapply(1:2, big_function, future.globals = FALSE), what = what),
    error = function(e) conditionMessage(e)))
}
# Claim 2: shap_fits_in_workers() and future at the same three limits.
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
# Claim 3: at 1.5 times the size future's second check refuses, at 0.99
# times its first; both refusals must become with_importance_workers()'s
# own error.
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

# ── 17. class labels that are not R names keep their names in iml ──────────
# Class labels in real metadata often contain a space, a hyphen, a "+" or
# start with a digit ("root rot", "1-day"). iml cleans up every answer of the
# prediction function step 19 gives it: a data frame's column names become R
# names ("root rot" -> "root.rot"), a matrix's are put back as they were.
# cache_reference_predictions() therefore hands iml a matrix. Claims, on a
# binary and on a three-class target, through the functions step 19 uses
# (build_predict_probabilities(), cache_reference_predictions(), iml's
# Predictor, build_explain_sample()):
#   1. the classes in the SHAP results are the task's own labels, so the
#      SHAP tables use the same class names as every other table;
#   2. binary: the per-class SHAP figure draws the panel of the positive
#      class ("root rot"), not the alphabetically first class;
#   3. permutation importance (loss "ce") runs; with renamed classes iml
#      stops, because its predicted classes no longer match the true ones.
source(file.path("R", "tabflux_figure_helpers.R"))   # shap_class_summary(), plot_shap_by_class()
# odd_label_run(): a small task with the given class labels (40 samples per
# class, two taxa that separate the classes, one of noise), a kknn model,
# and iml's SHAP values of three samples and permutation importance (2
# shuffles per taxon), set up as step 19 sets them up. Returns the SHAP
# results with a value_model column (the taxon's value, as step 19 adds it
# before shap_class_summary()), and the permutation results or the error.
odd_label_run <- function(class_labels) {
  set.seed(17)
  n_per_class <- 40L
  truth <- factor(rep(class_labels, each = n_per_class), levels = class_labels)
  class_index <- as.integer(truth)
  odd_dt <- data.table(
    taxon_a = rnorm(length(truth)) + 2 * class_index,
    taxon_b = rnorm(length(truth)) - class_index,
    taxon_c = rnorm(length(truth)),
    target = truth
  )
  odd_task <- as_task_classif(odd_dt, target = "target", id = "odd_labels")
  odd_model <- lrn("classif.kknn", predict_type = "prob", k = 7)$train(odd_task)
  # The inputs step 19 builds: taxon columns, a one-row template with the
  # target as a factor of the training classes, the column roles.
  odd_features <- odd_task$feature_names
  odd_template <- as.data.frame(odd_task$data()[1, , drop = FALSE])
  odd_template$target <- factor(odd_template$target, levels = odd_task$class_names)
  odd_predict <- build_predict_probabilities(odd_features, odd_template, odd_task$class_names,
                                             odd_task$col_roles, stand_in_log_messages)
  odd_x <- as.data.frame(odd_task$data(cols = odd_features))
  odd_cached <- cache_reference_predictions(odd_predict, odd_x)
  odd_predictor <- Predictor$new(model = odd_model, data = odd_x, y = odd_task$truth(),
                                 predict.function = odd_cached, type = "prob")
  invisible(stored_reference_prediction(odd_cached, odd_model))
  # SHAP: three samples, one from each end and one from the middle.
  explain_one <- build_explain_sample(odd_predictor, odd_x, odd_task$row_ids, 10L, 42L, odd_cached)
  explained <- c(1L, n_per_class + 1L, length(truth))
  shap_parts <- lapply(explained, function(i) explain_one(i)$results)
  shap_results <- dplyr::bind_rows(shap_parts)
  shap_results$value_model <- odd_x[cbind(shap_results$sample_id, match(shap_results$feature, odd_features))]
  # Permutation importance, as step 19 runs it (fewer shuffles), in this R
  # process ("sequential": no worker processes).
  future::plan(future::sequential)
  set.seed(42L + 400L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  perm_results <- tryCatch(
    FeatureImp$new(odd_predictor, loss = "ce", n.repetitions = 2, compare = "difference")$results,
    error = function(e) e)
  list(shap = shap_results, perm = perm_results)
}
# Binary target: "root rot" (the positive class) and "healthy".
binary_labels <- c("root rot", "healthy")
binary_run <- odd_label_run(binary_labels)
stopifnot(setequal(unique(as.character(binary_run$shap$class)), binary_labels))
cat("PASS: binary target: the SHAP results keep the class labels 'root rot' and 'healthy'
")
binary_summary <- shap_class_summary(binary_run$shap)
binary_plot <- plot_shap_by_class(binary_summary, method_label = "K-Nearest Neighbor",
                                  positive_class = "root rot")
stopifnot(identical(unique(as.character(binary_plot$data$class)), "root rot"))
cat("PASS: binary target: the per-class SHAP figure draws the positive class 'root rot'
")
stopifnot(is.data.frame(binary_run$perm), nrow(binary_run$perm) == 3L)
cat("PASS: binary target: permutation importance runs with a class label that has a space
")
# Three classes, each label something R would rename.
multi_labels <- c("cultivated lettuce", "1-day", "a+b")
multi_run <- odd_label_run(multi_labels)
stopifnot(setequal(unique(as.character(multi_run$shap$class)), multi_labels),
          is.data.frame(multi_run$perm))
cat("PASS: three classes: the SHAP results keep 'cultivated lettuce', '1-day' and 'a+b', and permutation importance runs
")

# ── 18. plot_dumbbell(): nothing dropped above 1 ────────────────────────────
# Steps 16 and 18 compare the benchmark with a test set in two dumbbell
# figures. A benchmark mean + 1 SD often passes 1 (AUC 0.97 +/- 0.05), and
# log-loss is often above 1 (chance on three classes is ln 3 = 1.10). An x
# axis fixed at 0 to 1 made ggplot2 drop those bars and dots, the bars
# without a warning. Claims, on hand-made tables of two methods and three
# metrics (four of the six SD bars pass 1, one log-loss is above 1):
#   1. both figures keep every green SD bar, magenta interval, grey line and
#      both dots, with no NA position;
#   2. in the figure by metric only the log-loss panel widens past 1;
#      the accuracy panel stays at about 0 to 1.
if (requireNamespace("ggplot2", quietly = TRUE)) {
  db_bench <- data.frame(method = c("GLM", "Random Forest"), learner_id = c("glmnet", "ranger"),
                         accuracy = c(0.90, 0.85), auc = c(0.97, 0.93), logloss = c(0.40, 1.45),
                         check.names = FALSE)
  db_test <- data.frame(method = c("GLM", "Random Forest"), learner_id = c("glmnet", "ranger"),
                        accuracy = c(0.80, 0.75), auc = c(0.90, 0.88), logloss = c(0.60, 1.80),
                        check.names = FALSE)
  db_spread <- data.frame(method = rep(c("GLM", "Random Forest"), each = 3),
                          metric = rep(c("accuracy", "auc", "logloss"), 2),
                          sd = c(0.05, 0.10, 0.20, 0.20, 0.10, 0.30))
  db_ci <- data.frame(method = rep(c("GLM", "Random Forest"), each = 3),
                      metric = rep(c("accuracy", "auc", "logloss"), 2),
                      ci_low = c(0.70, 0.80, 0.40, 0.65, 0.78, 1.50),
                      ci_high = c(0.90, 0.98, 0.80, 0.85, 0.96, 2.10))
  # layer_rows_kept(): for each of the five drawn layers of a built figure
  # (bars, line, dots; the empty layer that only widens the axis is left
  # out), are all six method x metric rows there, with every x position
  # known?
  layer_rows_kept <- function(plot) {
    built <- ggplot2::ggplot_build(plot)
    drawn <- vapply(plot$layers, function(layer) !inherits(layer$geom, "GeomBlank"), logical(1))
    kept <- vapply(built$data[drawn], function(layer) {
      x_cols <- intersect(c("x", "xend"), names(layer))
      nrow(layer) == 6L && !anyNA(layer[, x_cols])
    }, logical(1))
    sum(drawn) == 5L && all(kept)
  }
  db_warnings <- character(0)
  db_plots <- withCallingHandlers(
    plot_dumbbell(db_bench, db_spread, db_test, db_ci, test_label = "Internal test"),
    warning = function(w) {
      db_warnings <<- c(db_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  by_method_ok <- withCallingHandlers(layer_rows_kept(db_plots$by_method), warning = function(w) {
    db_warnings <<- c(db_warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  by_metric_ok <- withCallingHandlers(layer_rows_kept(db_plots$by_metric), warning = function(w) {
    db_warnings <<- c(db_warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  stopifnot(by_method_ok, by_metric_ok, length(db_warnings) == 0L)
  cat("PASS: dumbbell figures keep every bar, line and dot above 1, with no warning\n")
  # The x range of each panel of the figure by metric, by panel name.
  metric_layout <- ggplot2::ggplot_build(db_plots$by_metric)$layout
  panel_names <- as.character(metric_layout$layout$metric[order(metric_layout$layout$PANEL)])
  panel_upper <- vapply(metric_layout$panel_params, function(pp) pp$x.range[2], numeric(1))
  names(panel_upper) <- panel_names
  stopifnot(panel_upper[["logloss"]] >= 2.1, panel_upper[["accuracy"]] < 1.2)
  cat("PASS: in the figure by metric only the log-loss panel widens past 1\n")
}

# ── 19. roc_curves_by_fold(): no curve for a fold with one class ───────────
# Under LODO a held-out group can hold samples of one class only. Such a fold
# has no ROC curve; drawn as one, it would be a diagonal that looks like a
# fold scored at chance (step 14's ROC figure). Claim: on the LODO results of
# the toy task with one fold cut down to its "case" samples, that fold is
# left out, with no row of missing points, and the other folds and the
# pooled curve stay.
one_class_results <- data.table::copy(res_lodo)
fold_one_prediction <- one_class_results$prediction[[1]]$clone(deep = TRUE)
case_rows <- fold_one_prediction$row_ids[as.character(fold_one_prediction$truth) == "case"]
one_class_results$prediction[[1]] <- fold_one_prediction$filter(case_rows)
one_class_curves <- roc_curves_by_fold(one_class_results, "kknn", "case")
stopifnot(setequal(unique(one_class_curves$fold), c("2", "3", "4", "pooled")),
          !anyNA(one_class_curves$fpr), !anyNA(one_class_curves$tpr))
cat("PASS: ROC by fold leaves out a fold whose test part holds one class\n")

# ── 20. F1 is 0, not missing, when no positive is found ──────────────────────
# score_base_metrics() (R/tabflux_scoring_helpers.R) scores every fold, the
# pooled set and the test sets. When a test set holds positives but no sample
# is called positive, F1 = 2 TP / (2 TP + FP + FN) = 0; mlr3 gives NaN there
# (precision is undefined), and the fold mean of the benchmark table would
# leave such a fold out and overstate F1. Without positives in the test set
# F1 stays undefined. The positive class is the first class level, as
# task$positive sets it in step 09.
# binary_prediction(): a prediction from truth and response labels, with
# probabilities that follow the response.
binary_prediction <- function(truth, response) {
  levels_pn <- c("pos", "neg")
  prob_pos <- ifelse(response == "pos", 0.8, 0.2)
  mlr3::PredictionClassif$new(
    row_ids = seq_along(truth),
    truth = factor(truth, levels = levels_pn),
    response = factor(response, levels = levels_pn),
    prob = cbind(pos = prob_pos, neg = 1 - prob_pos)
  )
}
f1_measures <- c("classif.fbeta", "classif.precision", "classif.recall")
missed_all <- score_base_metrics(binary_prediction(c("pos", "pos", "neg", "neg"), rep("neg", 4)), f1_measures)
no_positives <- score_base_metrics(binary_prediction(rep("neg", 4), rep("neg", 4)), f1_measures)
found_one <- score_base_metrics(binary_prediction(c("pos", "pos", "neg", "neg"), c("pos", "neg", "neg", "neg")), f1_measures)
ok("F1 = 0 when positives exist and none is called positive (precision stays undefined)",
   identical(missed_all[["classif.fbeta"]], 0) && is.na(missed_all[["classif.precision"]]) &&
     missed_all[["classif.recall"]] == 0)
ok("F1 stays undefined without positives in the test set, and is mlr3's own value otherwise",
   is.na(no_positives[["classif.fbeta"]]) && isTRUE(all.equal(found_one[["classif.fbeta"]], 2 / 3)))

# ── 21. fairness gaps: pooled, and only groups with enough samples ──────────
# The fairness gaps (dataset.pta, binary targets) compare the true-positive
# rate, false-positive rate and balanced accuracy of the PTA groups. Two
# rules keep a gap from being set by noise:
#   - a group's rate counts only with at least fairness_min_class_n (5)
#     distinct samples of the class it is computed on; repeated predictions
#     of the same sample (repeated_cv, subsampling) do not count twice;
#   - the benchmark's gaps are computed once on each method's pooled
#     out-of-fold predictions, not averaged over folds (a fold holds few
#     samples of each group).
# A hand-made prediction: groups G1 and G2 with 10 positives and 10
# negatives each, group G3 with 1 of each. G1 finds 8 of its positives, G2
# 6; G3 misses its one positive and calls its negative positive. Counted, G3
# would set the TPR gap to 0.8 and the FPR gap to 1; left out, the gaps come
# from G1 and G2 only: TPR 0.8 - 0.6 = 0.2, FPR 0.1 - 0.0 = 0.1.
fair_truth <- c(rep("pos", 10), rep("neg", 10), rep("pos", 10), rep("neg", 10), "pos", "neg")
fair_response <- c(rep("pos", 8), rep("neg", 2), "pos", rep("neg", 9),
                   rep("pos", 6), rep("neg", 4), rep("neg", 10),
                   "neg", "pos")
fair_groups <- c(rep("G1", 20), rep("G2", 20), "G3", "G3")
fair_pred <- binary_prediction(fair_truth, fair_response)
fair_lookup <- setNames(fair_groups, as.character(seq_along(fair_groups)))
fair_gaps <- compute_fairness_gaps(fair_pred, NULL, "pos", pta_lookup = fair_lookup)
ok("a PTA group with fewer than 5 samples of a class is left out of that class's gap",
   isTRUE(all.equal(fair_gaps[["fairness.tpr"]], 0.2)) && isTRUE(all.equal(fair_gaps[["fairness.fpr"]], 0.1)) &&
     isTRUE(all.equal(fair_gaps[["fairness.bacc"]], abs((0.8 + 0.9) / 2 - (0.6 + 1.0) / 2))))
# Distinct samples: a group of 2 positives and 2 negatives predicted in three
# repeats (12 predictions) still has 2 of each and stays out, so with one
# other group no gap is left.
repeat_truth <- c(rep("pos", 6), rep("neg", 6), "pos", "pos", "neg", "neg")
repeat_pred <- binary_prediction(repeat_truth, repeat_truth)
small_and_big <- c(rep("big", 12), rep("small", 4))
repeat_lookup <- setNames(small_and_big, as.character(seq_along(small_and_big)))
repeated_pred <- do.call(c, list(repeat_pred, repeat_pred, repeat_pred, keep_duplicates = TRUE))
repeated_stats <- fairness_group_stats(repeated_pred, NULL, "pos", pta_lookup = repeat_lookup)
ok("group sizes count distinct samples, not repeated predictions",
   length(repeated_pred$row_ids) == 3 * length(repeat_truth) &&
     repeated_stats$n_pos[repeated_stats$pta == "small"] == 2 &&
     all(is.na(compute_fairness_gaps(repeated_pred, NULL, "pos", pta_lookup = repeat_lookup))))
# The note step 14 prints names the groups left out and the gaps they miss.
fair_note <- fairness_gap_note(fairness_group_stats(fair_pred, NULL, "pos", pta_lookup = fair_lookup), "pos")
ok("the fairness note says how the gaps are computed and lists the groups left out",
   grepl("pooled out-of-fold predictions", fair_note, fixed = TRUE) &&
     grepl("G3 (1 'pos', 1 other: left out of TPR, FPR, balanced accuracy)", fair_note, fixed = TRUE) &&
     !grepl("G1 (", fair_note, fixed = TRUE))
# The groups left out are listed in alphabetical order, whatever the order of
# the predictions: add a second small group, G0 (1 positive, 1 negative),
# after G3 and check that the note lists G0 first.
sorted_truth <- c(fair_truth, "pos", "neg")
sorted_response <- c(fair_response, "pos", "neg")
sorted_groups <- c(fair_groups, "G0", "G0")
sorted_lookup <- setNames(sorted_groups, as.character(seq_along(sorted_groups)))
sorted_note <- fairness_gap_note(fairness_group_stats(binary_prediction(sorted_truth, sorted_response), NULL, "pos",
                                                      pta_lookup = sorted_lookup), "pos")
position_g0 <- regexpr("G0 (", sorted_note, fixed = TRUE)
position_g3 <- regexpr("G3 (", sorted_note, fixed = TRUE)
ok("the groups left out are listed in alphabetical order",
   position_g0 > 0 && position_g3 > 0 && position_g0 < position_g3)
# Pooled, not per fold: on the LODO folds of the toy task each fold tests one
# site, so with the site as PTA a fold has a single group and no gap; the
# mean of per-fold gaps was therefore NA. aggregate_benchmark_scores() must
# give the gaps of the pooled predictions instead, as the last three columns.
site_lookup <- group_lookup
bench_fair <- aggregate_benchmark_scores(res_lodo, lapply(measures, msr), task, "case",
                                         fairness_active = TRUE, pta_lookup = site_lookup)
pooled_fair <- compute_fairness_gaps(pool_outer_predictions(res_lodo, "kknn"), task, "case", pta_lookup = site_lookup)
ok("benchmark fairness gaps come from the pooled out-of-fold predictions, after the fold means",
   identical(tail(names(bench_fair), 3), c("fairness.fpr", "fairness.tpr", "fairness.bacc")) &&
     !is.na(bench_fair$fairness.fpr) &&
     isTRUE(all.equal(unlist(bench_fair[1, c("fairness.fpr", "fairness.tpr", "fairness.bacc")]), pooled_fair)) &&
     isTRUE(all.equal(bench_fair$classif.bacc,
                      aggregate_benchmark_scores(res_lodo, lapply(measures, msr), task, "case")$classif.bacc)))

# ── 22. folds whose fold means mislead: warning or note ──────────────────────
# fold_mean_problems() (step 14) looks at each outer fold's test part (the
# class_counts column of fold_metrics) and at how many folds each metric has
# a value in (fold_metric_spread()):
#   - a fold of one class or one sample, or a metric with no value in some
#     folds: a warning that points to the pooled out-of-fold metrics;
#   - a multi-class fold that lacks some classes: a note with each method's
#     pooled balanced accuracy;
#   - folds that hold every class: neither.
# toy_fold_metrics(): a per-fold table as step 14 labels it, one method.
toy_fold_metrics <- function(n_test, class_counts, bacc, f1 = NULL) {
  out <- data.frame(method = "Random Forest", iteration = seq_along(n_test), n_test = n_test,
                    class_counts = class_counts, `balanced accuracy` = bacc, check.names = FALSE)
  if (!is.null(f1)) out$f1 <- f1
  out
}
clean_folds <- toy_fold_metrics(c(8, 8, 8), rep("Diseased=4; Healthy=4", 3), c(0.8, 0.7, 0.9), f1 = c(0.8, 0.6, 0.9))
one_class_folds <- toy_fold_metrics(c(8, 8, 8), c("Diseased=4; Healthy=4", "Diseased=0; Healthy=8", "Diseased=4; Healthy=4"),
                                    c(0.8, 1.0, 0.9), f1 = c(0.8, NA, 0.9))
one_sample_folds <- toy_fold_metrics(c(1, 1, 1), c("Diseased=1; Healthy=0", "Diseased=0; Healthy=1", "Diseased=0; Healthy=1"),
                                     c(1, 0, 1))
some_class_folds <- toy_fold_metrics(c(9, 9, 9), c("a=3; b=3; c=3", "a=4; b=5; c=0", "a=3; b=3; c=3"), c(0.8, 0.6, 0.7))
# Both classes in every fold, but F1 has no value in one fold (e.g. no sample
# called positive there): a warning about that only.
missing_only_folds <- toy_fold_metrics(c(8, 8, 8), rep("Diseased=4; Healthy=4", 3), c(0.8, 0.5, 0.9),
                                       f1 = c(0.8, NA, 0.9))
# A three-class target with one single-class fold: AUC is not scored there.
multi_one_class_folds <- toy_fold_metrics(c(9, 9, 9), c("a=3; b=3; c=3", "a=9; b=0; c=0", "a=3; b=3; c=3"),
                                          c(0.8, 1.0, 0.7))
pooled_toy <- data.frame(method = "Random Forest", `balanced accuracy` = 0.55, check.names = FALSE)
clean_problems <- fold_mean_problems(clean_folds, fold_metric_spread(clean_folds), pooled_toy)
one_class_problems <- fold_mean_problems(one_class_folds, fold_metric_spread(one_class_folds), pooled_toy)
one_sample_problems <- fold_mean_problems(one_sample_folds, fold_metric_spread(one_sample_folds), pooled_toy)
some_class_problems <- fold_mean_problems(some_class_folds, fold_metric_spread(some_class_folds), pooled_toy)
missing_only_problems <- fold_mean_problems(missing_only_folds, fold_metric_spread(missing_only_folds), pooled_toy)
multi_one_class_problems <- fold_mean_problems(multi_one_class_folds, fold_metric_spread(multi_one_class_folds), pooled_toy)
ok("folds that hold every class: no warning and no note",
   is.null(clean_problems$warning) && is.null(clean_problems$note))
ok("a single-class fold and a metric missing in a fold: a warning naming both and pointing to oof_metrics.csv",
   grepl("1 of 3 outer folds test a single class (folds 2)", one_class_problems$warning, fixed = TRUE) &&
     grepl("Random Forest f1 (2 of 3 folds)", one_class_problems$warning, fixed = TRUE) &&
     grepl("metrics/oof_metrics.csv", one_class_problems$warning, fixed = TRUE) &&
     is.null(one_class_problems$note))
ok("single-sample folds (outer loo without groups): a warning that says what to change",
   grepl("3 of 3 outer folds test a single sample", one_sample_problems$warning, fixed = TRUE) &&
     grepl("set dataset.group, or use evaluation.outer: cv", one_sample_problems$warning, fixed = TRUE) &&
     !grepl("Single-class folds come from", one_sample_problems$warning, fixed = TRUE))
ok("a metric missing in some folds only: a warning without the one-class and one-sample sentences",
   grepl("Random Forest f1 (2 of 3 folds)", missing_only_problems$warning, fixed = TRUE) &&
     !grepl("In a fold with one class", missing_only_problems$warning, fixed = TRUE) &&
     !grepl("folds come from", missing_only_problems$warning, fixed = TRUE))
ok("a single-class fold of a multi-class target: AUC is not named",
   grepl("1 of 3 outer folds test a single class (folds 2)", multi_one_class_problems$warning, fixed = TRUE) &&
     !grepl("AUC", multi_one_class_problems$warning, fixed = TRUE) &&
     grepl("AUC, PR AUC", one_class_problems$warning, fixed = TRUE))
ok("a multi-class fold that lacks a class: a note with the pooled balanced accuracy, no warning",
   is.null(some_class_problems$warning) &&
     grepl("1 of 3 outer folds test only some of the 3 classes", some_class_problems$note, fixed = TRUE) &&
     grepl("Random Forest 0.550", some_class_problems$note, fixed = TRUE))

# ── 23. majority_fold_label(): a tie between fold labels ─────────────────────
# Under repeated_cv or subsampling a sample can be tested by several folds,
# and step 14 gives it the label most of them gave (predictions.csv, the
# prediction overview). With an even split, the tie must go to the class its
# averaged probabilities favour (divided by the class's training share under
# the class-prior correction), not to the class whose name sorts first.
# Two classes; "Diseased" sorts before "Healthy". Training shares 0.4 / 0.6.
two_weights <- c(Diseased = 0.4, Healthy = 0.6)
ok("a clear majority wins, whatever the probabilities",
   majority_fold_label(c("Healthy", "Healthy", "Diseased"),
                       c(Diseased = 0.9, Healthy = 0.1), two_weights) == "Healthy")
ok("one fold, one label: that label",
   majority_fold_label("Diseased", c(Diseased = 0.2, Healthy = 0.8), two_weights) == "Diseased")
# A tie with mean P(Diseased) 0.45 / P(Healthy) 0.55: without the
# correction (weights 1) Healthy has the larger probability and wins; the
# alphabetical rule would have said Diseased.
ok("a tie goes to the larger mean probability, not the first name (no correction)",
   majority_fold_label(c("Diseased", "Healthy"), c(Diseased = 0.45, Healthy = 0.55),
                       c(Diseased = 1, Healthy = 1)) == "Healthy")
# With the correction P(Diseased) 0.45 is above its training share 0.4, so
# Diseased wins (0.45 / 0.4 > 0.55 / 0.6), as each fold would decide.
ok("a tie under the class-prior correction: probability over training share",
   majority_fold_label(c("Healthy", "Diseased"), c(Diseased = 0.45, Healthy = 0.55),
                       two_weights) == "Diseased")
# Three classes tied one vote each (three repeats): the largest mean
# probability wins; a class with fewer votes is never chosen, even with a
# higher probability.
three_probs <- c(dairy = 0.2, fish = 0.3, meat = 0.5)
three_weights <- c(dairy = 1, fish = 1, meat = 1)
ok("a three-way tie goes to the largest mean probability",
   majority_fold_label(c("dairy", "fish", "meat"), three_probs, three_weights) == "meat")
ok("only the tied top classes compete",
   majority_fold_label(c("dairy", "fish", "dairy", "fish"), three_probs, three_weights) == "fish")
ok("a missing probability never wins a tie",
   majority_fold_label(c("dairy", "fish"), c(dairy = NA, fish = 0.1, meat = 0.9), three_weights) == "fish")

# Reached only when every check above has passed.
cat("\nAll prediction-helper tests passed.\n")
