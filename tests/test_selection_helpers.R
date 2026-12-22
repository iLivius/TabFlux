# Tests for R/tabflux_selection_helpers.R — plain script, no framework.
# With preprocessing.selecting on, select_features() picks the taxa the models
# use: it ranks the taxa, scores ever smaller sets of the top-ranked ones by
# cross-validation (CV), and keeps the smallest set that scores about as well
# as the best. Step 11 (scripts/steps/11_feature_selection.R) runs it for the
# final models, run_outer_evaluation() again in each outer fold of step 14
# when evaluation.nested is on. A fault here changes the taxa every later
# model sees, or stops a run with an error that does not say why.
#
# Checked (the "simple" mode, used above 10 training samples, and the
# helpers of the small-sample "ensemble" mode, without running it):
#   1. The same data and seed keep the same features whatever random-number
#      generator R has active.
#   2. A grouped task never gets more CV folds than it has groups.
#   3. With the class-prior correction on, selection runs and keeps an
#      informative feature.
#   4. A grouped training part with a single group stops with a message that
#      says what to change, naming the outer fold when it runs in one.
#   5. Small-sample mode: inner folds an 80 % subsample can fill (4 or 5), or
#      a stop with advice below 5 groups / a largest class of 5.
#   6. Small-sample mode: with a single-point Pareto front the vote keeps the
#      median subset size, not 1 taxon.
#   7. Simple mode: folds whose training part lacks a class give one warning;
#      ranger's raw "Dropped unused factor level" warnings are silenced; a
#      tie of every subset size on such folds is warned about.
#   8. The prefilter's ranking (rank_prefilter_taxa()): taxa with one value
#      in every sample are left out; the rest go highest information gain
#      first, equal gains highest variance first, then in name order, gain-0
#      taxa included; a budget cut through equal gains follows that order.
#   9. Simple mode: empty taxa never reach RFE, and at the budget cut taxa
#      of equal gain are taken highest variance first; with 99 or more
#      usable taxa RFE goes down to 10 taxa, not 2.
#  10. Simple mode: adding empty and flat taxa, even across the num_col
#      line, changes neither the kept taxa nor where the random-number
#      generator ends (with RFE running): the budget and the smallest subset
#      are counted from the usable taxa.
#  11. Simple mode: with fewer than 2 usable taxa every taxon is kept (a
#      warning, no stop); with no more usable taxa than RFE's smallest
#      subset (counted from the usable taxa, so exactly 2) those taxa are
#      kept without RFE (a note), without the fold note or warning, and the
#      generator still restarts; with one usable taxon more, RFE runs; at
#      the num_col line, 98 usable taxa go down to 2 and 99 down to 10.
#
# Run from the repository root, in the tabflux-r conda environment or image:
#   Rscript tests/test_selection_helpers.R
#   docker run --rm -v "$PWD:/work" ghcr.io/ilivius/tabflux:1.7.0 Rscript tests/test_selection_helpers.R
# CI runs it in the image it builds (.github/workflows/ci.yml). About a minute.
# Output: one or more PASS lines per check (thirty-four in all), among the tables
# and notes select_features() prints. No SKIP. A failed check stops the script
# with an error and a non-zero exit status; the checks after it do not run.

# Part of the packages a run attaches in step 02, enough for select_features()
# in "simple" mode. The mlr3 and bbotk (the optimiser behind mlr3fselect) logs
# are switched off, so the search does not print a line per subset.
suppressMessages({
  library(mlr3); library(mlr3learners); library(mlr3pipelines); library(mlr3extralearners)
  library(mlr3fselect); library(mlr3filters); library(paradox); library(data.table); library(future)
})
lgr::get_logger("mlr3")$set_threshold("off"); lgr::get_logger("bbotk")$set_threshold("off")
source(file.path("R", "tabflux_config_helpers.R"))   # report_note() / report_warning(), used by the helpers below
source(file.path("R", "tabflux_selection_helpers.R"))
# MeasureClassifBaccPrior (check 3), and the advice helpers
# (class_change_advice(), advice_sentence()) that select_features() uses in
# its warnings, in every check.
source(file.path("R", "tabflux_training_helpers.R"))
# ok(): stop the script with an error if the condition is FALSE, otherwise
# print "PASS: <label>".
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

# ── toy grouped task (checks 1, 2 and 4) ─────────────────────────────────────
# 90 samples from 3 studies (ds1-ds3, 30 each). The class (a or b) follows a
# hidden signal; good1 and good2 are that signal plus noise, noise1-noise12
# are noise only. set.seed(7): the same table on every run.
set.seed(7)
n <- 90
dt <- data.table(lodo = factor(rep(paste0("ds", 1:3), each = n / 3)))
for (j in 1:12) set(dt, j = paste0("noise", j), value = rnorm(n))
signal <- rnorm(n)
dt[, target := factor(ifelse(signal + rnorm(n, sd = 0.4) > 0, "a", "b"))]
dt[, good1 := signal + rnorm(n, sd = 0.3)][, good2 := signal + rnorm(n, sd = 0.5)]
# The study column lodo gets mlr3's group role, as the dataset.group column
# does in a run (step 09), and is kept out of the features: every fold then
# holds out whole studies.
task <- as_task_classif(dt, target = "target", id = "toy")
task$set_col_roles("lodo", "group")
task$col_roles$feature <- setdiff(task$col_roles$feature, "lodo")

# ── 1. same features whatever the random-number generator ────────────────────
# A parallel back end switches R to the L'Ecuyer-CMRG generator. From the same
# seed, the two generator kinds draw different CV splits for scoring the
# subsets, and so can keep a different number of features. select_features()
# names the generator kind (Mersenne-Twister) when it sets its seed
# (seed + 1000), so both kinds must give the same features here.

# Switch R to the generator `kind`, run select_features() on a fresh copy of
# the toy task and return the names of the features it keeps. The seed is
# always 42, so only the generator kind differs between calls. Its notes are
# silenced; out_dir is a throwaway temporary folder.
select_under <- function(kind) {
  suppressWarnings(RNGkind(kind))
  suppressMessages(select_features(task_train = task$clone(deep = TRUE), seed = 42,
                                   num_threads = 2, out_dir = tempfile())$selected_feats)
}
mt <- select_under("Mersenne-Twister")
le <- select_under("L'Ecuyer-CMRG")
# Back to R's default generator for the rest of the file.
suppressWarnings(RNGkind("Mersenne-Twister"))
# Same features under both kinds, the same again on a repeat call, and at
# least one of the two informative features kept.
ok("selection ignores the ambient RNG kind", identical(sort(mt), sort(le)))
ok("selection is repeatable", identical(sort(mt), sort(select_under("Mersenne-Twister"))))
ok("an informative feature survived (good1 or good2)", any(c("good1", "good2") %in% mt))

# ── 2. CV folds capped by the number of groups ───────────────────────────────
# Subsets are scored by up to 5-fold CV, and on a grouped task each fold holds
# out whole groups: 3 studies cannot fill 5 folds, and an empty fold would
# stop the run later. select_features() lowers the folds to 3 and says so in
# a note (report_note(), an R message when no report is being rendered).
# The handler below stores every message instead of printing it;
# capture.output() hides the printed result table.
fs_messages <- character(0)
withCallingHandlers(
  invisible(capture.output(
    select_features(task_train = task$clone(deep = TRUE), seed = 1, num_threads = 1, out_dir = tempfile())
  )),
  message = function(m) {
    fs_messages <<- c(fs_messages, conditionMessage(m))
    invokeRestart("muffleMessage")
  }
)
ok("inner folds capped by the number of groups (3 folds for 3 studies)",
   any(grepl("reduced to 3 folds (number of groups)", fs_messages, fixed = TRUE)))

# ── 3. feature selection with the class-prior correction ─────────────────────
# With evaluation.prior_correction on (the config default; select_features()
# itself defaults to off, as in checks 1 and 2), the predicted class is the one
# whose probability, divided by the class's share of the training samples, is
# largest (plain largest probability favours the majority class).
# select_features() then ranks subsets by the balanced accuracy of that
# decision (MeasureClassifBaccPrior, from R/tabflux_training_helpers.R,
# sourced at the top), on random-forest probabilities.
# Toy data: 100 samples in three unbalanced classes (a 70, b 20, c 10), no
# groups. f1-f3 carry the class: noise plus the class number (a 1, b 2, c 3);
# f4-f30 are noise only. set.seed(5): the same table on every run.
set.seed(5)
dsel <- data.frame(target = factor(c(rep("a", 70), rep("b", 20), rep("c", 10))))
# `if`, not ifelse(): ifelse() on a single TRUE returns only the first class
# number, which would shift the whole column by one constant (no signal).
for (j in 1:30) dsel[[paste0("f", j)]] <- rnorm(100) + if (j <= 3) as.integer(dsel$target) else 0
tsel <- mlr3::as_task_classif(dsel, target = "target")
fs_c <- select_features(task_train = tsel$clone(deep = TRUE), seed = 1, num_threads = 1,
                        out_dir = file.path(tempdir(), "fs_prior"), prior_correction = TRUE)
# The kept subset is not empty, holds only the task's own features, and keeps
# at least one of f1-f3.
stopifnot(length(fs_c$selected_feats) >= 1, all(fs_c$selected_feats %in% tsel$feature_names))
cat("PASS: feature selection runs with the corrected measure and returns a subset\n")
stopifnot(any(c("f1", "f2", "f3") %in% fs_c$selected_feats))
cat("PASS: that subset holds at least one of the three informative features\n")

# ── 4. a grouped task with a single group ────────────────────────────────────
# Folds hold out whole groups, so with one group in the training part no fold
# can leave samples to fit on, and mlr3 would stop with "No observations",
# which does not say why. select_features() stops first; the last folder of
# out_dir picks the advice: the run's metrics folder (final model, step 11)
# points at the data and evaluation.test_split; an outer fold's folder
# (outer_fold_02, step 14) names the fold and suggests setting
# evaluation.nested to false. The task keeps only study ds1 of the toy task.
one_group_task <- task$clone(deep = TRUE)
one_group_task$filter(which(dt$lodo == "ds1"))
# Run select_features() on the one-study task with the given out_dir and
# return the error message it stops with, or "no stop" (fails the check).
single_group_stop <- function(out_dir) {
  tryCatch({
    suppressMessages(select_features(task_train = one_group_task$clone(deep = TRUE), seed = 1,
                                     num_threads = 1, out_dir = out_dir))
    "no stop"
  }, error = function(e) conditionMessage(e))
}
# One call per place select_features() runs from. The folders need not exist:
# the stop comes before select_features() creates out_dir.
in_run <- single_group_stop(file.path(tempdir(), "one_group", "metrics"))
in_fold <- single_group_stop(file.path(tempdir(), "one_group", "outer_fold_02"))
ok("a grouped task with a single group stops with a message that says what to change",
   startsWith(in_run, "Feature selection: the training part keeps a single group (dataset.group)") &&
     grepl("Use data with more groups, or a smaller evaluation.test_split.", in_run, fixed = TRUE) &&
     startsWith(in_fold, "Feature selection, outer fold 2: the training part keeps a single group (dataset.group)") &&
     grepl("set evaluation.nested: false", in_fold, fixed = TRUE))

# ── 5. small-sample mode: inner folds a subsample can fill, or a clear stop ──
# The small-sample (ensemble) mode splits each 80 % subsample into CV folds:
# whole groups, or class by class. Five fixed folds left a fold empty on
# 5 + 5 data or 5 groups, and mlr3 stopped with an error that blamed a wrong
# cause. ensemble_inner_folds() must give 4 folds there, 5 from 6 groups or
# a largest class of 6, and stop with advice below 5 (xgboost's hold-out for
# early stopping then comes out empty whatever the fold count).
# small_task(): a task from a class vector and, optionally, a group vector
# (group role, as dataset.group in step 09; otherwise the class is the
# stratum). Two noise features; only the fold counts matter here.
small_task <- function(target, group = NULL) {
  d <- data.table(f1 = rnorm(length(target)), f2 = rnorm(length(target)), target = factor(target))
  if (!is.null(group)) d[, grp := factor(group)]
  t <- as_task_classif(d, target = "target", id = "small")
  if (!is.null(group)) {
    t$set_col_roles("grp", "group")
    t$col_roles$feature <- setdiff(t$col_roles$feature, "grp")
  } else {
    t$set_col_roles("target", c("target", "stratum"))
  }
  t
}
# folds_and_notes(): the fold count and the notes given, or the error text.
folds_and_notes <- function(task, where = "") {
  notes <- character(0)
  folds <- tryCatch(
    withCallingHandlers(ensemble_inner_folds(task, where),
                        message = function(m) { notes <<- c(notes, conditionMessage(m)); invokeRestart("muffleMessage") }),
    error = function(e) conditionMessage(e))
  list(folds = folds, notes = notes)
}
set.seed(4)
five_five <- folds_and_notes(small_task(rep(c("a", "b"), each = 5)))
six_four <- folds_and_notes(small_task(c(rep("a", 6), rep("b", 4))))
five_groups <- folds_and_notes(small_task(rep(c("a", "b"), 5), group = rep(paste0("g", 1:5), 2)))
six_groups <- folds_and_notes(small_task(rep(c("a", "b"), 5), group = c(paste0("g", 1:6), paste0("g", 1:4))))
ok("5 + 5 samples: 4 inner folds, with a note; 6 + 4: 5 folds, no note",
   identical(five_five$folds, 4L) && length(five_five$notes) == 1 &&
     grepl("inner folds reduced to 4 (largest class has 5 samples)", five_five$notes, fixed = TRUE) &&
     identical(six_four$folds, 5L) && length(six_four$notes) == 0)
ok("5 groups: 4 inner folds; 6 groups: 5",
   identical(five_groups$folds, 4L) && identical(six_groups$folds, 5L))
four_four <- folds_and_notes(small_task(rep(c("a", "b"), each = 4)))
four_groups_fold <- folds_and_notes(small_task(rep(c("a", "b"), 4), group = rep(paste0("g", 1:4), 2)), where = ", outer fold 2")
ok("4 + 4 samples or 4 groups: a stop naming preprocessing.selecting, and in an outer fold evaluation.nested",
   is.character(four_four$folds) &&
     grepl("Feature selection: the training part has 8 samples (largest class 4 samples)", four_four$folds, fixed = TRUE) &&
     grepl("preprocessing.selecting: false", four_four$folds, fixed = TRUE) &&
     !grepl("evaluation.nested", four_four$folds, fixed = TRUE) &&
     grepl("Feature selection, outer fold 2: the training part has 8 samples (4 groups)", four_groups_fold$folds, fixed = TRUE) &&
     grepl("evaluation.nested: false", four_groups_fold$folds, fixed = TRUE))
# The requirement named in the stop follows the design: groups only with
# dataset.group, the largest class otherwise.
ok("the stop names 5 groups when grouped, a class of 5 training samples when not",
   grepl("needs 5 or more groups (dataset.group)", four_groups_fold$folds, fixed = TRUE) &&
     !grepl("a class with 5", four_groups_fold$folds, fixed = TRUE) &&
     grepl("needs a class with 5 or more training samples", four_four$folds, fixed = TRUE) &&
     !grepl("groups", four_four$folds, fixed = TRUE))
# The folds work: on an 80 % subsample (as the ensemble draws them) every
# fold of the count ensemble_inner_folds() chose, for 5 + 5 data and for 5
# groups, has samples to test.
folds_all_filled <- function(task, n_folds) {
  sub <- rsmp("subsampling", repeats = 1, ratio = 0.8)
  sub$instantiate(task)
  part <- task$clone(deep = TRUE)$filter(sub$train_set(1))
  cv <- rsmp("cv", folds = n_folds)
  cv$instantiate(part)
  all(sapply(seq_len(cv$iters), function(k) length(cv$test_set(k)) > 0))
}
ok("the chosen fold count on an 80 % subsample of 5 + 5 samples, and of 5 groups, leaves no fold empty",
   folds_all_filled(small_task(rep(c("a", "b"), each = 5)), five_five$folds) &&
     folds_all_filled(small_task(rep(c("a", "b"), 5), group = rep(paste0("g", 1:5), 2)), five_groups$folds))

# ── 6. small-sample mode: the committee size when the front has one point ────
# The vote keeps as many taxa as the knee of the estimated Pareto front. When
# every run sits at one subset size (common when each run is scored on 2
# samples), the front is a single point: mlr3fselect used to return a knee
# of 1 taxon with only a warning, and the vote kept one taxon.
# ensemble_committee_size() must use the median subset size instead, give
# a note, and raise no "no knee point" warning. Built from a made-up result
# table, so no selection is run.
fake_efs <- function(n_features, scores) {
  taxa <- paste0("t", 1:20)
  result <- data.table(
    resampling_iteration = seq_along(n_features),
    learner_id = "rf",
    features = lapply(n_features, function(k) taxa[seq_len(k)]),
    n_features = n_features,
    classif.bacc = scores
  )
  EnsembleFSResult$new(result = result, features = taxa, measure = msr("classif.bacc"))
}
committee_of <- function(efs) {
  notes <- character(0); warns <- character(0)
  size <- withCallingHandlers(ensemble_committee_size(efs),
    message = function(m) { notes <<- c(notes, conditionMessage(m)); invokeRestart("muffleMessage") },
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(size = size, notes = notes, warns = warns)
}
one_point <- committee_of(fake_efs(rep(3L, 6), c(0.5, 1, 0.5, 0, 1, 0.5)))
ok("a single-point front: the median subset size (3), a note, no warning",
   identical(one_point$size, 3L) && length(one_point$warns) == 0 &&
     grepl("The Pareto front has a single point", one_point$notes[1], fixed = TRUE))
many_points <- committee_of(fake_efs(c(2L, 4L, 8L, 16L, 2L, 4L, 8L, 16L), c(0.5, 0.7, 0.8, 0.85, 0.5, 0.7, 0.8, 0.85)))
ok("a front with several points: the estimated knee, with its note",
   many_points$size >= 2 && many_points$size <= 16 &&
     grepl("Estimated knee point", many_points$notes[1], fixed = TRUE))

# ── 7. simple mode: folds without a class are warned about, ranger's noise is not
# Grouped folds are not stratified, so a class found in one study is missing
# from the training part of the fold that holds that study out. The forest
# is fitted there without it (ranger warns "Dropped unused factor level(s)"
# on every fit). select_features() must give one TabFlux warning that names
# the class and the folds, and let none of ranger's raw warnings through.
# 100 samples from 4 studies of 25; class c only in study ds4.
set.seed(9)
dc <- data.table(study = factor(rep(paste0("ds", 1:4), each = 25)))
dc[, target := factor(c(rep(c("a", "b"), length.out = 75), rep(c("a", "b", "c", "c", "c"), 5)))]
for (j in 1:8) set(dc, j = paste0("f", j), value = rnorm(100) + if (j <= 2) as.integer(dc$target) else 0)
task_c <- as_task_classif(dc, target = "target", id = "toy_c")
task_c$set_col_roles("study", "group")
task_c$col_roles$feature <- setdiff(task_c$col_roles$feature, "study")
fs_warnings <- character(0)
invisible(capture.output(withCallingHandlers(
  suppressMessages(select_features(task_train = task_c$clone(deep = TRUE), seed = 1, num_threads = 1,
                                   out_dir = file.path(tempdir(), "fs_class", "outer_fold_03"))),
  warning = function(w) { fs_warnings <<- c(fs_warnings, conditionMessage(w)); invokeRestart("muffleWarning") })))
ok("a selection fold without a class gives one warning naming the fold count, the class and the outer fold, with the grouped advice",
   sum(grepl("Feature selection, outer fold 3: in 1 of 4 folds the training part has no sample of class c.",
             fs_warnings, fixed = TRUE)) == 1 &&
     any(grepl("Merge or drop classes found in only one or two groups.", fs_warnings, fixed = TRUE)))
ok("ranger's raw 'Dropped unused factor level' warnings do not reach the log",
   !any(grepl("Dropped unused factor level", fs_warnings, fixed = TRUE)))
# A training task that lacks a class entirely (an outer fold's training part
# keeps the class name): not counted here; step 14 warns about it.
no_c <- task_c$clone(deep = TRUE)$filter(which(dc$target != "c"))
no_c_folds <- rsmp("cv", folds = 3); no_c_folds$instantiate(no_c)
ok("a class absent from the whole training task is not counted as missing from the folds",
   selection_folds_without_class(no_c, no_c_folds)$folds_without_class == 0)

# Without groups the same warning can come when a class has a single
# training sample: the folds follow the rarest class (2 folds), and the fold
# that tests that sample trains without it. The advice must then speak of
# classes with very few samples, not of groups.
set.seed(10)
du <- data.table(target = factor(c(rep(c("a", "b"), length.out = 59), "c")))
for (j in 1:6) set(du, j = paste0("f", j), value = rnorm(60) + if (j <= 2) as.integer(du$target) else 0)
task_u <- as_task_classif(du, target = "target", id = "toy_u")
task_u$set_col_roles("target", c("target", "stratum"))
u_warnings <- character(0)
invisible(capture.output(withCallingHandlers(
  suppressMessages(select_features(task_train = task_u$clone(deep = TRUE), seed = 1, num_threads = 1,
                                   out_dir = file.path(tempdir(), "fs_ungrouped"))),
  warning = function(w) { u_warnings <<- c(u_warnings, conditionMessage(w)); invokeRestart("muffleWarning") })))
u_fold_warning <- grep("folds the training part has no sample of class c", u_warnings, value = TRUE, fixed = TRUE)
ok("ungrouped: the fold warning advises on classes with very few samples and does not mention groups",
   length(u_fold_warning) == 1 &&
     grepl("preprocessing.min_samples_per_class", u_fold_warning, fixed = TRUE) &&
     !grepl("group", u_fold_warning, fixed = TRUE))

# Extreme case: three studies with one class each. Every fold's training
# part lacks the class it tests, so every subset size scores 0 and the
# one-SE rule keeps the smallest by the tie alone: a second warning says so.
set.seed(12)
dd <- data.table(study = factor(rep(paste0("s", 1:3), each = 15)), target = factor(rep(c("a", "b", "c"), each = 15)))
for (j in 1:6) set(dd, j = paste0("f", j), value = rnorm(45) + if (j <= 2) as.integer(dd$target) else 0)
task_tie <- as_task_classif(dd, target = "target", id = "toy_tie")
task_tie$set_col_roles("study", "group")
task_tie$col_roles$feature <- setdiff(task_tie$col_roles$feature, "study")
tie_warnings <- character(0)
invisible(capture.output(withCallingHandlers(
  suppressMessages(select_features(task_train = task_tie$clone(deep = TRUE), seed = 1, num_threads = 1,
                                   out_dir = file.path(tempdir(), "fs_tie"))),
  warning = function(w) { tie_warnings <<- c(tie_warnings, conditionMessage(w)); invokeRestart("muffleWarning") })))
tie_warning <- grep("every subset size", tie_warnings, value = TRUE, fixed = TRUE)
ok("every subset size scoring the same on folds without a class is warned about as a tie, with what to change",
   length(tie_warning) == 1 &&
     grepl("Feature selection: every subset size scored 0, so the one-SE rule kept the smallest", tie_warning, fixed = TRUE) &&
     grepl("Merge or drop classes found in only one or two groups, or set preprocessing.selecting: false.", tie_warning, fixed = TRUE))

# ── 8. the prefilter's ranking, on a made-up table ───────────────────────────
# Simple mode passes RFE the top of the list that rank_prefilter_taxa()
# returns. Before, the information-gain prefilter filled its budget with
# gain-0 taxa in a random order, so which of them entered RFE changed with
# the number of empty or flat taxa in the table. Now taxa with one value in
# every training sample are left out, the rest go highest gain first; equal
# gains go highest variance first (a taxon that moves more between samples
# is more likely to carry a weak signal), and equal gain and variance go in
# name order. Gain-0 taxa still count (a weak signal can score 0).
# Made-up table of four samples, with made-up gains (no filter is run):
#   - t_top varies, gain 0.5;
#   - t_c, t_b and t_a share a gain of 0.2. t_b varies most (variance 5.33),
#     so it comes first although its name does not; t_c and t_a have the
#     same values in reverse order (same variance, 1.67), so only the name
#     puts t_a before t_c (t_c comes first in the table);
#   - t_zero and t_na have gain 0 and no gain (NA, counted as 0); t_na
#     varies more (1.33 against 0.33), so it comes first;
#   - empty (no reads: -6 after tss_log with the default pseudocount) and
#     flat are constant.
made_up_table <- data.table(
  t_c    = c(4, 3, 2, 1),
  t_b    = c(0, 4, 0, 4),
  t_a    = c(1, 2, 3, 4),
  t_top  = c(0, 5, 0, 5),
  t_zero = c(1, 1, 2, 2),
  t_na   = c(3, 1, 3, 1),
  empty  = c(-6, -6, -6, -6),
  flat   = c(2.5, 2.5, 2.5, 2.5)
)
made_up_gain <- c(t_c = 0.2, t_b = 0.2, t_a = 0.2, t_top = 0.5, t_zero = 0, t_na = NA, empty = 0, flat = 0)
ranking_all <- rank_prefilter_taxa(made_up_table, made_up_gain)
ok("prefilter ranking: constant taxa are left out and counted; the others are kept, gain-0 ones included",
   setequal(ranking_all$taxa, c("t_top", "t_a", "t_b", "t_c", "t_na", "t_zero")) &&
     ranking_all$n_constant == 2 && ranking_all$n_usable == 6 && ranking_all$n_with_gain == 4)
ok("prefilter ranking: highest gain first; equal gains by highest variance, then by name; NA as 0",
   identical(ranking_all$taxa, c("t_top", "t_b", "t_a", "t_c", "t_na", "t_zero")))
# select_features() keeps the top of this list, up to the budget. A budget
# of 2 cuts through the gain-0.2 tie, where variance decides (t_b in, t_a
# out); a budget of 3 cuts through the part of it where gain and variance
# are both equal, where the name decides (t_a in, t_c out).
ranking_cut_2 <- head(ranking_all$taxa, 2)
ranking_cut_3 <- head(ranking_all$taxa, 3)
ok("prefilter ranking: a budget cut through equal gains keeps the higher variance, then the earlier name",
   identical(ranking_cut_2, c("t_top", "t_b")) &&
     identical(ranking_cut_3, c("t_top", "t_b", "t_a")))

# ── 9. select_features(): what reaches RFE ───────────────────────────────────
# Checks 9 to 11 look at the task select_features() hands to RFE. fselect()
# (mlr3fselect) runs RFE; select_features() was sourced into this script's
# workspace, so it finds a function of that name defined here before the
# package's own. The stand-in below notes the taxa of the task it is given
# (elimination_inputs, one entry per call) and then runs the real fselect()
# unchanged; with stop_before_elimination TRUE it stops instead, for checks
# that need only the input (no forests are fitted, so they run fast).
# It is removed again at the end of check 11.
elimination_inputs <- list()
stop_before_elimination <- FALSE
fselect <- function(...) {
  fselect_args <- list(...)
  elimination_inputs[[length(elimination_inputs) + 1]] <<- fselect_args$task$feature_names
  if (stop_before_elimination) stop("stopped before RFE (test)")
  mlr3fselect::fselect(...)
}

# listen_to_selection(): run select_features() (seed 1) on a fresh copy of
# `task` and return the kept taxa (sorted, NULL when it stopped), its notes,
# its warnings, the error text if it stopped, the taxa each RFE call was
# given (rfe_inputs; empty when RFE did not run), and the state of R's
# random-number generator right after the call (rng: .Random.seed, the
# numbers that fix where the next draw comes from). Nothing is printed.
# out_dir: the run's metrics folder, or an outer fold's folder (its name
# then appears in the messages).
listen_to_selection <- function(task, out_dir) {
  notes <- character(0)
  warns <- character(0)
  error_text <- NULL
  fs_run <- NULL
  elimination_inputs <<- list()
  invisible(capture.output(
    fs_run <- tryCatch(
      withCallingHandlers(
        select_features(task_train = task$clone(deep = TRUE), seed = 1, num_threads = 1, out_dir = out_dir),
        message = function(m) { notes <<- c(notes, conditionMessage(m)); invokeRestart("muffleMessage") },
        warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }),
      error = function(e) { error_text <<- conditionMessage(e); NULL })
  ))
  rng_after <- get(".Random.seed", envir = globalenv())
  list(kept = sort(fs_run$selected_feats), notes = notes, warns = warns, error = error_text,
       rfe_inputs = elimination_inputs, rng = rng_after)
}

# Toy data for the budget cut: 30 samples in two classes of 15; n001-n520
# are noise (a few get information gain above 0 by chance, the others gain
# 0), empty01-empty10 are 0 in every sample. 520 usable taxa, so the budget
# is 500 (make_fs_prefilter_budget()): the 10 empty taxa are left out, the
# taxa with gain go first, and the cut falls through the taxa of gain 0,
# which must be taken highest variance first (then by name), not at random
# as the filter orders them, and not in name order. The noise columns all
# have different variances, so here the variance alone decides.
# set.seed(31): the same table on every run.
set.seed(31)
d_cut <- data.table(target = factor(rep(c("a", "b"), each = 15)))
for (j in 1:520) set(d_cut, j = sprintf("n%03d", j), value = rnorm(30))
for (j in 1:10) set(d_cut, j = sprintf("empty%02d", j), value = 0)
task_cut <- as_task_classif(d_cut, target = "target", id = "toy_cut")
# The same filter as select_features(), to know each taxon's gain here.
cut_filter <- flt("information_gain")
cut_filter$calculate(task_cut)
cut_gain <- cut_filter$scores
noise_taxa <- sprintf("n%03d", 1:520)
noise_gain <- cut_gain[noise_taxa]
taxa_with_gain <- noise_taxa[noise_gain > 0]
# The taxa of gain 0 and their variance across the 30 samples.
gain_zero_taxa <- noise_taxa[noise_gain == 0]
gain_zero_variance <- numeric(length(gain_zero_taxa))
for (k in seq_along(gain_zero_taxa)) {
  gain_zero_variance[k] <- var(d_cut[[gain_zero_taxa[k]]])
}
# The taxa of gain 0 that fit in the budget: highest variance first, then
# by name. For comparison, the ones name order alone would take.
gain_zero_slots <- 500 - length(taxa_with_gain)
variance_order <- order(-gain_zero_variance, gain_zero_taxa, method = "radix")
gain_zero_by_variance <- gain_zero_taxa[variance_order]
gain_zero_by_name <- sort(gain_zero_taxa, method = "radix")
expected_rfe_input <- c(taxa_with_gain, head(gain_zero_by_variance, gain_zero_slots))
name_order_input <- c(taxa_with_gain, head(gain_zero_by_name, gain_zero_slots))
stop_before_elimination <- TRUE
cut_run <- listen_to_selection(task_cut, file.path(tempdir(), "fs_cut"))
stop_before_elimination <- FALSE
cut_input <- if (length(cut_run$rfe_inputs) == 1) cut_run$rfe_inputs[[1]] else character(0)
ok("empty taxa never reach RFE",
   length(cut_input) == 500 && !any(startsWith(cut_input, "empty")))
# (The first condition confirms that the cut does fall among taxa of gain
# 0, so that their order matters here; the second that the variance order
# takes other taxa there than the name order would.)
ok("at the budget cut, taxa of equal gain are taken highest variance first",
   length(gain_zero_taxa) > gain_zero_slots &&
     !setequal(expected_rfe_input, name_order_input) &&
     setequal(cut_input, expected_rfe_input))
# 520 usable taxa, so the smallest subset RFE may reach is 10 here (99 or
# more usable taxa with the default num_col of 100), not 2: the subset
# sizes in the note must run from 500 down to 10 and stop there. The check
# looks at the end of the note on purpose: the list that stops at 10 is the
# start of the list that stops at 2 ("..., 12, 10" then ", 8, 6, 5, 4, 3,
# 2"), so a plain "contains" check would also pass if RFE went down to 2.
cut_sizes_text <- paste(make_fs_subset_sizes(start = 500, stop = 10), collapse = ", ")
cut_note_end <- paste0("500 passed to RFE (at most 500); subset sizes = ", cut_sizes_text)
ok("from 99 usable taxa up, RFE goes down to 10 taxa, not 2",
   any(endsWith(trimws(cut_run$notes), cut_note_end)))

# ── 10. empty and flat taxa change neither the kept taxa nor the generator ──
# Toy data: 80 samples in two classes of 40. t01-t16 carry the class, with a
# signal growing from t01 to t16 (set.seed(21) gives 9 of them information
# gain above 0; the others score 0, not always the weakest, because the gain
# is computed on binned values); t17-t24 are noise only: 24 taxa, 25
# columns. The same table again with 100 empty taxa (0 in every sample) and
# 10 flat ones (2.5 in every sample): 134 taxa, 135 columns, across the
# num_col line (100 columns). The prefilter's budget and the smallest subset
# RFE may reach (2 taxa below num_col, otherwise 10) are counted from the 24
# usable taxa in both, so the added taxa change neither. RFE runs for real
# here.
set.seed(21)
dg <- data.table(target = factor(rep(c("a", "b"), each = 40)))
for (j in 1:24) {
  signal_strength <- if (j <= 16) 0.4 + j / 16 else 0
  set(dg, j = sprintf("t%02d", j), value = rnorm(80) + signal_strength * as.integer(dg$target))
}
task_gain <- as_task_classif(dg, target = "target", id = "toy_gain")
dg_padded <- copy(dg)
for (j in 1:100) set(dg_padded, j = sprintf("empty%03d", j), value = 0)
for (j in 1:10) set(dg_padded, j = sprintf("flat%02d", j), value = 2.5)
task_padded <- as_task_classif(dg_padded, target = "target", id = "toy_gain_padded")
gain_plain <- listen_to_selection(task_gain, file.path(tempdir(), "fs_gain"))
gain_padded <- listen_to_selection(task_padded, file.path(tempdir(), "fs_gain_padded"))
# The 24 t-taxa vary, so all of them go to RFE, those with gain 0 too.
gain_filter <- flt("information_gain")
gain_filter$calculate(task_gain)
n_with_gain <- sum(gain_filter$scores > 0)
padded_input <- if (length(gain_padded$rfe_inputs) == 1) gain_padded$rfe_inputs[[1]] else character(0)
ok("RFE gets every taxon that varies, those with gain 0 included, and no empty or flat one",
   setequal(padded_input, sprintf("t%02d", 1:24)) && n_with_gain < 24)
# The note's budget ("at most 24") and subset sizes (from 24 down to 2,
# make_fs_subset_sizes()) are counted from the 24 usable taxa, not from the
# 134 candidates.
expected_sizes_text <- paste(make_fs_subset_sizes(start = 24, stop = 2), collapse = ", ")
expected_note <- sprintf("Applied information-gain prefilter before RFE: 134 candidate features; 110 constant in the training samples, dropped; %d with information gain above 0; 24 passed to RFE (at most 24); subset sizes = %s",
                         n_with_gain, expected_sizes_text)
ok("the prefilter note gives the candidates, the constant taxa dropped, the taxa with gain and the taxa passed to RFE, with the budget and subset sizes counted from the usable taxa",
   any(grepl(expected_note, gain_padded$notes, fixed = TRUE)))
# The kept taxa alone could come out the same by luck: the signal in t01-t16
# is strong enough that RFE may keep the same taxa even when its random
# draws move. So the generator must also end in the same state with and
# without the added taxa. That holds because the CV folds are drawn before
# the prefilter (from seed + 1000, the same in both runs), the generator
# restarts right after it (seed + 1007; seed 1 here, so 1008), and RFE
# scores the same subset sizes in both: every later draw is then the same.
# Without the restart, the filter's one random number per taxon (134
# against 24) would leave it at different points; with the smallest subset
# counted from every candidate taxon, the padded table would stop RFE at 10
# taxa instead of 2 and fit fewer forests.
ok("adding empty and flat taxa across the num_col line changes neither the kept taxa nor where the generator ends (RFE ran in both, restart at 1008)",
   length(gain_plain$rfe_inputs) == 1 && length(gain_padded$rfe_inputs) == 1 &&
     identical(gain_plain$kept, gain_padded$kept) &&
     identical(gain_plain$rng, gain_padded$rng) &&
     any(grepl("Feature selection RNG seed reset to 1008 after the prefilter", gain_padded$notes, fixed = TRUE)))

# ── 11. too few usable taxa: RFE or the whole selection is skipped ───────────
# Fewer than 2 taxa that vary: nothing to select from. 40 samples; only v1
# varies (it carries the class), 5 empty and 3 flat taxa. Every taxon is
# kept, as with preprocessing.selecting: false, with one warning that names
# the outer fold the selection ran in; no stop, and RFE does not run.
set.seed(30)
d_one <- data.table(target = factor(rep(c("a", "b"), each = 20)))
set(d_one, j = "v1", value = rnorm(40) + 2 * as.integer(d_one$target))
for (j in 1:5) set(d_one, j = sprintf("empty%d", j), value = 0)
for (j in 1:3) set(d_one, j = sprintf("flat%d", j), value = 1.5)
task_one <- as_task_classif(d_one, target = "target", id = "toy_one_usable")
one_usable <- listen_to_selection(task_one, file.path(tempdir(), "fs_one", "outer_fold_02"))
ok("fewer than 2 usable taxa: no stop, selection skipped, every taxon kept, one warning naming the fold",
   is.null(one_usable$error) &&
     length(one_usable$rfe_inputs) == 0 &&
     identical(one_usable$kept, sort(task_one$feature_names)) &&
     length(one_usable$warns) == 1 &&
     startsWith(one_usable$warns, "Feature selection, outer fold 2: 1 of the 9 candidate taxa has more than one value across the 40 training samples") &&
     grepl("all 9 taxa are kept", one_usable$warns, fixed = TRUE))
# No more usable taxa than the smallest subset RFE may keep. That subset is
# counted from the usable taxa: 2 below 99 of them (num_col 100), so the
# skip happens with exactly 2 usable taxa, which is also the boundary (RFE
# could not drop any of them). 60 samples from 3 studies of 20; class a
# only in study ds1, class b in ds2 and ds3. v01-v02 carry the class, plus
# 100 empty taxa: 102 taxa (103 columns, past num_col), yet the smallest
# subset is 2, not 10, because the empty taxa do not count. The studies are
# the CV groups: 3 folds (fewer than 5), and the fold that holds out ds1
# trains without class a. On the skip path neither the note on fewer folds
# nor the warning about a fold without a class may be given, since no CV
# runs on those folds.
# The same table again with 20 more empty taxa (122 taxa) must leave the
# generator in the same state: the restart after the prefilter also runs
# when RFE is skipped.
set.seed(50)
d_edge <- data.table(study = factor(rep(paste0("ds", 1:3), each = 20)),
                     target = factor(rep(c("a", "b", "b"), each = 20)))
for (j in 1:2) set(d_edge, j = sprintf("v%02d", j), value = rnorm(60) + 2 * as.integer(d_edge$target))
for (j in 1:100) set(d_edge, j = sprintf("empty%03d", j), value = 0)
d_edge_padded <- copy(d_edge)
for (j in 101:120) set(d_edge_padded, j = sprintf("empty%03d", j), value = 0)
# The study column gets mlr3's group role and is kept out of the taxa, as in
# the toy grouped task at the top of this file.
make_edge_task <- function(edge_table, task_id) {
  edge_task <- as_task_classif(edge_table, target = "target", id = task_id)
  edge_task$set_col_roles("study", "group")
  edge_task$col_roles$feature <- setdiff(edge_task$col_roles$feature, "study")
  edge_task
}
task_edge <- make_edge_task(d_edge, "toy_edge")
task_edge_padded <- make_edge_task(d_edge_padded, "toy_edge_padded")
edge_run <- listen_to_selection(task_edge, file.path(tempdir(), "fs_edge"))
edge_padded_run <- listen_to_selection(task_edge_padded, file.path(tempdir(), "fs_edge_padded"))
ok("as many usable taxa as RFE's smallest subset (2, counted from the usable taxa): RFE skipped, those taxa kept, with a note",
   is.null(edge_run$error) &&
     length(edge_run$rfe_inputs) == 0 &&
     identical(edge_run$kept, c("v01", "v02")) &&
     any(grepl("Feature selection: only 2 of 102 candidate taxa vary across the training samples, no more than the smallest subset RFE may keep (2), so RFE is skipped and all 2 are kept.",
               edge_run$notes, fixed = TRUE)))
ok("when RFE is skipped, no note on fewer folds and no warning about a fold without a class",
   length(edge_run$warns) == 0 &&
     !any(grepl("resampling reduced", edge_run$notes, fixed = TRUE)))
ok("when RFE is skipped, the generator still restarts after the prefilter: more empty taxa leave it in the same state",
   is.null(edge_padded_run$error) &&
     length(edge_padded_run$rfe_inputs) == 0 &&
     identical(edge_run$rng, edge_padded_run$rng))
# Just past the boundary: one usable taxon more than the smallest subset.
# 60 samples; s1-s2 carry the class, s3 is noise, plus 100 empty taxa: 103
# taxa (104 columns, past num_col). Counted from the 3 usable taxa the
# smallest subset is 2, so RFE runs on s1-s3 and scores 3 and 2 taxa;
# counted from every candidate taxon it would be 10, and RFE would be
# skipped. Only the input to RFE is needed, so it stops there.
set.seed(40)
d_three <- data.table(target = factor(rep(c("a", "b"), each = 30)))
for (j in 1:2) set(d_three, j = paste0("s", j), value = rnorm(60) + 3 * as.integer(d_three$target))
set(d_three, j = "s3", value = rnorm(60))
for (j in 1:100) set(d_three, j = sprintf("empty%03d", j), value = 0)
task_three <- as_task_classif(d_three, target = "target", id = "toy_three_usable")
stop_before_elimination <- TRUE
three_usable <- listen_to_selection(task_three, file.path(tempdir(), "fs_three"))
stop_before_elimination <- FALSE
three_input <- if (length(three_usable$rfe_inputs) == 1) three_usable$rfe_inputs[[1]] else character(0)
ok("one usable taxon more than RFE's smallest subset: RFE runs on the usable taxa, down to 2, the empty taxa not counted",
   setequal(three_input, c("s1", "s2", "s3")) &&
     any(grepl("Applied information-gain prefilter before RFE: 103 candidate features; 100 constant in the training samples, dropped;",
               three_usable$notes, fixed = TRUE)) &&
     any(grepl("3 passed to RFE (at most 3); subset sizes = 3, 2", three_usable$notes, fixed = TRUE)))
# The num_col line itself, counted from the usable taxa. RFE goes down to 2
# taxa when the usable taxa plus the class column make fewer than num_col
# (100) columns, otherwise to 10: 98 usable taxa give 99 columns (down to
# 2), 99 usable taxa give 100 columns (down to 10). Toy data: 30 samples in
# two classes of 15; u01-u99 are noise, plus 10 empty taxa that must not
# count. The 98-taxa table is the same without u99. Only the note is
# needed, so it stops before RFE. As in check 9, the note is checked at its
# end, because the list that stops at 10 is the start of the list that
# stops at 2.
set.seed(60)
d_line <- data.table(target = factor(rep(c("a", "b"), each = 15)))
for (j in 1:99) set(d_line, j = sprintf("u%02d", j), value = rnorm(30))
for (j in 1:10) set(d_line, j = sprintf("empty%02d", j), value = 0)
d_line_98 <- copy(d_line)
set(d_line_98, j = "u99", value = NULL)
task_line_99 <- as_task_classif(d_line, target = "target", id = "toy_line_99")
task_line_98 <- as_task_classif(d_line_98, target = "target", id = "toy_line_98")
stop_before_elimination <- TRUE
line_99_run <- listen_to_selection(task_line_99, file.path(tempdir(), "fs_line_99"))
line_98_run <- listen_to_selection(task_line_98, file.path(tempdir(), "fs_line_98"))
stop_before_elimination <- FALSE
# What the end of each note must be: every usable taxon passed on (the
# budget, 500 at least, is larger than the usable taxa), then the subset
# sizes down to 10 or 2.
line_99_end <- paste0("99 passed to RFE (at most 99); subset sizes = ",
                      paste(make_fs_subset_sizes(start = 99, stop = 10), collapse = ", "))
line_98_end <- paste0("98 passed to RFE (at most 98); subset sizes = ",
                      paste(make_fs_subset_sizes(start = 98, stop = 2), collapse = ", "))
ok("at the num_col line, counted from the usable taxa: 98 usable taxa go down to 2, 99 down to 10",
   any(endsWith(trimws(line_98_run$notes), line_98_end)) &&
     any(endsWith(trimws(line_99_run$notes), line_99_end)))
# The stand-in fselect() is no longer needed.
rm(fselect)

# Printed only when every check above passed.
cat("\nAll selection-helper tests passed.\n")
