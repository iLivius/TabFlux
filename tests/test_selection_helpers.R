# Tests for R/tabflux_selection_helpers.R — plain script, no framework.
# With preprocessing.selecting on, select_features() picks the taxa the models
# use: it ranks the taxa, scores ever smaller sets of the top-ranked ones by
# cross-validation (CV), and keeps the smallest set that scores about as well
# as the best. Step 11 (scripts/steps/11_feature_selection.R) runs it for the
# final models, run_outer_evaluation() again in each outer fold of step 14
# when evaluation.nested is on. A fault here changes the taxa every later
# model sees, or stops a run with an error that does not say why.
#
# Checked (only the "simple" mode, used above 10 training samples):
#   1. The same data and seed keep the same features whatever random-number
#      generator R has active.
#   2. A grouped task never gets more CV folds than it has groups.
#   3. With the class-prior correction on, selection runs and keeps an
#      informative feature.
#   4. A grouped training part with a single group stops with a message that
#      says what to change, naming the outer fold when it runs in one.
#
# Run from the repository root, in the tabflux-r conda environment or image:
#   Rscript tests/test_selection_helpers.R
#   docker run --rm -v "$PWD:/work" ghcr.io/ilivius/tabflux:1.7.0 Rscript tests/test_selection_helpers.R
# CI runs it in the image it builds (.github/workflows/ci.yml). Under a minute.
# Output: one or more PASS lines per check (seven in all), among the tables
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
# decision (MeasureClassifBaccPrior, sourced below), on random-forest
# probabilities.
source(file.path("R", "tabflux_training_helpers.R"))   # MeasureClassifBaccPrior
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

# Printed only when every check above passed.
cat("\nAll selection-helper tests passed.\n")
