# =============================================================================
# Step 09 of 19: Define Task
# =============================================================================
# Why this step
#   Scores are honest only on samples that played no part in training, and
#   learners compare fairly only on the same splits. Samples of one study,
#   site or field share traits (protocol, sequencing run, place) a model can
#   learn instead of the biology, so with dataset.group set whole groups stay
#   on one side of every split. This step turns the normalized table into an
#   mlr3 task (the table plus each column's role), reserves the optional
#   internal test set and draws, once, the outer folds scored in step 14.
#
# Takes in
#   - step 02: report_note() and the helpers of R/tabflux_evaluation_helpers.R
#   - step 03: seed, num_jobs, num_threads, fast_tuning, group_col, pta, eval_*
#   - step 06: dataset_attr, positive_class, print_group_diagnostics()
#   - step 08: tab (made in step 06, normalized by step 08)
#   - Files: none (every input is an object in the R session)
# What it does
#   1. Checks Sample and target, makes tab$target a factor, numbers rows 1..n.
#   2. Builds the task: group column -> role "group", else class -> "stratum".
#   3. evaluation.test_split > 0: reserves task_test; the rest is task_train.
#   4. Draws the outer folds on task_train; sets up inner folds unless "auto".
#   5. Resolves num_jobs "auto", the positive class and fast_tuning; keeps
#      untouched copies of the tasks.
#   6. Prints the evaluation design, the fold table and the task summary.
# Produces
#   - task_train -> steps 10, 12 to 15 and 17 to 19; task_test (NULL without
#     an internal test set) -> steps 15, 17.
#   - untouched copies: task_train_base -> steps 11, 14; task_test_base -> 11.
#   - outer_resampling -> step 14; inner_resampling (NULL = "auto") -> 13, 14.
#   - sample_lookup, group_lookup, pta_lookup -> steps 14, 15; sample_lookup
#     and row_ids -> step 19; tab$target, now a factor -> step 18.
#   - num_jobs (a number from here on) -> step 13 (tuning workers, reused by
#     step 14); fast_tuning -> steps 13, 14.
#   - Files: none written.
#   - In the report: test-set line, worker count, evaluation design with one
#     row per outer fold, notes, task summary, group / PTA x class tables.
# Random numbers
#   - set.seed(seed + 2000) in build_test_split() (test_split > 0 only), then
#     set.seed(seed + 300) for the outer folds. Nothing else draws.
# Run by hand: run steps 01 to 08 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs all 19.
# Former notebook chunk: "task" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# tab (made in step 06, normalized by step 08) has one row per sample and the
# columns Sample, target, group / pta when set, and one column per taxon.
# Sanity checks: every row needs a sample name and a class label; sample
# names must be unique and present, as they label the rows in the
# predictions and exports of later steps.
stopifnot(all(c("Sample", "target") %in% names(tab)))
stopifnot(!anyDuplicated(tab$Sample), !anyNA(tab$Sample))

# Make the class column a factor (one level per class), in tab itself:
# step 18 reads its levels.
if (!is.factor(tab$target)) tab$target <- as.factor(tab$target)

# Rows are identified by a plain number, 1..n in tab's order (shuffled in
# step 06, so that order shapes the folds drawn below), not by sample name:
# mlr3 needs whole numbers as row ids. Class balancing (e.g. SMOTE, in the
# preprocessing graph that step 10 builds and step 13 joins to each learner)
# numbers the rows it adds from n + 1 on.
# sample_lookup maps row id -> sample name for the prediction tables of steps
# 14 and 15 and the SHAP export of step 19.
row_ids <- seq_len(nrow(tab))
sample_lookup <- data.frame(
  row_id = row_ids,
  Sample = tab$Sample,
  stringsAsFactors = FALSE
)
# Row id -> protected attribute (PTA) group. The PTA column (dataset.pta) is a
# metadata variable, such as country or crop, across which fairness gaps are
# computed (does the model do equally well in every group?). Used by the
# scoring helpers of steps 14 and 15; NULL when dataset.pta is empty.
pta_lookup <- if ("pta" %in% names(tab)) {
  stats::setNames(as.character(tab$pta), as.character(row_ids))
} else {
  NULL
}

# Row id -> group (dataset.group). The fold number alone does not say which
# group a fold held out (the fold order is drawn at random), so this lookup
# names it: in the fold table below and in the per-group scores of steps 14
# and 15. NULL without a grouping column.
group_lookup <- if ("group" %in% names(tab)) {
  stats::setNames(as.character(tab$group), as.character(row_ids))
} else {
  NULL
}

# Leave the two bookkeeping columns out of the task. Sample is text, which the
# learners and the feature-selection steps cannot handle. pta must never
# become a feature, and mlr3 knows a "pta" column role only while mlr3fairness
# is attached (see sanitize_task_col_roles() below), so the column stays out
# and pta_lookup carries it. The group column stays: it becomes the grouping
# variable of every split.
backend_tab <- tab[, setdiff(names(tab), c("Sample", "pta")), drop = FALSE]

# The backend is mlr3's data store behind a task. Its rows are addressed by
# the integer row ids made above (the primary key), not by a table column.
backend <- mlr3::as_data_backend(backend_tab, primary_key = row_ids)

# sanitize_task_col_roles(task): drop every column role that the mlr3 of the
# current R session does not know. mlr3 sorts a task's columns into roles
# (feature, target, group, stratum, ...), and add-on packages add their own
# (mlr3fairness: "pta"). An unknown role, e.g. "pta" left on a task built
# while mlr3fairness was attached, makes every pipeline step (PipeOp) that
# checks roles reject the task. Returns the task, changed in place. Called on
# every task this step builds; no other step calls it. local() gives the
# function a private cache (allowed_roles), so the probe task is built once.
sanitize_task_col_roles <- local({
  allowed_roles <- NULL
  function(task) {
    if (is.null(allowed_roles)) {
      # First call: ask mlr3 which roles exist, via a tiny throwaway task.
      probe <- mlr3::as_task_classif(
        data.frame(x = c(1, 2, 3, 4), y = factor(c("a", "b", "a", "b"))),
        target = "y"
      )
      allowed_roles <<- names(probe$col_roles)
    }
    keep_roles <- intersect(names(task[["col_roles"]]), allowed_roles)
    task$.__enclos_env__$private$.col_roles <- task[["col_roles"]][keep_roles]
    task
  }
})

# The classification task: target = the class column; every other column is
# a feature for now. mlr3 names a task after the variable handed in
# ("backend"), and every copy keeps that name: it fills the task_id column
# of metrics/fold_metrics.csv and metrics/lodo_metrics.csv (step 14).
# `task` holds every sample and is used only in this step.
task <- mlr3::as_task_classif(backend, target = "target")
task <- sanitize_task_col_roles(task)

# Give the non-feature columns their roles.
#   group (dataset.group) -> role "group": every split keeps all samples of a
#     group together, on its training side or its test side. This turns
#     rsmp("loo") into leave-one-group-out: the outer "lodo" folds, and the
#     inner tuning folds when there are few groups.
#   target -> roles "target" and "stratum", only without a grouping column:
#     the folds keep the class ratio of the whole data. mlr3 cannot combine
#     grouping with stratification.
if ("group" %in% names(tab)) task$set_col_roles("group", "group")
if ("group" %in% names(tab)) {
  task$set_col_roles("target", "target")
} else {
  task$set_col_roles("target", c("target", "stratum"))
}
# set_col_roles() above already took the group column out of the features.
# Writing mlr3's internal role slot directly is a second guard, against an
# add-on package registering the roles again; in a normal run it changes
# nothing.
task$.__enclos_env__$private$.col_roles$feature <- setdiff(
  task$.__enclos_env__$private$.col_roles$feature,
  intersect("group", task$backend$colnames)
)
task <- sanitize_task_col_roles(task)

# Last guard: a character column that slipped through would crash the
# pipeline much later with a cryptic error, so stop here with a clear one.
unsupported_feature_types <- task$feature_types[type == "character", id]
if (length(unsupported_feature_types)) {
  stop(
    "Unsupported character feature columns reached the modeling task: ",
    paste(unsupported_feature_types, collapse = ", "),
    ". Convert or remove them before feature selection."
  )
}

# ── Internal test set (evaluation.test_split) ────────────────────────────────
# Reserved first, before feature selection, tuning, the outer folds and the
# final models see anything. test_split > 0: whole groups (with dataset.group;
# the fraction then counts groups, not samples) or a draw stratified by class,
# scored once by the final models in step 15 (Prediction). test_split = 0 (the
# default): nothing is reserved; the outer folds below, and an external test
# set (step 18) if one is given, give the estimate.
# eval_test_split is evaluation.test_split; every eval_* value in this step is
# the evaluation.* setting of the same name, read in step 03.
# build_test_split() (R/tabflux_evaluation_helpers.R) returns NULL at 0,
# refuses 0.5 or more, and draws with its own seed: set.seed(seed + 2000),
# without naming the generator type, so the R session's current type is used.
#   task_train – what selection, tuning, outer folds and final models see
#   task_test  – the reserved part, or NULL
test_split_ids <- build_test_split(task, eval_test_split, seed)
if (!is.null(test_split_ids)) {
  task_train <- sanitize_task_col_roles(task$clone(deep = TRUE)$filter(test_split_ids$train_ids))
  task_test  <- sanitize_task_col_roles(task$clone(deep = TRUE)$filter(test_split_ids$test_ids))
  cat(sprintf("\nInternal test set: %d of %d samples reserved (test_split = %s%s)\n",
              task_test$nrow, task$nrow, eval_test_split,
              if ("group" %in% names(tab)) ", whole groups" else ", stratified by class"))
} else {
  task_train <- sanitize_task_col_roles(task$clone(deep = TRUE))
  task_test  <- NULL
}

# ── Outer evaluation folds ────────────────────────────────────────────────────
# The outer folds decide which TRAINING samples each fold tests; their scores
# are the ones reported (step 14). Drawn once, here, on task_train, so every
# learner meets the same folds. With dataset.group set, every strategy works
# on whole groups: "lodo" = one fold per group, "cv" = whole groups per fold.
# build_outer_resampling() caps the fold count of cv, repeated_cv and
# subsampling at the size of the rarest class in task_train (min_class_count)
# or, with dataset.group set, at the number of groups.
# The draw (which group becomes fold 1 under lodo; which groups or samples
# share a fold under cv) has a seed of its own, seed + 300, so the random
# numbers earlier steps use up (e.g. the plots of step 07) do not change it.
# tab's row order, drawn in step 06, still does (see the row ids above).
set.seed(seed + 300L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
min_class_count <- min(table(task_train$truth()))
outer_resampling <- build_outer_resampling(
  outer = eval_outer,
  outer_folds = eval_outer_folds,
  outer_repeats = eval_outer_repeats,
  min_count = min_class_count,
  task = task_train
)

# The inner (tuning) resampling, built here but not drawn: each tuning draws
# its folds on the training part it tunes on (steps 13 and 14). NULL =
# evaluation.inner "auto": train_methods() picks a scheme per learner
# (choose_tuning_resampling(), R/tabflux_training_helpers.R). Otherwise the
# configured scheme, grouped like the task, its fold count capped as above.
inner_resampling <- if (eval_inner == "auto") NULL else build_inner_resampling(
  inner = eval_inner, inner_folds = eval_inner_folds, inner_repeats = eval_inner_repeats,
  min_count = min_class_count, task = task_train
)

# num_jobs and num_threads come from execution.num_jobs and
# execution.num_threads (step 03); num_jobs is "auto" or a whole number.
# num_jobs "auto": one tuning worker (a parallel R process) per inner fold, at
# most num_threads. Without groups that is evaluation.inner_folds. With a
# grouping column it is the number of groups in tab, since "auto" tuning is
# leave-one-group-out up to max(inner_folds, 10) groups
# (choose_tuning_resampling()). Above that many groups, or with an explicit
# evaluation.inner, workers can outnumber folds. That is kept on purpose: each
# batch of settings is scored on every inner fold, so extra workers can still
# be kept busy, and num_jobs also sets the tuners' batch sizes
# (get_tuner_for_method(), R/tabflux_training_helpers.R), so counting folds
# instead would change the tuned settings of such runs.
if (identical(num_jobs, "auto")) {
  inner_iterations <- if ("group" %in% names(tab)) length(unique(as.character(tab$group))) else eval_inner_folds
  num_jobs <- max(1L, min(as.integer(num_threads), as.integer(inner_iterations)))
}
cat("Parallel workers for tuning the R learners (num_jobs):", num_jobs, "\n")

# Print the design before anything is trained: one row per outer fold with
# its training and test sizes and the group(s) it holds out. eval_nested
# (evaluation.nested) is only printed here; step 14 acts on it.
outer_fold_table <- describe_outer_folds(outer_resampling, group_lookup = group_lookup)
cat(sprintf("\nEvaluation design: test_split = %s, outer = %s (%d fold%s), nested = %s, inner = %s\n",
            eval_test_split, eval_outer, outer_resampling$iters, if (outer_resampling$iters > 1) "s" else "",
            eval_nested, eval_inner))
print(outer_fold_table)

# Binary target: tell mlr3 which class is "positive" (skipped when the name is
# not one of the classes). mlr3 then lists it first, and AUC, PR-AUC,
# precision, recall, specificity and F1 refer to it. dataset_attr (step 06) is
# "binary" or "multi-class". positive_class is dataset.positive_class (read
# in step 03); when that is empty, step 06 fills in the smaller class of a
# binary target.
if (exists("dataset_attr") && dataset_attr == "binary" &&
    exists("positive_class") && positive_class %in% levels(task$truth())) {
  task$positive       <- positive_class
  task_train$positive <- positive_class
  if (!is.null(task_test)) task_test$positive <- positive_class
}

# Untouched copies of task_train (here) and task_test (below), made after the
# positive class is set so they carry it. With selection on, step 11 replaces
# task_train and task_test with copies that keep only the selected taxa, made
# from these copies, so a rerun of step 11 starts again from all taxa. Step
# 14's outer folds also start from task_train_base.
task_train_base <- task_train$clone(deep = TRUE)

# fast_tuning (cheaper tuning schedules, set in step 03) is decided once,
# here, on the training task before feature selection. Each nested outer fold
# selects its own taxa: deciding per fold could tune a fold that kept 20 taxa
# differently from one that kept 125. Below 25 taxa or 500 training samples
# the shortcuts do not pay off (see the note printed below), so it is switched
# off, for every fold and the final models alike.
if (fast_tuning && (length(task_train_base$feature_names) < 25 || task_train_base$nrow < 500)) {
  report_note("preprocessing.fast_tuning is off: ", length(task_train_base$feature_names),
          " features and ", task_train_base$nrow,
          " samples are below the 25 / 500 the shortcuts need to pay off.")
  fast_tuning <- FALSE
}
# The untouched copy of the internal test set (NULL without one).
task_test_base <- if (!is.null(task_test)) task_test$clone(deep = TRUE) else NULL

# Task summary, then group x class tables of the training and test parts. A
# group with only one class cannot be scored meaningfully when held out under
# lodo, so these tables are worth a look before training. group_col and pta
# (step 03) hold the NAMES of the metadata columns copied into tab$group and
# tab$pta, printed so the report records which columns were used. pta is not
# in the task, so the PTA tables take it from tab, matched by row id.
# print_group_diagnostics() (step 06) only prints.
cat("\nTask summary:\n")
cat("  Samples:", task$nrow, "\n")
cat("  Features:", length(task$feature_names), "\n")
cat("  Target:", task$target_names, "\n")
cat("  Classes:", paste(levels(task$truth()), collapse = ", "), "\n")
if ("group" %in% names(tab)) {
  cat("  LODO column:", group_col, "\n")
  cat("  Datasets:", length(unique(as.character(tab$group))), "\n")
}
if ("pta" %in% names(tab)) {
  cat("  PTA source column:", pta, "\n")
  cat("  PTA groups:", length(unique(as.character(tab$pta))), "\n")
}
if ("group" %in% task_train$backend$colnames) {
  print_group_diagnostics(task_train$data(cols = c("target", "group")), "group", "Training groups")
}
if (!is.null(pta_lookup)) {
  train_pta <- tab[match(task_train$row_ids, row_ids), c("target", "pta"), drop = FALSE]
  print_group_diagnostics(train_pta, "pta", "Training PTA groups")
}
if (!is.null(task_test) && "group" %in% task_test$backend$colnames) {
  print_group_diagnostics(task_test$data(cols = c("target", "group")), "group", "Test groups")
}
if (!is.null(task_test) && !is.null(pta_lookup)) {
  test_pta <- tab[match(task_test$row_ids, row_ids), c("target", "pta"), drop = FALSE]
  print_group_diagnostics(test_pta, "pta", "Test PTA groups")
}
# ---- End of step code ----
