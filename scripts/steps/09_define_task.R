# =============================================================================
# Step 09 of 19: Define Task
# =============================================================================
# Report section "Define Task". This code was the chunk "task" of the former
# notebook analysis/tabflux.qmd; it is copied below unchanged, apart from
# seven comment lines added under the comment on num_jobs "auto": with a
# grouping column it counts the groups also when evaluation.inner names a
# scheme with fewer folds, and why that stays so.
#
# What it is for
#   Turns the normalized samples x taxa table into an mlr3 task (the table plus the
#   role of each column: the class to predict, the study grouping) and fixes the
#   evaluation design before anything learns: the internal test set, if any, and the
#   outer folds. The folds are drawn once, here, so every learner meets the same ones.
#
# Takes in
#   - tab (made by step 06 Preprocess Data, normalized by step 08): one row per
#     sample with Sample, target (the class), one column per taxon and, when set,
#     group (dataset.group: study or site) and pta (dataset.pta: protected attribute).
#     Its row order (shuffled in step 06) becomes the row ids, so it shapes the folds.
#   - dataset_attr ("binary" or "multi-class") and print_group_diagnostics(), both
#     made in step 06.
#   - positive_class: dataset.positive_class read in step 03; step 06 fills in the
#     minority class when it is empty and the target has two classes.
#   - settings from step 03: seed; the evaluation.* values eval_test_split,
#     eval_outer, eval_outer_folds, eval_outer_repeats, eval_inner,
#     eval_inner_folds, eval_inner_repeats and eval_nested (printed only);
#     num_jobs, num_threads, fast_tuning; group_col and pta (column names,
#     printed only).
#   - helpers sourced in step 02: build_test_split(), build_outer_resampling(),
#     build_inner_resampling(), describe_outer_folds(), report_note().
#   - files: none.
#
# What it does
#   1. Checks for the Sample and target columns and for unique, non-missing
#      sample names; makes target a factor; numbers the rows 1..n (row ids) and
#      maps row id -> sample, group and protected attribute.
#   2. Builds the task without Sample and pta. The group column gets the "group" role
#      (a study stays whole inside a fold); without groups the class also gets the
#      "stratum" role (folds keep the class ratio). Stops if a text column would
#      become a feature.
#   3. evaluation.test_split > 0: whole groups, or a draw within each class, go to
#      task_test, the rest to task_train. At 0, task_test is NULL; 0.5 or more
#      stops the run.
#   4. Draws the outer folds once on task_train (evaluation.outer: lodo = one fold
#      per group; for cv, repeated_cv and subsampling the fold count is capped by
#      the size of the rarest class, or by the number of groups) and defines the
#      inner resampling unless it is "auto".
#   5. Resolves num_jobs "auto" (one worker per group, else per inner fold; at most
#      num_threads), makes positive_class the positive class of a binary target (it
#      orients AUC, precision, recall), freezes untouched copies (task_train_base,
#      task_test_base) and turns fast_tuning off below 25 taxa or 500 samples.
#   6. Prints the evaluation design, the fold table and the task summary.
#
# Produces
#   - task_train -> step 10; step 11 swaps in a copy with only the selected taxa when
#     selection is on; then steps 12 to 15 and 17 to 19 use it.
#   - task_test (reserved samples or NULL; reduced by step 11 too) -> steps 15, 17.
#   - task_train_base, task_test_base -> step 11 restarts from them; the outer folds
#     of step 14 Benchmark split task_train_base.
#   - outer_resampling -> step 14 only.
#   - inner_resampling (NULL = "auto") -> step 13 (tuning of the final models)
#     and step 14 (tuning inside the nested outer folds).
#   - sample_lookup, group_lookup, pta_lookup -> steps 14 and 15 (prediction tables,
#     per-group and fairness scores); sample_lookup and row_ids -> step 19.
#   - num_jobs (now a number) -> step 13, as the tuning workers of the R
#     learners (also those of step 14's nested folds); fast_tuning (maybe
#     off) -> steps 13 and 14.
#   - the task name "backend": mlr3 names a task after the variable handed to
#     as_task_classif(), and the copies keep it. Step 14 writes it into the
#     task_id column of metrics/fold_metrics.csv and metrics/lodo_metrics.csv.
#   - files in the run folder: none.
#   - in the report: the test-set line, the worker count, the evaluation design with
#     one row per outer fold, notes, the task summary, group / PTA x class tables.
#
# Random numbers
#   - Only when evaluation.test_split > 0: set.seed(seed + 2000) inside
#     build_test_split() (generator type not named), then the draw of the
#     reserved samples.
#   - set.seed(seed + 300), generator type named, right before
#     build_outer_resampling() draws the outer folds. Nothing else draws.
#
# To run it by hand: run steps 01 to 08 first in the same R session;
# normally scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md).
# =============================================================================

# ---- Step code (moved from the notebook chunk "task") ----
# Turn the normalized abundance table into an mlr3 classification task and
# split it into training and test parts.
#
# Input: `tab` from the normalize chunk — one row per sample, columns Sample,
#        target (the class labels), optional group_col (study/group) and pta (protected
#        attribute), plus one depth-normalized column per taxon.
# Output, used by every later chunk:
#   task             – the full task (all samples)
#   task_train       – what feature selection, tuning and benchmarking see
#   task_test        – the internal test set scored in the Prediction chunk
#                      (NULL unless evaluation.test_split > 0)
#   task_*_base      – frozen copies the feature-selection chunk restarts from
#   sample_lookup, pta_lookup, group_lookup – row id -> sample / group tables
#                      used by the metric exports
#
# Sanity checks: the task needs a sample id and a class label per row.
stopifnot(all(c("Sample", "target") %in% names(tab)))
stopifnot(!anyDuplicated(tab$Sample), !anyNA(tab$Sample))

# Ensure factor target
if (!is.factor(tab$target)) tab$target <- as.factor(tab$target)

# Identify task rows by a plain row number (1..n), not by sample name: SMOTE
# invents new rows later and gives them new numeric ids, which sample-name ids
# could not carry. sample_lookup keeps the row number -> sample name mapping,
# used by the Benchmark chunk to label predictions.csv.
row_ids <- seq_len(nrow(tab))
sample_lookup <- data.frame(
  row_id = row_ids,
  Sample = tab$Sample,
  stringsAsFactors = FALSE
)
# Row id -> protected attribute (PTA) group. The PTA column is a metadata
# variable such as country or crop on which the fairness gaps are computed
# (does the model do equally well in every group?). Used by the scoring
# helpers in the benchmark and prediction chunks; NULL when no PTA is set.
pta_lookup <- if ("pta" %in% names(tab)) {
  stats::setNames(as.character(tab$pta), as.character(row_ids))
} else {
  NULL
}

# Row-id → LODO group lookup. The benchmark shuffles fold order, so this is
# how each LODO fold is traced back to the study/group it held out when the
# per-group metrics are exported later.
group_lookup <- if ("group" %in% names(tab)) {
  stats::setNames(as.character(tab$group), as.character(row_ids))
} else {
  NULL
}

# Drop the two reporting-only columns before the table goes into the task.
# Sample is character data, which the learners and feature-selection pipeops
# cannot handle. pta would be accepted (it is a factor) but must never become a
# feature, and mlr3 only knows a "pta" column role while mlr3fairness is
# attached (see sanitize_task_col_roles below), so it stays out and pta_lookup
# does the job. group_col stays: it becomes the grouping variable for
# leave-one-dataset-out resampling.
backend_tab <- tab[, setdiff(names(tab), c("Sample", "pta")), drop = FALSE]

# The backend is the data store behind an mlr3 task. Rows are addressed by
# the integer row ids created above, not by a column of the table.
backend <- mlr3::as_data_backend(backend_tab, primary_key = row_ids)

# mlr3 tags every task column with a "role": feature, target, group, stratum,
# weight... Extension packages can add roles (mlr3fairness adds "pta"). This
# helper drops any role the currently loaded mlr3 does not recognise — e.g. a
# leftover "pta" role on a task built while mlr3fairness was attached, which
# would make every pipeop fail its role check. The allowed set is read from mlr3
# itself, so it matches this session's extensions.
# Applied to `task` at creation and to every clone/filter building task_train /
# task_test below; no later chunk calls it.
# local({...}) gives the function a private cache (allowed_roles), so the probe
# task is built only once.
sanitize_task_col_roles <- local({
  allowed_roles <- NULL
  function(task) {
    if (is.null(allowed_roles)) {
      # Ask mlr3 itself which roles exist right now: build a minimal throwaway
      # task and read its role slots. Computed once, then reused.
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

# Create the classification task: target = the class labels, every other
# backend column is a feature for now.
task <- mlr3::as_task_classif(backend, target = "target")
task <- sanitize_task_col_roles(task)

# Assign the non-feature roles.
#   group_col -> "group": resampling keeps all samples of a study together, so a
#           study is either entirely in a fold's training part or entirely
#           in its test part. This is what turns rsmp("loo") into
#           leave-one-group-out: the outer "lodo" folds, and the inner tuning
#           folds when there are few groups.
#   target -> "stratum" (only without a grouping column): folds keep the
#           class ratio of the whole data. mlr3 cannot combine grouping and
#           stratification.
# set_col_roles() already moved group_col out of the feature role; the direct write
# into the private role slot below is a guard against an extension package
# re-registering roles. In a normal session it changes nothing.
if ("group" %in% names(tab)) task$set_col_roles("group", "group")
if ("group" %in% names(tab)) {
  task$set_col_roles("target", "target")
} else {
  task$set_col_roles("target", c("target", "stratum"))
}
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
# final model see anything. With test_split > 0 the reserved samples are whole
# groups (group role, dataset.group) or a class-stratified draw, scored once by
# the final models in the Prediction section. With test_split = 0 (the default)
# nothing is reserved: the final model uses all samples, and generalisation comes
# from the outer folds below plus the external set.
#   task_train – what selection, tuning, the outer folds and the final model see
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
# The outer resampling decides which TRAINING samples are tested in each
# fold and is instantiated here, once, on task_train, so every learner meets
# the same folds. With dataset.group set, the task carries the "group" role
# and mlr3 makes every strategy work on whole groups: "lodo" = one fold per
# group, "cv" = whole groups per fold. The rarest class caps the fold count
# (build_outer_resampling).
# The folds are a random draw: under lodo the order of the groups (which
# group becomes fold 1), under cv which groups or samples share a fold. They
# get a seed of their own, like every other step that draws random numbers.
# Before, they took the generator wherever the plots of the Inspect Data
# chunk (sample subsets, t-SNE) had left it, so a change to a plot could
# reshuffle the folds and every number computed on them.
set.seed(seed + 300L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
min_class_count <- min(table(task_train$truth()))
outer_resampling <- build_outer_resampling(
  outer = eval_outer,
  outer_folds = eval_outer_folds,
  outer_repeats = eval_outer_repeats,
  min_count = min_class_count,
  task = task_train
)

# The inner (tuning) resampling: NULL = "auto" (train_methods() picks per
# method), otherwise the explicit choice from the config, grouped like the task.
inner_resampling <- if (eval_inner == "auto") NULL else build_inner_resampling(
  inner = eval_inner, inner_folds = eval_inner_folds, inner_repeats = eval_inner_repeats,
  min_count = min_class_count, task = task_train
)

# num_jobs "auto": one parallel worker per inner fold, never more than cores.
# With a grouping column the fold count is taken as the number of groups: the
# inner resampling is leave-one-group-out up to max(inner_folds, 10) groups
# (choose_tuning_resampling()). Above that it is k-fold over the groups
# (evaluation.inner_folds folds), so the group count overstates the folds and
# the worker count can exceed them. Without groups it is evaluation.inner_folds.
# With a grouping column the count is the number of groups also when
# evaluation.inner names a scheme (cv, repeated_cv, loo) with fewer folds.
# The count is a speed setting, not a fold count: each batch of settings is
# scored on every inner fold, so more workers than folds can still be kept
# busy (random search, 9 workers on 5 folds: all 9 busy). num_jobs also sizes
# those batches (get_tuner_for_method(), R/tabflux_training_helpers.R), so
# counting the folds instead would change the tuned settings of such runs.
if (identical(num_jobs, "auto")) {
  inner_iterations <- if ("group" %in% names(tab)) length(unique(as.character(tab$group))) else eval_inner_folds
  num_jobs <- max(1L, min(as.integer(num_threads), as.integer(inner_iterations)))
}
cat("Parallel workers for tuning the R learners (num_jobs):", num_jobs, "\n")

outer_fold_table <- describe_outer_folds(outer_resampling, group_lookup = group_lookup)
cat(sprintf("\nEvaluation design: test_split = %s, outer = %s (%d fold%s), nested = %s, inner = %s\n",
            eval_test_split, eval_outer, outer_resampling$iters, if (outer_resampling$iters > 1) "s" else "",
            eval_nested, eval_inner))
print(outer_fold_table)

# Binary tasks: tell mlr3 which class is "positive". This orients AUC, PR-AUC,
# precision, recall, specificity and F1, and the prob.<class> column the
# Benchmark chunk averages. positive_class comes from the config, or was set to
# the minority class in the pre-process chunk.
if (exists("dataset_attr") && dataset_attr == "binary" &&
    exists("positive_class") && positive_class %in% levels(task$truth())) {
  task$positive       <- positive_class
  task_train$positive <- positive_class
  if (!is.null(task_test)) task_test$positive <- positive_class
}

# Freeze the untouched post-split tasks. Feature selection shrinks task_train
# and task_test in place, so a rerun of that chunk would otherwise start from
# the already-reduced tasks; it restarts from these copies instead.
task_train_base <- task_train$clone(deep = TRUE)

# Resolve fast_tuning ONCE, here, from the task before feature selection.
# Each outer fold selects its own taxa; if the rule were applied to each fold's
# post-selection task, a fold that kept 20 taxa would tune under a different
# protocol than a fold that kept 125. Resolved here, every fold and the final
# model tune the same way.
if (fast_tuning && (length(task_train_base$feature_names) < 25 || task_train_base$nrow < 500)) {
  report_note("preprocessing.fast_tuning is off: ", length(task_train_base$feature_names),
          " features and ", task_train_base$nrow,
          " samples are below the 25 / 500 the shortcuts need to pay off.")
  fast_tuning <- FALSE
}
task_test_base <- if (!is.null(task_test)) task_test$clone(deep = TRUE) else NULL

# Diagnostics: sizes, classes and the class-by-study tables for each split. A
# study with only one class cannot be scored meaningfully when held out under
# LODO, so this is worth a look before training.
# Unquoted `group_col` and `pta` are the settings-chunk variables holding the NAME of
# the metadata columns copied into tab$group / tab$pta, printed so the report
# records which columns were used. print_group_diagnostics() comes from the
# Preprocess Data chunk and prints only.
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
