# =============================================================================
# Step 06 of 19: Preprocess Data
# =============================================================================
# Report section "Preprocess Data". This code was the chunk "pre-process" of the
# former notebook analysis/tabflux.qmd; it is copied below unchanged.
#
# What it is for
#   Builds the working table `tab` that every later step starts from: drops
#   unusable samples and classes, can thin out samples and taxa for quick tests,
#   and shuffles the sample order. Also fixes, once, the kind of task, the
#   scores and the positive class (the one AUC, precision and recall refer to).
#
# Takes in
#   - tab_raw (made by step 05 Import Data): raw counts + outcome column
#     (+ group, pta), sample IDs as row names, rows sorted by ID; also
#     grouping_active, pta_active and feature_level from step 05
#   - settings from step 03 Set Parameters: target, pta, positive_class (may be
#     empty), min_samples_per_class, samples_to_keep, feat_to_keep
#   - from step 02: report_note() and the attached packages dplyr, magrittr
#     (%<>%) and mlr3 (msr(), which turns a score name into a score object)
#   - files: none
#
# What it does
#   1. Moves the sample IDs into a "Sample" column and renames the outcome
#      column "target", so no later step needs the metadata column name.
#   2. Drops samples with zero reads at the modelled level (at a deep rank such
#      as species a sample can lose them all).
#   3. Drops classes smaller than min_samples_per_class (too few to spread over
#      the folds), then keeps a random fraction samples_to_keep of each class.
#      With a PTA column (protected attribute), at least two groups must stay.
#   4. With feat_to_keep < 1, keeps only that fraction of the taxa, the most
#      abundant by summed relative abundance; at 1 all taxa stay.
#   5. Two classes = "binary", more = "multi-class"; fewer stops the run. This
#      fixes the scores the models are compared on (bmr_measures) and tuned on
#      (train_measures), the positive class (from the config, else the smaller
#      class) and whether fairness metrics apply (binary target + PTA column).
#   6. Shuffles the rows, which the class filter left ordered by class, then
#      prints the final size, the class counts and the group tables.
#
# Produces
#   - tab: one row per sample, in shuffled order; columns Sample, target,
#     group / pta when set, then the taxa as raw counts -> step 07 Inspect Data
#     and step 08 Normalize Abundances (normalizes it in place for steps 09
#     onward). Its row order becomes the task's row ids in step 09; the fold
#     split and step 19's choice of SHAP samples (and their seeds) depend on it.
#   - positive_class (final value) -> steps 09, 14, 15, 18, 19; dataset_attr
#     ("binary" / "multi-class") -> steps 09, 10, 13, 14, 18, 19
#   - bmr_measures -> steps 14, 15, 18; train_measures -> steps 13, 14;
#     fairness_active -> steps 14, 15; print_group_diagnostics() -> step 09
#   - files in the run folder: none
#   - in the report: notes on dropped samples; the printed feature cap, task
#     type, tuning metrics, positive class, fairness metrics (when they apply),
#     final size, class and group tables
#
# Random numbers
#   - slice_sample(prop = samples_to_keep), one draw per class: which samples
#     stay; even at 1 it reorders the samples within each class.
#   - dplyr::sample_frac(size = 1): a random order of all rows.
#   Both continue the stream of set.seed(seed) in step 03 (execution.seed);
#   nothing in between draws, so on the same setup (same software and locale,
#   see step 05) the order depends only on the seed and the data. Step 07's
#   plots continue this stream; step 09 sets its own seeds.
#
# To run it by hand: run steps 01 to 05 first in the same R session;
# normally scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md). To run it a second time, start again
# from step 03: this step changes tab_raw (a second run would replace the
# sample IDs with row numbers), and only step 03's set.seed() repeats the draws.
# =============================================================================

# ---- Step code (moved from the notebook chunk "pre-process") ----
# Input: tab_raw from the import chunk (raw counts + outcome [+ group_col, pta]).
# dplyr verbs below drop row names, so the sample IDs move into a "Sample"
# column. It stays a bookkeeping column (never a feature) all the way to the
# task chunk, where it becomes the row-id → sample-name lookup.
tab_raw$Sample <- rownames(tab_raw)
rownames(tab_raw) <- NULL

# From here on the outcome column is always called "target", so no later
# chunk needs to know the metadata column name.
names(tab_raw)[names(tab_raw) == target] <- "target"

# Drop samples with zero reads at the modelled rank before anything looks at the
# sample set. At deep ranks (species) a sample can lose every read to the
# "unassigned" filter, leaving no community information (0/0 relative
# abundance). Dropping here means the class-distribution decisions, the
# ordination plots and the normalization all see the same samples.
pre_feature_cols <- setdiff(names(tab_raw), c("Sample", "target",
                                              if (grouping_active) "group",
                                              if (pta_active) "pta"))
pre_sample_reads <- rowSums(tab_raw[, pre_feature_cols, drop = FALSE], na.rm = TRUE)
if (any(pre_sample_reads == 0)) {
  report_note(sprintf(
    "Dropping %d sample(s) with zero reads at the '%s' level: %s",
    sum(pre_sample_reads == 0), feature_level,
    paste(head(tab_raw$Sample[pre_sample_reads == 0], 10), collapse = ", ")
  ))
  tab_raw <- tab_raw[pre_sample_reads > 0, , drop = FALSE]
}

# Drop classes with fewer than min_samples_per_class samples (config, 5): such a
# class cannot be spread over CV folds. Then keep a random fraction
# samples_to_keep of each remaining class (1 = keep all; < 1 for quick test
# runs). droplevels() forgets the removed classes so they do not linger as empty
# factor levels in the mlr3 task. With every class at or above the minimum and
# samples_to_keep = 1 both steps are pass-throughs.
class_count_col <- ".class_count_tmp"

tab <- tab_raw %>%
  group_by(target) %>%
  mutate(!!class_count_col := dplyr::n()) %>%
  filter(.data[[class_count_col]] >= min_samples_per_class) %>%
  slice_sample(prop = samples_to_keep) %>%
  ungroup() %>%
  select(-all_of(class_count_col)) %>%
  as.data.frame() %>%
  droplevels()

# Sanity check on the config value only: feat_to_keep must be a number greater
# than 0 and at most 1. The abundance filter itself runs about 20 lines further
# down, in the `if (feat_to_keep < 1)` block after the PTA check.
stopifnot(is.numeric(feat_to_keep), feat_to_keep > 0, feat_to_keep <= 1)

# Fairness metrics compare groups of the protected attribute; after the class
# filter at least two groups must remain, otherwise there is nothing to compare.
if ("pta" %in% names(tab)) {
  tab$pta <- droplevels(as.factor(tab$pta))
  if (nlevels(tab$pta) < 2) {
    stop(sprintf("PTA column '%s' has fewer than two groups after filtering.", pta))
  }
}

# Separate metadata columns from taxa columns before abundance-based filtering
non_feature_cols <- c("Sample", "target", if (grouping_active) "group", if (pta_active) "pta")
feat_cols <- setdiff(names(tab), non_feature_cols)
p0 <- length(feat_cols)

if (feat_to_keep< 1) {
  # Keep only the top-abundance fraction of features. This is a fast pre-filter
  # before any model-based feature selection later.
  for (cn in feat_cols) {
    if (!is.numeric(tab[[cn]])) {
      suppressWarnings(tab[[cn]] <- as.numeric(tab[[cn]]))
    }
  }
  # Rank features by summed RELATIVE abundance (each sample's counts divided by
  # its total) rather than raw counts. With raw counts a deeply sequenced
  # sample contributes more to every feature's total, so the ranking would
  # partly reflect sequencing depth instead of community composition.
  feat_mat <- as.matrix(tab[, feat_cols, drop = FALSE])
  sample_reads <- rowSums(feat_mat, na.rm = TRUE)
  feat_props <- sweep(feat_mat, 1, pmax(sample_reads, 1), "/")  # pmax guards empty samples
  totals <- colSums(feat_props, na.rm = TRUE)
  k <- max(1, floor(p0 * feat_to_keep))
  ord <- order(totals, decreasing = TRUE)
  sel <- feat_cols[ord][seq_len(k)]
} else {
  # feat_to_keep == 1: keep all features (no abundance pre-filter)
  sel <- feat_cols
  k <- p0
}

# `tab` now holds the working sample set and feature set; every later chunk
# (ordination, normalization, task) starts from it.
tab <- tab[, c(non_feature_cols, sel), drop = FALSE]

# Diagnostics
cat(sprintf("\nAfter feature cap: kept %d of %d features (%.1f%%) by total abundance.\n",
            k, p0, 100 * k / p0))


# Pick the metric set for the number of classes. Binary tasks get the full
# suite, including area under the ROC curve (AUC) and under the precision-recall
# curve (PR-AUC, more informative when one class is rare). Multi-class tasks get
# accuracy, balanced accuracy (mean of the per-class recalls, so guessing the
# big class does not flatter the score) and log-loss; most other measures are
# defined for two classes only.
# Fairness metrics are added only for a binary task with a protected-attribute
# column: how far false-positive rate, true-positive rate and balanced accuracy
# differ between that column's groups.
fairness_active <- FALSE
fairness_metric_ids <- character()

# Decided once, so every later stage reports the same things ("bmr" = benchmark
# result):
#   bmr_measures   → benchmark, prediction and external-test scoring
#   train_measures → what the tuner optimises ("Train models"): balanced
#                    accuracy and log-loss at once, keeping every setting no
#                    other setting beats on both — the Pareto front.
#                    train_methods() (R/tabflux_training_helpers.R) then picks
#                    one row from it by execution.tuning_selection: by default
#                    "one_se", the lowest log-loss among the settings within one
#                    paired standard error of the best balanced accuracy
#                    (paired = compared with the best setting fold by fold);
#                    "max_bacc" takes the highest balanced accuracy instead.
#   positive_class → task$positive in the task chunk; orients AUC / PR-AUC and
#                    the "prob.<class>" column in the prediction exports
if (length(levels(as.factor(tab$target))) > 2) {
  dataset_attr <- "multi-class"
  bmr_measure_ids <- c("classif.acc", "classif.bacc", "classif.logloss")
  train_measures <- c("classif.bacc", "classif.logloss")
} else if (length(levels(as.factor(tab$target))) == 2) {
  dataset_attr <- "binary"
  bmr_measure_ids <- c("classif.acc", "classif.bacc", "classif.logloss",
                       "classif.precision", "classif.recall", "classif.specificity",
                       "classif.fbeta", "classif.auc", "classif.prauc")
  train_measures <- c("classif.bacc", "classif.logloss")

  # No positive class in the config: take the minority class. With perfectly
  # balanced classes which.min() picks the first name alphabetically, which is
  # why dataset.positive_class should be stated whenever the classes are even.
  if (positive_class == "") {
    counts <- table(tab$target)
    positive_class <- names(which.min(counts))
  }
} else {
  # One class left (or none). Almost always the class filter, not the data:
  # preprocessing.min_samples_per_class drops any class smaller than its value,
  # and on a subset that can remove everything but the largest class. The
  # message below names the survivors and the threshold.
  surviving <- table(tab$target)
  stop(
    "Only ", length(surviving), " class left in the target column '", target, "' — ",
    "a classifier needs at least two.\n",
    "  Surviving: ", paste(names(surviving), surviving, sep = " = ", collapse = ", "), "\n",
    "  preprocessing.min_samples_per_class is ", min_samples_per_class,
    "; lower it, or widen the data, if classes were dropped by that filter."
  )
}

if (dataset_attr == "binary" && pta_active) {
  fairness_active <- TRUE
  fairness_metric_ids <- c("fairness.fpr", "fairness.tpr", "fairness.bacc")
} else if (pta_active) {
  report_note("PTA is set, but fairness metrics are skipped because the target is not binary.")
}

# msr() turns each measure id into an mlr3 Measure object. bmr = benchmark
# result: this is the list of measures the "Benchmark" chunk, the prediction
# chunk and the external test set are all scored with.
bmr_measures <- lapply(bmr_measure_ids, msr) # Measure objects

cat("\nDataset type:", dataset_attr, "\n")
cat("Selected metrics:", paste(train_measures, collapse = ", "), "\n")
cat("Positive class:", positive_class, "\n")
if (pta_active) cat("PTA source column:", pta, "\n")
if (fairness_active) {
  cat("Fairness metrics:",
      paste(fairness_metric_ids, collapse = ", "),
      "\n")
}

# Print how samples spread over the groups of one metadata column (LODO group or
# protected attribute), plus a group × class table. Called here on the full table
# and again in the task chunk on the train / test halves: a group contributing
# only one class makes a poor LODO fold, and that shows up here. Prints only.
print_group_diagnostics <- function(data, col_name, label, target_col = "target") {
  if (!(col_name %in% names(data)) || !(target_col %in% names(data))) {
    return(invisible(NULL))
  }
  
  group_vals <- as.character(data[[col_name]])
  target_vals <- as.character(data[[target_col]])
  keep <- !is.na(group_vals) & nzchar(group_vals)
  if (!any(keep)) {
    return(invisible(NULL))
  }
  
  group_vals <- group_vals[keep]
  target_vals <- target_vals[keep]
  
  cat("\n", label, " distribution:\n", sep = "")
  print(sort(table(group_vals), decreasing = TRUE))
  cat(label, " x target:\n", sep = "")
  print(table(group_vals, target_vals))
}

# Shuffle the rows. They are ordered by CLASS at this point: the
# group_by(target) + slice_sample() step above returns all samples of one class,
# then all of the other, so anything splitting by position would get
# single-class folds. (The import chunk sorted by accession ID, not by study.)
# Reproducible via set.seed(seed) in the settings chunk.
tab %<>% dplyr::sample_frac(size = 1)

# Final size of the working table, printed for the record. Later stages
# recompute their own sizes from the mlr3 task (the feature-selection chunk
# even reuses the name n_features for its minimum feature count).
n_samples  <- nrow(tab)
n_features <- length(sel)
cat("\nAfter filtering: ", n_samples, "samples and", n_features, "features.\n")
table_summary <- table(tab$target)
cat("Class distribution:\n")
print(table_summary)
if ("group" %in% names(tab)) print_group_diagnostics(tab, "group", "Groups")
if ("pta" %in% names(tab)) print_group_diagnostics(tab, "pta", "PTA groups")
# ---- End of step code ----
