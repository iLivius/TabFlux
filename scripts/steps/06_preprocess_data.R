# =============================================================================
# Step 06 of 19: Preprocess Data
# =============================================================================
# Why this step
#   Builds the working table `tab` that every later step starts from. Samples
#   without reads at the modelled level carry no community information, and
#   classes with too few samples cannot be spread over the folds: both are
#   dropped. Quick test runs can also thin out samples and taxa. The step also
#   fixes, once, the task type, the metrics and the positive class (the class
#   AUC, precision and recall refer to). Next, step 07 plots `tab`, step 08
#   normalizes it and step 09 turns it into the task the models train on.
#
# Takes in
#   - step 05: tab_raw, grouping_active, pta_active, feature_level
#   - step 03: target, pta, positive_class, min_samples_per_class,
#     samples_to_keep, feat_to_keep (config values)
#   - step 02: report_note(); packages dplyr, magrittr (%<>%), mlr3 (msr())
#   - files: none
# What it does
#   1. Moves the sample IDs into a "Sample" column and drops samples with
#      zero reads at the modelled level.
#   2. Drops classes below min_samples_per_class (named in a note), then keeps
#      a random fraction samples_to_keep of each class (at least the minimum);
#      fewer than two classes stops the run. A PTA column (protected
#      attribute: the groups fairness metrics compare) must keep 2+ groups.
#   3. Drops taxa without reads in the kept samples; feat_to_keep < 1 keeps
#      that fraction, the most abundant (stops if a sample loses all reads).
#   4. Two classes = "binary", more = "multi-class"; sets the metrics, the
#      positive class (config, which must name a class; else the smaller
#      class) and whether fairness metrics apply (binary target + PTA column).
#   5. Shuffles the rows; prints the final size, class counts and group tables.
# Produces
#   - tab (one row per sample, shuffled; Sample, target, group / pta when set,
#     taxa as raw counts) -> steps 07 and 08 (08 normalizes it for 09 onward)
#   - dataset_attr ("binary" / "multi-class") -> steps 09, 10, 13, 14, 18, 19;
#     positive_class (final value) -> steps 09, 14, 15, 18, 19
#   - bmr_measures -> steps 14, 15, 18; train_measures -> steps 13, 14;
#     fairness_active -> steps 14, 15; print_group_diagnostics() -> step 09
#   - files: none
#   - In the report: dropped samples, classes and taxa, feature cap, task type,
#     tuning metrics, positive class (binary), fairness metrics (if any),
#     final size, class/group tables
# Random numbers
#   slice_sample() (samples kept) and sample_frac() (the shuffle) continue the
#   stream of set.seed(seed) from step 03; step 09 sets its own seeds.
# Run by hand: run steps 01 to 05 first in the same R session; normally the
#   step runner runs all 19 (docs/getting-started/interactive.md). Run it once
#   only (it changes tab_raw); to repeat it, start again from step 03.
# Former notebook chunk: "pre-process" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# tab_raw (step 05): one row per sample, with the raw counts of each taxon,
# the outcome column "target", and "group" / "pta" when set;
# the sample IDs are its row names, sorted by ID. dplyr verbs below drop row
# names, so the sample IDs move into a "Sample" column. It is never a feature:
# step 09 turns it into sample_lookup (task row id -> sample name) and leaves
# it out of the task. This changes tab_raw itself: a second run of this step
# would take row numbers as sample IDs. To run it again by hand, start from
# step 03: step 05 rebuilds tab_raw, and only step 03's set.seed() repeats
# the draws below.
tab_raw$Sample <- rownames(tab_raw)
rownames(tab_raw) <- NULL

# Drop samples with zero reads at the modelled level before anything looks at
# the sample set. At a deep rank (species) all of a sample's reads can come
# from features with no name at that rank; step 05 drops those reads, which
# leaves the sample empty (its relative abundances would be 0/0). Dropping it
# here means the class filter, the plots (step 07) and the normalization
# (step 08) all see the same samples. Reads are summed over the taxa only:
# grouping_active / pta_active (step 05) are TRUE when the config sets a
# group / PTA column, and those columns are left out. The note names the
# level (feature_level, step 05: "ASV", "SGB" or the rank) and lists up to
# 10 of the dropped samples.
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

# Class sizes before the class filter below, so the report can name the
# classes that filter drops. Counted on the class names as text: a class
# whose samples were all removed above (zero reads) has no sample left and is
# not counted, so it is not blamed on the class filter; a numeric 0/1 target
# is counted the same way. too_small_text lists the dropped classes as
# "'name' (size)", in quotes so that each label reads exactly as written,
# e.g. a case variant ('healthy' next to 'Healthy') or a doubled inner space
# ('Not  sick'); spaces at either end were already removed in step 05
# (trim_class_labels()). The note here and the stop further down both
# print it.
class_sizes_before <- table(as.character(tab_raw$target))
too_small_classes <- class_sizes_before[class_sizes_before < min_samples_per_class]
too_small_text <- paste(sprintf("'%s' (%d)", names(too_small_classes), as.integer(too_small_classes)),
                        collapse = ", ")
if (length(too_small_classes) > 0) {
  report_note(sprintf(
    "Dropping %d class(es) with fewer than %d samples (preprocessing.min_samples_per_class): %s.",
    length(too_small_classes), min_samples_per_class, too_small_text
  ))
}

# Drop classes with fewer than min_samples_per_class samples (config
# preprocessing.min_samples_per_class, default 5): such a class cannot be
# spread over the folds. Then keep a random fraction samples_to_keep (config
# preprocessing.samples_to_keep) of each remaining class (1 = all; less for
# quick test runs), but never fewer than min_samples_per_class samples of a
# class. Without that floor the fraction, rounded down, could leave a class
# below the minimum just applied (a class of 6 at 0.3 keeps 1 sample) or
# remove it, so a quick run would not keep the classes of the full run.
# How: slice_sample(prop = 1) shuffles the samples of each class, then the
# first max(min_samples_per_class, floor(class size x samples_to_keep)) of
# them are kept. At samples_to_keep = 1 this is the same draw as a plain
# slice_sample(prop = samples_to_keep) and keeps every sample.
# slice_sample() draws random numbers even at 1, where it keeps every sample
# but reorders them; it continues the stream of set.seed(seed) from step 03,
# with no draw in between. The rows come out ordered by class; the shuffle at
# the end of this step mixes them again. droplevels() removes the dropped
# classes from the factor levels, so the mlr3 task does not carry them as
# empty classes. class_count_col names a temporary column holding each
# sample's class size.
class_count_col <- ".class_count_tmp"

tab <- tab_raw %>%
  group_by(target) %>%
  mutate(!!class_count_col := dplyr::n()) %>%
  filter(.data[[class_count_col]] >= min_samples_per_class) %>%
  slice_sample(prop = 1) %>%
  filter(dplyr::row_number() <= max(min_samples_per_class,
                                    floor(dplyr::n() * samples_to_keep))) %>%
  ungroup() %>%
  select(-all_of(class_count_col)) %>%
  as.data.frame() %>%
  droplevels()

# A classifier needs at least two classes. Fewer left is almost always the
# class filter above, not the data: on a small subset min_samples_per_class
# can remove every class but the largest. Checked right after the filter,
# before the PTA check below, which would otherwise stop first with a message
# about PTA groups. The message names the classes left and the classes the
# filter dropped, with their sizes.
surviving_classes <- table(tab$target)
if (length(surviving_classes) < 2) {
  if (length(surviving_classes) == 0) {
    first_line <- paste0("No class left in the target column '", target, "'")
    surviving_line <- ""
  } else {
    first_line <- paste0("Only 1 class left in the target column '", target, "'")
    surviving_line <- paste0("\n  Surviving: ",
                             paste(names(surviving_classes), surviving_classes, sep = " = ", collapse = ", "))
  }
  dropped_line <- ""
  if (length(too_small_classes) > 0) {
    dropped_line <- paste0("\n  Dropped (fewer than ", min_samples_per_class, " samples): ", too_small_text)
  }
  stop(
    first_line, " — a classifier needs at least two.",
    surviving_line, dropped_line, "\n",
    "  preprocessing.min_samples_per_class is ", min_samples_per_class,
    "; lower it, or widen the data, if classes were dropped by that filter.",
    call. = FALSE
  )
}

# Check the config value (preprocessing.feat_to_keep, read in step 03) before
# the taxa filter below uses it: feat_to_keep must be a number greater than 0
# and at most 1.
stopifnot(is.numeric(feat_to_keep), feat_to_keep > 0, feat_to_keep <= 1)

# Fairness metrics compare the groups of the protected attribute (PTA, config
# dataset.pta; `pta`, from step 03, holds its metadata column name for the
# message). droplevels() forgets PTA groups the filters above emptied; at
# least two must remain, or there is nothing to compare. This runs for any
# target, before the task type is known.
if ("pta" %in% names(tab)) {
  tab$pta <- droplevels(as.factor(tab$pta))
  if (nlevels(tab$pta) < 2) {
    stop(sprintf("PTA column '%s' has fewer than two groups after filtering.", pta))
  }
}

# Split the columns into metadata (non_feature_cols) and taxa (feat_cols).
non_feature_cols <- c("Sample", "target", if (grouping_active) "group", if (pta_active) "pta")
feat_cols <- setdiff(names(tab), non_feature_cols)

# Drop the taxa with no reads in any sample kept here. Either their reads
# were all in samples removed before this point (count-table samples without
# a metadata row or without a class (step 05), classes below
# min_samples_per_class, or the samples_to_keep subsample), or the input
# table already held them with no reads at all (e.g. a table exported after
# removing samples). Such a column says nothing about the samples analysed,
# but it would still be counted as a feature here and in steps 08, 09 and 11
# (step 11's information-gain prefilter leaves out taxa with one value in
# every training sample, which such a column usually is after step 08).
# Under normalization "tss_clr" it would not even be constant: it would shift
# every sample's centred log-ratios. cfmd_prepare_inputs()
# (R/tabflux_cfmd_helpers.R) drops such taxa for the same reason, but before
# the class filter. Every kept sample has reads (zero-read drop above), so at
# least one taxon always remains. A note gives the number dropped.
feat_reads <- colSums(as.matrix(tab[, feat_cols, drop = FALSE]), na.rm = TRUE)
absent_feats <- feat_cols[feat_reads == 0]
if (length(absent_feats) > 0) {
  report_note(sprintf(
    "Dropping %d taxa with no reads in the %d samples kept (found only in samples removed earlier, or in none).",
    length(absent_feats), nrow(tab)
  ))
  tab <- tab[, setdiff(names(tab), absent_feats), drop = FALSE]
  feat_cols <- setdiff(feat_cols, absent_feats)
}
# p0 = number of taxa before the cap below.
p0 <- length(feat_cols)

if (feat_to_keep< 1) {
  # Keep only the most abundant fraction of the taxa: a quick cut for test
  # runs, before any model-based selection (step 11). It ignores the class
  # labels. First, every taxon column is made numeric (a guard: step 05
  # already converts counts read as text).
  for (cn in feat_cols) {
    if (!is.numeric(tab[[cn]])) {
      suppressWarnings(tab[[cn]] <- as.numeric(tab[[cn]]))
    }
  }
  # Rank taxa by summed RELATIVE abundance (each sample's counts divided by
  # its total), not by raw counts: with raw counts a deeply sequenced sample
  # weighs more in every total, and the ranking would partly reflect
  # sequencing depth instead of community composition.
  feat_mat <- as.matrix(tab[, feat_cols, drop = FALSE])
  sample_reads <- rowSums(feat_mat, na.rm = TRUE)
  feat_props <- sweep(feat_mat, 1, pmax(sample_reads, 1), "/")  # pmax guards empty samples
  totals <- colSums(feat_props, na.rm = TRUE)
  # k = number of taxa kept (that fraction of p0, rounded down, at least 1);
  # sel = the k taxa with the largest totals, most abundant first.
  k <- max(1, floor(p0 * feat_to_keep))
  ord <- order(totals, decreasing = TRUE)
  sel <- feat_cols[ord][seq_len(k)]

  # The cap can leave a sample with no reads at all: every read it has sits
  # in taxa ranked below the cut-off (for example a study or food type whose
  # taxa are rare in the rest of the table). The zero-read check above ran
  # before the cap, so it cannot catch this, and step 08 cannot turn an
  # empty sample into relative abundances (0/0). Stop here and name the
  # samples and the setting. Dropping the samples instead could take a class
  # below min_samples_per_class, which was applied above.
  reads_in_kept_taxa <- rowSums(feat_mat[, sel, drop = FALSE], na.rm = TRUE)
  emptied_by_cap <- tab$Sample[reads_in_kept_taxa == 0]
  if (length(emptied_by_cap) > 0) {
    stop(sprintf(paste0("%d sample(s) have no reads in the %d taxa kept by ",
                        "preprocessing.feat_to_keep = %s: %s. Raise feat_to_keep, ",
                        "or set it to 1 to keep all taxa."),
                 length(emptied_by_cap), k, format(feat_to_keep),
                 paste(head(emptied_by_cap, 10), collapse = ", ")),
         call. = FALSE)
  }
} else {
  # feat_to_keep = 1: keep every taxon, in its original order.
  sel <- feat_cols
  k <- p0
}

# Keep the metadata columns and the selected taxa. From here on `tab` is the
# working table that steps 07 (plots), 08 (normalization) and 09 (task) use.
tab <- tab[, c(non_feature_cols, sel), drop = FALSE]

# Report how many taxa the cap kept (all of them at feat_to_keep = 1).
cat(sprintf("\nAfter feature cap: kept %d of %d features (%.1f%%) by total abundance.\n",
            k, p0, 100 * k / p0))


# Fairness metrics stay off unless the task turns out binary with a PTA
# column (decided below).
fairness_active <- FALSE
fairness_metric_ids <- character()

# Fix the scoring once, from the number of classes, so every later step
# reports the same metrics ("bmr" = benchmark result):
#   bmr_measures   -> what steps 14 (Benchmark), 15 (Prediction) and 18
#                     (External Test Set) score the models with
#   train_measures -> what step 13, and step 14 inside nested folds, tune on:
#                     balanced accuracy and log-loss as two goals, keeping
#                     the settings no other beats on both (Pareto front);
#                     train_methods() (R/tabflux_training_helpers.R) picks
#                     one of them by execution.tuning_selection
#   positive_class -> task$positive in step 09: the class AUC, PR-AUC,
#                     precision and recall refer to
# Both task types are scored on accuracy, balanced accuracy (the mean of the
# per-class recalls, so guessing the big class does not flatter it) and
# log-loss (penalises confident wrong probabilities; lower is better). Binary
# tasks add precision, recall, specificity, F-score (fbeta) and the areas
# under the ROC curve (AUC) and the precision-recall curve (PR-AUC, more
# informative when one class is rare); mlr3 defines these for two classes
# only.
if (length(levels(as.factor(tab$target))) > 2) {
  dataset_attr <- "multi-class"
  bmr_measure_ids <- c("classif.acc", "classif.bacc", "classif.logloss")
  train_measures <- c("classif.bacc", "classif.logloss")

  # dataset.positive_class applies to two-class targets only; a value set
  # here is not used anywhere. The note says so and lists the classes, in
  # case two classes were expected and a stray label made a third.
  if (nzchar(positive_class)) {
    multi_class_names <- levels(as.factor(tab$target))
    report_note(sprintf(paste0(
      "dataset.positive_class ('%s') is ignored: the target has %d classes (%s), ",
      "and the setting applies to two-class targets only. If you expected two ",
      "classes, check the labels in '%s'."),
      positive_class, length(multi_class_names),
      paste(multi_class_names, collapse = ", "), target
    ))
  }
} else {
  # Two classes (fewer stopped the run right after the class filter above).
  dataset_attr <- "binary"
  bmr_measure_ids <- c("classif.acc", "classif.bacc", "classif.logloss",
                       "classif.precision", "classif.recall", "classif.specificity",
                       "classif.fbeta", "classif.auc", "classif.prauc")
  train_measures <- c("classif.bacc", "classif.logloss")

  # No positive class in the config (dataset.positive_class empty, the
  # default, so positive_class from step 03 is ""): take the smaller class.
  # With equal class sizes which.min() takes the first class in sorted order,
  # so name dataset.positive_class whenever the classes are balanced.
  if (positive_class == "") {
    counts <- table(tab$target)
    positive_class <- names(which.min(counts))
  }

  # A configured positive class must be one of the two classes, written
  # exactly as in the metadata. Otherwise nothing would complain until the
  # end of step 14, after all the tuning and every outer fold, with an error
  # that names neither the setting nor the classes. Usual causes: a typo or
  # another letter case; an unquoted yes / no in the config, which YAML reads
  # as TRUE / FALSE; or a class the class filter above removed. tab$target
  # holds only the classes left after the filters (droplevels() above).
  class_names <- levels(as.factor(tab$target))
  if (!positive_class %in% class_names) {
    stop(sprintf(paste0(
      "dataset.positive_class is '%s', but the classes of '%s' after filtering are: %s. ",
      "Write the class exactly as in the metadata (case included), in quotes: YAML reads ",
      "an unquoted yes / no, y / n, on / off, true / false as TRUE / FALSE. If the class ",
      "is missing, preprocessing.min_samples_per_class (%s) may have removed it."),
      positive_class, target, paste(class_names, collapse = ", "),
      format(min_samples_per_class)), call. = FALSE)
  }
}

# Fairness gaps: false-positive rate, true-positive rate and balanced accuracy
# per PTA group, highest minus lowest. They need a positive class, so only a
# binary target gets them; with a multi-class target a note says they are
# skipped. fairness_metric_ids is only printed below; compute_fairness_gaps()
# (R/tabflux_scoring_helpers.R) scores the gaps in steps 14 and 15.
if (dataset_attr == "binary" && pta_active) {
  fairness_active <- TRUE
  fairness_metric_ids <- c("fairness.fpr", "fairness.tpr", "fairness.bacc")
} else if (pta_active) {
  report_note("PTA is set, but fairness metrics are skipped because the target is not binary.")
}

# msr() turns each measure id into an mlr3 Measure object, the form steps 14,
# 15 and 18 score with.
bmr_measures <- lapply(bmr_measure_ids, msr)

# Print the decisions for the report: task type, tuning metrics
# (train_measures), positive class (two-class targets only: no metric of a
# multi-class target uses it), and the PTA column and fairness metrics when
# they apply.
cat("\nDataset type:", dataset_attr, "\n")
cat("Selected metrics:", paste(train_measures, collapse = ", "), "\n")
if (dataset_attr == "binary") cat("Positive class:", positive_class, "\n")
if (pta_active) cat("PTA source column:", pta, "\n")
if (fairness_active) {
  cat("Fairness metrics:",
      paste(fairness_metric_ids, collapse = ", "),
      "\n")
}

# print_group_diagnostics() prints how the samples spread over the groups of
# one metadata column ("group" = dataset.group, whose groups are held out
# whole; or "pta"), then a group x class table. Input: a data frame with that
# column and the class column (target_col); label heads the printout. Used at
# the end of this step on `tab` and in step 09 on the training and test
# parts: a group holding a single class makes a poor held-out fold, and these
# tables show it. Prints only; no caller uses its return value.
print_group_diagnostics <- function(data, col_name, label, target_col = "target") {
  # Nothing to print without the group column or the class column.
  if (!(col_name %in% names(data)) || !(target_col %in% names(data))) {
    return(invisible(NULL))
  }
  
  # Leave out samples whose group is missing or empty; print nothing if none
  # is left.
  group_vals <- as.character(data[[col_name]])
  target_vals <- as.character(data[[target_col]])
  keep <- !is.na(group_vals) & nzchar(group_vals)
  if (!any(keep)) {
    return(invisible(NULL))
  }
  
  group_vals <- group_vals[keep]
  target_vals <- target_vals[keep]
  
  # Group sizes, largest first, then the group x class table.
  cat("\n", label, " distribution:\n", sep = "")
  print(sort(table(group_vals), decreasing = TRUE))
  cat(label, " x target:\n", sep = "")
  print(table(group_vals, target_vals))
}

# Shuffle the rows. The class filter left them ordered by class (all samples
# of one class, then the next), so anything splitting the table by position
# would get single-class folds. The draw continues the stream of
# set.seed(seed) from step 03 (config execution.seed). With the same software
# and locale (the computer's language setting, which decides how step 05
# sorted the sample IDs), the order depends only on the seed and the data.
# It becomes the task's row ids in step 09; the fold draws and step 19's
# choice of SHAP samples (and their seeds) depend on it. %<>% (magrittr)
# pipes tab into sample_frac() and assigns the result back to tab.
tab %<>% dplyr::sample_frac(size = 1)

# Final size of the working table, printed for the record only; later steps
# count their own (step 08 from `tab`, step 17 from the mlr3 tasks).
n_samples  <- nrow(tab)
n_features <- length(sel)
cat("\nAfter filtering: ", n_samples, "samples and", n_features, "features.\n")
# Class counts and, when set, the group and PTA tables (function above).
table_summary <- table(tab$target)
cat("Class distribution:\n")
print(table_summary)
if ("group" %in% names(tab)) print_group_diagnostics(tab, "group", "Groups")
if ("pta" %in% names(tab)) print_group_diagnostics(tab, "pta", "PTA groups")
# ---- End of step code ----
