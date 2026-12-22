# =============================================================================
# Per-group scores across taxonomic levels (R/tabflux_summary_helpers.R)
# =============================================================================
# Why: with dataset.group set (a column such as study, field or dataset),
#   step 14 scores each outer fold on the group(s) it held out, i.e. on data
#   the fold's model was not trained on, and writes metrics/lodo_metrics.csv.
#   The multi-level wrapper stacks that file from every taxonomic level into
#   one long table (one row per level x method x fold): complete but hard to
#   read. pivot_lodo_metrics_wide() and plot_lodo_metrics_by_level() turn it
#   into a table and a figure that compare the levels group by group.
#   Nothing here writes files.
# Used by: scripts/run_multi_tax_levels.R (the table and the figure, after
#   all levels ran; saved to <date>_<ds>_<ver>_multi_tax_results/);
#   scripts/steps/14_benchmark.R (lodo_chance_level(),
#   shorten_heldout_label() and fold_design_sentence() for its own per-group
#   figure; step 02 loads this file); tests/test_summary_helpers.R (checks
#   all six functions).
# Main functions:
#   pivot_lodo_metrics_wide()    - table: groups x levels, per method and metric
#   plot_lodo_metrics_by_level() - figure: balanced accuracy per group and level
#   match_folds_across_levels()  - joins the levels' folds by the groups held out
#   fold_design_sentence()       - the figures' nested / internal sentence
# Terms:
#   LODO       - leave-one-dataset-out: each outer fold holds out one group.
#   grouped cv - cross-validation that keeps groups whole: each outer fold
#                holds out one or more groups. The "lodo" names
#                (lodo_metrics.csv, the functions) are used for every grouped
#                design (also repeated_cv, subsampling, loo).
# The input columns are read here by name: method, heldout_dataset, n_test,
# class_counts, iteration and the metric columns (e.g. "balanced accuracy",
# named by label_measure_name()) come from step 14; tax_level is added by the
# wrapper's read_level_metrics(). Rename one there, rename it here too.
# =============================================================================

# Chance level for balanced accuracy: 1 / number of classes.
# Balanced accuracy averages the per-class recalls, so random guessing among
# K classes scores 1/K: 0.5 for two classes, 0.14 for the seven food
# categories of the cFMD category run. A line fixed at 0.5 would show a
# seven-class fold scoring 0.43, three times chance, as "below chance".
# Input:  a per-group table (step 14's lodo_metrics or the wrapper's stacked
#         table) with class_counts, e.g. "dairy=1115; ...; fish=0; ...".
#         Only the class names count; a class absent from a fold's test part
#         is still listed, with 0.
# Output: one number, the height of the dotted chance line in both per-group
#         figures; 0.5 when class_counts is missing or empty, or names fewer
#         than two classes.
lodo_chance_level <- function(lodo_metrics_all) {
  counts <- lodo_metrics_all$class_counts
  if (is.null(counts) || !length(stats::na.omit(counts))) return(0.5)
  # Split every cell into "name=count" entries and keep the distinct names.
  entries <- unlist(strsplit(as.character(stats::na.omit(counts)), ";", fixed = TRUE))
  classes <- unique(trimws(sub("=.*$", "", entries)))
  classes <- classes[nzchar(classes)]
  if (length(classes) < 2L) return(0.5)
  1 / length(classes)
}


# Short axis label for the group(s) a fold held out, one label per fold.
# heldout_dataset joins a fold's held-out groups with ";". Under LODO that is
# one name; under grouped cv it lists every group of the fold (up to 12
# dataset names on the cFMD category run), and an axis label that long leaves
# no room in the figure for the bars and titles.
# Under grouped repeated_cv or subsampling one group can be held out alone in
# several folds (for example with 9 groups and 10 folds, every group in each
# of the 3 repeats). Its bare name would then label several folds, and the
# per-group table and figures would mix them up (bars drawn on top of each
# other or stacked, only the first fold kept). Such a label gets its fold
# number.
# Input:  labels    - the heldout_dataset column;
#         iteration - the fold number of each label (NULL: position in labels,
#                     and then no label counts as repeated);
#         max_chars - the longest one-group name kept as it is;
#         by        - optional, one value per label: where to look for repeats.
#                     The wrapper's tables hold every taxonomic level, each with
#                     its own folds, so it passes the tax_level column; NULL
#                     (step 14: one level) looks over all labels together.
# Output: same-length character vector: a one-group label of at most
#         max_chars characters stays, or becomes "<group> (fold <i>)" when the
#         group was held out alone in more than one fold; any other becomes
#         "fold <i> (<k> groups)". NA stays NA. The full list stays in
#         lodo_metrics.csv and the wrapper's long CSV.
shorten_heldout_label <- function(labels, iteration = NULL, max_chars = 40L, by = NULL) {
  labels <- as.character(labels)
  fold_no <- if (is.null(iteration)) seq_along(labels) else as.integer(iteration)

  # Replace a label that names several groups or is too long; NA stays NA.
  n_groups <- lengths(strsplit(labels, ";", fixed = TRUE))
  too_long <- !is.na(labels) & (nchar(labels) > max_chars | n_groups > 1L)
  labels[too_long] <- sprintf("fold %s (%d groups)", fold_no[too_long], n_groups[too_long])

  # A one-group label held out in more than one fold: add the fold number.
  # Only when the fold numbers are known (without them, positions would make
  # every label look repeated). Repeats are counted within each value of
  # `by` (the level), as the number of different fold numbers per label.
  if (!is.null(iteration)) {
    if (is.null(by)) by <- rep("", length(labels))
    one_group <- !too_long & !is.na(labels)
    level_and_label <- paste(by, labels, sep = " | ")
    folds_per_label <- tapply(fold_no, level_and_label, function(folds) length(unique(folds)))
    repeated <- one_group & folds_per_label[level_and_label] > 1L
    labels[repeated] <- sprintf("%s (fold %s)", labels[repeated], fold_no[repeated])
  }
  labels
}


# Match the folds of different taxonomic levels by the groups they held out.
# Why: each level draws its own outer folds (step 06 shuffles the samples,
# step 09 assigns the folds), so a level that dropped a sample with no reads
# at that level (step 06) can hold out other groups in "fold 1" than the
# other levels, and under LODO the groups come in another fold order. Rows
# matched by fold number or by the short label would then put the scores of
# different held-out groups side by side. Matched by the groups held out,
# they compare like with like.
# Input:  lodo_metrics_all - the wrapper's stacked table
#                            (read_level_metrics("lodo_metrics.csv"); columns
#                            tax_level, method, heldout_dataset, iteration),
#                            levels stacked in the config's order.
# Output: the same table with two more columns:
#         fold_key   - what joins rows across levels: the full list of held-out
#                      groups plus "#n", the n-th time this level and method
#                      held out exactly those groups (n > 1 only under
#                      repeated_cv or subsampling);
#         fold_label - the short label to show (shorten_heldout_label(), taken
#                      from the first level that ran the fold). When levels
#                      drew different folds and two of them got the same short
#                      label, each gets the levels that ran it in brackets,
#                      e.g. "fold 1 (3 groups) [species]".
#         Used by pivot_lodo_metrics_wide() and plot_lodo_metrics_by_level().
match_folds_across_levels <- function(lodo_metrics_all) {
  folds <- lodo_metrics_all
  membership <- as.character(folds$heldout_dataset)
  if (is.null(folds$iteration)) {
    fold_no <- seq_len(nrow(folds))
  } else {
    fold_no <- as.numeric(folds$iteration)
  }

  # The key: which groups, and the how-many-th time (in fold order) this
  # level and method held them out.
  occurrence <- stats::ave(fold_no, folds$tax_level, folds$method, membership,
                           FUN = function(folds_of_one) rank(folds_of_one, ties.method = "first"))
  folds$fold_key <- paste0(membership, " #", occurrence)

  # The short label of every row, repeats counted within each level.
  short_label <- shorten_heldout_label(membership, folds$iteration, by = folds$tax_level)

  # One label per key, method by method (each method has its own rows).
  folds$fold_label <- NA_character_
  for (method_i in unique(folds$method)) {
    rows <- which(folds$method == method_i)
    keys <- unique(folds$fold_key[rows])
    # The label of the first row with each key: the first level that ran it.
    first_rows <- rows[match(keys, folds$fold_key[rows])]
    key_labels <- short_label[first_rows]

    # Different groups under the same label (levels that drew different
    # folds): add the levels that ran each, so no two keys share a label.
    shared <- key_labels %in% key_labels[duplicated(key_labels)]
    for (j in which(shared)) {
      levels_of_key <- unique(folds$tax_level[rows][folds$fold_key[rows] == keys[j]])
      key_labels[j] <- sprintf("%s [%s]", key_labels[j], paste(levels_of_key, collapse = ", "))
    }
    folds$fold_label[rows] <- key_labels[match(folds$fold_key[rows], keys)]
  }
  folds
}


# Wide table of the per-group scores, to compare the levels group by group.
# Input:  lodo_metrics_all - the stacked long table from the wrapper's
#                            read_level_metrics("lodo_metrics.csv");
#         level_order      - levels in column order (the config's order);
#         metrics          - metric columns to spread; those not in the table
#                            are skipped (multi-class runs have no AUC).
# Output: one data frame of stacked blocks, one per method x metric. Columns:
#         method, metric, heldout_dataset, n_test, then one per level. Rows:
#         one per outer fold (NA where a level did not run it), then "mean".
#         A row joins the levels only where their folds held out the same
#         groups (match_folds_across_levels() above); heldout_dataset is its
#         short label. The wrapper writes it to
#         lodo_metrics_all_tax_levels_wide.csv.
pivot_lodo_metrics_wide <- function(lodo_metrics_all, level_order,
                                    metrics = c("balanced accuracy", "auc")) {
  # Keep only the metrics and levels the table has; no metric left is an error.
  metrics <- intersect(metrics, names(lodo_metrics_all))
  if (!length(metrics)) stop("None of the requested metrics is a column of the LODO table.")
  level_order <- intersect(level_order, unique(lodo_metrics_all$tax_level))

  # The key that joins the levels (same groups held out) and the label to
  # show; the full list of groups stays in the long CSV the wrapper writes
  # next to the wide one.
  lodo_metrics_all <- match_folds_across_levels(lodo_metrics_all)

  # One block per method x metric, collected here and stacked at the end.
  blocks <- list()
  for (method_i in unique(lodo_metrics_all$method)) {
    rows_method <- lodo_metrics_all[lodo_metrics_all$method == method_i, , drop = FALSE]
    # The rows of every block of this method: its folds, in alphabetical
    # order of their labels.
    keys <- unique(rows_method$fold_key)
    key_labels <- rows_method$fold_label[match(keys, rows_method$fold_key)]
    label_order <- order(key_labels)
    keys <- keys[label_order]
    key_labels <- key_labels[label_order]

    for (metric_i in metrics) {
      # Skeleton: one row per fold; the level columns are filled in below.
      # n_test comes from the first level in the table that ran the fold;
      # other levels may differ by a few samples, because step 06 drops
      # samples with zero reads at the modelled level (mostly at deep levels
      # such as species).
      wide <- data.frame(
        method = method_i,
        metric = metric_i,
        heldout_dataset = key_labels,
        n_test = rows_method$n_test[match(keys, rows_method$fold_key)],
        stringsAsFactors = FALSE, check.names = FALSE
      )
      # One column per level: each fold's score there, matched by its key; NA
      # when that level has no fold that held out those groups.
      for (level_i in level_order) {
        rows_level <- rows_method[rows_method$tax_level == level_i, , drop = FALSE]
        wide[[level_i]] <- rows_level[[metric_i]][match(keys, rows_level$fold_key)]
      }

      # "mean" row: plain average of each level column over its rows (NA
      # skipped), 4 decimals. Every row is one outer fold, also under
      # repeated designs, so this mean matches the level's benchmark table
      # (aggregate_benchmark_scores()), up to rounding.
      mean_row <- wide[1, , drop = FALSE]
      mean_row$heldout_dataset <- "mean"
      mean_row$n_test <- NA
      for (level_i in level_order) {
        mean_row[[level_i]] <- round(mean(wide[[level_i]], na.rm = TRUE), 4)
      }
      blocks[[length(blocks) + 1]] <- rbind(wide, mean_row)
    }
  }
  # Stack the blocks (method by method, metric by metric) into one table.
  wide_all <- do.call(rbind, blocks)
  rownames(wide_all) <- NULL
  wide_all
}

# The subtitle sentence of both per-group figures (step 14's and the
# wrapper's) that says how far the scores can be trusted: nested estimates,
# or internal ones that are mildly optimistic. It names only what ran:
# "feature selection" only with preprocessing.selecting on (without it only
# the tuning learned from the data), and "training" groups because the
# internal test set (evaluation.test_split) is set aside before selection,
# tuning and the outer folds.
# Input:  nested     - evaluation.nested (TRUE / FALSE);
#         selecting  - preprocessing.selecting (TRUE / FALSE);
#         group_unit - what the groups are called in the figure, e.g.
#                      "'field' groups" (step 14 under lodo) or "groups".
# Output: one sentence (character), e.g. "Nested: tuning repeated inside
#         every fold." or "Internal estimates: feature selection and tuning
#         used all training groups."
fold_design_sentence <- function(nested, selecting, group_unit) {
  learned_what <- "tuning"
  if (isTRUE(selecting)) {
    learned_what <- "feature selection and tuning"
  }
  if (isTRUE(nested)) {
    sentence <- sprintf("Nested: %s repeated inside every fold.", learned_what)
  } else {
    sentence <- sprintf("Internal estimates: %s used all training %s.", learned_what, group_unit)
  }
  sentence
}

# Per-group figure: balanced accuracy of every method at every held-out
# group, one panel per level, dotted line at chance (lodo_chance_level()).
# Bars near that line mean the method predicts that group no better than
# chance, whatever its mean says.
# Input:  lodo_metrics_all, level_order - as for pivot_lodo_metrics_wide();
#         nested - evaluation.nested; sets only the subtitle
#                  (fold_design_sentence()): nested or mildly optimistic
#                  internal estimates;
#         outer  - evaluation.outer; only "lodo" (one group per fold) gets the
#                  LODO title and axis name. The cFMD category run uses "cv".
#         selecting - preprocessing.selecting (default TRUE); sets only the
#                  subtitle: "feature selection" is named only when it ran.
# Output: a ggplot object. The wrapper saves it as
#         lodo_metrics_all_tax_levels.png (.svg too when svglite is installed).
#         One x position per fold, labelled as in the wide table
#         (match_folds_across_levels()): the same position in two panels
#         means the same groups held out.
plot_lodo_metrics_by_level <- function(lodo_metrics_all, level_order, nested, outer = "lodo",
                                       selecting = TRUE) {
  # Only this function needs ggplot2; the wrapper checks for it before calling.
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required to draw the LODO figure.")
  }
  # Short x-axis labels, one per fold, shared by the levels only where they
  # held out the same groups (match_folds_across_levels()).
  lodo_metrics_all$heldout_dataset <- match_folds_across_levels(lodo_metrics_all)$fold_label
  # Panels in level_order (the config's order), not alphabetical, so they
  # read phylum -> species.
  lodo_metrics_all$tax_level <- factor(lodo_metrics_all$tax_level, levels = level_order)

  # Chance for balanced accuracy is 1 / number of classes (0.5 only for a
  # binary target). The subtitle gives that value and says whether the scores
  # are nested estimates, so the figure cannot be misread on its own.
  # The second sentence comes from fold_design_sentence() (above), shared
  # with step 14's own per-group figure.
  chance <- lodo_chance_level(lodo_metrics_all)
  subtitle <- paste(
    sprintf("Dotted line = chance (%.2f).", chance),
    fold_design_sentence(nested, selecting, "groups")
  )

  # Bars: one per method, side by side, at each held-out group; two panels
  # per row; y axis fixed at 0-1 so the panels compare; group names tilted
  # 45 degrees so long ones do not overlap.
  ggplot2::ggplot(
    lodo_metrics_all,
    ggplot2::aes(x = heldout_dataset, y = `balanced accuracy`, fill = method)
  ) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.7) +
    ggplot2::geom_hline(yintercept = chance, linetype = "dotted", colour = "grey40") +
    ggplot2::facet_wrap(~tax_level, ncol = 2) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(
      # Only outer = "lodo" gets the LODO title and axis name: under cv,
      # repeated_cv and subsampling a fold can hold out several groups.
      title = if (identical(outer, "lodo"))
        "LODO: balanced accuracy per held-out dataset, by taxonomic level"
      else "Balanced accuracy per outer fold, by taxonomic level",
      subtitle = subtitle,
      x = if (identical(outer, "lodo")) "Held-out dataset" else "Held-out groups (per fold)",
      y = "Balanced accuracy", fill = "Method"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   plot.title = ggplot2::element_text(face = "bold"))
}
