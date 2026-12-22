# =============================================================================
# Figure helpers: reusable copies of the result figures, and the per-class
# SHAP figure (R/tabflux_figure_helpers.R)
# =============================================================================
# Why: the report's own figure files have numbered names and one size
#   (report_parts/<step>/fig_01.png, ..., 10 x 7 in). For slides and
#   manuscripts, the main result figures are also written to figures/ in the
#   run folder (next to metrics/), under stable descriptive names, in two
#   formats: PNG at 300 dpi (slides, posters) and SVG (vector: it scales, and
#   fonts, colours and panels can be edited in Inkscape or Illustrator without
#   blurring). The second part answers "which taxa drive each class?" from the
#   SHAP values of the best model (per sample, how far each taxon moved each
#   class's predicted probability): strength = mean absolute SHAP value,
#   direction = sign of the rank correlation between the taxon's value and
#   its SHAP value, because the signed mean cancels out (see "Per-class SHAP
#   figure" below).
# Used by: step 02 (scripts/steps/02_methods_and_libraries.R) sources this
#   file; steps 14, 15 and 19 export their main result figures with
#   show_and_save_figure() (names in docs/reference/output.md; step 14's
#   other figures stay in the report only); step 19 also calls
#   shap_class_summary(), plot_shap_by_class(), label_features() and the
#   importance bar-chart helpers. Steps 07 and 12 use the ordination helpers
#   at the end of the file (step 03 the settings check). Tested by
#   tests/test_figure_helpers.R, and by tests/test_summary_helpers.R for
#   save_report_figure().
# Main functions:
#   show_and_save_figure() - print a figure into the report and export it;
#   save_report_figure()   - write the PNG and SVG copies to figures/;
#   order_permutation_importance(), describe_permutation_scores(),
#   importance_bar_data(), importance_figure_subtitle() - step 19's
#                            importance ranking and bar charts;
#   shap_class_summary()   - SHAP values -> one row per taxon x class;
#   plot_shap_by_class()   - bars of the strongest taxa of each class;
#   label_features()       - model column names -> readable taxon labels;
#   ordination helpers     - shared parts of the PCA / t-SNE plots of steps
#                            07 and 12 (filter_ordination_taxa() and others).
# Needs: report_note() (R/tabflux_config_helpers.R, sourced before this file
#   in step 02), dplyr, ggplot2, and svglite for the SVG copies; the
#   ordination helpers also zCompositions and factoextra. An export
#   never stops the run: a copy that cannot be written is skipped.
# =============================================================================


# The figures/ folder of a run: created on first use, its path returned.
# Input:  save_dir - the run folder (set in step 03; metrics/ lives there too).
# Output: the folder's path, returned invisibly (not printed at the console
#         or into the report). Safe to call repeatedly.
# Used by save_report_figure() below.
tabflux_figure_dir <- function(save_dir) {
  path <- file.path(save_dir, "figures")
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}


# Write one ggplot to figures/ as PNG + SVG: the reusable copy of a report
# figure.
#
# Input:  plot     - a ggplot object (anything ggplot2::ggsave() accepts);
#                    NULL (e.g. plot_shap_by_class() with nothing to draw)
#                    writes nothing;
#         name     - file stem, no extension. Keep it descriptive and stable:
#                    users cite these names in slides, and the documentation
#                    lists them by name;
#         save_dir - the run folder; the files land in its figures/ subfolder;
#         width, height - inches. The defaults suit a 16:9 slide;
#         dpi      - resolution of the PNG. 300 is print quality.
# Output: the paths of the files written, invisibly. Without ggplot2 nothing
#         is written, without svglite only the PNG. A failed write is skipped,
#         with a note (report_note()) when neither file could be written: an
#         exported copy is a convenience and must never stop a long run.
# Called by show_and_save_figure() below.
save_report_figure <- function(plot, name, save_dir, width = 10, height = 6.5, dpi = 300) {
  if (is.null(plot) || !requireNamespace("ggplot2", quietly = TRUE)) return(invisible(character(0)))
  dir_path <- tabflux_figure_dir(save_dir)
  # File path without extension. Each run of characters other than letters,
  # digits, ".", "_" and "-" becomes one "_" ("my figure/name" ->
  # my_figure_name): a plain file name, and a "/" cannot point into a
  # subfolder or outside figures/.
  stem <- file.path(dir_path, gsub("[^A-Za-z0-9._-]+", "_", name))
  written <- character(0)

  # The PNG copy (both copies get a white background, bg). ggsave()'s messages
  # and warnings are muted and an error is caught by try(), so a failed
  # export never stops the step.
  ok <- try(suppressMessages(suppressWarnings(
    ggplot2::ggsave(paste0(stem, ".png"), plot, width = width, height = height, dpi = dpi, bg = "white")
  )), silent = TRUE)
  if (!inherits(ok, "try-error")) written <- c(written, paste0(stem, ".png"))

  # SVG needs the svglite device; without it, the PNG alone is still written.
  if (requireNamespace("svglite", quietly = TRUE)) {
    ok <- try(suppressMessages(suppressWarnings(
      ggplot2::ggsave(paste0(stem, ".svg"), plot, width = width, height = height, device = svglite::svglite, bg = "white")
    )), silent = TRUE)
    if (!inherits(ok, "try-error")) written <- c(written, paste0(stem, ".svg"))
  }

  # Neither copy written: a note (in the report during a run), not an error.
  if (!length(written)) report_note("Could not export the figure '", name, "'; the report copy is unaffected.")
  invisible(written)
}


# Print a figure into the report and export it, in one call.
# One call instead of print(p) next to save_report_figure(p, ...) at every
# figure, so the export cannot be forgotten.
# Input/Output: as save_report_figure(). Printing puts the figure in the
#   report (on screen when the steps are run by hand).
# Used by step 14 (per_group_balanced_accuracy, out_of_fold_by_class,
# calibration_curve), step 15 (internal_test_by_class) and step 19
# (importance_<method>, importance_by_class).
show_and_save_figure <- function(plot, name, save_dir, width = 10, height = 6.5, dpi = 300) {
  print(plot)
  save_report_figure(plot, name, save_dir, width = width, height = height, dpi = dpi)
}


# ── Importance bar charts and the permutation ranking (step 19) ──────────────
# Step 19 draws one bar per taxon for the best model's importance (SHAP or
# permutation) and writes the full ranking to a CSV in metrics/. The figure
# has a fixed size, so it shows only the strongest taxa; the CSV keeps all.

# Put the permutation importance table in one fixed order: the order of
# metrics/permutation_importance.csv and of the bars in the figure.
#
# Why: permutation importance (iml's FeatureImp, step 19) is the rise in
# classification error when one taxon is shuffled, measured on the training
# samples. That error moves in steps of 1/number of samples, so many taxa get
# exactly the same score. iml sorts by score only, and the figure used to
# sort again in its own way, so the CSV and the figure listed tied taxa in
# different orders. One shared order removes that difference.
# Input:  results - iml's results table: one row per taxon with the columns
#         feature, importance (median rise over the shuffles) and
#         importance.95 (its 95th percentile).
# Output: the same rows, highest importance first; equal scores are put in
#         order by importance.95 (highest first), then by taxon name, so the
#         order is the same on every run. The order of exactly tied taxa
#         still says nothing about the biology.
# Used by step 19 before it writes the CSV and draws the figure.
order_permutation_importance <- function(results) {
  sort_order <- order(-results$importance, -results$importance.95, as.character(results$feature))
  sorted <- results[sort_order, , drop = FALSE]
  rownames(sorted) <- NULL
  sorted
}

# One line for the report that says how coarse the permutation scores are.
#
# Why: with N training samples a score can only take the values 0, 1/N, 2/N,
# ... (or halfway between two, because the score is the median of 100
# shuffles and the median of an even number of values is the mean of the
# middle two). On a small dataset, or with a model that fits its training
# samples perfectly (a random forest), most taxa then share a score, and the
# ranking among them means nothing. The figure and the CSV cannot show this.
# Input:  importance - the importance column of the permutation results;
#         n_train    - the number of training samples it was measured on.
# Output: one line of text, e.g. "Permutation importance: rise in
#         classification error on the 120 training samples of the final
#         model, in steps of 1/120 = 0.0083 (or half a step); 50 of 60 taxa
#         share their score with another taxon, and their order among
#         themselves means nothing."
# Used by step 19, which prints it after every permutation importance run.
describe_permutation_scores <- function(importance, n_train) {
  # Scores are compared after rounding to 10 decimals: two equal scores can
  # differ in the last digit of a computer number when they were computed
  # from different pairs of shuffles.
  rounded_scores <- round(importance, 10)
  is_tied <- duplicated(rounded_scores) | duplicated(rounded_scores, fromLast = TRUE)
  n_tied <- sum(is_tied)
  sprintf(paste0(
    "Permutation importance: rise in classification error on the %d training samples of ",
    "the final model, in steps of 1/%d = %.4f (or half a step); %d of %d taxa share their ",
    "score with another taxon, and their order among themselves means nothing."),
    n_train, n_train, 1 / n_train, n_tied, length(importance))
}

# The rows and bar order of an importance bar chart.
#
# Why: the figure shows the strongest taxa of a ranking, top-down in the
# ranking's own order, so it lists taxa as the CSV does. coord_flip() (bars
# drawn sideways) puts the first level of the axis at the bottom, so the
# levels are the labels in reverse order.
# Input:  ranking    - the ranking, strongest first (the permutation table
#                      after order_permutation_importance()), with a column
#                      'feature' (model column names);
#         n_bars_max - bars drawn at most;
#         labels     - readable taxon labels named by model column name
#                      (see label_features()), or NULL.
# Output: the first n_bars_max rows, plus a column 'label': the readable
#         label, a factor whose last level is the first row (the top bar).
# Used by step 19 for importance_perm. (importance_shap keeps reorder() on
# its single score, which gives the same order when no two taxa tie.)
importance_bar_data <- function(ranking, n_bars_max, labels = NULL) {
  bar_data <- head(ranking, n_bars_max)
  bar_labels <- label_features(bar_data$feature, labels)
  bar_data$label <- factor(bar_labels, levels = rev(unique(bar_labels)))
  bar_data
}

# Subtitle of an importance bar chart that shows only the strongest taxa.
#
# Why: the bar chart is drawn on a fixed canvas (10 x 6.5 in, 10 x 7 in in
# the report); beyond about 30 bars the taxon names overprint. Step 19 draws
# the first n_bars_max taxa of the ranking, and the subtitle says so and
# where the full ranking is.
# Input:  n_taxa     - taxa in the full ranking;
#         n_bars_max - bars drawn at most;
#         csv_file   - the CSV in metrics/ that holds the full ranking;
#         note       - optional extra text, appended in brackets.
# Output: the subtitle text on two lines (one line would run off the right
#         edge next to long taxon names), or NULL (no subtitle; the figure is
#         unchanged) when every taxon fits.
# Used by step 19 for importance_shap and importance_perm.
importance_figure_subtitle <- function(n_taxa, n_bars_max, csv_file, note = NULL) {
  if (n_taxa <= n_bars_max) return(NULL)
  first_line <- sprintf("The %d highest of %d taxa", n_bars_max, n_taxa)
  if (!is.null(note)) first_line <- paste0(first_line, " (", note, ")")
  second_line <- paste0("Full ranking: metrics/", csv_file)
  paste0(first_line, "\n", second_line)
}


# ── Per-class SHAP figure ─────────────────────────────────────────────────────
#
# What a SHAP value is here: phi = how far one taxon's value in one sample
# moved the model's predicted probability of one class away from the model's
# average prediction (positive = towards that class, negative = away from it).
# Step 19 computes one phi per explained sample x taxon x class for the best
# model (explained samples = its training samples, all or a random subset).
#
# Why the figure does not plot the signed mean of phi. SHAP values are measured
# against the average prediction, so over the explained samples a taxon's
# pushes up (in samples where it is abundant) and down (in samples where it is
# rare or absent) largely cancel. The signed mean then sits near zero even for
# a taxon the model leans on heavily, which hides it, and its sign is not a
# reliable direction. In the cFMD case study (config_cfmd_category.yaml;
# TabFlux 1.7.0, metrics/shap_class_contributions.csv), S. thermophilus for
# dairy, the strongest taxon of the run, has a mean |phi| of about 0.057 and a
# signed mean within 0.001 of zero; L. cremoris for dairy has a negative
# signed mean although samples with more of it get a higher P(dairy).
#
# So each taxon x class is described by two separate numbers:
#   strength  = mean |phi|: how far the taxon moves P(class), up or down;
#   direction = the sign of the Spearman correlation between the taxon's value
#               and its phi. Spearman = a correlation computed on ranks, so it
#               only asks "does more of the taxon go with a higher phi?", not
#               whether the relation is a straight line. Positive: samples
#               with more of the taxon get a higher P(class); negative: a lower
#               P(class).

# The three direction labels and their bar colours, kept in one place so the
# summary table (column direction) and the figure always use the same wording.
# Blue and red stay distinguishable for the common forms of colour blindness;
# grey marks taxa whose direction cannot be measured.
# Used by shap_class_summary() (labels) and plot_shap_by_class() (colours).
shap_direction_colours <- c(
  "more of it: higher P(class)" = "#1f78b4",
  "more of it: lower P(class)"  = "#e31a1c",
  "no variation"                = "grey60"
)


# Spearman correlation between a taxon's value and its phi, for one taxon x
# class: the direction in shap_class_summary() below, its only caller.
# Input:  value - the taxon's value the model saw, one per explained sample;
#         phi   - the matching SHAP values.
# Output: one number between -1 and 1, or NA when fewer than two samples have
#         both numbers, or when either of them is the same in every sample (a
#         phi that never moves, or a taxon absent from all explained samples,
#         whose value is then constant under every normalisation but
#         tss_clr; shap_class_summary() catches that case by the read counts):
#         a correlation is undefined then, and there is no direction to
#         report.
shap_direction_rho <- function(value, phi) {
  # Keep the samples where both numbers are known (drops NA, NaN and Inf).
  both_known <- is.finite(value) & is.finite(phi)
  value <- value[both_known]
  phi <- phi[both_known]
  # Too few samples, or nothing varies: no correlation, so no direction.
  if (length(value) < 2) return(NA_real_)
  if (stats::var(value) == 0 || stats::var(phi) == 0) return(NA_real_)
  stats::cor(value, phi, method = "spearman")
}


# Condense per-sample SHAP values into one row per taxon x class.
#
# Input:  shap_long - one row per explained sample x taxon x class, with the
#         columns
#           feature      taxon (model column) name;
#           class        target class the phi refers to;
#           phi          SHAP value (change in predicted probability);
#           value_model  the taxon's value the model saw in that sample, after
#                        the run's normalisation (preprocessing.normalization,
#                        e.g. tss_log);
#         and optionally
#           raw_count    the taxon's read count in that sample, before
#                        normalisation (step 19 adds it).
#         Step 19 passes shap_export, the table it also writes to
#         metrics/shap_values.csv, so a finished run can be re-summarised
#         from that file.
# What it does: groups the rows by taxon and class and computes, per group,
#         the signed mean, the mean absolute value and the Spearman direction
#         (see the section comment above), then turns the direction into one of
#         the three labels of shap_direction_colours; a taxon with no reads in
#         any explained sample gets no direction. Stops with an error when
#         a needed column is missing.
# Output: data frame, one row per taxon x class, sorted by class and then by
#         strength (strongest taxon first), with the columns
#           feature, class,
#           mean_phi       signed mean (kept for reference; cancels, see above),
#           mean_abs_phi   strength,
#           direction_rho  Spearman correlation; NA when there is no variation,
#                          or when the table has raw_count and the taxon has
#                          no reads in any explained sample,
#           direction      text label.
#         Step 19 writes it to metrics/shap_class_contributions.csv and passes
#         it to plot_shap_by_class().
shap_class_summary <- function(shap_long) {
  # A table that lacks one of the four columns stops here, naming the missing
  # ones, rather than with an unclear error inside dplyr.
  needed_cols <- c("feature", "class", "phi", "value_model")
  missing_cols <- setdiff(needed_cols, names(shap_long))
  if (length(missing_cols) > 0) {
    stop("shap_class_summary(): the SHAP table has no column ",
         paste(missing_cols, collapse = ", "),
         ". It needs one row per sample x taxon x class with the columns ",
         "feature, class, phi and value_model.")
  }

  # A taxon with no reads in any explained sample has no direction to
  # report. Under most normalisations its value is then the same in every
  # sample and the correlation is NA anyway. Under tss_clr it is not: an
  # absent taxon gets ln(pseudocount) minus the sample's mean log-proportion,
  # which differs from sample to sample, so the correlation would describe
  # how sparse the samples are, not the taxon. So count, per taxon x class,
  # the explained samples in which the taxon has reads (raw_count > 0), where
  # the table has raw_count (step 19's has; the column is optional, so an
  # older shap_values.csv can still be summarised).
  has_counts <- "raw_count" %in% names(shap_long)
  if (!has_counts) shap_long$raw_count <- NA_real_

  # One group per taxon x class; each group holds one row per explained sample.
  by_taxon_class <- dplyr::group_by(shap_long, feature, class)
  class_summary <- dplyr::summarise(
    by_taxon_class,
    mean_phi      = mean(phi),
    mean_abs_phi  = mean(abs(phi)),
    direction_rho = shap_direction_rho(value_model, phi),
    n_with_reads  = sum(raw_count > 0, na.rm = TRUE),
    .groups = "drop"
  )
  class_summary <- as.data.frame(class_summary)

  # No reads in any explained sample: no direction (NA, labelled "no
  # variation" below). The helper count is then dropped, so the table keeps
  # its documented columns.
  if (has_counts) {
    no_reads <- class_summary$n_with_reads == 0
    class_summary$direction_rho[no_reads] <- NA_real_
  }
  class_summary$n_with_reads <- NULL

  # Correlation -> label. Everything starts as "no variation" (rho is NA);
  # a known rho then decides between the two directions. A rho of exactly 0
  # (rare) is filed under "higher", so every known rho gets a direction.
  labels <- names(shap_direction_colours)
  rho <- class_summary$direction_rho
  direction <- rep(labels[3], nrow(class_summary))
  direction[!is.na(rho) & rho >= 0] <- labels[1]
  direction[!is.na(rho) & rho < 0] <- labels[2]
  class_summary$direction <- direction

  # Strongest taxa of each class first, so the CSV reads top-down per class.
  class_summary <- class_summary[order(class_summary$class, -class_summary$mean_abs_phi), ]
  rownames(class_summary) <- NULL
  class_summary
}


# Turn model column names into the labels the figures show.
#
# Why: the models see sanitised column names, i.e. made into valid R names by
# sanitize_feature_names() (defined in step 03, run in step 05):
# "ASV.2743823e7602", "Duganella.other". The figures show the label step 05
# stores in feature_name_map instead: the original taxon name, and at ASV
# level the ID with the last two named ranks of its taxonomy
# ("ASV_2743823e7602 (o__Hyphomicrobiales--other; f__Rhizobiaceae)").
# Input:  features - model column names;
#         labels   - named character vector, label per model name (built from
#                    feature_name_map: names = feature_model, values =
#                    feature_label), or NULL.
# Output: the labels, same order as features. A feature with no label, or
#         labels = NULL, keeps its own name, so a figure never shows "NA".
# Used by plot_shap_by_class() below and by the importance bar charts of
# step 19 (scripts/steps/19_feature_importance.R).
label_features <- function(features, labels = NULL) {
  features <- as.character(features)
  if (is.null(labels)) return(features)
  # Look each name up; a name missing from labels gives NA and keeps itself.
  found <- unname(labels[features])
  ifelse(is.na(found), features, found)
}


# Draw the strongest taxa of each class as horizontal bars.
#
# Input:  summary        - the output of shap_class_summary();
#         method_label   - model name for the title, e.g. "TabPFN";
#         top_n          - taxa shown per class. NULL picks the default: 5 per
#                          class when there are more than two classes, 10 for a
#                          binary target (only one panel is drawn then);
#         positive_class - binary targets only: the class whose panel is drawn.
#                          With two classes the phi of one class is the mirror
#                          image of the other's, so one panel says it all; the
#                          run's positive class (dataset.positive_class, or the
#                          smaller class; step 06) keeps the figure pointing
#                          the same way as the metrics. NULL, "" or a name that
#                          is not a class fall back to the alphabetically first
#                          class;
#         feature_labels - optional: the axis label of each taxon, named by
#                          its model name (see label_features()). NULL shows
#                          the names in summary$feature.
# What it does: keeps each class's top_n taxa by mean |phi|, draws one panel
#         per class (two panels per row), bar length = mean |phi|, bar colour =
#         direction. Bars are sorted within each panel, strongest on top. The
#         same taxon can appear in several panels, so each bar gets a label
#         unique to its panel (taxon + "___" + class) for sorting, and the axis
#         shows only the taxon's label, looked up from that bar label.
#         The x axis is shared by all panels, so bar lengths compare across
#         classes as well as within one.
# Output: a ggplot object, or NULL (with a note, report_note()) when the table
#         is empty. Step 19 prints and saves it as "importance_by_class" with
#         show_and_save_figure(), 11 in wide and taller for each row of panels.
plot_shap_by_class <- function(summary, method_label, top_n = NULL, positive_class = NULL,
                               feature_labels = NULL) {
  # No SHAP rows: a note instead of an empty figure.
  if (is.null(summary) || nrow(summary) == 0) {
    report_note("plot_shap_by_class(): no SHAP values to draw.")
    return(NULL)
  }

  # Which classes get a panel, and how many taxa each shows.
  classes <- sort(unique(as.character(summary$class)))
  is_binary <- length(classes) == 2L
  if (is_binary) {
    # isTRUE() is FALSE for NULL, NA and "", so all three fall back to
    # classes[1], the alphabetically first class.
    if (isTRUE(positive_class %in% classes)) {
      panel_classes <- positive_class
    } else {
      panel_classes <- classes[1]
    }
    if (is.null(top_n)) top_n <- 10L
  } else {
    panel_classes <- classes
    if (is.null(top_n)) top_n <- 5L
  }

  # Keep the top_n strongest taxa of each drawn class (ties broken by row
  # order, so a panel never shows more than top_n bars).
  top_rows <- dplyr::filter(summary, class %in% panel_classes)
  top_rows <- dplyr::group_by(top_rows, class)
  top_rows <- dplyr::slice_max(top_rows, mean_abs_phi, n = top_n, with_ties = FALSE)
  top_rows <- as.data.frame(dplyr::ungroup(top_rows))

  # Sort bars within each panel. A discrete y axis draws its first level at
  # the bottom, so ordering by increasing strength puts the strongest on top.
  # Each panel only draws its own labels (scales = "free_y" below), so one
  # overall order, sorted inside each class, sorts every panel.
  top_rows <- top_rows[order(top_rows$class, top_rows$mean_abs_phi), ]
  top_rows$bar_id <- paste(top_rows$feature, top_rows$class, sep = "___")
  top_rows$bar_id <- factor(top_rows$bar_id, levels = top_rows$bar_id)
  top_rows$class <- factor(top_rows$class, levels = panel_classes)

  # bar_id -> taxon label, for the axis labels. A lookup rather than cutting
  # the text at "___", so a taxon or class name that itself contains "___"
  # is still labelled correctly.
  taxon_of_bar <- stats::setNames(label_features(top_rows$feature, feature_labels),
                                  as.character(top_rows$bar_id))
  axis_label <- function(bar_ids) unname(taxon_of_bar[bar_ids])

  # The subtitle says how to read bar length and colour, so the figure reads
  # on its own, also as an exported copy in a slide.
  plot_title <- paste0("Most influential taxa per class, ", method_label, " model")
  plot_subtitle <- paste0(
    "Bar length: mean |SHAP value|, how far the taxon moves P(class) on average, up or down.\n",
    "Colour: sign of the Spearman correlation between the taxon's value and its SHAP value; ",
    "grey = no variation."
  )

  # One bar per taxon x class, one panel per class, two panels per row.
  # "free_y" gives each panel only its own taxa; the x axis stays shared.
  ggplot2::ggplot(top_rows, ggplot2::aes(x = mean_abs_phi, y = bar_id, fill = direction)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::facet_wrap(~ class, ncol = 2, scales = "free_y") +
    # Bars start at the axis line (no gap at 0); a little room on the right.
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::scale_y_discrete(labels = axis_label) +
    ggplot2::scale_fill_manual(name = NULL, values = shap_direction_colours,
                               breaks = names(shap_direction_colours)) +
    ggplot2::labs(
      title    = plot_title,
      subtitle = plot_subtitle,
      x        = "Mean |SHAP value| (change in predicted probability of the class)",
      y        = NULL
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title          = ggplot2::element_text(size = 14, face = "bold"),
      plot.title.position = "plot",   # title and subtitle start at the left edge
      strip.text          = ggplot2::element_text(size = 12, face = "bold", hjust = 0),
      panel.grid.major.y  = ggplot2::element_blank(),
      panel.spacing.x     = ggplot2::unit(1.5, "lines"),
      legend.position     = "bottom",
      # extra right margin so the last tick label of the right column is not cut
      plot.margin         = ggplot2::margin(10, 20, 10, 10)
    )
}


# =============================================================================
# Ordination helpers: the PCA and t-SNE plots of steps 07 and 12
# =============================================================================
# Steps 07 (Inspect Data, all taxa) and 12 (Inspect Selected Taxa, the
# selected taxa) draw the same maps. The functions below hold the parts both
# steps share, so the two steps treat the data the same way. None of them
# draws random numbers: the maps' random draws stay where they were.


# Check the two downsampling settings once, when the config is read.
#
# Why: above visualization.downsample_threshold samples, steps 07 and 12 plot
# a random visualization.downsample_size of them. If the size were larger
# than the threshold, a table with a number of samples in between would have
# fewer samples than the plots try to draw, and R would stop deep inside
# step 07 or 12 with an error that names no setting. With size <= threshold,
# every table that is downsampled has more samples than the size, so the draw
# always works.
# Input:  downsample_threshold, downsample_size - the two settings as step 03
#         reads them (as.integer(); text that is not a number becomes NA);
#         threshold_as_written, size_as_written - the same two settings as
#         written in the config, shown in the message so that a word such as
#         'all' is named rather than the NA it became. They default to the
#         numbers, for a call without the config at hand (the tests).
# Output: nothing (invisible TRUE); stops with a message naming the setting
#         to change. Used by step 03 (scripts/steps/03_set_parameters.R).
check_ordination_settings <- function(downsample_threshold, downsample_size,
                                      threshold_as_written = downsample_threshold,
                                      size_as_written = downsample_size) {
  # Missing or not a whole number (NA after as.integer()), or a size below 1:
  # checked first, so the comparison below never meets an NA.
  values_missing <- is.na(downsample_threshold) || is.na(downsample_size)
  if (values_missing || downsample_size < 1) {
    stop("visualization.downsample_threshold and visualization.downsample_size must be whole numbers, ",
         "downsample_size at least 1 (got '", threshold_as_written, "' and '", size_as_written, "').",
         call. = FALSE)
  }
  if (downsample_size > downsample_threshold) {
    stop("visualization.downsample_size (", downsample_size, ") must not be larger than ",
         "visualization.downsample_threshold (", downsample_threshold, "): above the threshold ",
         "the ordination plots draw downsample_size samples, so there must be at least that many. ",
         "Lower downsample_size or raise downsample_threshold.",
         call. = FALSE)
  }
  invisible(TRUE)
}


# Choose the taxa and samples the compositional maps are drawn from.
#
# Why: the maps of raw counts (step 07 always; step 12 with normalization
# "none") replace zeros and take the CLR (centred log-ratio). Three kinds of
# rows and columns would distort them:
#   - rare taxa (seen in fewer than prevalence_threshold of the samples):
#     after zero replacement they are mostly replacement values, noise that
#     the PCA would weigh like a real taxon;
#   - constant taxa (one value in every sample): zero replacement and the CLR
#     would give them artificial variation, and the PCA cannot scale them;
#   - empty samples: a sample whose reads all sit in the taxa just removed is
#     left with only zeros. Zero replacement fills every such sample with the
#     same values, so they would all be drawn on one point of the map, an
#     artificial group. They are left out of the maps instead.
# Leaving out samples can make a taxon constant over the samples that are
# left (e.g. a taxon whose only zeros were in the empty samples), and
# dropping that taxon can in turn empty a sample whose reads were all in it.
# So the constant-taxon and empty-sample filters are repeated until a pass
# removes nothing. With count data this almost always takes one pass.
# Input:  X - samples x taxa, raw counts (percentages for cFMD input), no NA
#             (the steps stop on NA before this);
#         prevalence_threshold - a fraction of samples (config
#             visualization.prevalence_threshold; 0.05 = 5 %).
# Output: a list with
#           X         - the kept samples x the kept taxa;
#           has_reads - one TRUE/FALSE per input sample, TRUE = kept. The
#                       steps cut the class labels with it, so each sample
#                       keeps its class colour.
#         With fewer than two taxa left at any point, no sample is marked
#         as left out (has_reads all TRUE) and X is returned as it is; the
#         steps then stop (07) or skip the maps (12) without using it.
# Used by steps 07 and 12 (scripts/steps/07_inspect_data.R,
# scripts/steps/12_inspect_selected_taxa.R).
filter_ordination_taxa <- function(X, prevalence_threshold) {
  # Prevalence: the share of samples in which each taxon was seen (value
  # above 0); rare taxa are dropped.
  prevalence <- colMeans(X > 0)
  X <- X[, prevalence >= prevalence_threshold, drop = FALSE]

  # has_reads: one TRUE/FALSE per input sample, all kept to start with.
  # It always refers to the input rows, also after rows of X are removed.
  n_input_samples <- nrow(X)
  has_reads <- rep(TRUE, n_input_samples)

  # Repeat until a pass removes no sample (see "Leaving out samples" above).
  # Every pass that does not stop removes at least one sample, so the loop
  # always ends.
  repeat {
    # Constant taxa: zero variance across the samples still kept.
    X <- drop_constant_ordination_taxa(X)

    # Fewer than two taxa left: no map can be drawn (the steps stop or skip
    # the maps), so no sample is marked as left out; otherwise every sample
    # would count as empty when no taxon is left, and the steps' note about
    # left-out samples would be misleading.
    if (ncol(X) < 2) {
      return(list(X = X, has_reads = rep(TRUE, n_input_samples)))
    }

    # Empty samples: no reads left in the kept taxa.
    sample_is_empty <- rowSums(X) == 0
    if (!any(sample_is_empty)) {
      break
    }

    # Mark them in has_reads: kept_rows gives, for each row of X, its
    # position in the input table.
    kept_rows <- which(has_reads)
    has_reads[kept_rows[sample_is_empty]] <- FALSE
    X <- X[!sample_is_empty, , drop = FALSE]
  }

  list(X = X, has_reads = has_reads)
}


# Drop the taxa that have one value in every sample (variance 0).
# Input:  X - samples x taxa. Output: X without those taxa.
# With no taxon, or fewer than two samples, there is no variance to compute
# (var() gives NA), so X comes back as it is; the steps then find too few
# taxa or samples for the maps. Used by filter_ordination_taxa() above.
drop_constant_ordination_taxa <- function(X) {
  if (ncol(X) == 0 || nrow(X) < 2) return(X)
  taxon_variance <- apply(X, 2, stats::var)
  X[, taxon_variance > 0, drop = FALSE]
}


# Replace zeros before the CLR, only when there are any.
#
# Why: the CLR takes logs, and log(0) does not exist, so zeros are replaced
# by small values first: zCompositions' "count zero multiplicative" method
# (CZM; cmultRepl()). cmultRepl() stops with "Label 0 was not found in the
# data set" when the table holds no zero at all, e.g. a few taxa present in
# every sample. Then nothing needs replacing and the table goes to the CLR
# as it is: the CLR gives the same result whether or not each sample was
# first rescaled to sum to 1.
# Input:  X - samples x taxa, counts (or percentages), no NA, at least two
#         taxa (filter_ordination_taxa() and the steps' check come first).
# Output: a numeric matrix with no zeros, for compositions::clr(). With
#         zeros, cmultRepl()'s rows sum to 1 and it prints "No. adjusted
#         imputations: N" (into the step's output.txt).
# The cmultRepl() settings are the ones steps 07 and 12 have always used:
#   z.warning = 1 and z.delete = FALSE turn off the default dropping of taxa
#   and samples with over 80 % zeros: such taxa are common in microbiome
#   tables, and a dropped sample would no longer match its class label.
# Used by steps 07 and 12.
replace_zeros_for_clr <- function(X) {
  X <- as.matrix(X)
  if (!any(X == 0)) return(X)
  zCompositions::cmultRepl(X,
                           label = 0,
                           method = "CZM",
                           z.warning = 1,     # no "too many zeros" check
                           z.delete  = FALSE) # keep all taxa and samples
}


# The contribution chart: the taxa contributing most to PC1 and PC2.
#
# Why: factoextra's fviz_contrib() draws vertical bars with the taxon names
# at 45 degrees under them. Feature labels can be long (at ASV level the ID
# with the last two named ranks, about 60 characters), and at the report's
# figure size the left-most labels are then cut off at the figure edge. So
# the chart is turned on its side: horizontal bars, labels written out in
# full on the left, the largest bar on top.
# Input:  pca - a prcomp() result; the row names of pca$rotation are the
#               names shown (the steps set them to the feature labels);
#         top - how many taxa to show (10).
# Output: a ggplot object; the steps draw it. The dashed red line is what
#         each taxon would contribute if all contributed equally.
# Used by steps 07 and 12.
plot_pca_contributions <- function(pca, top = 10) {
  factoextra::fviz_contrib(pca, choice = "var", axes = 1:2, top = top,
                           xtickslab.rt = 0) +        # labels written level
    ggplot2::coord_flip() +                           # bars run left to right
    ggplot2::scale_x_discrete(limits = rev, name = NULL) +  # largest bar on top
    ggplot2::labs(y = "Contributions (%)") +
    # fviz_contrib() hides this axis title; bring it back for the flipped axis.
    ggplot2::theme(axis.title.x = ggplot2::element_text())
}


# Whole-number ticks for the axis "Number of components" of the elbow plot.
#
# Why: one tick per component makes an unreadable row of numbers when there
# are a hundred components, and ggplot2's own ticks can fall between
# components (1, 1.5, 2, ...) when there are only two or three. pretty()
# (base R) picks about five evenly spaced round values over the axis range;
# rounding them gives whole component numbers, and unique() removes the
# repeats rounding can make.
# Input:  limits - the axis range, which ggplot2 passes in.
# Output: the tick positions, e.g. 1 2 3 for three components and
#         0 50 100 150 for 144. Used by steps 07 and 12
#         (scale_x_continuous(breaks = whole_number_breaks)).
whole_number_breaks <- function(limits) {
  unique(round(pretty(limits)))
}


# The printed lines "Most important variable for PC<i>: <taxon>".
#
# Why: for each component, the taxon with the largest absolute loading (its
# weight in that component, sign ignored) hints at what the component
# stands for. prcomp() makes as many components as there are samples or
# taxa, whichever is fewer, often over a hundred; the last ones carry almost
# no variance, so their top taxon means nothing. Only the first components
# up to the one that reaches 90 % of the variance are listed, and at most
# max_components of them.
# Input:  loadings       - pca$rotation: one row per taxon (row names = the
#                          names to print), one column per component;
#         num_components - the first component whose cumulative share of the
#                          variance reaches 90 % (computed in the steps);
#         max_components - the most lines to print (10).
# Output: a character vector, one line per listed component, PC1 first.
#         Used by steps 07 and 12, which print each line.
pca_top_taxon_lines <- function(loadings, num_components, max_components = 10) {
  n_listed <- min(max_components, num_components, ncol(loadings))
  taxon_names <- rownames(loadings)
  lines <- character(n_listed)
  for (i in seq_len(n_listed)) {
    largest_row <- which.max(abs(loadings[, i]))
    lines[i] <- paste0("Most important variable for PC", i, ": ", taxon_names[largest_row])
  }
  lines
}
