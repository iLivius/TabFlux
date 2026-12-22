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
#   shap_class_summary(), plot_shap_by_class() and label_features(). Tested by
#   tests/test_figure_helpers.R, and by tests/test_summary_helpers.R for
#   save_report_figure().
# Main functions:
#   show_and_save_figure() - print a figure into the report and export it;
#   save_report_figure()   - write the PNG and SVG copies to figures/;
#   shap_class_summary()   - SHAP values -> one row per taxon x class;
#   plot_shap_by_class()   - bars of the strongest taxa of each class;
#   label_features()       - model column names -> readable taxon labels.
# Needs: report_note() (R/tabflux_config_helpers.R, sourced before this file
#   in step 02), dplyr, ggplot2, and svglite for the SVG copies. An export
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
# reliable direction. In the cFMD case study (config_cfmd_category.yaml),
# S. thermophilus for dairy, the strongest taxon of the run, has a mean |phi|
# of about 0.11 and a signed mean within 0.01 of zero; L. cremoris for dairy
# has a negative signed mean although samples with more of it get a higher
# P(dairy).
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
#         tss_clr): a correlation is undefined then, and there is no direction
#         to report.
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
#                        e.g. tss_log).
#         Step 19 passes shap_export, the table it also writes to
#         metrics/shap_values.csv, so a finished run can be re-summarised
#         from that file.
# What it does: groups the rows by taxon and class and computes, per group,
#         the signed mean, the mean absolute value and the Spearman direction
#         (see the section comment above), then turns the direction into one of
#         the three labels of shap_direction_colours. Stops with an error when
#         a needed column is missing.
# Output: data frame, one row per taxon x class, sorted by class and then by
#         strength (strongest taxon first), with the columns
#           feature, class,
#           mean_phi       signed mean (kept for reference; cancels, see above),
#           mean_abs_phi   strength,
#           direction_rho  Spearman correlation, NA when there is no variation,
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

  # One group per taxon x class; each group holds one row per explained sample.
  by_taxon_class <- dplyr::group_by(shap_long, feature, class)
  class_summary <- dplyr::summarise(
    by_taxon_class,
    mean_phi      = mean(phi),
    mean_abs_phi  = mean(abs(phi)),
    direction_rho = shap_direction_rho(value_model, phi),
    .groups = "drop"
  )
  class_summary <- as.data.frame(class_summary)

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
