#!/usr/bin/env Rscript

# =============================================================================
# Tables and figures of the cFMD learner comparison
# (scripts/make_cfmd_comparison.R)
# =============================================================================
# Why: the comparison page (docs/cfmd/comparison.md) asks how much of the gap
#   between learners comes from the learner and how much from the rule that
#   turns a sample's category probabilities into one predicted category:
#     largest  the category with the largest probability;
#     default  TabFlux's default (evaluation.prior_correction: true): each
#              probability divided by the category's frequency in the
#              training samples of that outer fold, then the largest. A rare
#              category needs a lower probability to win, so dairy (two
#              thirds of the cFMD samples) no longer wins most close calls.
# Design: nothing is refitted. The run saved each sample's out-of-fold
#   probabilities (from the model of the outer fold that held the sample out)
#   and its default-rule category; the largest-probability category is
#   recomputed from the same probabilities. Both rules thus score the same
#   models (tuned, and their taxa selected, under the default rule) and share
#   one log-loss: a penalty for confident wrong probabilities, computed from
#   the probabilities alone, so the rule does not change it.
# Input: the run folder of a finished grouped run (dataset.group set) that
#   tests each dataset in one outer fold only (e.g. outer: cv or lodo), such
#   as the cFMD case study (config_cfmd_category.yaml). Three tables of its
#   metrics/ folder are read, all written by step 14
#   (scripts/steps/14_benchmark.R). The run must also have:
#   - evaluation.prior_correction: true (the default); with false both rules
#     give the same numbers (apart from ties) and nothing warns (block 5).
#   - group names that fread reads as text: not plain numbers (the amplicon
#     demo's fields 1-9) or dates written YYYY-MM-DD. Otherwise the script
#     stops (block 4 or 8) or can put samples in wrong folds (block 8 warns).
#   - at most three learners: the figure palette has three colours, and
#     block 3 stops on a run with more.
# Used by: nothing calls it; it is run by hand. The comparison page quotes
#   the CSVs (rounded) and shows the PNGs, copied by hand to docs/assets/.
# Layout: blocks 1-5 read the run, 6-9 make the tables, 10-13 draw the figures.
#
# Usage, from the project root (the image has the script in /work/scripts):
#   Rscript scripts/make_cfmd_comparison.R <run folder> <out_dir>
#   e.g. Rscript scripts/make_cfmd_comparison.R \
#          out/<date>_TabFlux_category_target_category_tax_sgb_saved_learners \
#          out/comparison
# Writes to <out_dir> (created if missing): headline.csv, per_class.csv and
#   per_fold.csv (columns: block 9), and three figures, each as a light .png
#   and a _dark.png: cfmd_cmp_rule, cfmd_cmp_per_class, cfmd_cmp_per_fold.
# Packages: data.table and ggplot2, both in the TabFlux image.
# =============================================================================

suppressMessages({
  library(data.table)
  library(ggplot2)
})


# ---- 1. Command line: which run to read, where to write ---------------------------
# Argument 1 = the run folder ("<...>_saved_learners", the one holding metrics/).
# Argument 2 = the output folder; created when it does not exist.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript scripts/make_cfmd_comparison.R <run_saved_learners_folder> <out_dir>")
}
run_dir <- args[[1]]
out_dir <- args[[2]]

# The three tables read in block 2. Stop before any work when one is missing: the
# folder is not a finished run, or the run had no dataset.group (step 14 then writes
# no lodo_metrics.csv).
metrics_dir <- file.path(run_dir, "metrics")
oof_file <- file.path(metrics_dir, "oof_predictions.csv")
lodo_file <- file.path(metrics_dir, "lodo_metrics.csv")
spread_file <- file.path(metrics_dir, "benchmark_metrics_spread.csv")
for (needed_file in c(oof_file, lodo_file, spread_file)) {
  if (!file.exists(needed_file)) {
    stop("File not found: ", needed_file,
         "\nThe first argument must be a finished run's '<...>_saved_learners' folder.")
  }
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# ---- 2. Read the run's three tables -----------------------------------------------
# All three come from step 14 (scripts/steps/14_benchmark.R) and are only read.
#   oof     oof_predictions.csv: one row per sample x learner, with the learner key
#           (`method`, e.g. ranger), dataset (`group`), true category (`truth`),
#           default-rule category (`response`) and one `prob.<category>` column per
#           category -> both predictions (block 5) and their scores
#   lodo    lodo_metrics.csv: one row per outer fold x learner, with the fold number
#           (`iteration`), the datasets it held out (`heldout_dataset`, "A;B;C"),
#           the learner key (`learner_id`) and label (`method`), and the run's own
#           fold scores -> the key-label link (block 3), the fold of each sample
#           (block 4), the check (block 8)
#   spread  benchmark_metrics_spread.csv: mean and SD over the outer folds of each
#           metric (`metric`) per learner label (`method`) -> log-loss, copied as is
oof <- fread(oof_file)
lodo <- fread(lodo_file)
spread <- fread(spread_file)


# ---- 3. Learners: names, display labels and fixed order ---------------------------
# oof_predictions.csv names a learner by its key (ranger); lodo_metrics.csv and
# benchmark_metrics_spread.csv by the run's label ("Random Forest"). lodo_metrics.csv
# holds both (`learner_id`, `method`), so key_to_run_label links them; blocks 7 and 8
# need that link to find each learner's log-loss and the run's own fold scores.
# display_labels holds the docs' spelling ("Random forest"); a learner not listed
# there keeps the run's label.
key_to_run_label <- unique(lodo[, .(learner_id, method)])
display_labels <- c(tabpfn = "TabPFN", ranger = "Random forest", xgboost = "XGBoost")

# Every learner in the predictions needs its label from lodo_metrics.csv.
learner_keys_in_run <- unique(oof$method)
missing_keys <- setdiff(learner_keys_in_run, key_to_run_label$learner_id)
if (length(missing_keys) > 0) {
  stop("Learner(s) in oof_predictions.csv but not in lodo_metrics.csv: ",
       paste(missing_keys, collapse = ", "))
}

# Fixed order: TabPFN, random forest, XGBoost (those present), then any other
# learner. learner_keys sets the row order of the tables (block 7 loops over it);
# learner_order, the labels in the same order, sets each learner's place and
# colour on the figures (blocks 10-13), the same on every figure.
known_first <- intersect(names(display_labels), learner_keys_in_run)
learner_keys <- c(known_first, setdiff(learner_keys_in_run, known_first))

# Label of each learner: the docs' spelling when listed, else the run's label.
learner_label <- character(0)
for (learner_key in learner_keys) {
  if (learner_key %in% names(display_labels)) {
    learner_label[learner_key] <- display_labels[[learner_key]]
  } else {
    learner_label[learner_key] <- key_to_run_label$method[key_to_run_label$learner_id == learner_key][1]
  }
}
learner_order <- unname(learner_label[learner_keys])

# The figures use three validated colours (one per learner, block 10); more learners
# would need more colours than the palette has been checked for.
if (length(learner_keys) > 3) {
  stop("The figures have colours for at most 3 learners; the run has ",
       length(learner_keys), ".")
}


# ---- 4. Which outer fold tested each dataset --------------------------------------
# oof_predictions.csv has no fold column, but the per-fold scores (block 7) need one.
# The folds are grouped: a whole dataset is held out together, so the fold of a sample
# is the fold of its dataset (`group`). lodo_metrics.csv lists, for every fold
# (`iteration`), the datasets it held out as "A;B;C". Every learner shares the same
# folds, so the rows of all learners give the same map. A dataset listed under two
# folds (e.g. outer: repeated_cv, which tests it once per repeat) stops the script:
# each sample needs one fold.
# Group names that are plain numbers or dates break this block: fread reads them as
# numbers or dates, not as text. With one group per fold (lodo), strsplit() below
# stops ("non-character argument"). With several, date names stop at the "no fold"
# check below, and number names make dataset_to_fold[group] take the n-th entry of
# the map, not the dataset named "n", so samples can get a wrong fold, or none (NA)
# when n is larger than the number of datasets in the map. See the header.
dataset_to_fold <- integer(0)
for (row_index in seq_len(nrow(lodo))) {
  fold_number <- as.integer(lodo$iteration[row_index])
  heldout_datasets <- strsplit(lodo$heldout_dataset[row_index], ";", fixed = TRUE)[[1]]
  for (dataset in heldout_datasets) {
    already_mapped <- dataset %in% names(dataset_to_fold)
    if (already_mapped && dataset_to_fold[[dataset]] != fold_number) {
      stop("Dataset ", dataset, " is listed under two folds in lodo_metrics.csv.")
    }
    dataset_to_fold[dataset] <- fold_number
  }
}

# Every dataset in the predictions needs a fold; then each prediction row gets the
# fold number of its dataset.
unmapped_datasets <- setdiff(unique(oof$group), names(dataset_to_fold))
if (length(unmapped_datasets) > 0) {
  stop("Dataset(s) in oof_predictions.csv with no fold in lodo_metrics.csv: ",
       paste(unmapped_datasets, collapse = ", "))
}
oof[, fold := unname(dataset_to_fold[group])]
fold_numbers <- sort(unique(oof$fold))

# Datasets per fold, only for the subtitle of the per-fold figure (block 13).
datasets_per_fold <- as.integer(table(dataset_to_fold))


# ---- 5. The two predictions for every sample --------------------------------------
# Categories = the `prob.<category>` columns, in the order the run wrote them.
# pred_default = the saved `response` (the run's own decision, default rule).
# pred_largest = the category with the largest saved probability. which.max() returns
# the FIRST category when two probabilities tie exactly, the same tie-break the run
# uses for its own decision (ties_method "first" in apply_prior_correction(),
# R/tabflux_training_helpers.R).
# A run made with evaluation.prior_correction: false saved the learner's own label as
# `response`, which for every TabFlux learner is the category with the largest
# probability, so the two rules then agree apart from exact ties.
prob_columns <- grep("^prob\\.", names(oof), value = TRUE)
categories <- sub("^prob\\.", "", prob_columns)
prob_matrix <- as.matrix(oof[, ..prob_columns])
index_of_largest <- apply(prob_matrix, 1, which.max)

oof[, pred_default := as.character(response)]
oof[, pred_largest := categories[index_of_largest]]
oof[, truth := as.character(truth)]

# The two rules by name, and the column of `oof` that holds each rule's prediction.
rules <- c("largest", "default")
prediction_column <- c(largest = "pred_largest", default = "pred_default")


# ---- 6. Scores ---------------------------------------------------------------------
# Recomputed from the predictions, because the run scored only its own decision rule.
# Accuracy = share of all samples predicted correctly (block 7, no function needed);
# dominated by dairy, two thirds of the cFMD samples.

# Recall of one category = share of its samples that were predicted as that category.
# Input: true and predicted categories of the same samples (one fold, or every
# out-of-fold prediction of a learner) and the category. Used by balanced_accuracy()
# and for the pooled recall of per_class.csv (block 7).
recall_of <- function(truth, predicted, category) {
  is_this_category <- truth == category
  mean(predicted[is_this_category] == category)
}

# Balanced accuracy = the mean recall over the categories present in `truth`. A
# category with no sample in a fold has no recall there and is left out of that
# fold's mean, as mlr3 does when it scores the run; block 8 relies on that match.
# Input: true and predicted categories of one fold's test samples (block 7).
balanced_accuracy <- function(truth, predicted) {
  categories_present <- unique(truth)
  recalls <- numeric(length(categories_present))
  for (i in seq_along(categories_present)) {
    recalls[i] <- recall_of(truth, predicted, categories_present[i])
  }
  mean(recalls)
}


# ---- 7. Tables: one pass per learner and rule -------------------------------------
# For each learner and each rule:
#   per fold      balanced accuracy and accuracy on that fold's test samples
#   headline      mean and SD (n - 1 denominator) of those fold values, the way the
#                 run summarises its folds, plus the run's log-loss (mean and SD over
#                 folds, benchmark_metrics_spread.csv)
#   per category  recall pooled over ALL out-of-fold predictions of that learner,
#                 i.e. every sample counted once, whatever fold tested it
# Rows are collected in lists and stacked at the end.
headline_rows <- list()
per_class_rows <- list()
per_fold_rows <- list()

for (learner_key in learner_keys) {
  label <- learner_label[[learner_key]]
  learner_rows <- oof[method == learner_key]

  # The run's log-loss for this learner. The spread table names learners by the
  # run's label, so look it up through key_to_run_label (block 3).
  run_label <- key_to_run_label$method[key_to_run_label$learner_id == learner_key][1]
  logloss_row <- spread[method == run_label & metric == "logloss"]
  if (nrow(logloss_row) != 1) {
    stop("No single log-loss row for '", run_label, "' in benchmark_metrics_spread.csv.")
  }

  for (rule in rules) {
    predicted_all <- learner_rows[[prediction_column[[rule]]]]

    # Score each outer fold on its own test samples; one per_fold row per fold.
    fold_bacc <- numeric(length(fold_numbers))
    fold_acc <- numeric(length(fold_numbers))
    for (i in seq_along(fold_numbers)) {
      in_fold <- learner_rows$fold == fold_numbers[i]
      truth_fold <- learner_rows$truth[in_fold]
      predicted_fold <- predicted_all[in_fold]

      fold_bacc[i] <- balanced_accuracy(truth_fold, predicted_fold)
      fold_acc[i] <- mean(predicted_fold == truth_fold)

      per_fold_rows[[length(per_fold_rows) + 1]] <- data.table(
        learner = label, rule = rule, fold = fold_numbers[i],
        n_test = sum(in_fold), bacc = fold_bacc[i]
      )
    }

    # Pooled recall of each category, with its number of samples.
    for (category in categories) {
      n_category <- sum(learner_rows$truth == category)
      per_class_rows[[length(per_class_rows) + 1]] <- data.table(
        learner = label, rule = rule, cls = category, n = n_category,
        recall = recall_of(learner_rows$truth, predicted_all, category)
      )
    }

    # Headline row: mean and SD of the fold scores, and the run's log-loss.
    headline_rows[[length(headline_rows) + 1]] <- data.table(
      learner = label, rule = rule,
      bacc_mean = mean(fold_bacc), bacc_sd = sd(fold_bacc),
      acc_mean = mean(fold_acc), acc_sd = sd(fold_acc),
      logloss_mean = logloss_row$mean, logloss_sd = logloss_row$sd
    )
  }
}

headline <- rbindlist(headline_rows)
per_class <- rbindlist(per_class_rows)
per_fold <- rbindlist(per_fold_rows)


# ---- 8. Check: the default rule reproduces the run's own fold scores --------------
# lodo_metrics.csv holds the balanced accuracy the run itself computed per fold and
# learner (rounded to 4 decimals). The default-rule values above are recomputed from
# the saved predictions and must agree within that rounding (1e-4). A larger gap
# means block 4 put samples in the wrong fold (number-like group names, see the
# header), which makes the fold scores and their means wrong under both rules, or
# `response` is not the decision the run was scored on, which mislabels the "default"
# results. The script then warns and still writes the tables; a fold without exactly
# one run value is skipped. A sample block 4 left without a fold (NA) makes the
# scores NA, and the script stops here ("missing value where TRUE/FALSE needed").
for (learner_key in learner_keys) {
  run_label <- key_to_run_label$method[key_to_run_label$learner_id == learner_key][1]
  for (fold_number in fold_numbers) {
    run_value <- lodo[method == run_label & iteration == fold_number][["balanced accuracy"]]
    our_value <- per_fold[learner == learner_label[[learner_key]] & rule == "default" &
                            fold == fold_number, bacc]
    if (length(run_value) == 1 && abs(run_value - our_value) > 1e-4) {
      warning(sprintf("%s, fold %d: default-rule balanced accuracy %.4f, run reports %.4f.",
                      learner_label[[learner_key]], fold_number, our_value, run_value))
    }
  }
}


# ---- 9. Write the tables -----------------------------------------------------------
# Columns (bacc = balanced accuracy, acc = accuracy), one row per:
#   headline.csv   learner x rule: bacc_mean, bacc_sd, acc_mean, acc_sd (over the
#                  outer folds), logloss_mean, logloss_sd (copied from the run)
#   per_class.csv  learner x rule x category (`cls`): n (samples), pooled recall
#   per_fold.csv   learner x rule x fold: n_test (test samples), bacc
# fwrite keeps 15 significant digits: no rounding here, the docs round when quoting.
fwrite(headline, file.path(out_dir, "headline.csv"))
fwrite(per_class, file.path(out_dir, "per_class.csv"))
fwrite(per_fold, file.path(out_dir, "per_fold.csv"))


# ---- 10. Figure style: one light and one dark theme -------------------------------
# The docs site has a light and a dark theme and shows the matching PNG. Both themes
# use the same three hues in the same order (blue, orange, green = learner 1, 2, 3
# of learner_order), each tuned for its background and checked for colour-blind
# separation. surface = background, ink = main text (titles, axis titles, panel
# headings), ink2 = secondary text (tick labels, subtitle, legend, value labels),
# grid = grid lines.
themes <- list(
  light = list(surface = "#fcfcfb", ink = "#0b0b0b", ink2 = "#52514e", grid = "#e6e5e1",
               cols = c("#2a78d6", "#eb6834", "#1baf7a")),
  dark  = list(surface = "#1a1a19", ink = "#ffffff", ink2 = "#c3c2b7", grid = "#383835",
               cols = c("#3987e5", "#d95926", "#199e70"))
)

# Shared ggplot theme for the three figures, given one entry of `themes`: background,
# grid and text colours, text sizes, legend on top. fig_rule(), fig_class() and
# fig_fold() (blocks 11-13) add it to their plot.
base_theme <- function(t) {
  theme_minimal(base_size = 12) +
    theme(plot.background = element_rect(fill = t$surface, colour = NA),
          panel.background = element_rect(fill = t$surface, colour = NA),
          panel.grid.major = element_line(colour = t$grid, linewidth = 0.35),
          panel.grid.minor = element_blank(),
          text = element_text(colour = t$ink),
          axis.text = element_text(colour = t$ink2, size = 11),
          plot.title = element_text(face = "bold", size = 13),
          plot.subtitle = element_text(colour = t$ink2, size = 10.5),
          strip.text = element_text(colour = t$ink, face = "bold", hjust = 0, size = 11),
          legend.position = "top", legend.justification = "left",
          legend.text = element_text(colour = t$ink2, size = 11),
          legend.title = element_blank(),
          plot.margin = margin(10, 14, 8, 8))
}

# Learner label -> colour for one theme: the n-th learner of learner_order gets the
# n-th colour, so a learner has the same colour on every figure. Used for the colour
# and fill scales of the three figures.
learner_colours <- function(t) {
  setNames(t$cols[seq_along(learner_order)], learner_order)
}

# Build a figure twice (light, dark) and save both PNGs.
# make = a function that takes one theme and returns the ggplot (fig_rule() etc.);
# name = the file name without ".png"; width and height in inches.
# Output: <out_dir>/<name>.png and <out_dir>/<name>_dark.png, 200 dpi, on the theme's
# background colour.
save_both <- function(make, name, width, height) {
  for (mode in names(themes)) {
    plot_object <- make(themes[[mode]])
    suffix <- if (mode == "dark") "_dark" else ""
    ggsave(file.path(out_dir, paste0(name, suffix, ".png")), plot_object,
           width = width, height = height, dpi = 200, bg = themes[[mode]]$surface)
  }
}

# Axis limits on multiples of `step`, at least half a step beyond the lowest and the
# highest value, so no point sits on the edge of the panel (e.g. lowest value 0.406,
# step 0.1 -> lower limit 0.3). round() removes floating-point dust so the last break
# is not dropped. Used for the x axis of figure 1 and the y axis of figure 3.
round_limits <- function(values, step) {
  lower <- round(floor((min(values) - step / 2) / step) * step, 6)
  upper <- round(ceiling((max(values) + step / 2) / step) * step, 6)
  c(lower, upper)
}

# How many datasets a fold holds out, as text for the subtitle of figure 3: "12",
# "11 or 12" or "10 to 13". Input: datasets_per_fold (block 4).
describe_count_range <- function(counts) {
  smallest <- min(counts)
  largest <- max(counts)
  if (smallest == largest) return(as.character(smallest))
  if (largest - smallest == 1) return(sprintf("%d or %d", smallest, largest))
  sprintf("%d to %d", smallest, largest)
}


# ---- 11. Figure 1: balanced accuracy under each rule ------------------------------
# One row per learner: an open circle at the largest-probability score, a filled one
# at the default-rule score, joined by a line. The length of the line is what the
# rule alone changes; the horizontal gap between rows is what the learner changes.
# Input: headline (mean balanced accuracy over folds). Consumer: comparison page,
# section "The decision rule".

# Legend text of the two markers.
rule_labels <- c(largest = "Largest probability",
                 default = "Largest probability / training frequency (default)")

# Plot data: learners top to bottom in learner_order (ggplot draws the first factor
# level at the bottom, hence rev()); rule_segments has one row per learner with the
# scores of both rules, the two ends of its line; x axis in steps of 0.02.
rule_plot_data <- copy(headline)
rule_plot_data[, learner := factor(learner, levels = rev(learner_order))]
rule_plot_data[, rule := factor(rule, levels = c("largest", "default"))]
rule_segments <- dcast(rule_plot_data, learner ~ rule, value.var = "bacc_mean")
rule_x_limits <- round_limits(rule_plot_data$bacc_mean, 0.02)
rule_x_breaks <- round(seq(rule_x_limits[1], rule_x_limits[2], by = 0.02), 6)
rule_x_title <- sprintf("Balanced accuracy, mean of %d grouped folds", length(fold_numbers))

# The figure in one theme `t`; save_both() draws it light and dark.
fig_rule <- function(t) {
  cols <- learner_colours(t)
  ggplot() +
    geom_segment(data = rule_segments,
                 aes(y = learner, yend = learner, x = largest, xend = default, colour = learner),
                 linewidth = 1, lineend = "round", show.legend = FALSE) +
    # open (largest) and filled (default) markers; the legend explains the shapes
    geom_point(data = rule_plot_data,
               aes(y = learner, x = bacc_mean, colour = learner, shape = rule),
               size = 3.8, stroke = 1.2, fill = t$surface) +
    # redraw the default-rule marker with a thin background-coloured ring, so it
    # stays readable where it touches the line
    geom_point(data = rule_plot_data[rule == "default"],
               aes(y = learner, x = bacc_mean, fill = learner),
               shape = 21, size = 3.8, stroke = 0.9, colour = t$surface, show.legend = FALSE) +
    geom_text(data = rule_plot_data,
              aes(y = learner, x = bacc_mean, label = sprintf("%.3f", bacc_mean)),
              colour = t$ink2, size = 3.6, vjust = -1.3) +
    scale_colour_manual(values = cols, guide = "none") +
    scale_fill_manual(values = cols, guide = "none") +
    scale_shape_manual(values = c(largest = 21, default = 16), labels = rule_labels) +
    guides(shape = guide_legend(nrow = 2, override.aes = list(colour = t$ink2))) +
    scale_x_continuous(limits = rule_x_limits, breaks = rule_x_breaks) +
    labs(x = rule_x_title, y = NULL,
         title = "Balanced accuracy under two decision rules",
         subtitle = "Same saved probabilities per learner; only the rule that picks the category differs.") +
    base_theme(t) +
    theme(panel.grid.major.y = element_blank())
}
save_both(fig_rule, "cfmd_cmp_rule", 7.4, 3.6)


# ---- 12. Figure 2: recall per category, both rules --------------------------------
# One panel per rule; one row per category, largest first, labelled with its sample
# count; one dot per learner. Shows what the default rule gains on the small
# categories and what it costs on dairy. Input: per_class. Consumer: comparison page,
# section "Per category".

# Categories by sample count, largest first: the order of the rows from the top.
# Every learner predicted the same samples, so each category has one count.
category_sizes <- unique(per_class[, .(cls, n)])
category_sizes <- category_sizes[order(-n)]
# Row label: category and its sample count, e.g. "dairy (2,467)".
category_label <- function(category, n) {
  sprintf("%s (%s)", category, prettyNum(n, big.mark = ","))
}

# Plot data: row labels (levels reversed, as in figure 1, so the largest category is
# on top), learners in learner_order, and the panel titles, largest-probability panel
# on the left.
class_plot_data <- copy(per_class)
class_plot_data[, cls_lab := factor(category_label(cls, n),
                                    levels = rev(category_label(category_sizes$cls, category_sizes$n)))]
class_plot_data[, learner := factor(learner, levels = learner_order)]
class_plot_data[, rule := factor(c(largest = "Largest probability", default = "Default rule")[rule],
                                 levels = c("Largest probability", "Default rule"))]

# The figure in one theme `t`; save_both() draws it light and dark.
fig_class <- function(t) {
  ggplot(class_plot_data, aes(x = recall, y = cls_lab, fill = learner)) +
    # dots of the learners side by side within a category row (position_dodge)
    geom_point(shape = 21, size = 3.4, stroke = 0.7, colour = t$surface,
               position = position_dodge(width = 0.6)) +
    facet_wrap(~ rule, nrow = 1) +
    scale_fill_manual(values = learner_colours(t)) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                       labels = c("0", "0.25", "0.50", "0.75", "1")) +
    labs(x = "Recall, pooled out-of-fold predictions", y = NULL,
         title = "Recall per food category",
         subtitle = "Categories ordered by sample count.") +
    base_theme(t) +
    theme(panel.grid.major.y = element_line(colour = t$grid, linewidth = 0.35),
          panel.spacing = unit(1.4, "lines"))
}
save_both(fig_class, "cfmd_cmp_per_class", 8.8, 4.6)


# ---- 13. Figure 3: balanced accuracy per fold, default rule -----------------------
# One line per learner across the outer folds, each fold labelled with its test
# sample count. Shows that the held-out datasets move the score more than the learner
# does. Input: per_fold (default rule only). Consumer: comparison page, section
# "Per fold".

# Plot data: the default-rule rows, learners in learner_order, folds in number order.
fold_plot_data <- per_fold[rule == "default"]
fold_plot_data[, learner := factor(learner, levels = learner_order)]
fold_sizes <- unique(fold_plot_data[, .(fold, n_test)])
fold_sizes <- fold_sizes[order(fold)]
# x-axis label of a fold: its number, and its test sample count on a second line.
fold_label <- function(fold, n) {
  sprintf("Fold %d\n%s samples", fold, prettyNum(n, big.mark = ","))
}
fold_plot_data[, fold_lab := factor(fold_label(fold, n_test),
                                    levels = fold_label(fold_sizes$fold, fold_sizes$n_test))]
# y axis in steps of 0.1; the subtitle says how many datasets each fold held out.
fold_y_limits <- round_limits(fold_plot_data$bacc, 0.1)
fold_y_breaks <- round(seq(fold_y_limits[1], fold_y_limits[2], by = 0.1), 6)
fold_subtitle <- sprintf("Default rule. Each fold holds out %s whole datasets.",
                         describe_count_range(datasets_per_fold))

# The figure in one theme `t`; save_both() draws it light and dark.
fig_fold <- function(t) {
  cols <- learner_colours(t)
  ggplot(fold_plot_data, aes(x = fold_lab, y = bacc, group = learner, colour = learner)) +
    geom_line(linewidth = 0.9, lineend = "round", linejoin = "round") +
    geom_point(aes(fill = learner), shape = 21, size = 3.2, stroke = 0.8, colour = t$surface) +
    scale_colour_manual(values = cols) +
    scale_fill_manual(values = cols) +
    scale_y_continuous(limits = fold_y_limits, breaks = fold_y_breaks) +
    labs(x = NULL, y = "Balanced accuracy",
         title = "Balanced accuracy per outer fold",
         subtitle = fold_subtitle) +
    base_theme(t) +
    theme(panel.grid.major.x = element_blank())
}
save_both(fig_fold, "cfmd_cmp_per_fold", 7.6, 4.2)


# ---- 14. Report what was written --------------------------------------------------
# Print the full path of the output folder and the nine files written to it.
written_files <- c("headline.csv", "per_class.csv", "per_fold.csv",
                   "cfmd_cmp_rule.png", "cfmd_cmp_rule_dark.png",
                   "cfmd_cmp_per_class.png", "cfmd_cmp_per_class_dark.png",
                   "cfmd_cmp_per_fold.png", "cfmd_cmp_per_fold_dark.png")
cat("Learner comparison written to ", normalizePath(out_dir), ":\n", sep = "")
cat(paste0("  ", written_files, collapse = "\n"), "\n")
