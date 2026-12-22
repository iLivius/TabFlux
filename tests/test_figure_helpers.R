# Tests for the per-class SHAP table and figure (R/tabflux_figure_helpers.R).
#
# Why: step 19 (scripts/steps/19_feature_importance.R) explains the best model
# with SHAP values (phi = how far one taxon's value in one sample moved the
# predicted probability of one class). shap_class_summary() condenses them into
# one row per taxon x class and plot_shap_by_class() draws the strongest taxa
# per class. Step 19 saves them in the run folder as
# metrics/shap_class_contributions.csv and figures/importance_by_class.png.
# A fault here would hide a strong taxon or flip its direction (more of it
# raising or lowering the class probability): a wrong biological reading.
#
# Checks:
#   - strength = mean |phi|: a taxon whose signed mean cancels to about 0
#     still ranks first; both means match hand computations;
#   - direction = sign of the Spearman correlation (a correlation on ranks)
#     between the taxon's value and its phi, or "no variation"; also "no
#     variation" for a taxon with no reads in any explained sample (tss_clr);
#   - row order of the table: one block per class, strongest taxon first;
#   - the figure: panels, bar count, bar order, readable axis labels;
#   - a missing column stops with a clear message; an empty table gives NULL;
#   - step 19's importance bar charts: the permutation ranking has one fixed
#     order, shared by the CSV and the figure; the report line counts tied
#     scores; long rankings are cut to the strongest taxa with a subtitle;
#   - the ordination helpers of steps 07 and 12 (last section): the
#     downsampling settings check, the taxa and empty-sample filter, zero
#     replacement without zeros, the horizontal contribution chart, the
#     elbow plot's ticks and the capped list of top taxa per component.
# save_report_figure() is tested in tests/test_summary_helpers.R.
#
# Plain R script, no test framework. Run it from the repository root (needs
# the R packages dplyr, ggplot2, zCompositions and factoextra), or in the
# image with the repository mounted (-v; without it the image tests its own
# copy of R/ and tests/):
#   Rscript tests/test_figure_helpers.R
#   docker run --rm -v "$PWD:/work" ghcr.io/ilivius/tabflux:1.7.0 Rscript tests/test_figure_helpers.R
# CI (.github/workflows/ci.yml) runs it in an image built from the repository.
# Each check prints "PASS: <check>"; this file has no SKIP case. A failed
# check stops the script ('Error in ok("<check>", ... : cond is not TRUE',
# exit status 1); a full pass ends with "All figure-helper tests passed."

# report_note() (config helpers) is called by the figure helpers under test.
source(file.path("R", "tabflux_config_helpers.R"))
source(file.path("R", "tabflux_figure_helpers.R"))

# ok(): one check. Prints "PASS: <label>" when cond is TRUE, otherwise stops.
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

# ── Toy SHAP table: 20 samples x 3 classes (A, B, C) x 7 taxa ────────────────
# Same layout as shap_export in step 19 (saved as metrics/shap_values.csv),
# reduced to the columns used here: one row per sample x taxon x class, with
# the SHAP value phi and the taxon's value the model saw (value_model).
# P(A) = predicted probability of class A. Each taxon is built for one check:
#   strong   - abundant (value 1) in half the samples, absent (value 0) in the
#              other half. For class A it adds +0.30 to P(A) when abundant and
#              removes 0.30 when absent: the signed mean is 0, the mean |phi|
#              is the largest of the table, and more of it = higher P(A).
#   negative - evenly spaced values from 0 to 1; its phi for A falls as the
#              value rises, so more of it = lower P(A).
#   constant - the same value in every sample; its phi varies, but there is no
#              variation in the taxon to correlate with.
#   weak1..4 - small random effects; with them each class has 7 taxa, more
#              than the default top_n (taxa shown per class) of 5.
# Apart from strong x A and negative x A, every taxon x class gets small
# random phi.
n_samples <- 20
classes <- c("A", "B", "C")
taxa <- c("strong", "negative", "constant", "weak1", "weak2", "weak3", "weak4")
# Fixed seed: the random values and the row shuffle are the same on every run.
set.seed(42)

# value_model of each taxon: one value per sample, the same for every class.
value_of <- list(
  strong   = rep(c(1, 0), length.out = n_samples),
  negative = seq(0, 1, length.out = n_samples),
  constant = rep(0.5, n_samples),
  weak1    = runif(n_samples),
  weak2    = runif(n_samples),
  weak3    = runif(n_samples),
  weak4    = runif(n_samples)
)

# One block of 20 rows per taxon x class, phi as described above; the blocks
# are then stacked into one long table and its rows shuffled.
rows <- list()
for (taxon in taxa) {
  value <- value_of[[taxon]]
  for (cl in classes) {
    if (taxon == "strong" && cl == "A") {
      phi <- ifelse(value == 1, 0.30, -0.30)
    } else if (taxon == "negative" && cl == "A") {
      phi <- 0.10 - 0.20 * value          # falls as the value rises
    } else if (taxon == "constant") {
      phi <- rnorm(n_samples, 0, 0.02)
    } else {
      phi <- rnorm(n_samples, 0, 0.01)
    }
    rows[[length(rows) + 1]] <- data.frame(
      sample_id = seq_len(n_samples), feature = taxon, class = cl,
      phi = phi, value_model = value, stringsAsFactors = FALSE
    )
  }
}
shap_long <- do.call(rbind, rows)
shap_long <- shap_long[sample(nrow(shap_long)), ]   # row order must not matter

# ── shap_class_summary() ─────────────────────────────────────────────────────
# The table step 19 writes as metrics/shap_class_contributions.csv: one row
# per taxon x class, with these six columns in this order.
summary_tab <- shap_class_summary(shap_long)
ok("one row per taxon x class, with the documented columns",
   nrow(summary_tab) == length(taxa) * length(classes) &&
     identical(names(summary_tab),
               c("feature", "class", "mean_phi", "mean_abs_phi", "direction_rho", "direction")))

# row_of(): the summary row of one taxon x class.
row_of <- function(taxon, cl) summary_tab[summary_tab$feature == taxon & summary_tab$class == cl, ]

# Strength: the strong taxon's +0.30 and -0.30 cancel in the signed mean, yet
# mean |phi| ranks it first for class A; this is why the figure uses mean
# |phi|. Direction: its value and phi rise together, so direction_rho (the
# Spearman correlation) is about +1 and the label says "higher".
strong_A <- row_of("strong", "A")
ok("the cancelling taxon has a signed mean of about 0 ...", abs(strong_A$mean_phi) < 1e-12)
class_A <- summary_tab[summary_tab$class == "A", ]
ok("... but ranks first for class A by mean |phi|",
   class_A$feature[1] == "strong" && strong_A$mean_abs_phi == max(class_A$mean_abs_phi))
ok("more of the strong taxon = higher P(A)",
   strong_A$direction == "more of it: higher P(class)" && strong_A$direction_rho > 0.99)

# The negative taxon: phi falls as its value rises, so direction_rho is about
# -1 and the label says "lower".
negative_A <- row_of("negative", "A")
ok("a taxon whose phi falls with its value is labelled 'lower'",
   negative_A$direction == "more of it: lower P(class)" && negative_A$direction_rho < -0.99)

# The constant taxon, in all three classes: its value never changes, so there
# is no correlation (direction_rho NA) and the label is "no variation" (a grey
# bar in the figure).
constant_rows <- summary_tab[summary_tab$feature == "constant", ]
ok("a taxon with a constant value gets NA rho and 'no variation'",
   all(is.na(constant_rows$direction_rho)) && all(constant_rows$direction == "no variation"))

# Both means of two cells, recomputed by hand from the shuffled long table:
# the grouping must not mix up taxa or classes.
for (cell in list(c("negative", "A"), c("weak2", "C"))) {
  phi_cell <- shap_long$phi[shap_long$feature == cell[1] & shap_long$class == cell[2]]
  got <- row_of(cell[1], cell[2])
  ok(paste0("mean_phi and mean_abs_phi of ", cell[1], " x ", cell[2], " match the hand computation"),
     isTRUE(all.equal(got$mean_phi, mean(phi_cell))) &&
       isTRUE(all.equal(got$mean_abs_phi, mean(abs(phi_cell)))))
}

# Row order, so the CSV reads top-down per class, in two checks:
#   - the rows come in one block per class (A, then B, then C), never mixed;
#   - within each class, mean |phi| never rises down the table (strongest
#     taxon first).
# The second check alone cannot see mixed-up classes: split() regroups the
# rows by class wherever they sit in the table.
ok("rows come grouped by class, in alphabetical order",
   !is.unsorted(summary_tab$class))
ok("rows are sorted by class, strongest taxon first",
   all(sapply(split(summary_tab$mean_abs_phi, summary_tab$class),
              function(x) !is.unsorted(rev(x)))))

# A table without value_model (the input for the direction) stops with an
# error that names the missing column.
missing_col <- try(shap_class_summary(shap_long[, c("feature", "class", "phi")]), silent = TRUE)
ok("a table without value_model stops with a clear message",
   inherits(missing_col, "try-error") && grepl("value_model", missing_col))

# ── a taxon with no reads in the explained samples gets no direction ─────────
# Under preprocessing.normalization: tss_clr a taxon absent from a sample gets
# ln(pseudocount) minus that sample's mean log-proportion, which differs from
# sample to sample. So a correlation with phi can be computed for a taxon that
# has no reads in any explained sample, and it would describe how sparse the
# samples are, not the taxon. With raw_count in the table (step 19 adds it),
# such a taxon must get NA and "no variation"; a taxon with reads keeps its
# direction; the table keeps its six columns. Toy: 10 samples; each sample's
# mean log-proportion varies; "absent" has 0 reads everywhere, "present" has
# 1 to 10 reads; phi rises with the model value for both, so without the
# read check the absent taxon would be labelled "higher".
n_clr <- 10
sample_mean_log <- seq(-6, -4, length.out = n_clr)
present_counts <- 1:n_clr
absent_value <- log(1e-6) - sample_mean_log
present_value <- log(present_counts / 1000) - sample_mean_log
clr_long <- data.frame(
  feature = rep(c("absent", "present"), each = n_clr),
  class = "A",
  raw_count = c(rep(0, n_clr), present_counts),
  value_model = c(absent_value, present_value),
  phi = 0.01 * c(absent_value, present_value)
)
clr_summary <- shap_class_summary(clr_long)
clr_absent <- clr_summary[clr_summary$feature == "absent", ]
clr_present <- clr_summary[clr_summary$feature == "present", ]
ok("tss_clr: a taxon with no reads in any explained sample gets NA rho and 'no variation', although its value varies",
   stats::var(absent_value) > 0 && is.na(clr_absent$direction_rho) && clr_absent$direction == "no variation")
ok("tss_clr: a taxon with reads keeps its direction, and the table keeps its six columns",
   clr_present$direction == "more of it: higher P(class)" &&
     identical(names(clr_summary), c("feature", "class", "mean_phi", "mean_abs_phi", "direction_rho", "direction")))

# ── plot_shap_by_class(): multi-class ────────────────────────────────────────
# ggplot_build() computes a plot's panels, bars and axis labels without
# drawing it; the checks read them from there. Its data[[1]] holds the bars,
# one row per bar: PANEL, y position, xmax = bar length (mean |phi|).
multi_plot <- plot_shap_by_class(summary_tab, method_label = "Random Forest")
multi_built <- ggplot2::ggplot_build(multi_plot)
bars <- multi_built$data[[1]]

# Three classes: three panels, each with the default top_n of 5 bars (out of
# 7 taxa); the title names the model (method_label).
ok("multi-class: one panel per class", nrow(multi_built$layout$layout) == length(classes))
ok("multi-class: at most 5 bars per panel by default (class A has 7 taxa)",
   all(table(bars$PANEL) <= 5) && max(table(bars$PANEL)) == 5)
ok("the title names the method",
   grepl("Random Forest", multi_plot$labels$title))

# Panel A: the top bar (largest y position) has the strong taxon's mean |phi|
# as its length and is the longest bar, so the strongest taxon sits on top.
panel_of_A <- multi_built$layout$layout$PANEL[multi_built$layout$layout$class == "A"]
bars_A <- bars[bars$PANEL == panel_of_A, ]
top_bar_A <- bars_A[which.max(bars_A$y), ]
ok("panel A: the strong taxon's bar is on top and is the longest",
   isTRUE(all.equal(top_bar_A$xmax, strong_A$mean_abs_phi)) && top_bar_A$xmax == max(bars_A$xmax))

# Each bar is identified as taxon + "___" + class (a taxon can appear in
# several panels); the axis must show the taxon name alone.
y_labels <- multi_built$layout$panel_params[[as.integer(panel_of_A)]]$y$get_labels()
ok("axis labels are plain taxon names", "strong" %in% y_labels && !any(grepl("___", y_labels)))

# An explicit top_n replaces the default: 2 bars in every panel.
few_plot <- ggplot2::ggplot_build(plot_shap_by_class(summary_tab, "RF", top_n = 2))
ok("an explicit top_n is respected", all(table(few_plot$data[[1]]$PANEL) == 2))

# ── Readable labels: label_features() and plot_shap_by_class(feature_labels) ─
# The models see sanitised column names: names R accepts, with each run of
# spaces or punctuation turned into one dot ("Duganella--other" becomes
# "Duganella.other"; sanitize_feature_names(), applied in step 05). Step 19
# passes a lookup, model name -> feature_label of feature_name_map (step 05);
# at ASV level the label is the ASV ID plus the last two named ranks of its
# taxonomy. A taxon missing from the lookup keeps its own name, never "NA".
lookup <- c(strong = "ASV_1 (f__Comamonadaceae; g__Variovorax)")
ok("label_features: label where known, own name otherwise", identical(
  label_features(c("strong", "negative"), lookup),
  c("ASV_1 (f__Comamonadaceae; g__Variovorax)", "negative")))
ok("label_features: no lookup = names unchanged",
   identical(label_features(c("strong", "negative")), c("strong", "negative")))
labelled_built <- ggplot2::ggplot_build(
  plot_shap_by_class(summary_tab, "RF", feature_labels = lookup))
labelled_axis <- labelled_built$layout$panel_params[[as.integer(panel_of_A)]]$y$get_labels()
ok("plot_shap_by_class: the axis shows the label instead of the model name",
   "ASV_1 (f__Comamonadaceae; g__Variovorax)" %in% labelled_axis && !"strong" %in% labelled_axis)

# ── plot_shap_by_class(): binary ─────────────────────────────────────────────
# With two classes the phi of one class mirrors the other's, so the figure
# draws one panel, for the positive class, with a default top_n of 10. The
# toy table keeps classes A and B and adds 5 taxa with small random phi (12
# taxa in all), so that 10 bars can be drawn.
binary_long <- shap_long[shap_long$class %in% c("A", "B"), ]
extra <- lapply(1:5, function(k) {
  data.frame(sample_id = seq_len(n_samples), feature = paste0("extra", k),
             class = rep(c("A", "B"), each = n_samples),
             phi = rnorm(2 * n_samples, 0, 0.01),
             value_model = rep(runif(n_samples), 2), stringsAsFactors = FALSE)
})
binary_long <- rbind(binary_long, do.call(rbind, extra))
binary_summary <- shap_class_summary(binary_long)

# positive_class = "B": one panel, for B, with 10 bars.
binary_built <- ggplot2::ggplot_build(plot_shap_by_class(binary_summary, "TabPFN", positive_class = "B"))
ok("binary: one panel, for the positive class",
   nrow(binary_built$layout$layout) == 1 && as.character(binary_built$layout$layout$class) == "B")
ok("binary: 10 bars by default", nrow(binary_built$data[[1]]) == 10)

# No usable positive class (here ""): the alphabetically first class, A. In a
# run, step 06 has already replaced an empty dataset.positive_class with the
# rarer class.
fallback_built <- ggplot2::ggplot_build(plot_shap_by_class(binary_summary, "TabPFN", positive_class = ""))
ok("binary without a usable positive class: the alphabetically first class",
   as.character(fallback_built$layout$layout$class) == "A")

# An empty summary (no SHAP values) returns NULL with a note instead of an
# error. suppressMessages() hides the note: outside a report render,
# report_note() prints it as an R message.
ok("an empty table gives NULL, not an error",
   is.null(suppressMessages(plot_shap_by_class(binary_summary[0, ], "TabPFN"))))

# ── Importance bar charts and the permutation ranking (step 19) ─────────────
# Permutation importance moves in steps of 1/number of training samples, so
# many taxa tie. The CSV (metrics/permutation_importance.csv) and the figure
# (importance_perm) used to list tied taxa in different orders, and the
# figure drew every taxon, so on a fixed canvas the names overprinted. Toy
# ranking: 5 taxa, three of them tied at 0; between the ties importance.95
# decides first (zeta), then the name (alpha before mid).
perm_toy <- data.frame(
  feature = c("mid", "zeta", "top", "alpha", "low"),
  importance = c(0, 0, 0.02, 0, -0.01),
  importance.05 = 0,
  importance.95 = c(0, 0.01, 0.03, 0, 0),
  stringsAsFactors = FALSE
)
perm_sorted <- order_permutation_importance(perm_toy)
ok("permutation ranking: highest first, ties by importance.95, then by name",
   identical(perm_sorted$feature, c("top", "zeta", "alpha", "mid", "low")))

# The figure reads top-down in the CSV's order: with coord_flip() the last
# level of the axis is the top bar, so it must be the CSV's first row.
perm_bars <- importance_bar_data(perm_sorted, 30L, labels = c(top = "Top genus"))
ok("bar chart: the CSV's first taxon is the top bar, with its readable label",
   identical(levels(perm_bars$label), rev(c("Top genus", "zeta", "alpha", "mid", "low"))))
perm_built <- ggplot2::ggplot_build(
  ggplot2::ggplot(perm_bars, ggplot2::aes(x = label, y = importance)) +
    ggplot2::geom_col() + ggplot2::coord_flip())
top_bar_row <- which.max(perm_built$data[[1]]$x)
ok("bar chart: drawn with coord_flip(), the highest bar is the CSV's first row",
   isTRUE(all.equal(perm_built$data[[1]]$y[top_bar_row], 0.02)))
ok("bar chart: at most n_bars_max bars", nrow(importance_bar_data(perm_sorted, 2L)) == 2)

# The report line: number of training samples, step size, tied taxa (here 3
# at 0; a score computed two ways that differs only in the last digit counts
# as tied too).
perm_line <- describe_permutation_scores(c(0.02, 0, 0, 0, -0.01, 0.1 + 0.2, 0.3), 50)
ok("report line names the samples and the step size",
   grepl("on the 50 training samples", perm_line) && grepl("1/50 = 0.0200", perm_line))
ok("report line counts the taxa that share a score",
   grepl("5 of 7 taxa share their score", perm_line))

# Subtitle: only when bars are left out; it names the CSV with every taxon.
ok("no subtitle when every taxon fits",
   is.null(importance_figure_subtitle(15, 30L, "shap_importance.csv")))
ok("subtitle when bars are left out",
   identical(importance_figure_subtitle(80, 30L, "permutation_importance.csv", note = "ties"),
             "The 30 highest of 80 taxa (ties)\nFull ranking: metrics/permutation_importance.csv"))

# ── Ordination helpers (PCA and t-SNE plots of steps 07 and 12) ────────────
# Steps 07 (Inspect Data) and 12 (Inspect Selected Taxa) share these helpers.
# The maps feed no model, but a fault here draws a misleading figure or stops
# the run with an R error that names no setting.

# check_ordination_settings(): step 03 checks the two downsampling settings.
# Above downsample_threshold samples the maps draw downsample_size of them;
# a size larger than the threshold would make R's sample() stop later in
# step 07 or 12 with an error naming no setting. The check stops at once and
# names both settings; a missing value (NA, e.g. text in the config) gets
# its own clear message rather than R's "missing value where TRUE/FALSE
# needed".
size_too_large <- try(check_ordination_settings(500L, 1000L), silent = TRUE)
ok("downsample_size above downsample_threshold stops, naming both settings",
   inherits(size_too_large, "try-error") &&
     grepl("visualization.downsample_size", size_too_large, fixed = TRUE) &&
     grepl("visualization.downsample_threshold", size_too_large, fixed = TRUE))
size_missing <- try(check_ordination_settings(10000L, NA_integer_), silent = TRUE)
ok("a missing downsample_size stops with a message naming the setting",
   inherits(size_missing, "try-error") &&
     grepl("visualization.downsample_size", size_missing, fixed = TRUE) &&
     !grepl("TRUE/FALSE", size_missing, fixed = TRUE))
# A word in the config (downsample_size: all): the message shows it as
# written, not the NA that as.integer() made of it.
size_word <- try(check_ordination_settings(10000L, NA_integer_, threshold_as_written = 10000,
                                           size_as_written = "all"), silent = TRUE)
ok("a word as downsample_size is shown as written in the message",
   inherits(size_word, "try-error") && grepl("'all'", size_word, fixed = TRUE))
ok("the shipped values (10000 and 1000) and size = threshold pass",
   isTRUE(check_ordination_settings(10000L, 1000L)) &&
     isTRUE(check_ordination_settings(500L, 500L)))

# filter_ordination_taxa(): rare taxa, constant taxa and empty samples.
# Toy table, 10 samples x 5 taxa, prevalence threshold 0.3 (30 %):
#   common1-3 - seen in most of samples 1-8, never in 9 and 10;
#   rare      - seen only in samples 9 and 10 (20 % of the samples), so the
#               prevalence filter drops it, and samples 9 and 10 are left
#               with no reads. Zero replacement would fill both with the
#               same values and the PCA would draw them on one point, so
#               they must be left out;
#   flat      - 5 in samples 1-8, 0 in samples 9 and 10: it varies only
#               because of the empty samples, so it must be dropped once
#               they are gone (otherwise prcomp(scale. = TRUE) stops on it).
toy_counts <- data.frame(
  common1 = c(10, 3, 0, 8, 12, 5, 7, 1, 0, 0),
  common2 = c(0, 4, 9, 2, 0, 6, 3, 8, 0, 0),
  common3 = c(5, 0, 2, 7, 3, 0, 4, 6, 0, 0),
  rare    = c(0, 0, 0, 0, 0, 0, 0, 0, 20, 15),
  flat    = c(5, 5, 5, 5, 5, 5, 5, 5, 0, 0)
)
toy_filtered <- filter_ordination_taxa(toy_counts, prevalence_threshold = 0.3)
ok("samples with no reads in the kept taxa are marked and left out",
   identical(toy_filtered$has_reads, c(rep(TRUE, 8), FALSE, FALSE)) &&
     nrow(toy_filtered$X) == 8)
ok("rare taxa are dropped, and a taxon made constant by leaving out samples too",
   identical(names(toy_filtered$X), c("common1", "common2", "common3")))
ok("every sample left has reads, so no two samples get only replacement values",
   all(rowSums(toy_filtered$X) > 0))
# A threshold no taxon passes leaves no taxon to draw: the steps then stop or
# skip the maps, so no sample is reported as left out.
toy_none_left <- filter_ordination_taxa(toy_counts, prevalence_threshold = 0.95)
ok("no taxon left: no sample is marked as left out",
   ncol(toy_none_left$X) == 0 && all(toy_none_left$has_reads))

# A chain: leaving out an empty sample makes a taxon constant, and dropping
# that taxon empties another sample. Toy table, 6 samples x 4 taxa,
# threshold 0.3:
#   rare  - seen only in sample 6, dropped by the prevalence filter, so
#           sample 6 is empty and left out;
#   flat2 - 2 in samples 1-5, 0 in sample 6: constant once sample 6 is gone,
#           so it is dropped;
#   sample 4 had reads only in flat2, so it is now empty and must be left
#   out too (otherwise it reaches zero replacement with only zeros).
chain_counts <- data.frame(
  taxonA = c(3, 0, 5, 0, 2, 0),
  taxonB = c(1, 4, 0, 0, 6, 0),
  flat2  = c(2, 2, 2, 2, 2, 0),
  rare   = c(0, 0, 0, 0, 0, 9)
)
chain_filtered <- filter_ordination_taxa(chain_counts, prevalence_threshold = 0.3)
ok("a sample emptied by dropping a constant taxon is left out as well",
   identical(chain_filtered$has_reads, c(TRUE, TRUE, TRUE, FALSE, TRUE, FALSE)) &&
     identical(names(chain_filtered$X), c("taxonA", "taxonB")) &&
     all(rowSums(chain_filtered$X) > 0))

# replace_zeros_for_clr(): zero replacement before the CLR. With zeros, every
# zero is replaced and each sample sums to 1. Without any zero (e.g. a few
# taxa present in every sample), zCompositions::cmultRepl() would stop with
# "Label 0 was not found in the data set"; the helper passes the table on
# unchanged instead. capture.output() keeps cmultRepl()'s "No. adjusted
# imputations" line out of the test log.
invisible(capture.output(toy_replaced <- replace_zeros_for_clr(toy_filtered$X)))
ok("with zeros: none left, and each sample sums to 1",
   all(toy_replaced > 0) && isTRUE(all.equal(unname(rowSums(toy_replaced)), rep(1, 8))))
no_zero_counts <- data.frame(taxonA = c(4, 6, 9, 2), taxonB = c(1, 3, 5, 8), taxonC = c(7, 2, 2, 6))
no_zero_result <- try(replace_zeros_for_clr(no_zero_counts), silent = TRUE)
ok("without any zero: no error, the values come back unchanged as a matrix",
   is.matrix(no_zero_result) && identical(unname(no_zero_result), unname(as.matrix(no_zero_counts))))

# A small PCA for the last three helpers: 30 samples x 40 taxa of random
# values (fixed seed), so prcomp() makes 30 components.
set.seed(7)
toy_pca_values <- matrix(rnorm(30 * 40), nrow = 30,
                         dimnames = list(NULL, paste0("taxon", 1:40)))
toy_pca <- prcomp(toy_pca_values, scale. = TRUE)

# plot_pca_contributions(): the contribution chart as horizontal bars, so
# long labels (at ASV level, the ID with two ranks of its taxonomy) show in
# full instead of being cut off under the bars. The steps first give the
# loadings the feature labels; here one long label stands in for them.
long_label <- "ASV_2743823e7602 (o__Hyphomicrobiales--other; f__Rhizobiaceae)"
labelled_pca <- toy_pca
rownames(labelled_pca$rotation)[1] <- long_label
contrib_plot <- plot_pca_contributions(labelled_pca, top = 40)
contrib_built <- ggplot2::ggplot_build(contrib_plot)
taxon_axis <- contrib_built$layout$panel_params[[1]]$y$get_labels()
ok("contribution chart: bars are horizontal (coordinates flipped)",
   inherits(contrib_plot$coordinates, "CoordFlip"))
ok("contribution chart: the long label is shown in full on the taxon axis",
   long_label %in% taxon_axis)
# The axis title: factoextra's own chart also has the label "Contributions
# (%)" but hides it through the theme (element_blank), so the check looks at
# the theme element that draws the title (axis.title.x; with the coordinates
# flipped it sits under the horizontal bars).
contrib_title_element <- contrib_plot$theme$axis.title.x
ok("contribution chart: 10 bars by default, the axis title kept and shown",
   nrow(ggplot2::ggplot_build(plot_pca_contributions(toy_pca))$data[[1]]) == 10 &&
     identical(contrib_plot$labels$y, "Contributions (%)") &&
     inherits(contrib_title_element, "element_text") &&
     !inherits(contrib_title_element, "element_blank"))

# whole_number_breaks(): the elbow plot's axis "Number of components" gets
# about five whole-number ticks, not one per component (unreadable with a
# hundred components) and not ggplot2's 1.5, 2.5 (between components) when
# there are only three.
ok("whole_number_breaks: 3 components give ticks 1, 2, 3",
   identical(whole_number_breaks(c(1, 3)), c(1, 2, 3)))
ok("whole_number_breaks: 144 components give ticks 0, 50, 100, 150",
   identical(whole_number_breaks(c(1, 144)), c(0, 50, 100, 150)))

# pca_top_taxon_lines(): one printed line per component, for the components
# up to the 90 % point only, and at most 10, not one for each of the (here
# 30) components. Each line names the taxon with the largest absolute
# loading of that component.
lines_capped <- pca_top_taxon_lines(toy_pca$rotation, num_components = 20, max_components = 10)
lines_few <- pca_top_taxon_lines(toy_pca$rotation, num_components = 3, max_components = 10)
ok("top-taxon lines: at most 10, and no more than up to the 90 % point",
   length(lines_capped) == 10 && length(lines_few) == 3)
expected_pc2_taxon <- rownames(toy_pca$rotation)[which.max(abs(toy_pca$rotation[, 2]))]
ok("top-taxon lines: each names the taxon with the largest absolute loading",
   identical(lines_few[2], paste0("Most important variable for PC2: ", expected_pc2_taxon)))

# Reached only when every check above has passed.
cat("\nAll figure-helper tests passed.\n")
