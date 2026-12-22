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
#     between the taxon's value and its phi, or "no variation";
#   - the figure: panels, bar count, bar order, readable axis labels;
#   - a missing column stops with a clear message; an empty table gives NULL.
# save_report_figure() is tested in tests/test_summary_helpers.R.
#
# Plain R script, no test framework. Run it from the repository root (needs
# the R packages dplyr and ggplot2), or in the image with the repository
# mounted (-v; without it the image tests its own copy of R/ and tests/):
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

# Within each class, mean |phi| never rises down the table (strongest taxon
# first), so the CSV reads top-down per class.
ok("rows are sorted by class, strongest taxon first",
   all(sapply(split(summary_tab$mean_abs_phi, summary_tab$class),
              function(x) !is.unsorted(rev(x)))))

# A table without value_model (the input for the direction) stops with an
# error that names the missing column.
missing_col <- try(shap_class_summary(shap_long[, c("feature", "class", "phi")]), silent = TRUE)
ok("a table without value_model stops with a clear message",
   inherits(missing_col, "try-error") && grepl("value_model", missing_col))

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

# Reached only when every check above has passed.
cat("\nAll figure-helper tests passed.\n")
