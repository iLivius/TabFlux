# =============================================================================
# Step 08 of 19: Normalize Abundances
# =============================================================================
# Report section "Normalize Abundances". This code was the chunk "normalize" of
# the former notebook analysis/tabflux.qmd; it is copied below unchanged, apart
# from one message, reworded so it no longer speaks of the notebook or of
# rendering.
#
# What it is for
#   Corrects the counts in `tab` for sequencing depth before step 09 builds the
#   modelling task. Read numbers vary a lot between samples and systematically
#   between studies, so a model on raw counts could recognise a study by its
#   depth instead of learning biology. Last change to the table before the
#   task; the raw counts are kept for the SHAP export in step 19.
#
# Takes in
#   - tab (made by step 06 Preprocess Data): Sample, target, group / pta when
#     set, and the taxa as raw counts
#   - sample_total_reads (step 05 Import Data): every read of each sample before
#     summing to a rank; used only with preprocessing.relative_to: all_reads
#   - grouping_active, pta_active, feature_level (step 05)
#   - settings from step 03 Set Parameters: normalization, pseudocount,
#     relative_to, group_col, tax_level_key, save_dir (the run folder)
#   - helpers sourced in step 02: find_empty_samples() and
#     normalize_abundance() (R/tabflux_data_helpers.R), report_note()
#   - files: none
#
# What it does
#   1. Lists the taxa columns (norm_feat_cols) and stops if a sample has zero
#      reads (step 06 drops those; this fires only if steps ran out of order).
#   2. Keeps a copy of the raw table (tab_counts).
#   3. normalize_abundance() applies the method in normalization, sample by
#      sample. The default, tss_log, divides each count by the sample's total
#      (its reads at the modelled level, or with relative_to: all_reads all its
#      reads) and takes log10(share + pseudocount); "tss" stops at the shares,
#      "tss_clr" takes their centred log-ratio, "none" keeps the counts. Each
#      sample is scaled by its own reads alone (nothing is learned from the
#      other samples), so step 18 can treat the external test set identically.
#   4. Writes the result into tab in place; keeps library_sizes (what each
#      sample was divided by) and level_read_totals (its reads at the modelled
#      level; the same numbers unless relative_to: all_reads applies).
#   5. Prints the method and the spread of reads per sample (and per group).
#   6. Writes the settings and the full feature list into the run folder.
#
# Produces
#   - tab, now normalized (same rows, same order) -> step 09 Define Task builds
#     the mlr3 task (the data object the models are trained on) from it; steps
#     10, 13 and 14 read only its group column, step 18 its class levels, step
#     19 its values for shap_values.csv
#   - tab_counts (raw counts, rows as in tab) -> step 19 (raw_count column)
#   - norm_feat_cols (every taxon before feature selection) -> step 18 (the list
#     the external test set is aligned to) and step 19
#   - library_sizes (in tab row order, not named by sample) -> step 19
#     (proportion column); level_read_totals -> step 18 (low-depth flag)
#   - files in the run folder: normalization.json (method, pseudocount,
#     relative_to, rank, numbers of features and samples) and
#     reference_features.csv (column feature_model) -> for preparing new data
#     outside TabFlux; no step reads them back
#   - in the report: the method, the reads per sample at the modelled level
#     (min, median, max, spread), per group when set; with relative_to:
#     all_reads also the totals it divides by, or, for a samples x features
#     table (never summed to a rank), a note that it changes nothing there
#
# Random numbers
#   None.
#
# To run it by hand: run steps 01 to 07 first in the same R session;
# normally scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md). Run it only once after step 06: it
# overwrites tab, and a second run would treat the normalized values as counts.
# =============================================================================

# ---- Step code (moved from the notebook chunk "normalize") ----
# Correct for sequencing depth before the modeling task is built.
#
# Placed here because `tab` still holds the raw counts the ordination chunk
# above needs. From the task definition onward everything must see
# depth-corrected values: library size varies ~30x between samples and
# systematically between studies, so a model on raw counts can identify the
# study from its depth instead of learning biology.
#
# The transform (default tss_log = log10 relative abundance) is per-sample and
# estimates nothing from the data, so the same function is applied to the
# external test set. Options in normalize_abundance() (R/tabflux_data_helpers.R).

# Identify the feature columns; everything else is bookkeeping metadata.
norm_meta_cols <- c("Sample", "target", if (grouping_active) "group", if (pta_active) "pta")
norm_feat_cols <- setdiff(names(tab), norm_meta_cols)

# Zero-read samples were already dropped in the pre-process chunk, before the
# class-distribution decisions and the ordination plots. This guard only fires
# if the chunks were run out of order. Careful when reading the message: the
# pre-process chunk removed `tab`'s row names, so find_empty_samples() reports
# row POSITIONS ("1", "5", ...), not sample IDs — look them up in tab$Sample.
empty_samples <- find_empty_samples(tab[, norm_feat_cols, drop = FALSE])
if (length(empty_samples)) {
  stop("Sample(s) with zero reads reached the normalization step: ",
       paste(empty_samples, collapse = ", "),
       ". Start again from step 03.")
}

# Keep the raw counts: the importance chunk's SHAP export reports the raw
# count and proportion next to the value the model saw, and library size is a
# QC quantity worth showing per sample. tab_counts must stay row-aligned with
# tab, which nothing after this point reorders.
tab_counts <- tab

# The total each sample is divided by (preprocessing.relative_to, Set
# Parameters chunk): NULL = its reads at the modelled level (the row sums, the
# default); "all_reads" = every read of the sample, counted in the import chunk
# before the aggregation to a rank (sample_total_reads, looked up by tab$Sample
# because the pre-process chunk dropped the row names and reordered the rows).
abundance_totals <- NULL
if (relative_to == "all_reads") {
  if (is.null(sample_total_reads)) {
    report_note("preprocessing.relative_to = 'all_reads': this input layout is never ",
                "aggregated to a rank, so all reads and the reads at the modelled level are the same.")
  } else {
    abundance_totals <- unname(sample_total_reads[as.character(tab$Sample)])
  }
}
normalized <- normalize_abundance(
  tab[, norm_feat_cols, drop = FALSE],
  method = normalization,
  pseudocount = pseudocount,
  totals = abundance_totals
)
# From here on `tab` holds normalized values → "Define Task" builds the mlr3 task
# from it. library_sizes = total reads per sample, used by the SHAP export and
# the external-test QC flag below_training_min_depth. It is UNNAMED and in `tab`
# row order (the pre-process chunk dropped the row names), so map an entry back
# to a sample via tab$Sample at the same position, or via sample_lookup.
tab[, norm_feat_cols] <- normalized$data
library_sizes <- normalized$library_sizes
# The reads each sample has at the modelled level. Equal to library_sizes by
# default; with relative_to: "all_reads" library_sizes holds the larger totals.
# The depth printout and the external test set's depth flag use these.
level_read_totals <- rowSums(as.matrix(tab_counts[, norm_feat_cols, drop = FALSE]))

# Report the depth spread — the size of the problem the normalization removes.
# These are the reads the samples have AT THE MODELLED LEVEL (the sum of the
# feature columns), which is what the relative abundances are computed on. After
# aggregation to a rank they can be far below the sequencing depth: reads not
# named at that rank were dropped in the import chunk (its "share of reads kept"
# lines). The label says so, so the numbers are not read as sequencing depth.
cat(sprintf(
  "\nNormalization: %s (pseudocount %g)\nReads per sample at the '%s' level (the totals the relative abundances use): min %s | median %s | max %s (%.0fx spread)\n",
  normalization, pseudocount, feature_level,
  format(min(level_read_totals), big.mark = ","),
  format(round(stats::median(level_read_totals)), big.mark = ","),
  format(max(level_read_totals), big.mark = ","),
  max(level_read_totals) / max(min(level_read_totals), 1)
))
if (!is.null(abundance_totals)) {
  cat(sprintf(
    "Relative abundances divide by ALL reads of each sample (relative_to: all_reads): min %s | median %s | max %s\n",
    format(min(library_sizes), big.mark = ","),
    format(round(stats::median(library_sizes)), big.mark = ","),
    format(max(library_sizes), big.mark = ",")
  ))
}
if (grouping_active) {
  # Median depth per study group: large differences here are exactly the batch
  # signal that would leak into a model trained on raw counts.
  depth_by_group <- tapply(level_read_totals, tab$group, stats::median)
  cat(sprintf("Median reads at the '%s' level per '%s' group:\n", feature_level, group_col))
  print(round(sort(depth_by_group, decreasing = TRUE)))
}

# Record the settings and the full pre-selection feature space next to the saved
# learners. With feature_name_map.csv, that is everything needed to prepare a
# future dataset the same way. The "External Test Set" chunk uses the in-memory
# versions (norm_feat_cols, normalization, pseudocount); the files are for
# reusing the saved learners outside the notebook.
jsonlite::write_json(
  list(
    normalization = normalization,
    pseudocount = pseudocount,
    relative_to = relative_to,
    tax_level = tax_level_key,
    n_features = length(norm_feat_cols),
    n_samples = nrow(tab)
  ),
  file.path(save_dir, "normalization.json"),
  auto_unbox = TRUE, pretty = TRUE
)
readr::write_csv(
  data.frame(feature_model = norm_feat_cols),
  file.path(save_dir, "reference_features.csv")
)
# ---- End of step code ----
