# =============================================================================
# Step 08 of 19: Normalize Abundances
# =============================================================================
# Why this step
#   Reads per sample (sequencing depth) vary widely, and systematically between
#   studies: on raw counts a model could recognise a study by its depth instead
#   of learning the community. This step divides each sample's counts by its
#   total (relative abundance) and, by default, takes the log. Each sample is
#   scaled by its own reads alone, so step 18 can treat the external test set
#   identically. It runs after step 07, whose plots need raw counts, and is the
#   last change to the table before step 09 builds the modelling task.
#
# Takes in
#   - tab (step 06): Sample, target, group / pta (protected attribute, for the
#     fairness metrics) when set, taxa as raw counts (percentages for cFMD)
#   - sample_total_reads (step 05): each sample's reads before aggregation
#   - grouping_active, pta_active (step 05): is a group / pta column set
#   - feature_level (step 05): the level's name, for the printout
#   - normalization, pseudocount, relative_to, group_col, tax_level_key,
#     save_dir = the run folder (step 03)
#   - find_empty_samples(), normalize_abundance(), report_note() (step 02)
# What it does
#   1. Stops if a sample has no reads in the taxa columns.
#   2. Keeps the raw counts aside (tab_counts).
#   3. Normalizes each sample (preprocessing.normalization), overwriting tab.
#   4. Prints the method and the reads per sample, per group when set.
#   5. Saves the settings and the full taxa list in the run folder.
# Produces
#   - tab, normalized (same rows, same order) -> step 09 builds the mlr3 task
#     (the data object the models train on) from it; steps 10, 13 and 14 use
#     only its group column, step 18 its class levels, step 19 its values
#   - tab_counts (raw counts), library_sizes (each sample's divisor) -> step 19
#   - level_read_totals (reads at the modelled level) -> step 18 (depth flag)
#   - norm_feat_cols (every taxon before feature selection) -> step 18 (aligns
#     the external test set to it) and step 19
#   - normalization.json, reference_features.csv in the run folder: for
#     preparing new data outside TabFlux; no step reads them back
#   - In the report: the method and the reads per sample, per group when set
# Run by hand: run steps 01 to 07 first in the same R session; normally the
#   step runner runs all 19 (docs/getting-started/interactive.md). Run it once
#   only: it overwrites tab, so a second run would take the normalized values
#   for counts. To repeat it, start again from step 03.
# Former notebook chunk: "normalize" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# The taxa columns: every column except the sample ID, the class and the
# optional group / pta columns. norm_feat_cols is also the full taxa list
# before feature selection that steps 18 and 19 use.
norm_meta_cols <- c("Sample", "target", if (grouping_active) "group", if (pta_active) "pta")
norm_feat_cols <- setdiff(names(tab), norm_meta_cols)

# Guard: a sample without a single read in the taxa columns has no community
# profile to normalize. Step 06 drops such samples before its feature cap, so
# this fires if the steps ran out of order (start again from step 03), or if
# preprocessing.feat_to_keep < 1 removed every taxon a sample had reads in
# (set feat_to_keep to 1 in the config and run again from step 01, not from
# step 03 as the message says: step 02 reads the config). The message gives
# row positions in tab ("1", "5"; tab has no row names), not sample IDs: look
# them up in tab$Sample.
empty_samples <- find_empty_samples(tab[, norm_feat_cols, drop = FALSE])
if (length(empty_samples)) {
  stop("Sample(s) with zero reads reached the normalization step: ",
       paste(empty_samples, collapse = ", "),
       ". Start again from step 03.")
}

# Raw counts kept aside for step 19: shap_values.csv shows each taxon's raw
# count next to the value the model saw. Same rows in the same order as tab;
# no later step reorders tab.
tab_counts <- tab

# The total each sample is divided by (preprocessing.relative_to):
#   "level" (default): abundance_totals stays NULL, so normalize_abundance()
#     takes the row sums, the sample's reads at the modelled level.
#   "all_reads": every read of the sample, counted in step 05 before the
#     aggregation to a rank dropped the reads not named there; looked up by
#     sample ID because step 06 filtered and shuffled the rows. The sample x
#     feature layout of input.asv_path is never aggregated (sample_total_reads
#     is NULL): a note says so and the row sums are used.
abundance_totals <- NULL
if (relative_to == "all_reads") {
  if (is.null(sample_total_reads)) {
    report_note("preprocessing.relative_to = 'all_reads': this input layout is never ",
                "aggregated to a rank, so all reads and the reads at the modelled level are the same.")
  } else {
    abundance_totals <- unname(sample_total_reads[as.character(tab$Sample)])
  }
}
# Normalize the taxa columns, one sample at a time (normalize_abundance() in
# R/tabflux_data_helpers.R; method from preprocessing.normalization):
#   tss_log (default): log10(relative abundance + pseudocount); the
#     pseudocount (default 1e-6) keeps the log of a zero defined
#   tss: relative abundance (count / the sample's total)
#   tss_clr: centred log-ratio, log(relative abundance + pseudocount) minus
#     the sample's mean of those logs
#   none: raw counts, no depth correction
# Returns the new values ($data) and each sample's divisor ($library_sizes).
normalized <- normalize_abundance(
  tab[, norm_feat_cols, drop = FALSE],
  method = normalization,
  pseudocount = pseudocount,
  totals = abundance_totals
)
# From here on tab holds the normalized values (step 09 builds the task from
# them). library_sizes (each sample's divisor) -> step 19, proportion column
# of shap_values.csv. Unnamed and in tab row order: its sample is tab$Sample
# at the same position (or sample_lookup, made in step 09).
tab[, norm_feat_cols] <- normalized$data
library_sizes <- normalized$library_sizes
# Each sample's reads at the modelled level (row sums of the raw counts); the
# same as library_sizes unless relative_to: "all_reads" divided by larger
# totals. Used by the printout below and by step 18, which flags external
# samples with fewer reads in the training taxa (norm_feat_cols) than the
# shallowest training sample (below_training_min_depth).
level_read_totals <- rowSums(as.matrix(tab_counts[, norm_feat_cols, drop = FALSE]))

# Print the spread of reads per sample (spread = max / min): the depth
# differences the normalization removes. These are reads at the modelled
# level; after aggregation to a rank (step 05 dropped the reads not named
# there, see its "share of reads kept" lines) they can be far below the
# sequencing depth, so the label names the level. cFMD input holds MetaPhlAn
# percentages, not reads: at SGB level every sample totals about 100 (1x
# spread). When the all_reads totals are in use (abundance_totals set
# above), a second line shows them.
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
  # Median reads per group (dataset.group, e.g. study): large differences
  # here are the batch signal a model on raw counts could learn.
  depth_by_group <- tapply(level_read_totals, tab$group, stats::median)
  cat(sprintf("Median reads at the '%s' level per '%s' group:\n", feature_level, group_col))
  print(round(sort(depth_by_group, decreasing = TRUE)))
}

# Save the settings and the full taxa list (before feature selection) next to
# the saved models, for preparing new data the same way outside TabFlux, with
# feature_name_map.csv (step 05: model column names <-> original taxon names).
# No step reads these files back; step 18 uses the objects in memory.
#   normalization.json: method, pseudocount, relative_to, taxonomic level,
#     numbers of features and samples
#   reference_features.csv: one column, feature_model (= norm_feat_cols)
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
