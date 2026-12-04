# =============================================================================
# Step 05 of 19: Import Data
# =============================================================================
# Report section "Import Data". This code was the chunk "import" of the former
# notebook analysis/tabflux.qmd; it is copied below unchanged.
#
# What it is for
#   Reads the sample metadata and the count table and builds the table the whole
#   analysis starts from: a row per sample, a column per feature (raw read
#   counts), plus the outcome. A feature is an ASV, an SGB (species-level genome
#   bin: the finest unit of MetaPhlAn profiles such as the public cFMD food
#   metagenomes, input.source: cfmd) or a taxon at the rank in
#   dataset.tax_level.
#
# Takes in
#   - from step 03 Set Parameters: the input paths (meta_path, counts_path,
#     taxa_path, asv_path), three_file_input (TRUE = counts + taxon table),
#     input_source ("files" or "cfmd"), target, group_col, pta, tax_level,
#     tax_level_key, save_dir (the run folder), and the functions
#     format_tax_level_label() and sanitize_feature_names()
#   - helpers sourced in step 02: the taxonomy and sequence-ID functions of
#     R/tabflux_data_helpers.R (taxon_assignments_at_rank(),
#     aggregate_counts_by_taxon(), sequence_based_feature_ids(), ...) and
#     report_note() / report_warning() (R/tabflux_config_helpers.R)
#   - files: the metadata (input.meta_path) and the counts: input.counts_path +
#     input.taxa_path (three-file layout) or input.asv_path (one table). With
#     input.source: cfmd, step 03 has pointed these at the files it built.
#
# What it does
#   1. Reads the metadata; its first column (sample IDs) becomes the row names.
#   2. Defines build_feature_matrix(): features x samples counts + taxonomy ->
#      samples x features. At a rank it sums each taxon's reads, drops the reads
#      not named there and reports the share kept (overall, per sample). Without
#      a rank, ASVs are named by a hash of their sequence (a short fingerprint,
#      the same in any dataset) when sequences exist; other IDs stay as given.
#   3. Reads the counts in the configured layout: counts + taxon table (matched
#      by feature ID) or one table with a 'taxonomy' column, both through
#      build_feature_matrix(); or a samples x features table, used as it is.
#   4. Checks that the target column and, when set, the group (dataset.group)
#      and PTA (dataset.pta: protected attribute, for fairness metrics) exist.
#   5. Keeps the samples found in both tables, sorted by ID, so the seeded
#      shuffle in step 06 starts from the same order on every run (R sorts
#      text by the computer's language setting, the locale, which the Docker
#      image fixes). Counts read as text are turned into numbers.
#   6. Makes the feature names valid R column names; feature_name_map records
#      each feature's original name, model name and figure label.
#   7. Drops samples without an outcome label, turns a text outcome into a
#      factor (classes in sorted order), builds tab_raw, prints a summary.
#
# Produces
#   - tab_raw: samples (IDs as row names) x features (raw counts) + the outcome
#     column under its metadata name (+ "group", "pta" when set) -> step 06 only
#   - feature_name_map -> step 18 External Test Set (matches new data by the
#     original names) and step 19 Feature Importance (axis labels)
#   - sample_total_reads (each sample's reads before summing to a rank)
#     -> step 08 Normalize Abundances, only with preprocessing.relative_to:
#     all_reads (NULL for a samples x features table)
#   - feature_level ("ASV", "SGB" or the rank) -> steps 06, 08, 17, 18;
#     grouping_active, pta_active (group / PTA column set?) -> steps 06, 08
#   - build_feature_matrix() and aggregate_requested (TRUE when summing to a
#     rank) -> step 18, to build the external test matrix the same way
#   - meta_df (the metadata, one row per sample) -> step 19, only to check that
#     the target column exists
#   - files in the run folder: feature_name_map.csv, a copy for preparing new
#     data outside TabFlux (no step reads it back)
#   - in the report: notes on reads kept at the rank (overall, per sample, per
#     class), feature naming, dropped samples, sample and feature counts,
#     classes, and the group / PTA columns in use
#
# Random numbers
#   None.
#
# To run it by hand: run steps 01 to 04 first in the same R session;
# normally scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md).
# =============================================================================

# ---- Step code (moved from the notebook chunk "import") ----
# Sample metadata (config input.meta_path). One row per sample; the first
# column holds the sample IDs, which must match the sample columns of the count
# table. Also carries the outcome column named in `target` (the class labels)
# and, if set, the grouping column named in `group_col` (site, study, ...).
# meta_df is keyed by sample ID so it can be lined up with the feature matrix.
meta_dt <- fread(meta_path, check.names = FALSE, showProgress = TRUE)
id_meta <- names(meta_dt)[1]
meta_df <- as.data.frame(meta_dt)
rownames(meta_df) <- make.unique(as.character(meta_df[[id_meta]]))
meta_df[[id_meta]] <- NULL

# Is aggregation to a rank requested? (tax_level empty, "asv" or "sgb" = stay
# at the finest level the input provides.)
# feature_level is the human label ("ASV", "SGB" or the rank name), used from
# here on in messages, the feature-name prefix (sanitize_feature_names) and the
# tax_level column of the exported metrics (Save Metrics chunk).
aggregate_requested <- nzchar(tax_level_key) && !(tax_level_key %in% c("asv", "sgb"))
feature_level <- format_tax_level_label(tax_level)

# Turns a features × samples count table plus its taxon table into the modeling
# matrix (rows = samples, cols = features), aggregated to the requested rank or
# kept at ASV level with stable feature names. Used by both input layouts below
# and, unchanged, for the external test set, so training and test data are
# prepared identically.
#
# Input:  feature_counts – data.frame, rows = features, cols = samples (raw counts)
#         feature_ids    – character, one ID per feature row
#         taxa_info      – data.frame with taxonomy for those features (rank
#                          columns and/or 'taxonomy' string; may have a
#                          'sequence' column), or NULL at ASV level without one
#         label          – "training" / "external test", for messages only
# Output: data.frame, rows = samples, cols = features:
#         aggregated: taxon names at tax_level_key (reads of unassigned
#                     features are dropped and reported)
#         ASV level:  sequence-derived hash IDs when sequences are available
#                     (comparable across datasets), else the input IDs
#                     (dataset-local — a warning says so).
# Helpers used (all from R/tabflux_data_helpers.R): taxon_assignments_at_rank(),
# aggregate_counts_by_taxon(), looks_like_sequences(), sequence_based_feature_ids().
# Consumers: asv_df here, ext_matrix in the "External Test Set" chunk.
build_feature_matrix <- function(feature_counts, feature_ids, taxa_info, label) {
  feature_counts <- as.data.frame(feature_counts)
  reads_retained_share <- NULL   # filled in below when reads are aggregated to a rank
  feature_taxonomy <- NULL       # filled in below at ASV level, for the figure labels
  # Every read of each sample, counted BEFORE the aggregation to a rank drops
  # the reads not named there: the total that preprocessing.relative_to:
  # "all_reads" divides by (Normalize Abundances chunk). Named by sample.
  sample_total_reads <- colSums(feature_counts, na.rm = TRUE)

  if (aggregate_requested) {
    if (is.null(taxa_info)) {
      stop(sprintf(
        "Taxonomic aggregation at '%s' requested for the %s data, but no taxonomy was provided.",
        tax_level_key, label
      ))
    }
    taxon <- taxon_assignments_at_rank(taxa_info, tax_level_key)

    # Report how many reads the rank filter costs: features not assigned at
    # this rank are dropped, and deep ranks can lose a lot (species keeps only
    # a few percent of reads with typical 16S assignments).
    reads_before <- sum(colSums(feature_counts, na.rm = TRUE))
    aggregated <- aggregate_counts_by_taxon(feature_counts, taxon)
    reads_after <- sum(colSums(aggregated$counts, na.rm = TRUE))
    report_note(sprintf(
      "%s data at '%s' level: %d of %d features assigned; %.1f%% of reads retained.",
      label, tax_level_key, aggregated$n_features_used,
      aggregated$n_features_used + aggregated$n_features_dropped,
      100 * reads_after / max(reads_before, 1)
    ))
    # The same share per sample. It can differ a lot between samples: one
    # abundant organism that the reference cannot name at this rank takes most
    # of a sample's reads with it (in the field pea demo, a root symbiont named
    # only to family). The relative abundances computed later use the reads
    # that remain, so a sample that kept few reads has every taxon inflated.
    # The spread is printed here; the per-sample shares travel with the result
    # (attribute "reads_retained_share") so the class breakdown can be printed
    # once the samples are matched to their metadata.
    reads_retained_share <- colSums(aggregated$counts, na.rm = TRUE) /
      pmax(colSums(feature_counts, na.rm = TRUE), 1)
    report_note(sprintf(
      "  Share of reads kept, per sample: lowest %.1f%%, median %.1f%%, highest %.1f%%.",
      100 * min(reads_retained_share), 100 * stats::median(reads_retained_share),
      100 * max(reads_retained_share)
    ))
    counts_out <- aggregated$counts
    feature_names <- rownames(aggregated$counts)
  } else {
    # ASV level. IDs like "ASV_12" are assigned per dataset in input order, so
    # the same ID means different organisms in different datasets. With
    # sequences we name the feature by an md5 hash of the sequence, identical
    # for the same ASV anywhere. Without them the input IDs are kept, and they
    # mean something only inside this dataset.
    sequences <- NULL
    if (!is.null(taxa_info)) {
      seq_col <- which(tolower(names(taxa_info)) == "sequence")
      if (length(seq_col)) sequences <- as.character(taxa_info[[seq_col[1]]])
    }
    if (is.null(sequences) && looks_like_sequences(feature_ids)) {
      # Canonical DADA2 output: the feature name IS the sequence.
      sequences <- feature_ids
    }

    if (!is.null(sequences)) {
      feature_names <- sequence_based_feature_ids(sequences)
      report_note(sprintf(
        "%s data at ASV level: feature IDs derived from sequences (stable across datasets).",
        label
      ))
    } else if (identical(input_source, "cfmd")) {
      # cFMD features are species-level genome bins (SGBs), MetaPhlAn 4's
      # finest unit. An SGB code is comparable across datasets, so nothing
      # needs warning about here: this is the native resolution of the
      # profiles, and aggregating to a rank would throw it away.
      feature_names <- make.unique(as.character(feature_ids))
      report_note(sprintf(
        "%s data at SGB level: %d species-level genome bins, stable identifiers from the MetaPhlAn database.",
        label, length(feature_names)
      ))
    } else {
      feature_names <- make.unique(as.character(feature_ids))
      report_warning(sprintf(
        paste0(
          "%s data at ASV level has no sequences: keeping the input feature IDs. ",
          "These are dataset-local — do NOT combine or compare with other ASV tables."
        ),
        label
      ))
    }
    counts_out <- feature_counts

    # The taxonomy of each ASV, for the figure labels: an ASV ID names no
    # organism, so the importance figures show it with the last two ranks its
    # taxonomy names (made after the renaming below, feature_labels_with_taxonomy()).
    # One string per ASV, named by its feature name; NULL when the table has no
    # taxonomy. Not for cFMD: an SGB feature name already carries the species.
    if (!is.null(taxa_info) && !identical(input_source, "cfmd")) {
      feature_taxonomy <- taxonomy_string_per_feature(taxa_info)
      if (!is.null(feature_taxonomy)) names(feature_taxonomy) <- feature_names
    }
  }

  # Transpose to the modeling layout: rows = samples, cols = features.
  out <- as.data.frame(t(as.matrix(counts_out)), check.names = FALSE)
  colnames(out) <- feature_names
  # Per-sample share of reads kept at the rank (NULL at ASV/SGB level, where no
  # read is dropped); read back right after the call, because later subsetting
  # of the table drops attributes.
  attr(out, "reads_retained_share") <- reads_retained_share
  attr(out, "sample_total_reads") <- sample_total_reads
  attr(out, "feature_taxonomy") <- feature_taxonomy
  out
}

if (three_file_input) {
  # ── Three-file layout (recommended; mirrors MetaFlux output) ────────────────
  #   counts: feature_id + one raw-count column per sample
  #   taxa:   feature_id, optional sequence, rank columns and/or taxonomy string
  # fread() reads .csv and .csv.gz transparently. integer64 = "double" keeps
  # very large counts as ordinary numbers; the integer64 type would be
  # silently misread by rowsum()/as.matrix() downstream.
  counts_dt <- fread(counts_path, check.names = FALSE, showProgress = TRUE, integer64 = "double")
  taxa_dt   <- fread(taxa_path,   check.names = FALSE, showProgress = TRUE)

  counts_df <- as.data.frame(counts_dt)
  feature_ids <- make.unique(as.character(counts_df[[1]]))
  counts_df[[1]] <- NULL
  rownames(counts_df) <- feature_ids

  taxa_df <- as.data.frame(taxa_dt)
  taxa_id_col <- names(taxa_df)[1]

  # The taxon table must describe at LEAST every feature in the counts table.
  # match() puts its rows into counts order, so a shuffled taxon table is fine
  # and extra rows are dropped; a counts feature with no taxonomy row stops the
  # run instead of being silently discarded.
  taxa_match <- match(feature_ids, make.unique(as.character(taxa_df[[taxa_id_col]])))
  if (anyNA(taxa_match)) {
    stop(sprintf(
      "%d feature(s) in '%s' have no row in the taxon table '%s'. First missing: %s",
      sum(is.na(taxa_match)), basename(counts_path), basename(taxa_path),
      feature_ids[which(is.na(taxa_match))[1]]
    ))
  }
  taxa_df <- taxa_df[taxa_match, , drop = FALSE]

  asv_df <- build_feature_matrix(
    feature_counts = counts_df,
    feature_ids = feature_ids,
    taxa_info = taxa_df,
    label = "Training"
  )
} else {
  # ── Legacy single-file layouts ──────────────────────────────────────────────
  asv_dt <- fread(asv_path, check.names = FALSE, showProgress = TRUE, integer64 = "double")
  id_asv <- names(asv_dt)[1]

  # Detect the layout by checking whether a 'taxonomy' column is present:
  #   Format 1 – regular sample × ASV table (rows = samples, cols = ASVs)
  #   Format 2 – BIOM-style ASV × sample table with a trailing 'taxonomy'
  #              column; supports aggregation to a higher rank.
  taxonomy_col <- names(asv_dt)[tolower(names(asv_dt)) == "taxonomy"][1]
  has_taxonomy_col <- !is.na(taxonomy_col)

  if (has_taxonomy_col) {
    # --- Format 2: BIOM-style (ASV × sample + taxonomy column) ---
    asv_tbl <- as.data.frame(asv_dt)
    feature_ids <- make.unique(as.character(asv_tbl[[id_asv]]))
    taxonomy_strings <- as.character(asv_tbl[[taxonomy_col]])

    sample_cols <- setdiff(names(asv_tbl), c(id_asv, taxonomy_col))
    if (!length(sample_cols)) {
      stop("Taxonomy-formatted input does not contain any sample columns.")
    }
    counts_df <- asv_tbl[, sample_cols, drop = FALSE]
    counts_df[] <- lapply(counts_df, function(x) suppressWarnings(as.numeric(x)))
    rownames(counts_df) <- feature_ids

    asv_df <- build_feature_matrix(
      feature_counts = counts_df,
      feature_ids = feature_ids,
      taxa_info = data.frame(taxonomy = taxonomy_strings, stringsAsFactors = FALSE),
      label = "Training"
    )
  } else {
    # --- Format 1: regular sample × ASV table (no taxonomy column) ---
    if (aggregate_requested) {
      stop(sprintf(
        paste0(
          "Taxonomic aggregation requested at '%s', but no 'taxonomy' column was found in '%s'. ",
          "Use the three-file input layout (counts_path + taxa_path), point `asv_path` at a ",
          "taxonomy-bearing table, or set `tax_level` to 'ASV'."
        ),
        tax_level_key,
        asv_path
      ))
    }

    asv_df <- as.data.frame(asv_dt)
    rownames(asv_df) <- make.unique(as.character(asv_df[[id_asv]]))
    asv_df[[id_asv]] <- NULL
  }
}

# Per-sample share of reads kept at the rank (set by build_feature_matrix(); NULL
# at ASV/SGB level and for the sample x feature layout). Read now, because the
# subsetting below drops the attribute; printed by class at the end of the chunk.
reads_retained_share <- attr(asv_df, "reads_retained_share")
# Every read of each sample before aggregation (for relative_to: "all_reads").
# NULL for the sample x feature layout, which is never aggregated.
sample_total_reads <- attr(asv_df, "sample_total_reads")
# One taxonomy string per ASV, named by feature (NULL at a rank, at SGB level
# and without taxonomy); becomes the figure labels after the renaming below.
feature_taxonomy <- attr(asv_df, "feature_taxonomy")

# The outcome column (config dataset.target) must exist in the metadata.
# Checked now, before anything is built on it.
if (!exists("target") || length(target) != 1 || !is.character(target)) {
  stop("Parameter 'target' must be defined in 'Set Parameters' as a single character string.")
}
if (!(target %in% colnames(meta_df))) {
  stop(sprintf("Target '%s' not found in metadata. Available: %s",
               target, paste(colnames(meta_df), collapse = ", ")))
}

# Check the optional LODO and PTA columns before later code depends on them.
# PTA = protected attribute: a grouping column (site, country, soil type) across
# which the model's error rates are compared, to see whether it works equally
# well for every group. Nothing to do with `target`, which everywhere else means
# the outcome being predicted.
grouping_active <- is.character(group_col) && length(group_col) == 1 && nzchar(trimws(group_col))
if (grouping_active && !(group_col %in% colnames(meta_df))) {
  stop(sprintf("Grouping column (dataset.group) '%s' not found in metadata. Available: %s",
               group_col, paste(colnames(meta_df), collapse = ", ")))
}

pta_active <- is.character(pta) && length(pta) == 1 && nzchar(trimws(pta))
if (pta_active && !(pta %in% colnames(meta_df))) {
  stop(sprintf("PTA column '%s' not found in metadata. Available: %s",
               pta, paste(colnames(meta_df), collapse = ", ")))
}

# Keep only samples present in BOTH the feature matrix and the metadata, and
# put both tables in the same (sorted) sample order. Sorting makes the row
# order reproducible before the seeded shuffle in the pre-process chunk.
common_ids <- intersect(rownames(asv_df), rownames(meta_df))
if (!length(common_ids)) stop("No overlapping sample IDs between ASV and metadata.")
common_ids <- sort(common_ids)
asv_df  <- asv_df[common_ids, , drop = FALSE]
meta_df <- meta_df[common_ids, , drop = FALSE]

# Counts read from CSV can arrive as text (e.g. quoted numbers). Convert; a
# column that still is not numeric afterwards means a malformed input file.
non_num <- !vapply(asv_df, is.numeric, logical(1))
if (any(non_num)) {
  for (cn in names(asv_df)[non_num]) {
    suppressWarnings({ asv_df[[cn]] <- as.numeric(asv_df[[cn]]) })
  }
}
if (any(!vapply(asv_df, is.numeric, logical(1)))) {
  stop("Feature table contains non-numeric columns after coercion. Clean inputs.")
}

# Make the feature names safe R column names (see sanitize_feature_names above).
# feature_name_map stays in memory for the external-test chunk, which aligns a
# new dataset by its original taxon names; the CSV is a copy for outside use.
feature_name_map <- sanitize_feature_names(
  feature_names = colnames(asv_df),
  tax_level = feature_level
)
safe_feature_names <- feature_name_map$feature_model

if (any(feature_name_map$renamed)) {
  colnames(asv_df) <- safe_feature_names
  n_renamed_features <- sum(feature_name_map$renamed)
  report_note(
    "Renamed ",
    n_renamed_features,
    " feature columns to syntactically valid names for modeling and feature selection."
  )
} else {
  colnames(asv_df) <- safe_feature_names
}

# The label each feature gets in the figures (column feature_label). By default
# the original name: "Duganella--other" reads better than the model's
# "Duganella.other". At ASV level the ID alone names no organism, so the label
# adds the last two ranks the ASV's taxonomy names, e.g.
# "ASV_2743823e7602 (o__Hyphomicrobiales--other; f__Rhizobiaceae)"
# (feature_labels_with_taxonomy(), R/tabflux_data_helpers.R). The Feature
# Importance chunk puts these labels on the axes of its figures.
feature_name_map$feature_label <- feature_name_map$feature_original
if (!is.null(feature_taxonomy)) {
  feature_name_map$feature_label <- feature_labels_with_taxonomy(
    feature_ids = feature_name_map$feature_original,
    taxonomy_strings = feature_taxonomy[feature_name_map$feature_original]
  )
}
readr::write_csv(feature_name_map, file.path(save_dir, "feature_name_map.csv"))

# Outcome vector y: the class label of every sample. Samples without a label
# cannot be used for supervised training, so they are dropped from both tables.
y <- meta_df[[target]]
y[y == ""] <- NA
keep <- !is.na(y)
if (sum(!keep)) {
  report_note(sprintf("Dropping %d samples with missing '%s'.", sum(!keep), target))
  asv_df  <- asv_df[keep, , drop = FALSE]
  meta_df <- meta_df[keep, , drop = FALSE]
  y <- y[keep]
}

# Make target factor by default
if (!is.numeric(y)) y <- as.factor(y)

# tab_raw is the output of this chunk: rows = samples, cols = features (raw
# counts) + the outcome column, plus group_col / pta below when configured.
# → consumed by the "Preprocess Data" chunk.
tab_raw <- cbind(asv_df, y)
colnames(tab_raw)[ncol(tab_raw)] <- target

# Add the optional grouping columns to the modeling table so they stay aligned with the same filtered samples
if (grouping_active) {
  group_values <- meta_df[[group_col]]
  group_values[group_values == ""] <- NA
  if (anyNA(group_values)) {
    stop(sprintf("Grouping column '%s' contains missing values after filtering. Fill them or leave 'dataset.group' empty.", group_col))
  }
  tab_raw$group <- as.factor(group_values)
}

if (pta_active) {
  pta_values <- meta_df[[pta]]
  pta_values[pta_values == ""] <- NA
  if (anyNA(pta_values)) {
    stop(sprintf("PTA column '%s' contains missing values after filtering. Fill them or leave 'pta' empty.", pta))
  }
  tab_raw$pta <- as.factor(pta_values)
}

# Quick report
report_note(sprintf("Samples: %d, features: %d, feature level: %s, target: %s",
                nrow(asv_df), ncol(asv_df), feature_level, target))
if (is.factor(y)) report_note(sprintf("Levels: %s", paste(levels(y), collapse = ", ")))
if (grouping_active) report_note(sprintf("LODO enabled with metadata column: %s", group_col))
if (pta_active) report_note(sprintf("PTA enabled with metadata column: %s", pta))

# Reads kept at the rank, by class (median share per class). If one class keeps
# far fewer reads than another, its relative abundances are inflated against
# the other class (they are computed on the reads that remain), and a taxon can
# look enriched in that class for that reason alone. Saying it here lets the
# reader weigh the SHAP directions further down.
if (!is.null(reads_retained_share) && is.factor(y)) {
  share_kept <- reads_retained_share[rownames(asv_df)]
  share_by_class <- tapply(share_kept, y, stats::median)
  report_note(sprintf(
    "Median share of reads kept at '%s' level, by class: %s.",
    tax_level_key,
    paste(sprintf("%s %.1f%%", names(share_by_class), 100 * share_by_class), collapse = ", ")
  ))
}
# ---- End of step code ----
