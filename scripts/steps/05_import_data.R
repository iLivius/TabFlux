# =============================================================================
# Step 05 of 19: Import Data
# =============================================================================
# Why this step
#   Turns the input files into the table all later steps start from: a row per
#   sample, a column per feature (raw read counts), plus the outcome. A feature
#   is an ASV, an SGB (species-level genome bin, the unit of MetaPhlAn profiles
#   such as cFMD) or a taxon at the rank in dataset.tax_level. ASVs with a known
#   sequence are named by a hash of it, the same in any dataset. Summing to a
#   rank drops the reads the reference could not name there; the step reports
#   that loss. Step 06 then filters and shuffles the table.
#
# Takes in
#   - step 02: report_note(), report_warning() (R/tabflux_config_helpers.R),
#     the taxonomy and sequence-ID helpers (R/tabflux_data_helpers.R)
#   - step 03: three_file_input, input_source, target, group_col, pta,
#     tax_level, tax_level_key, save_dir, format_tax_level_label(),
#     sanitize_feature_names()
#   - files: meta_path, plus counts_path + taxa_path or asv_path (from step 03)
# What it does
#   1. Reads the metadata; the sample IDs become its row names.
#   2. Builds the samples x features count table (build_feature_matrix());
#      a samples x features table without a 'taxonomy' column is used as it is.
#   3. Checks that the target column (and group / PTA columns, when set) exist.
#   4. Keeps the samples found in both tables, sorted by ID.
#   5. Makes the feature names valid R column names (feature_name_map).
#   6. Drops samples without an outcome; builds tab_raw; prints a summary.
# Produces
#   - tab_raw (samples x raw counts, the outcome, "group" / "pta") -> step 06
#   - feature_level ("ASV", "SGB" or the rank) -> steps 06, 08, 17, 18
#   - grouping_active, pta_active (group / PTA column set?) -> steps 06, 08
#   - sample_total_reads -> step 08, with preprocessing.relative_to: all_reads
#   - build_feature_matrix(), aggregate_requested -> step 18 (external test set)
#   - feature_name_map -> steps 18, 19; meta_df -> step 19 (target check)
#   - file in the run folder: feature_name_map.csv (no step reads it back)
#   - In the report: reads kept at the rank (overall, per sample, per class),
#     the feature-ID note (sequence hash, SGB, or a warning that the input IDs
#     are dataset-local), renamed features, dropped samples, the numbers of
#     samples and features, the class names and the group / PTA column
# Run by hand: run steps 01 to 04 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs all 19.
# Former notebook chunk: "import" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# Sample metadata (input.meta_path): one row per sample, the sample IDs in the
# first column (they must match the sample names of the count table), the
# outcome column named in `target` (dataset.target) and, when set, the group
# and PTA columns. The IDs become the row names (a repeated ID gets a suffix,
# e.g. ".1"), so meta_df can be lined up with the count table by sample.
meta_dt <- fread(meta_path, check.names = FALSE, showProgress = TRUE)
id_meta <- names(meta_dt)[1]
meta_df <- as.data.frame(meta_dt)
rownames(meta_df) <- make.unique(as.character(meta_df[[id_meta]]))
meta_df[[id_meta]] <- NULL

# Sum the counts to a rank? Not when dataset.tax_level is empty, "ASV" or
# "SGB": the features then stay at the finest level the input provides.
# build_feature_matrix() below and step 18 read aggregate_requested.
# feature_level is the label of that level ("ASV", "SGB" or the rank): used in
# messages, in the prefix sanitize_feature_names() gives to empty or reserved
# feature names, and in the tax_level column of the saved metrics (step 17).
aggregate_requested <- nzchar(tax_level_key) && !(tax_level_key %in% c("asv", "sgb"))
feature_level <- format_tax_level_label(tax_level)

# build_feature_matrix(): features x samples counts + their taxonomy -> the
# samples x features table the models use. Called below for the training data
# (asv_df) and by step 18 for the external test set, so both are built alike.
#   feature_counts, feature_ids: raw counts (one row per feature) and their IDs
#   taxa_info: the taxonomy of those rows (rank columns and/or a 'taxonomy'
#     string, maybe a 'sequence' column); may be NULL at ASV level
#   label: "Training" / "External test", for the messages
# Also reads aggregate_requested, tax_level_key and input_source ("files" or
# "cfmd", step 03), which are not arguments but objects of the R session.
# Returns the table (columns: taxa at the rank, else ASV or SGB IDs) with three
# attributes (values attached to it): reads_retained_share, sample_total_reads,
# feature_taxonomy. This step reads all three right after the call, step 18
# only sample_total_reads.
# Its taxonomy and sequence-ID helpers are in R/tabflux_data_helpers.R.
build_feature_matrix <- function(feature_counts, feature_ids, taxa_info, label) {
  feature_counts <- as.data.frame(feature_counts)
  reads_retained_share <- NULL   # filled in below when reads are aggregated to a rank
  feature_taxonomy <- NULL       # filled in below at ASV level, for the figure labels
  # Every read of each sample, counted before summing to a rank drops the
  # reads not named there: the total that preprocessing.relative_to: all_reads
  # divides by in step 08. Named by sample.
  sample_total_reads <- colSums(feature_counts, na.rm = TRUE)

  # At a rank: sum the reads of all features that share a taxon name there.
  if (aggregate_requested) {
    if (is.null(taxa_info)) {
      stop(sprintf(
        "Taxonomic aggregation at '%s' requested for the %s data, but no taxonomy was provided.",
        tax_level_key, label
      ))
    }
    # The taxon name of each feature at the rank (NA = not named there).
    taxon <- taxon_assignments_at_rank(taxa_info, tax_level_key)

    # Report what summing to the rank costs: features not named at this rank
    # are dropped with their reads, and deep ranks can lose a lot (with typical
    # 16S assignments, species keeps only a few percent of the reads).
    reads_before <- sum(colSums(feature_counts, na.rm = TRUE))
    aggregated <- aggregate_counts_by_taxon(feature_counts, taxon)
    reads_after <- sum(colSums(aggregated$counts, na.rm = TRUE))
    report_note(sprintf(
      "%s data at '%s' level: %d of %d features assigned; %.1f%% of reads retained.",
      label, tax_level_key, aggregated$n_features_used,
      aggregated$n_features_used + aggregated$n_features_dropped,
      100 * reads_after / max(reads_before, 1)
    ))
    # The same share per sample. It can vary a lot: one abundant organism the
    # reference cannot name at this rank takes most of a sample's reads with it
    # (in the field pea demo, a root symbiont named only to family). With
    # preprocessing.relative_to: level (the default) the relative abundances
    # use the reads that remain, so every taxon of such a sample is inflated.
    # The spread is printed here; the shares go back with the table (attribute
    # "reads_retained_share") for the per-class summary at the end of the step.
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
    # No rank: ASV (or SGB) level. IDs like "ASV_12" are numbered per dataset
    # in input order, so the same ID means different organisms in different
    # datasets. With sequences, each ASV is named by an md5 hash (a short
    # fingerprint) of its sequence, the same for that ASV in any dataset.
    # Without them the input IDs are kept: cFMD's SGB IDs mean the same bin in
    # any profile from the same MetaPhlAn database version; other IDs are valid
    # only inside this dataset (a warning says so).
    # The sequences come from a 'sequence' column of the taxon table, or are
    # the feature IDs themselves.
    sequences <- NULL
    if (!is.null(taxa_info)) {
      seq_col <- which(tolower(names(taxa_info)) == "sequence")
      if (length(seq_col)) sequences <- as.character(taxa_info[[seq_col[1]]])
    }
    if (is.null(sequences) && looks_like_sequences(feature_ids)) {
      # DADA2-style tables use the sequence as the feature ID; so does
      # MetaFlux's asv_table_seqs.txt, the input of the amplicon demo.
      sequences <- feature_ids
    }

    if (!is.null(sequences)) {
      # ID = "ASV_" + the first 12 characters of the hash; two features with
      # the same ID stop the run (sequence_based_feature_ids()). A sequence
      # repeated in the ID column reaches this function with a ".1" suffix
      # (make.unique() where the counts are read), so such a table is not taken
      # for sequences: it keeps its input IDs, with the warning below.
      feature_names <- sequence_based_feature_ids(sequences)
      report_note(sprintf(
        "%s data at ASV level: feature IDs derived from sequences (stable across datasets).",
        label
      ))
    } else if (identical(input_source, "cfmd")) {
      # cFMD: the features are SGBs (species-level genome bins, MetaPhlAn 4's
      # finest unit). The SGB code in each feature ID is MetaPhlAn's own and
      # names the same bin in every profile made with that database version,
      # so no warning is needed.
      feature_names <- make.unique(as.character(feature_ids))
      report_note(sprintf(
        "%s data at SGB level: %d species-level genome bins, stable identifiers from the MetaPhlAn database.",
        label, length(feature_names)
      ))
    } else {
      # No sequences and not cFMD: the IDs are kept, with a warning.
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

    # One taxonomy string per ASV, named by feature, for the figure labels:
    # an ASV ID names no organism, so step 19's figures add the last two
    # ranks its taxonomy names (labels made further down in this step).
    # NULL when the table has no taxonomy. Not for cFMD: its feature IDs
    # already carry the species or genus name where MetaPhlAn gives one,
    # e.g. Lactococcus_lactis__SGB7985.
    if (!is.null(taxa_info) && !identical(input_source, "cfmd")) {
      feature_taxonomy <- taxonomy_string_per_feature(taxa_info)
      if (!is.null(feature_taxonomy)) names(feature_taxonomy) <- feature_names
    }
  }

  # Transpose to the modeling layout: rows = samples, cols = features.
  out <- as.data.frame(t(as.matrix(counts_out)), check.names = FALSE)
  colnames(out) <- feature_names
  # Attach each sample's total reads and share of reads kept, and the ASV
  # taxonomy, to the table, for the caller to read back right after the call.
  # reads_retained_share is NULL at ASV/SGB level, where no read is dropped.
  attr(out, "reads_retained_share") <- reads_retained_share
  attr(out, "sample_total_reads") <- sample_total_reads
  attr(out, "feature_taxonomy") <- feature_taxonomy
  out
}

if (three_file_input) {
  # ── Three-file layout (recommended; mirrors MetaFlux output) ────────────────
  # Used when both paths below are set (three_file_input, step 03); otherwise
  # the single table in input.asv_path is read (the else branch further down).
  #   counts (input.counts_path): feature ID + one raw-count column per sample
  #   taxa (input.taxa_path): feature ID, optional sequence, rank columns
  #     and/or a taxonomy string
  # cFMD input always comes in this layout: with input.source: cfmd,
  # counts_path, taxa_path and meta_path point to the files step 03 built from
  # cFMD. fread() reads .csv and .csv.gz.
  # integer64 = "double" reads very large counts as ordinary numbers: the
  # integer64 type would be misread, without an error, by rowsum() and
  # as.matrix() further on.
  counts_dt <- fread(counts_path, check.names = FALSE, showProgress = TRUE, integer64 = "double")
  taxa_dt   <- fread(taxa_path,   check.names = FALSE, showProgress = TRUE)

  # The feature IDs (first column of the count table, whatever its name)
  # become the row names; a repeated ID gets a suffix (".1").
  counts_df <- as.data.frame(counts_dt)
  feature_ids <- make.unique(as.character(counts_df[[1]]))
  counts_df[[1]] <- NULL
  rownames(counts_df) <- feature_ids

  # The taxon table's feature IDs are its first column, too.
  taxa_df <- as.data.frame(taxa_dt)
  taxa_id_col <- names(taxa_df)[1]

  # The taxon table must have a row for every feature of the count table.
  # match() puts its rows into the count table's order, so a shuffled taxon
  # table is fine and extra rows are ignored; a feature without a taxonomy row
  # stops the run instead of being dropped without notice.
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
  # One table in input.asv_path; its first column holds the IDs.
  asv_dt <- fread(asv_path, check.names = FALSE, showProgress = TRUE, integer64 = "double")
  id_asv <- names(asv_dt)[1]

  # A column named 'taxonomy' (any case, any position) decides the layout:
  #   Format 1 – samples x features table, no taxonomy (rows = samples): used
  #              as it is, so it cannot be summed to a rank
  #   Format 2 – BIOM-style features x samples table with a 'taxonomy' column,
  #              e.g. MetaFlux's asv_table_seqs.txt (the amplicon demo)
  taxonomy_col <- names(asv_dt)[tolower(names(asv_dt)) == "taxonomy"][1]
  has_taxonomy_col <- !is.na(taxonomy_col)

  if (has_taxonomy_col) {
    # --- Format 2: BIOM-style (ASV × sample + taxonomy column) ---
    asv_tbl <- as.data.frame(asv_dt)
    feature_ids <- make.unique(as.character(asv_tbl[[id_asv]]))
    taxonomy_strings <- as.character(asv_tbl[[taxonomy_col]])

    # Every column other than the ID and the taxonomy column is a sample.
    # Counts become numbers; a cell that is not a number becomes NA.
    sample_cols <- setdiff(names(asv_tbl), c(id_asv, taxonomy_col))
    if (!length(sample_cols)) {
      stop("Taxonomy-formatted input does not contain any sample columns.")
    }
    counts_df <- asv_tbl[, sample_cols, drop = FALSE]
    counts_df[] <- lapply(counts_df, function(x) suppressWarnings(as.numeric(x)))
    rownames(counts_df) <- feature_ids

    # The taxonomy column is the only taxon information passed on; when the
    # IDs are sequences, build_feature_matrix() finds that out itself.
    asv_df <- build_feature_matrix(
      feature_counts = counts_df,
      feature_ids = feature_ids,
      taxa_info = data.frame(taxonomy = taxonomy_strings, stringsAsFactors = FALSE),
      label = "Training"
    )
  } else {
    # --- Format 1: regular sample × ASV table (no taxonomy column) ---
    # Without taxonomy no rank can be summed: stop if one is requested.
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

    # Used as it is (feature names as given, no hash IDs): the first column,
    # the sample IDs, becomes the row names.
    asv_df <- as.data.frame(asv_dt)
    rownames(asv_df) <- make.unique(as.character(asv_df[[id_asv]]))
    asv_df[[id_asv]] <- NULL
  }
}

# Read back what build_feature_matrix() attached to the table, as objects of
# their own: tab_raw, built with cbind() below, does not keep attributes.
# All three are NULL for the samples x features layout (format 1), which
# does not go through build_feature_matrix().
# Share of each sample's reads kept at the rank (NULL at ASV/SGB level);
# summarised by class at the end of this step.
reads_retained_share <- attr(asv_df, "reads_retained_share")
# Every read of each sample before summing to a rank: what step 08 divides by
# with preprocessing.relative_to: all_reads.
sample_total_reads <- attr(asv_df, "sample_total_reads")
# One taxonomy string per ASV, named by feature (NULL at a rank, for cFMD
# input and without taxonomy); turned into the figure labels further down.
feature_taxonomy <- attr(asv_df, "feature_taxonomy")

# The outcome column (config dataset.target) must exist in the metadata.
# Checked here, before anything is built on it.
if (!exists("target") || length(target) != 1 || !is.character(target)) {
  stop("Parameter 'target' must be defined in 'Set Parameters' as a single character string.")
}
if (!(target %in% colnames(meta_df))) {
  stop(sprintf("Target '%s' not found in metadata. Available: %s",
               target, paste(colnames(meta_df), collapse = ", ")))
}

# The optional group and PTA columns must exist too, when set.
#   group (dataset.group): the study, site or batch of each sample; step 09
#     makes it the task's group, so the folds never split a group.
#   PTA (dataset.pta, protected attribute): a column such as site or soil type
#     across which the model's error rates are compared, to see whether it
#     works equally well for every group (fairness metrics, binary outcome
#     only). It is not the outcome (the column named in `target`).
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

# Keep only the samples found in both the count table and the metadata (a
# sample in only one of them is dropped without a note), in the same order:
# sorted by ID. Sorting makes the order independent of how the input files list
# their samples, so the seeded shuffle in step 06 gives the same result on every
# run. R sorts text by the computer's language setting (the locale), which the
# Docker image fixes.
common_ids <- intersect(rownames(asv_df), rownames(meta_df))
if (!length(common_ids)) stop("No overlapping sample IDs between ASV and metadata.")
common_ids <- sort(common_ids)
asv_df  <- asv_df[common_ids, , drop = FALSE]
meta_df <- meta_df[common_ids, , drop = FALSE]

# A count column with a cell that is not a number (e.g. "n.d.") is read as
# text. Only the samples x features layout (format 1) can still hold such a
# column here; it is turned into numbers, and that cell becomes NA. A column
# still not numeric stops the run.
non_num <- !vapply(asv_df, is.numeric, logical(1))
if (any(non_num)) {
  for (cn in names(asv_df)[non_num]) {
    suppressWarnings({ asv_df[[cn]] <- as.numeric(asv_df[[cn]]) })
  }
}
if (any(!vapply(asv_df, is.numeric, logical(1)))) {
  stop("Feature table contains non-numeric columns after coercion. Clean inputs.")
}

# Make the feature names valid R column names (sanitize_feature_names(), step
# 03): mlr3's feature selection uses them as setting names, so a demo genus such
# as "1959-1" becomes "X1959.1". feature_name_map keeps both names; step 18
# uses it to match a new dataset by the original names.
feature_name_map <- sanitize_feature_names(
  feature_names = colnames(asv_df),
  tax_level = feature_level
)
safe_feature_names <- feature_name_map$feature_model

# Use the model names as column names; a note says how many changed.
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
# (feature_labels_with_taxonomy(), R/tabflux_data_helpers.R). Step 19 puts
# these labels on the axes of its figures. The map is also saved in the run
# folder (save_dir, step 03) as feature_name_map.csv, a copy for preparing new
# data outside TabFlux; no step reads it back.
feature_name_map$feature_label <- feature_name_map$feature_original
if (!is.null(feature_taxonomy)) {
  feature_name_map$feature_label <- feature_labels_with_taxonomy(
    feature_ids = feature_name_map$feature_original,
    taxonomy_strings = feature_taxonomy[feature_name_map$feature_original]
  )
}
readr::write_csv(feature_name_map, file.path(save_dir, "feature_name_map.csv"))

# Outcome vector y: the class label of every sample. Samples without a label
# (empty or NA) cannot be used for training, so they are dropped from both
# tables.
y <- meta_df[[target]]
y[y == ""] <- NA
keep <- !is.na(y)
if (sum(!keep)) {
  report_note(sprintf("Dropping %d samples with missing '%s'.", sum(!keep), target))
  asv_df  <- asv_df[keep, , drop = FALSE]
  meta_df <- meta_df[keep, , drop = FALSE]
  y <- y[keep]
}

# A text outcome becomes a factor, classes in sorted order; a numeric outcome
# stays numeric here and becomes a factor in step 09.
if (!is.numeric(y)) y <- as.factor(y)

# tab_raw, the output of this step: rows = samples (sample IDs as row names),
# columns = features (raw counts) + the outcome column under its metadata
# name, plus "group" and "pta" below when set. Used next by step 06.
tab_raw <- cbind(asv_df, y)
colnames(tab_raw)[ncol(tab_raw)] <- target

# Add the group and PTA columns, taken from the same filtered, sorted samples.
# An empty or NA value stops the run: every sample needs its group / PTA value.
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

# Summary for the report: samples, features, level, outcome, class names, and
# the group / PTA column. "LODO enabled" (leave-one-dataset-out) is printed for
# any group column; evaluation.outer and evaluation.inner decide how the folds
# use the groups.
report_note(sprintf("Samples: %d, features: %d, feature level: %s, target: %s",
                nrow(asv_df), ncol(asv_df), feature_level, target))
if (is.factor(y)) report_note(sprintf("Levels: %s", paste(levels(y), collapse = ", ")))
if (grouping_active) report_note(sprintf("LODO enabled with metadata column: %s", group_col))
if (pta_active) report_note(sprintf("PTA enabled with metadata column: %s", pta))

# Median share of reads kept at the rank, per class. If one class keeps far
# fewer reads, then with preprocessing.relative_to: level (the default) its
# relative abundances are inflated against the other class, and a taxon can
# look enriched in that class for that reason alone. Printed so the reader can
# weigh the SHAP directions of step 19.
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
