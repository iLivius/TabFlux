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
#     tax_level, tax_level_key, eval_outer, save_dir,
#     format_tax_level_label(), sanitize_feature_names()
#   - files: meta_path, plus counts_path + taxa_path or asv_path (from step 03)
# What it does
#   1. Reads the metadata; the sample IDs (as text) become its row names.
#   2. Builds the samples x features count table (build_feature_matrix());
#      a samples x features table without a 'taxonomy' column is used as it is.
#      Repeated sample names, text in count columns and tax_level 'SGB' on
#      an amplicon table (DNA sequences) stop the run. So does a rank at
#      which no feature is named; the message names the likely cause.
#   3. Checks that the target column (and group / PTA columns, when set) exist.
#   4. Keeps the samples found in both tables, sorted by ID; notes how many
#      each file loses. A repeated metadata ID whose rows differ stops the run.
#   5. Makes the feature names valid R column names (feature_name_map).
#   6. Drops samples without an outcome; builds tab_raw; prints a summary.
# Produces
#   - tab_raw (samples x raw counts, the outcome as "target", "group" /
#     "pta") -> step 06
#   - feature_level ("ASV", "SGB" or the rank) -> steps 06, 08, 17, 18
#   - grouping_active, pta_active (group / PTA column set?) -> steps 06, 08
#   - sample_total_reads -> step 08, with preprocessing.relative_to: all_reads
#   - build_feature_matrix(), aggregate_requested -> step 18 (external test set)
#   - feature_name_map -> steps 07, 12, 18, 19; meta_df -> step 19 (target check)
#   - file in the run folder: feature_name_map.csv (no step reads it back)
#   - In the report: reads kept at the rank (overall, per sample, per class),
#     the feature-ID note (sequence hash, SGB, or a warning that the input IDs
#     are dataset-local), renamed features, dropped and unmatched samples,
#     warnings on doubtful class labels, the numbers of samples and features,
#     the class names and the group / PTA column
# Run by hand: run steps 01 to 04 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs all 19.
# Former notebook chunk: "import" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# Sample metadata (input.meta_path): one row per sample, the sample IDs in the
# first column (they must match the sample names of the count table), the
# outcome column named in `target` (dataset.target) and, when set, the group
# and PTA columns. The IDs become the row names, so meta_df can be lined up
# with the count table by sample.
# The table is read by read_id_table() (R/tabflux_data_helpers.R), the
# reader for every table whose first column holds IDs (step 18 reads the
# external files with it too). The ID column is read as text: sample IDs are
# labels, not numbers, and "001" must stay "001" to match the count table's
# "001" (fread() alone would read a column of numbers as integers: 001 -> 1).
# meta_ids keeps the IDs as written, in file order: an ID listed twice is
# checked further down (before the two files are matched), and only its first
# row is kept. Until then a repeated ID gets a suffix (e.g. ".1"), because row
# names must be unique.
meta_dt <- read_id_table(meta_path, showProgress = TRUE)
id_meta <- names(meta_dt)[1]
meta_df <- as.data.frame(meta_dt)
meta_ids <- as.character(meta_df[[id_meta]])
rownames(meta_df) <- make.unique(meta_ids)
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

  # Check the count columns before anything is summed. The messages name the
  # setting the counts came from: the training counts reach this function
  # from input.counts_path, the external test counts from
  # input.test_counts_path. (The single table in input.asv_path never reaches
  # this check with text: where it is read, its sample columns are turned
  # into numbers, and a cell that is not a number becomes NA.)
  if (identical(label, "Training")) {
    counts_key <- "input.counts_path"
  } else {
    counts_key <- "input.test_counts_path"
  }
  counts_where <- sprintf("the %s count table (%s)", tolower(label), counts_key)
  # A sample column given twice would be renamed when the table is turned
  # round below, and then match no metadata row (stop_if_repeated_samples(),
  # R/tabflux_data_helpers.R).
  stop_if_repeated_samples(colnames(feature_counts), counts_where)
  # Every column must hold numbers. A text column (a 'sequence' or 'taxonomy'
  # column left in the file, or one cell such as "n.d.") would otherwise stop
  # the sums below with a bare R error that names no file or column. The
  # message shows the first value that is not a number, cut to 30 characters
  # by example_ids() (it can be a whole DNA sequence). Step 18 runs the same
  # check (find_text_count_columns()) on the external counts before it calls
  # this function, so for them this is a second guard.
  text_columns <- find_text_count_columns(feature_counts)
  if (length(text_columns)) {
    if (identical(label, "Training")) {
      where_it_belongs <- paste0(
        "A 'sequence' column belongs in the taxon table (input.taxa_path). ",
        "A table with a 'taxonomy' column is a single-file table: give it as ",
        "input.asv_path and leave input.counts_path and input.taxa_path empty."
      )
    } else {
      where_it_belongs <- paste0(
        "The external count table holds the feature IDs in its first column and ",
        "one count column per sample; the taxonomy (and any 'sequence' column) ",
        "goes in input.test_taxa_path."
      )
    }
    stop(sprintf(paste0(
      "The %s count table (%s) has %d column(s) that are not counts: %s (first ",
      "value that is not a number in '%s': '%s'). Every column after the first ",
      "must hold the raw counts of one sample. %s"),
      tolower(label), counts_key, length(text_columns),
      paste(head(names(text_columns), 5), collapse = ", "),
      names(text_columns)[1], example_ids(text_columns[[1]]), where_it_belongs), call. = FALSE)
  }
  # A column with no value at all (e.g. from a separator at the end of every
  # line) is read as logical NA (R's TRUE/FALSE type); it becomes a number
  # column, so the sums per taxon below accept it. Such a column matches no
  # metadata row and is dropped when the samples are matched.
  feature_counts[] <- lapply(feature_counts, function(x) if (is.logical(x)) as.numeric(x) else x)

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

    # Not a single feature named at this rank: the run cannot go on. Stop here,
    # where the taxon table is still at hand, with a message that names the
    # rank, the table (label) and the likely cause: the classifier never
    # reached this rank, or the taxonomy strings are not split by ';'
    # (no_taxon_at_rank_message(), R/tabflux_data_helpers.R).
    if (all(is.na(taxon))) {
      stop(no_taxon_at_rank_message(taxa_info, tax_level_key, label), call. = FALSE)
    }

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
      # dataset.tax_level "SGB" means "no summing", like "ASV", but it names
      # MetaPhlAn's genome bins. Features that are DNA sequences come from an
      # amplicon table: the run would be an ASV-level analysis whose folder,
      # report title and metrics all say SGB. Stop here, seconds into the
      # run. (An amplicon table without sequences, IDs like "ASV_1", cannot
      # be told apart from a user's own MetaPhlAn table and is not stopped.)
      if (identical(tax_level_key, "sgb")) {
        stop(sprintf(paste0(
          "dataset.tax_level is 'SGB', but the %s table carries DNA sequences ",
          "(an amplicon ASV table). SGB is only for MetaPhlAn profiles ",
          "(input.source: cfmd, or your own MetaPhlAn table). Set ",
          "dataset.tax_level to 'asv' (no summing) or to a rank such as 'genus'."),
          tolower(label)), call. = FALSE)
      }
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
  # read_id_table() (R/tabflux_data_helpers.R) keeps the feature IDs as
  # text and keeps line 1 as the header even when every sample name is a
  # number (001, 002, ...). The taxon table is read the same way, so a feature
  # ID such as "001" is identical in both tables and matches below.
  # integer64 = "double" reads very large counts as ordinary numbers: the
  # integer64 type would be misread, without an error, by rowsum() and
  # as.matrix() further on.
  counts_dt <- read_id_table(counts_path, showProgress = TRUE, integer64 = "double")
  taxa_dt   <- read_id_table(taxa_path, showProgress = TRUE)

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
  # One table in input.asv_path; its first column holds the IDs (feature IDs,
  # or sample IDs in the samples x features layout), read as text, with
  # line 1 as the header (read_id_table(), R/tabflux_data_helpers.R; very
  # large counts as ordinary numbers, as for input.counts_path above).
  asv_dt <- read_id_table(asv_path, showProgress = TRUE, integer64 = "double")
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
    # A sample column given twice stops the run here: setdiff() below would
    # silently keep only its first copy (stop_if_repeated_samples(),
    # R/tabflux_data_helpers.R).
    all_columns <- names(asv_tbl)
    sample_names_as_read <- all_columns[!(all_columns %in% c(id_asv, taxonomy_col))]
    stop_if_repeated_samples(sample_names_as_read,
                             sprintf("'%s' (input.asv_path)", basename(asv_path)))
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
    # the sample IDs, becomes the row names. A sample listed in two rows
    # stops the run: make.unique() would rename the copy ("S1.1"), which then
    # matches no metadata row and is dropped without a word.
    asv_df <- as.data.frame(asv_dt)
    stop_if_repeated_samples(asv_df[[id_asv]],
                             sprintf("'%s' (input.asv_path)", basename(asv_path)))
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

# Sample IDs listed more than once in the metadata (meta_ids, read at the top
# of this step). Only IDs that also have counts matter: the others are not
# used anyway. find_repeated_metadata_ids() (R/tabflux_data_helpers.R)
# compares the repeated rows in the columns TabFlux uses: the outcome, and
# the group and PTA columns when set. Rows that disagree stop the run (only
# the user knows which row is right); rows that agree give a note, and the
# first row is used.
columns_to_compare <- c(target, if (grouping_active) group_col, if (pta_active) pta)
repeated_meta <- find_repeated_metadata_ids(
  meta_ids = meta_ids,
  meta_values = meta_df[, columns_to_compare, drop = FALSE],
  ids_with_counts = rownames(asv_df)
)
if (length(repeated_meta$conflicts)) {
  stop(sprintf(paste0(
    "Sample ID(s) listed more than once in the metadata '%s' (input.meta_path) ",
    "with different values: %s. Keep one row per sample."),
    basename(meta_path), paste(head(repeated_meta$conflicts, 5), collapse = "; ")),
    call. = FALSE)
}
if (length(repeated_meta$repeated_ids)) {
  report_note(sprintf(
    "Metadata: %d sample ID(s) listed more than once with the same values (first: %s); the first row is used.",
    length(repeated_meta$repeated_ids), repeated_meta$repeated_ids[1]
  ))
}
# Keep the first row of each ID, under its ID as written. The suffixed copies
# ("S1.1") go: otherwise a copy could pick up the counts of a real sample
# called "S1.1" that has no metadata row of its own.
first_row_of_id <- !duplicated(meta_ids)
meta_df <- meta_df[first_row_of_id, , drop = FALSE]
rownames(meta_df) <- meta_ids[first_row_of_id]

# Keep only the samples found in both the count table and the metadata (IDs
# compared as text, exactly as written), in the same order: sorted by ID.
# Sorting makes the order independent of how the input files list their
# samples, so the seeded shuffle in step 06 gives the same result on every
# run. R sorts text by the computer's language setting (the locale), which the
# Docker image fixes.
# A sample found in only one file cannot be used. The note says how many each
# file loses and shows a few (example_ids(), R/tabflux_data_helpers.R), so an
# ID mismatch (row numbers from R's write.csv(), "001" against "1", "-"
# against "_") shows at once. No shared ID at all stops the run and shows IDs
# from both files.
common_ids     <- intersect(rownames(asv_df), rownames(meta_df))
only_in_counts <- setdiff(rownames(asv_df), rownames(meta_df))
only_in_meta   <- setdiff(rownames(meta_df), rownames(asv_df))
if (!length(common_ids)) {
  # Name both files and their settings, so the user knows which two to
  # compare: the counts come from input.counts_path (three-file layout) or
  # from the single table in input.asv_path.
  if (three_file_input) {
    counts_file    <- counts_path
    counts_setting <- "input.counts_path"
  } else {
    counts_file    <- asv_path
    counts_setting <- "input.asv_path"
  }
  stop(sprintf(paste0(
    "No sample ID is shared by the count table '%s' (%s) and the metadata '%s' (input.meta_path). ",
    "Sample IDs are read from the first metadata column, '%s': %s ... ",
    "The count table's sample names are: %s ... ",
    "The first metadata column must hold the count table's sample names, written the same way ",
    "(a file saved by R's write.csv() without row.names = FALSE starts with a column of row numbers)."),
    basename(counts_file), counts_setting, basename(meta_path),
    id_meta, example_ids(rownames(meta_df)), example_ids(rownames(asv_df))),
    call. = FALSE)
}
if (length(only_in_counts) || length(only_in_meta)) {
  # "(e.g. ...)" only for a side that lost samples.
  counts_examples <- ""
  if (length(only_in_counts)) counts_examples <- sprintf(" (e.g. %s)", example_ids(only_in_counts))
  meta_examples <- ""
  if (length(only_in_meta)) meta_examples <- sprintf(" (e.g. %s)", example_ids(only_in_meta))
  report_note(sprintf(paste0(
    "Samples in both the count table and the metadata: %d (used). ",
    "Only in the count table: %d%s. Only in the metadata: %d%s."),
    length(common_ids), length(only_in_counts), counts_examples,
    length(only_in_meta), meta_examples
  ))
}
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
# (feature_labels_with_taxonomy(), R/tabflux_data_helpers.R). Steps 07, 12
# and 19 put these labels on the axes of their figures. The map is also saved
# in the run folder (save_dir, step 03) as feature_name_map.csv, a copy for
# preparing new data outside TabFlux; no step reads it back.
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
# Text labels lose leading and trailing spaces first: "Healthy " (often from a
# quoted spreadsheet cell) is the class "Healthy" (trim_class_labels(),
# R/tabflux_data_helpers.R; step 18 trims the external labels with the same
# function, so both sides still match). A note counts the cells changed, so a
# class that grew by a few samples can be explained. Labels are otherwise
# compared exactly: case matters, and only an empty cell or NA counts as
# missing. Number labels (0/1) are left as they are.
y <- meta_df[[target]]
if (!is.numeric(y)) {
  trimmed_labels <- trim_class_labels(y)
  y <- trimmed_labels$labels
  if (trimmed_labels$n_trimmed > 0) {
    report_note(sprintf("Removed leading/trailing spaces from %d '%s' label(s).",
                        trimmed_labels$n_trimmed, target))
  }
}
y[y == ""] <- NA
keep <- !is.na(y)
if (sum(!keep)) {
  report_note(sprintf("Dropping %d samples with missing '%s'.", sum(!keep), target))
  asv_df  <- asv_df[keep, , drop = FALSE]
  meta_df <- meta_df[keep, , drop = FALSE]
  y <- y[keep]
}

# Two kinds of text label that are probably slips in the metadata. Both give
# a warning only: the samples are kept and the labels stay classes, because
# only the user can say what they mean (R/tabflux_data_helpers.R).
#   - labels that usually mean "missing" (N/A, unknown, ...): kept as a class
#     of their own, the model would learn to predict "unknown";
#   - labels that differ only in upper/lower case ("Healthy", "healthy"):
#     two classes, and the smaller one is usually removed by step 06's class
#     filter with its samples.
# The number of samples of each label is shown in brackets.
if (!is.numeric(y)) {
  samples_per_label <- table(y)
  label_names <- names(samples_per_label)

  missing_like_labels <- find_missing_like_labels(label_names)
  if (length(missing_like_labels)) {
    report_warning(sprintf(paste0(
      "The outcome column '%s' (dataset.target) has label(s) that usually mean 'missing': %s. ",
      "They are kept as classes; blank these cells in the metadata to drop the samples."),
      target,
      paste0(missing_like_labels, " (", samples_per_label[missing_like_labels], ")", collapse = ", ")
    ))
  }

  case_variant_labels <- find_case_variant_labels(label_names)
  if (length(case_variant_labels)) {
    report_warning(sprintf(paste0(
      "The outcome column '%s' (dataset.target) has labels that differ only in upper/lower case: %s. ",
      "They are separate classes; write them the same way in the metadata if they are the same class."),
      target,
      paste0(case_variant_labels, " (", samples_per_label[case_variant_labels], ")", collapse = ", ")
    ))
  }
}

# The outcome always becomes a factor: one level per class, in sorted order.
# TabFlux only classifies (there is no regression), so numbers are class
# codes too: fread() reads a column coded 0/1 or 1/2/3 (common in
# spreadsheets) as numbers, and the codes become the class names "0", "1".
# dataset.positive_class is then the code ("1"). The note shows the codes, at
# most 10, so the user can check that the column holds classes and not a
# measurement.
if (is.numeric(y)) {
  number_labels <- sort(unique(y))
  shown_labels <- paste(head(number_labels, 10), collapse = ", ")
  if (length(number_labels) > 10) shown_labels <- paste0(shown_labels, ", ...")
  report_note(sprintf(
    "The outcome column '%s' (dataset.target) holds numbers (%s); they are used as class labels.",
    target, shown_labels
  ))
}
y <- as.factor(y)

# tab_raw, the output of this step: rows = samples (sample IDs as row names),
# columns = features (raw counts) + the outcome column, plus "group" and "pta"
# below when set. Used next by step 06.
# The outcome column is called "target" from here on, whatever its metadata
# name (config dataset.target), so later steps find it without that name.
# Naming it here, before "group" and "pta" are added, also means an outcome
# column that happens to be called "group", "pta" or "Sample" cannot be
# overwritten by those working columns. "target" is a reserved name
# (sanitize_feature_names(), step 03), so no feature column has it. The
# metadata name stays in `target` (set in step 03): step 18 reads the outcome
# of the external test set by it, and steps 17 and 19 use it too.
tab_raw <- cbind(asv_df, y)
colnames(tab_raw)[ncol(tab_raw)] <- "target"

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
# the group / PTA column. A group column keeps each group's samples together
# in every split; it does not by itself mean leave-one-group-out: the line
# names evaluation.outer (eval_outer, step 03), which decides how the groups
# form the outer folds ("lodo" holds out one group per fold, "cv" puts whole
# groups into k folds).
report_note(sprintf("Samples: %d, features: %d, feature level: %s, target: %s",
                nrow(asv_df), ncol(asv_df), feature_level, target))
if (is.factor(y)) report_note(sprintf("Levels: %s", paste(levels(y), collapse = ", ")))
if (grouping_active) {
  report_note(sprintf(paste0(
    "Grouping column (dataset.group): %s. Samples of one group are never split across ",
    "training and test; evaluation.outer = %s decides how the groups form the outer folds."),
    group_col, eval_outer
  ))
}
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
