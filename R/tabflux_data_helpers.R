# =============================================================================
# Data helpers: from count tables to model features (R/tabflux_data_helpers.R)
# =============================================================================
# Why: a classifier needs one samples x features table in which each column
#   names the same taxon or ASV in every dataset, and in which differences in
#   sequencing depth are removed. These functions build that table from the
#   input counts and taxonomy: stable ASV names, taxon names at one rank,
#   counts summed per taxon, per-sample depth correction, and the matching of
#   a new dataset to the training features.
#   Design choice: no number is estimated from a set of samples. Each sample
#   is transformed from its own reads only (the pseudocount is a fixed
#   constant), so training data, an external test set and any later sample go
#   through the same code, and test samples cannot leak into training.
# Used by: step 02 (scripts/steps/02_methods_and_libraries.R) sources it.
#   - step 05 (05_import_data.R): build_feature_matrix(), defined there and
#     reused by step 18, calls the ID, taxonomy and aggregation functions; the
#     step then makes the ASV figure labels;
#   - step 08 (08_normalize_abundances.R): checks for empty samples, then
#     normalizes the training table;
#   - step 18 (18_external_test.R): build_feature_matrix() again for the
#     external test set, then alignment and normalization.
#   Tests: Rscript tests/test_data_helpers.R (from the repository root).
# Main functions:
#   sequence_based_feature_ids()   ASV sequences -> stable IDs "ASV_<12 hex>"
#   looks_like_sequences()         are the feature names DNA sequences?
#   taxon_assignments_at_rank()    taxa table -> one taxon name per feature
#   aggregate_counts_by_taxon()    feature counts -> taxon counts at one rank
#   taxonomy_string_per_feature()  taxa table -> one taxonomy string per ASV
#   feature_labels_with_taxonomy() ASV figure labels "<ID> (<last two ranks>)"
#   find_empty_samples()           samples with zero reads (step 08's guard)
#   normalize_abundance()          raw counts -> depth-corrected values
#   align_features_to_reference()  new dataset -> the training feature columns
# Terms: ASV = amplicon sequence variant, one exact DNA sequence from a
#   denoiser such as DADA2. Rank prefix = the "g__" in "g__Bacillus", which
#   says which rank a taxonomy field holds.
#   cFMD = the curated Food Metagenomic Data, public food metagenomes
#   profiled with MetaPhlAn 4 into SGBs (species-level genome bins).
# Packages: base R, plus digest for the md5 hashes (called as digest::digest()).
# =============================================================================


# ── Stable feature identifiers ────────────────────────────────────────────────

# Turn ASV sequences into short IDs that are the same in every dataset.
#
# Why: IDs like "ASV_12" are numbered per dataset in input order, so one name
# means different organisms in two datasets, and a join on it silently matches
# unrelated features. The sequence is the ASV's real identity but too long for
# a column name, so it is replaced by its md5 hash: a fixed-length fingerprint
# that is always the same for the same text and almost never shared by two
# different texts. Sequences are upper-cased and trimmed first ("acgt" and
# "ACGT " give one ID).
#
# Input:  one DNA sequence per feature: the taxa table's 'sequence' column, or
#         feature names that are sequences (see looks_like_sequences()).
# Output: IDs like "ASV_3f9c1a8b0e2d": the first 12 hex characters of the md5
#         (48 bits; under 0.1% chance of any collision among ~400k sequences,
#         and a duplicate ID stops the run below anyway).
# Called by build_feature_matrix() at ASV level: step 05 for the training data,
# step 18 for the external test set, which is matched to training on these IDs.
sequence_based_feature_ids <- function(sequences, prefix = "ASV_", n_chars = 12L) {
  sequences <- toupper(trimws(as.character(sequences)))

  # md5 of the sequence text itself (serialize = FALSE), so any md5 tool gives
  # the same hash outside R too.
  hashes <- vapply(
    sequences,
    function(s) digest::digest(s, algo = "md5", serialize = FALSE),
    character(1),
    USE.NAMES = FALSE
  )
  ids <- paste0(prefix, substr(hashes, 1L, n_chars))

  # Duplicates must never pass silently:
  #  * same sequence twice = malformed input (a denoiser emits each ASV once);
  #    keeping both splits its counts over two identical columns and
  #    double-counts it when another dataset is aligned to this one;
  #  * different sequences, same hash = a genuine collision.
  dup_ids <- unique(ids[duplicated(ids)])
  for (dup in dup_ids) {
    if (length(unique(sequences[ids == dup])) > 1L) {
      stop("Hash collision between different sequences for feature ID: ", dup,
           ". Increase n_chars.")
    }
    stop("The same sequence appears more than once in the input (feature ID ",
         dup, "). Deduplicate the table (sum the counts of identical ",
         "sequences) before running TabFlux.")
  }

  ids
}

# Decide whether feature names are DNA sequences (canonical DADA2 output names
# each ASV by its sequence) rather than short IDs like "ASV_12".
#
# Input:  the feature IDs of the counts table (its first column).
# Output: one TRUE/FALSE for the whole vector: TRUE only when every name is at
#         least min_length characters of A/C/G/T/U/N (either case). 50 is well
#         below any real amplicon length and well above any ID.
# Called by build_feature_matrix() at ASV level when there is no 'sequence'
# column to hash: TRUE -> the names are hashed into stable IDs
# (sequence_based_feature_ids()); FALSE -> the input names are kept as they are.
looks_like_sequences <- function(x, min_length = 50L) {
  x <- as.character(x)
  all(nchar(x) >= min_length & grepl("^[ACGTUNacgtun]+$", x))
}


# ── Taxon names at one rank ───────────────────────────────────────────────────

# Position of each rank in a semicolon-delimited taxonomy string WITHOUT rank
# prefixes ("Bacteria;Pseudomonadota;Gammaproteobacteria;...").
# Field 1 is called "kingdom" here although SILVA labels it Domain
# (Bacteria/Archaea); only the position matters. The names are also the rank
# keys the two taxon_*() functions below accept; the config's dataset.tax_level
# offers phylum to species of them (checked in step 03).
taxonomy_rank_positions <- c(
  kingdom = 1L, phylum = 2L, class = 3L, order = 4L,
  family = 5L, genus = 6L, species = 7L
)

# The prefix that marks each rank in a PREFIXED taxonomy string
# ("d__Bacteria;p__Pseudomonadota;...;g__Luteimonas"), as QIIME 2, GTDB,
# MetaFlux, UNITE and Kraken2-based tables write them.
# Why prefixes beat positions: reference databases do not agree on how many
# ranks sit above the genus. SILVA 144 adds a kingdom after the domain
# (d__;k__;p__;..., as in the amplicon demo), PR2 has supergroup, division and
# subdivision (d__;sg__;dv__;sbd__;c__;...), and the gyrB reference starts with
# a bare gene tag ("gyrB" or "other"). Counted by position, the sixth field of
# those strings is the family or the order, not the genus. A prefix names its
# rank wherever the field sits.
# Only these seven ranks are looked up. Other prefixes (PR2's sg__, dv__, sbd__;
# MetaPhlAn's t__) and unprefixed fields (the gyrB gene tag) are never looked
# up as a rank (the ASV figure labels may still show them). The kingdom also
# accepts the domain (d__): see taxonomy_field().
taxonomy_rank_prefixes <- c(
  kingdom = "k__", phylum = "p__", class = "c__", order = "o__",
  family = "f__", genus = "g__", species = "s__"
)

# Turn placeholder taxon labels into NA and strip one-letter rank prefixes.
#
# Why: "uncultured", "unassigned" or a bare "g__" are not taxa: they mean the
# classifier could not name the organism. Kept as names, every unnamed genus in
# the dataset would pool into one fake taxon "uncultured". As NA they are
# dropped (and counted) by aggregate_counts_by_taxon(). A real prefixed name
# keeps the name itself ("g__Bacillus" -> "Bacillus").
#
# Input:  labels: one rank column of the taxa table, or fields of taxonomy
#         strings.
# Output: same length; NA for placeholders, otherwise the cleaned name.
# Called by taxonomy_field(), taxon_assignments_at_rank() and
# feature_labels_with_taxonomy(). Placeholders are matched ignoring case;
# extend the list if a classifier or database uses another "no name" label.
clean_taxon_labels <- function(x) {
  x <- trimws(as.character(x))
  # QIIME-style prefixes: "g__Bacillus" -> "Bacillus"; a bare "g__" -> "".
  x <- sub("^[a-zA-Z]__", "", x)
  # Placeholder = empty (e.g. what a bare prefix leaves) or a "no name" word.
  placeholder <- !nzchar(x) | tolower(x) %in% c(
    "na", "nan", "null", "none", "unknown", "unclassified", "unassigned",
    "uncultured", "unidentified", "metagenome", "uncultured bacterium",
    "uncultured organism", "uncultured soil bacterium"
  )
  x[placeholder] <- NA_character_
  x
}

# Build species names from the genus and the species cell.
#
# Why: tools disagree on what the species cell holds.
#   * The epithet only ("niveus"), as DADA2's addSpecies and the cFMD loader
#     (R/tabflux_cfmd_helpers.R) write it. The same epithet recurs in unrelated
#     genera, so it is paired with the genus: "Streptomyces niveus".
#   * The whole name ("Candida_haemuloni", "Bacteroides fragilis"), as MetaFlux,
#     UNITE, GTDB and Kraken2 write it. It is kept as it is: pairing it again
#     would give "Candida Candida_haemuloni".
# The cell holds the whole name when it starts with the genus plus a space or
# an underscore. The test is case-sensitive, so the genus "Bacillus" never
# matches an epithet that begins with "bacillus". Two decorations are ignored
# for the test only (the names themselves are never changed):
#   * SILVA 144's "--other" after a genus ("a clade that does not contain the
#     type of the genus"): MetaFlux writes g__Lactobacillus--other next to
#     s__Lactobacillus iners;
#   * a leading "Candidatus " (provisional names), which NCBI and Kraken2 put
#     on the species but not always on the genus: g__Filomicrobium next to
#     s__Candidatus Filomicrobium marinum.
# A whole name under another genus (NCBI keeps some species under a former
# genus: g__Halopseudomonas, s__Pseudomonas denitrificans) is still paired
# with the genus: longer than needed, but unique, so no two taxa are merged.
#
# Input:  genus, species_cell - same length, already cleaned by
#         clean_taxon_labels() (NA = unassigned).
# Output: species names; NA where the genus or the species cell is missing (an
#         epithet without its genus names nothing).
# Called by taxon_from_taxonomy_string() and taxon_assignments_at_rank(), so
# both input forms (taxonomy string, rank columns) build species the same way.
species_from_genus_and_cell <- function(genus, species_cell) {
  genus <- as.character(genus)
  species_cell <- as.character(species_cell)
  if (length(genus) != length(species_cell)) {
    stop("species_from_genus_and_cell: one genus is needed per species cell.")
  }
  missing_part <- is.na(genus) | is.na(species_cell)

  # The two names as compared, without the decorations listed above.
  genus_compared <- sub("^Candidatus ", "", sub("--other$", "", genus))
  cell_compared <- sub("^Candidatus ", "", species_cell)

  # startsWith() compares plain text, not a search pattern, so genus names with
  # special characters (GTDB's "Bacillus_A", SILVA 144's
  # "Enterobacter--other+Klebsiella--other") are compared safely.
  whole_name <- !missing_part & (
    startsWith(cell_compared, paste0(genus_compared, " ")) |
      startsWith(cell_compared, paste0(genus_compared, "_"))
  )

  # "<Genus> <epithet>" by default; a whole name is kept as it is; NA where a
  # part is missing.
  species <- paste(genus, species_cell)
  species[whole_name] <- species_cell[whole_name]
  species[missing_part] <- NA_character_
  species
}

# Read the field at one rank from ONE taxonomy string.
#
# Input:  one semicolon-delimited taxonomy string, and a rank key ("kingdom" ...
#         "species").
# The string is read in one of two ways:
#   * BY PREFIX when any of its fields starts with a rank prefix (one to three
#     lowercase letters and two underscores: "g__", "sg__", "sbd__"). The rank's
#     value is the first field carrying that rank's prefix
#     (taxonomy_rank_prefixes), wherever it sits. No such field, or a bare
#     "g__", means unassigned at that rank.
#   * BY POSITION when no field has a prefix
#     ("Bacteria;Pseudomonadota;...;Luteimonas;terricola"): field 1 is the
#     kingdom ... field 7 the species (taxonomy_rank_positions).
# Output: the cleaned field (clean_taxon_labels()), or NA. For "species" this is
#         the species field as written (epithet or whole name); the caller
#         combines it with the genus.
# Called only by taxon_from_taxonomy_string(), once per string and rank.
taxonomy_field <- function(taxonomy_string, rank_key) {
  # A missing or empty string names no rank.
  if (is.na(taxonomy_string) || !nzchar(taxonomy_string)) return(NA_character_)
  parts <- trimws(strsplit(taxonomy_string, ";", fixed = TRUE)[[1]])

  if (any(grepl("^[a-z]{1,3}__", parts))) {
    # By prefix. field_with(prefix): the first field starting with that prefix,
    # cleaned (clean_taxon_labels() also removes the prefix); NA if none.
    # Exact text comparison: "s__" does not match "sg__" or "sbd__".
    field_with <- function(prefix) {
      hit <- parts[startsWith(parts, prefix)]
      if (length(hit)) clean_taxon_labels(hit[1]) else NA_character_
    }
    value <- field_with(taxonomy_rank_prefixes[[rank_key]])
    # The kingdom falls back to the domain: SILVA 138, GTDB and PR2 strings
    # start with d__ and have no k__, and "kingdom" means the top rank in
    # TabFlux (see taxonomy_rank_positions).
    if (rank_key == "kingdom" && is.na(value)) value <- field_with("d__")
    return(value)
  }

  # By position, strictly. Empty fields are NOT removed first: that would shift
  # every deeper rank up one slot whenever a middle rank is blank (e.g.
  # "Bacteria;;Gammaproteobacteria") and sum counts under the wrong taxon. An
  # empty field at the requested rank means "unassigned there" -> NA; so does a
  # string too short to reach the rank.
  position <- taxonomy_rank_positions[[rank_key]]
  if (length(parts) < position) return(NA_character_)
  clean_taxon_labels(parts[[position]])
}

# Extract the taxon name at one rank from taxonomy strings.
#
# Input:  semicolon-delimited taxonomy strings, one per feature, and a rank key
#         ("kingdom" ... "species"). Each string is read by its rank prefixes
#         when it has them, otherwise by position (taxonomy_field()).
# Output: taxon names; NA where a string does not name that rank. For "species"
#         the genus and species fields are combined by
#         species_from_genus_and_cell(): "<Genus> <epithet>" (e.g.
#         "Streptomyces niveus"), or the whole name when the field holds it.
# Called by taxon_assignments_at_rank() when the taxa table has no column for
# the REQUESTED rank, even if it has others: a table with a Genus but no Species
# column comes here at species level. Typical inputs: the trailing 'taxonomy'
# column of the single-file layout (MetaFlux's asv_table_seqs.txt, read this
# way by the amplicon demo), or a three-file taxa table holding only that
# string.
taxon_from_taxonomy_string <- function(taxonomy_strings, rank_key) {
  rank_key <- tolower(rank_key)
  # Check the name before looking it up: `[[` on an unknown name aborts with
  # "subscript out of bounds", which says nothing about ranks.
  if (!rank_key %in% names(taxonomy_rank_positions)) {
    stop("Unknown taxonomic rank: ", rank_key)
  }
  taxonomy_strings <- as.character(taxonomy_strings)

  # fields_at(rank): one cleaned field per string at that rank.
  fields_at <- function(rank) {
    vapply(taxonomy_strings, taxonomy_field, character(1),
           rank_key = rank, USE.NAMES = FALSE)
  }

  if (rank_key == "species") {
    # Needs both the genus and the species field.
    return(species_from_genus_and_cell(fields_at("genus"), fields_at("species")))
  }
  fields_at(rank_key)
}

# Extract the taxon name at one rank for every feature of a taxa table.
#
# Input:  taxa_df - the taxa table, one row per feature, in the row order of
#                   the counts table (steps 05 and 18 line the two up by
#                   feature ID with match(); in the single-file layout both
#                   come from one table). It may carry rank columns (Kingdom
#                   ... Species, as MetaFlux writes them), a 'taxonomy' string
#                   column, or both. Rank columns win: they are already parsed
#                   and unambiguous.
#         rank_key - "kingdom" ... "species" (tax_level_key, set in step 03).
# Output: one taxon name per row (NA = unassigned at that rank). Species is
#         "<Genus> <epithet>", or the whole name when the Species column holds
#         it (species_from_genus_and_cell()).
# Called by build_feature_matrix() (steps 05 and 18) when counts are summed to
# a rank; the result goes straight into aggregate_counts_by_taxon().
taxon_assignments_at_rank <- function(taxa_df, rank_key) {
  rank_key <- tolower(rank_key)
  if (!rank_key %in% names(taxonomy_rank_positions)) {
    stop("Unknown taxonomic rank: ", rank_key)
  }

  # Case-insensitive lookup of the rank columns: "Genus" and "genus" both work.
  find_col <- function(name) {
    hit <- which(tolower(names(taxa_df)) == tolower(name))
    if (length(hit)) taxa_df[[hit[1]]] else NULL
  }

  rank_col <- find_col(rank_key)

  if (!is.null(rank_col)) {
    if (rank_key == "species") {
      # The Species column holds the epithet (DADA2) or the whole name
      # (MetaFlux, UNITE, GTDB); species_from_genus_and_cell() handles both.
      # Either way the genus is needed, so a table without it stops here
      # with a clear message.
      genus_col <- find_col("genus")
      if (is.null(genus_col)) {
        stop("Taxon table has a 'Species' column but no 'Genus' column; ",
             "species names are built from both.")
      }
      return(species_from_genus_and_cell(clean_taxon_labels(genus_col),
                                         clean_taxon_labels(rank_col)))
    }
    return(clean_taxon_labels(rank_col))
  }

  # No column for this rank: read it from the taxonomy string instead
  # (taxonomy_field() cleans each field itself).
  tax_col <- find_col("taxonomy")
  if (is.null(tax_col)) {
    stop("Taxon table has neither a '", rank_key, "' column nor a 'taxonomy' column.")
  }
  taxon_from_taxonomy_string(tax_col, rank_key)
}

# ── Figure labels at ASV level ────────────────────────────────────────────────

# One taxonomy string per feature, for the figure labels of an ASV-level run.
#
# Why: at ASV level a feature is an ID ("ASV_2743823e7602") that says nothing
# about the organism. The importance figures add the last two named ranks of
# each ASV's taxonomy (feature_labels_with_taxonomy() below), and need one
# string per ASV to read them from.
# Input:  the taxa table of the feature rows, as build_feature_matrix()
#         receives it: a 'taxonomy' string column, rank columns (Kingdom ...
#         Species, as DADA2's assignTaxonomy writes them), or both.
# Output: character vector, one string per row of the table:
#           - the 'taxonomy' column as it is, when the table has one. It wins
#             over the rank columns because it carries the whole lineage, while
#             a table may hold only some rank columns (a lone Genus column
#             would give one rank, not two);
#           - otherwise the rank columns joined into one prefixed string
#             ("d__Bacteria;p__Pseudomonadota;...;g__Variovorax"), each value
#             given the prefix of its column's rank. A value that already has a
#             prefix keeps it; an empty or NA cell is left out;
#           - NULL when the table has neither: there is no taxonomy to show.
# Called by build_feature_matrix() at ASV level only. Not for cFMD input: its
# SGB feature names already carry the genus and species when the lineage names
# them (e.g. "Lactococcus_lactis__SGB7985"; see cfmd_lineage_to_taxa() in
# R/tabflux_cfmd_helpers.R). Step 05 passes the result to
# feature_labels_with_taxonomy().
taxonomy_string_per_feature <- function(taxa_df) {
  # Case-insensitive column lookup, as in taxon_assignments_at_rank().
  find_col <- function(name) {
    hit <- which(tolower(names(taxa_df)) == tolower(name))
    if (length(hit)) as.character(taxa_df[[hit[1]]]) else NULL
  }

  tax_col <- find_col("taxonomy")
  if (!is.null(tax_col)) return(tax_col)

  # No string: build one from the rank columns, top rank first. A Domain
  # column, which some tables carry above or instead of Kingdom, is read too.
  prefixes <- c(domain = "d__", taxonomy_rank_prefixes)
  rank_values <- list()
  for (rank in names(prefixes)) {
    column <- find_col(rank)
    if (!is.null(column)) rank_values[[rank]] <- column
  }
  if (!length(rank_values)) return(NULL)

  # One string per feature row: its non-empty rank values, top rank first,
  # joined by ";".
  n_rows <- nrow(taxa_df)
  strings <- character(n_rows)
  for (i in seq_len(n_rows)) {
    fields <- character(0)
    for (rank in names(rank_values)) {
      value <- trimws(rank_values[[rank]][i])
      if (is.na(value) || !nzchar(value)) next
      # Add the rank's prefix unless the cell already has one ("g__Bacillus").
      if (!grepl("^[a-z]{1,3}__", value)) value <- paste0(prefixes[[rank]], value)
      fields <- c(fields, value)
    }
    strings[i] <- paste(fields, collapse = ";")
  }
  strings
}

# Label features with their ID and the last two ranks their taxonomy names.
#
# Why: ASV IDs are stable across datasets but unreadable in a figure. The
# label keeps the ID, so a bar can be traced back to the tables, and adds the
# deepest two ranks the classifier could name. Two ASVs of the amplicon demo,
# the second named only down to the family:
#   "ASV_a0b1f105f827 (f__Comamonadaceae; g__Variovorax)"
#   "ASV_2743823e7602 (o__Hyphomicrobiales--other; f__Rhizobiaceae)"
# The deepest named rank differs from ASV to ASV, so the rank prefixes stay:
# they tell whether the last name is a genus, a family or an order.
# A field counts as named when clean_taxon_labels() keeps it, the same rule as
# for the aggregation: empty fields, bare prefixes ("g__", PR2's "sbd__") and
# placeholders ("g__uncultured", "Unassigned") are skipped. Strings without
# prefixes show their last two named fields as written ("Luteimonas;
# terricola").
# Input:  feature_ids      - the original feature names (before
#                            sanitize_feature_names() made them column names);
#         taxonomy_strings - one semicolon-delimited taxonomy per ID, same
#                            order (from taxonomy_string_per_feature()); NA
#                            allowed;
#         n_ranks          - how many of the deepest named ranks to show.
# Output: character vector of labels, same order as feature_ids;
#         "<ID> (unclassified)" when a string names no rank at all.
# Called by step 05 to fill feature_name_map$feature_label; step 19 puts these
# labels on the axes of its importance figures.
feature_labels_with_taxonomy <- function(feature_ids, taxonomy_strings, n_ranks = 2L) {
  feature_ids <- as.character(feature_ids)
  taxonomy_strings <- as.character(taxonomy_strings)
  if (length(feature_ids) != length(taxonomy_strings)) {
    stop("feature_labels_with_taxonomy: one taxonomy string is needed per feature ID.")
  }

  # deepest_named(s): the last n_ranks named fields of a string, joined by "; ".
  deepest_named <- function(s) {
    if (is.na(s) || !nzchar(trimws(s))) return("unclassified")
    fields <- trimws(strsplit(s, ";", fixed = TRUE)[[1]])
    # clean_taxon_labels() strips one-letter prefixes only ("g__"); PR2's
    # longer ones ("sbd__") are stripped first, so a bare "sbd__" is empty too.
    named <- fields[!is.na(clean_taxon_labels(sub("^[a-z]{1,3}__", "", fields)))]
    if (!length(named)) return("unclassified")
    paste(utils::tail(named, n_ranks), collapse = "; ")
  }
  ranks_shown <- vapply(taxonomy_strings, deepest_named, character(1), USE.NAMES = FALSE)
  paste0(feature_ids, " (", ranks_shown, ")")
}

# ── Summing counts per taxon ──────────────────────────────────────────────────

# Sum feature counts into taxon counts at one rank.
#
# Input:  counts - data.frame/matrix, rows = features, cols = samples, raw
#                  counts (the input counts table);
#         taxon  - one taxon name per feature row (from
#                  taxon_assignments_at_rank()); NA = unassigned.
# What it does: drops unassigned features (their reads are lost at this rank;
#         the caller reports how many), then sums the counts of all features
#         with the same taxon name.
# Output: list(counts = data.frame, rows = taxa, cols = samples;
#              n_features_used, n_features_dropped).
# Called by build_feature_matrix(), which turns `counts` into the samples x
# taxa table and reports "N of M features assigned; X% of reads retained". The
# external test set (step 18) takes the same path, so both tables lose the
# reads unassigned at this rank in the same way and their shares of reads
# kept can be compared.
aggregate_counts_by_taxon <- function(counts, taxon) {
  counts <- as.data.frame(counts)
  taxon <- as.character(taxon)
  if (length(taxon) != nrow(counts)) {
    stop("aggregate_counts_by_taxon: 'taxon' must have one entry per feature row.")
  }

  # Drop the features unassigned at this rank, counting them for the caller.
  keep <- !is.na(taxon)
  n_dropped <- sum(!keep)
  counts <- counts[keep, , drop = FALSE]
  taxon <- taxon[keep]

  if (!nrow(counts)) {
    stop("No features carry a taxonomic assignment at the requested rank.")
  }

  # rowsum() sums rows by group in one pass; the result has one row per taxon.
  # na.rm so a stray NA count (e.g. from coercing a malformed cell) does not
  # poison a whole taxon's total.
  aggregated <- rowsum(counts, group = taxon, na.rm = TRUE)

  list(
    counts = as.data.frame(aggregated),
    n_features_used = sum(keep),
    n_features_dropped = n_dropped
  )
}


# ── Per-sample normalization ──────────────────────────────────────────────────

# Report samples whose total read count is zero.
# Such a sample carries no community information: its relative abundance would
# be 0/0, and normalize_abundance() refuses it. Step 06 drops these samples
# with a note, but before its feature cap (preprocessing.feat_to_keep). Step 08
# calls this function as a guard just before normalizing and stops the run if
# one got through: steps run out of order, or feat_to_keep < 1 removed every
# taxon a sample had reads in.
#
# Input:  data.frame/matrix, rows = samples, cols = features, raw counts
#         (feature columns only: no Sample/target/group/pta columns).
# Output: the row names of the empty samples (empty when none). A data.frame
#         without row names, as step 08 passes, gives row POSITIONS ("1",
#         "5") instead of sample IDs.
find_empty_samples <- function(abundance) {
  totals <- rowSums(as.matrix(abundance))
  rownames(abundance)[totals == 0]
}

# Correct raw counts for sequencing depth, one sample at a time.
#
# Why: read depth varies many-fold between samples and systematically between
# studies, so a model on raw counts can tell studies apart by depth instead of
# by biology. Every method except "none" first divides each sample's counts by
# its total (TSS, total-sum scaling), which gives relative abundances and
# removes depth exactly. A log then makes a doubling the same step for rare and
# abundant taxa. CLR (centred log-ratio) also subtracts the sample's mean
# log-abundance, giving log-ratios to that sample's "average taxon": the usual
# transform for sequencing data, which is compositional (the total is set by
# depth, not by the community, so only ratios between taxa carry information).
# CLR is taken on the proportions: on sparse raw counts the pseudocount would
# dominate the mean log-abundance and most of the depth effect would survive.
#
# Input:  abundance   - rows = samples, cols = features, raw counts.
#         method      - config preprocessing.normalization:
#                       "none"    raw counts, no depth correction
#                       "tss"     relative abundance
#                       "tss_log" log10(relative abundance + pseudocount),
#                                 the default
#                       "tss_clr" CLR (natural log) of the relative abundances
#         pseudocount - config preprocessing.pseudocount (default 1e-6): added
#                       before a log so zeros are defined. On the proportion
#                       scale and fixed: a value estimated from the data would
#                       depend on which samples are present.
#         totals      - what each sample is divided by. NULL (default) = its
#                       reads in this table, i.e. at the modelled level
#                       (preprocessing.relative_to: "level"). For "all_reads"
#                       the caller passes every read of the sample, counted
#                       before the aggregation to a rank dropped the reads not
#                       named there. Proportions then sum to the share of reads
#                       kept, not to 1, so a sample that lost most of its reads
#                       does not have every remaining taxon inflated. Still one
#                       number per sample, taken from that sample alone.
# Output: list(data = data.frame, same shape and names as the input;
#              library_sizes = what each sample was divided by, in row order).
# Called by step 08 on the training table: `data` replaces the raw counts in
# `tab`, from which step 09 builds the modelling task; step 19's SHAP export
# reports proportion = raw count / library_sizes. Called by step 18 on the
# aligned external counts, with the same settings. Step 08 also saves the
# settings in normalization.json, for preparing new data outside TabFlux.
normalize_abundance <- function(abundance,
                                method = c("tss_log", "none", "tss", "tss_clr"),
                                pseudocount = 1e-6,
                                totals = NULL) {
  method <- match.arg(method)
  # Counts must be numbers and never negative.
  mat <- as.matrix(abundance)
  if (!is.numeric(mat)) stop("normalize_abundance: abundance table must be numeric.")
  if (any(mat < 0, na.rm = TRUE)) stop("normalize_abundance: negative counts found.")

  # The divisor per sample: the row sums, or the given totals (see above).
  row_sums <- rowSums(mat)
  if (is.null(totals)) {
    library_sizes <- row_sums
  } else {
    library_sizes <- as.numeric(totals)
    if (length(library_sizes) != nrow(mat) || anyNA(library_sizes)) {
      stop("normalize_abundance: 'totals' needs one number per sample (row), with no missing value.")
    }
    # A total must count at least the reads in the row; a smaller one would
    # give proportions above 1, i.e. it is not the sample's total. (Tolerance
    # for rounding in tables that store decimal counts.)
    if (any(library_sizes < row_sums - 1e-8 * pmax(row_sums, 1))) {
      stop("normalize_abundance: a sample's total is smaller than the reads in its row; ",
           "'totals' must count every read of the sample.")
    }
    names(library_sizes) <- rownames(mat)
  }
  # A zero total would give 0/0 proportions (see find_empty_samples()).
  if (any(library_sizes == 0)) {
    stop("normalize_abundance: sample(s) with zero total reads: ",
         paste(rownames(mat)[library_sizes == 0], collapse = ", "),
         ". Drop them first (see find_empty_samples()).")
  }

  if (method == "none") {
    out <- mat
  } else {
    # TSS: divide every count by its sample's total -> relative abundance.
    proportions <- sweep(mat, 1, library_sizes, "/")

    if (method == "tss") {
      out <- proportions
    } else if (method == "tss_log") {
      out <- log10(proportions + pseudocount)
    } else { # tss_clr
      log_props <- log(proportions + pseudocount)
      # Subtract each sample's mean log-proportion (= divide by the sample's
      # geometric mean on the raw scale).
      out <- sweep(log_props, 1, rowMeans(log_props), "-")
    }
  }

  # Put the original sample/feature names back: the model and the SHAP export
  # match columns by name, so the output must carry exactly the input names.
  out <- as.data.frame(out)
  dimnames(out) <- dimnames(abundance)
  list(data = out, library_sizes = library_sizes)
}


# ── Aligning new data to the training feature space ───────────────────────────

# Put a new dataset (external test set, future samples) onto the features the
# model was trained on.
#
# Input:  abundance          - data.frame, rows = samples, cols = features, RAW
#                              counts, named like the training features (taxon
#                              names at the modelled rank, or sequence-derived
#                              ASV IDs); step 18 makes it with
#                              build_feature_matrix().
#         reference_features - the features of the TRAINING table as step 08
#                              normalized it: after step 06's feat_to_keep
#                              pre-filter (all of them at the default 1), before
#                              feature selection. That is norm_feat_cols (also
#                              saved as reference_features.csv), turned back
#                              into original names through feature_name_map
#                              (step 05).
# What it does:
#   * features in the reference but absent here  -> added as zero columns
#     (the model expects the column; no evidence means a zero count)
#   * features here but not in the reference     -> dropped
#     (the model has no coefficient/split for them, and they would only distort
#     the normalization denominator)
#   * columns reordered to match the reference exactly.
# Alignment runs BEFORE normalization, so TSS/CLR denominators cover the same
# features as in training, and BEFORE subsetting to the selected features, so
# the denominator does not depend on which features survived selection.
# Output: list(
#   data              - aligned raw counts (samples x reference features)
#   novel_features    - the dropped feature names
#   missing_features  - the reference features that were zero-filled
#   reads_total       - per sample: all its reads at the modelled level
#   reads_covered     - per sample: reads inside the reference features
#   pct_reads_covered - per sample: 100 * covered / total. A LOW VALUE IS A
#                       WARNING SIGN: the model sees only part of that
#                       sample's community and predicts on thin evidence.
# )
# Called once, in step 18: the aligned counts get the model's column names, go
# through normalize_abundance() and are predicted. The three read counters
# become QC columns of external_predictions.csv (reads_at_rank,
# reads_in_reference, pct_reads_in_reference).
align_features_to_reference <- function(abundance, reference_features) {
  abundance <- as.data.frame(abundance)
  reference_features <- as.character(reference_features)

  # Features new in this dataset, and training features it lacks.
  novel <- setdiff(names(abundance), reference_features)
  missing <- setdiff(reference_features, names(abundance))

  # Read bookkeeping for the QC: all reads, and the reads in features the
  # model knows (0 for every sample when nothing is shared).
  reads_total <- rowSums(as.matrix(abundance))
  shared <- intersect(names(abundance), reference_features)
  reads_covered <- if (length(shared)) {
    rowSums(as.matrix(abundance[, shared, drop = FALSE]))
  } else {
    stats::setNames(rep(0, nrow(abundance)), rownames(abundance))
  }

  # Keep the shared columns, add a zero column for every reference feature
  # this dataset never observed, then impose the reference column order.
  aligned <- abundance[, shared, drop = FALSE]
  for (feature in missing) {
    aligned[[feature]] <- 0
  }
  aligned <- aligned[, reference_features, drop = FALSE]

  list(
    data = aligned,
    novel_features = novel,
    missing_features = missing,
    reads_total = reads_total,
    reads_covered = reads_covered,
    # pmax(..., 1) avoids 0/0 for a sample with no reads at all: it gets 0%.
    # Step 18 notes every sample with no reads in the reference features and
    # leaves it unpredicted.
    pct_reads_covered = 100 * reads_covered / pmax(reads_total, 1)
  )
}
