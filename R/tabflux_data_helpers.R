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
#     external test set, then alignment and normalization; the last two
#     sections read and check the input files (step 05 and step 18);
#   - the multi-level wrapper (scripts/run_multi_tax_levels.R): the early
#     rank check, before any level runs.
#   Tests: Rscript tests/test_data_helpers.R (from the repository root).
# Main functions:
#   sequence_based_feature_ids()   ASV sequences -> stable IDs "ASV_<12 hex>"
#   looks_like_sequences()         are the feature names DNA sequences?
#   taxon_assignments_at_rank()    taxa table -> one taxon name per feature
#   count_features_named_per_rank() features named per rank (wrapper check)
#   no_taxon_at_rank_message()     why no feature is named at the rank
#   aggregate_counts_by_taxon()    feature counts -> taxon counts at one rank
#   taxonomy_string_per_feature()  taxa table -> one taxonomy string per ASV
#   feature_labels_with_taxonomy() ASV figure labels "<ID> (<last two ranks>)"
#   find_empty_samples()           samples with zero reads (step 08's guard)
#   normalize_abundance()          raw counts -> depth-corrected values
#   align_features_to_reference()  new dataset -> the training feature columns
#   read_id_table()                reads a table whose first column holds IDs
#                                  (steps 05 and 18)
#   stop_if_repeated_samples(), find_text_count_columns(),
#   find_repeated_metadata_ids(), find_missing_like_labels(),
#   find_case_variant_labels(), example_ids()
#                                  step 05's checks of the inputs
#   trim_class_labels()            spaces around class labels (steps 05, 18)
#   has_sequence_ids(), external_ids_in_training(), external_label_mismatches()
#                                  step 18's checks of the external test set
# Terms: ASV = amplicon sequence variant, one exact DNA sequence from a
#   denoiser such as DADA2. Rank prefix = the "g__" in "g__Bacillus", which
#   says which rank a taxonomy field holds.
#   cFMD = the curated Food Metagenomic Data, public food metagenomes
#   profiled with MetaPhlAn 4 into SGBs (species-level genome bins).
# Packages: base R, plus digest for the md5 hashes (called as digest::digest())
#   and data.table for read_id_table() and read_taxonomy_for_rank_check()
#   (data.table::fread()).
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

# Turn placeholder taxon labels into NA and strip rank prefixes.
#
# Why: "uncultured", "unassigned" or a bare "g__" are not taxa: they mean the
# classifier could not name the organism. Kept as names, every unnamed genus in
# the dataset would pool into one fake taxon "uncultured". As NA they are
# dropped (and counted) by aggregate_counts_by_taxon(). A real prefixed name
# keeps the name itself ("g__Bacillus" -> "Bacillus").
# Two prefix styles are stripped:
#   * one letter per rank ("g__Bacillus"), as QIIME 2 (SILVA 138 and later),
#     GTDB, MetaFlux, UNITE and Kraken2-based tables write them;
#   * a level number ("D_5__Bacillus"), as older QIIME 2 classifiers trained
#     on SILVA 132 write them (D_0__ = domain ... D_6__ = species). Without
#     this, every name would keep its "D_5__", and "D_5__uncultured" would not
#     be seen as a placeholder: unrelated unnamed genera of different
#     families would be summed into one fake taxon.
#
# Input:  labels: one rank column of the taxa table, or fields of taxonomy
#         strings.
# Output: same length; NA for placeholders, otherwise the cleaned name.
# Called by taxonomy_field(), taxon_assignments_at_rank() and
# feature_labels_with_taxonomy(). Placeholders are matched ignoring case;
# extend the list if a classifier or database uses another "no name" label.
clean_taxon_labels <- function(x) {
  x <- trimws(as.character(x))
  # Rank prefixes: "g__Bacillus" or "D_5__Bacillus" -> "Bacillus"; a bare
  # "g__" or "D_5__" -> "".
  x <- sub("^([a-zA-Z]|D_[0-9]+)__", "", x)
  # Placeholder = empty (e.g. what a bare prefix leaves) or a "no name" word.
  # "ambiguous_taxa" is the label SILVA 132 classifiers give a field they
  # could not decide on.
  placeholder <- !nzchar(x) | tolower(x) %in% c(
    "na", "nan", "null", "none", "unknown", "unclassified", "unassigned",
    "uncultured", "unidentified", "metagenome", "uncultured bacterium",
    "uncultured organism", "uncultured soil bacterium", "ambiguous_taxa"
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
#     kingdom ... field 7 the species (taxonomy_rank_positions). SILVA 132
#     strings ("D_0__Bacteria;...;D_5__Bacillus") are read this way too:
#     their level numbers are not rank letters, and D_0 ... D_6 are exactly
#     the seven positions. clean_taxon_labels() strips the "D_5__".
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

# Check that a rank column holds the rank its name says.
#
# Why: rank columns are read by their names, and clean_taxon_labels() then
# strips the prefix, so nothing else would see a column holding the wrong
# rank. This happens when a taxonomy string with an extra rank above the
# genus (SILVA 144's d__ and k__, Kraken2, PR2) is split into Kingdom ...
# Species columns by position: every column is then one rank off, the Genus
# column holds "f__Bacillaceae", and a family-level model would be reported
# as genus without a warning. The prefixes the values carry show the shift.
# Only one-letter prefixes ("f__") are read, the ones clean_taxon_labels()
# strips. Longer prefixes (PR2's "dv__", "sg__"), SILVA 132's level numbers
# ("D_5__") and values without a prefix are not checked.
# The run stops only when the values with another rank's prefix outnumber
# those with the right prefix AND make up more than half of all non-empty
# cells. Some tables fill a cell the classifier left empty with a higher rank
# ("f__Rhizobiaceae" among "g__" names, or among names without a prefix, in a
# Genus column); such a column is not shifted and is read as it is. In a
# shifted table nearly every cell carries the wrong prefix, so it still stops.
#
# Input:  values      - one rank column of the taxa table, as read;
#         column_name - the column's name as the user wrote it, for the
#                       message;
#         rank_key    - the rank the column stands for ("kingdom" ...
#                       "species"). The kingdom also accepts the domain (d__),
#                       as taxonomy_field() does.
# Output: nothing (invisible NULL) when the column is fine; otherwise the run
#         stops with a message naming the column, the prefix found and what
#         to change.
# Called by taxon_assignments_at_rank() on every rank column it reads (for
# species: the Genus and the Species column).
check_rank_column_prefixes <- function(values, column_name, rank_key) {
  # Keep the non-empty cells only: NA and "" say nothing about the rank.
  values <- trimws(as.character(values))
  values <- values[!is.na(values) & nzchar(values)]
  n_values <- length(values)

  # The one-letter prefix of each value that has one ("f__Bacillaceae" ->
  # "f"), lower-cased so "G__" counts as "g". Values without one are left out.
  has_prefix <- grepl("^[a-zA-Z]__", values)
  if (!any(has_prefix)) return(invisible(NULL))
  prefix_letters <- tolower(substr(values[has_prefix], 1, 1))

  # The letters that fit this rank: its own, plus "d" (domain) for the kingdom.
  expected_letter <- substr(taxonomy_rank_prefixes[[rank_key]], 1, 1)
  accepted_letters <- expected_letter
  if (rank_key == "kingdom") accepted_letters <- c(expected_letter, "d")

  n_prefixed <- length(prefix_letters)
  n_fitting <- sum(prefix_letters %in% accepted_letters)
  n_other <- n_prefixed - n_fitting
  # The column is read as it is when the right prefix is at least as common
  # as the wrong ones, or when the wrong ones are half of the non-empty cells
  # or fewer (a few fill-ins among names without a prefix).
  if (n_other <= n_fitting) return(invisible(NULL))
  if (n_other * 2 <= n_values) return(invisible(NULL))

  # Most values carry another rank's prefix: the columns look shifted. Name the
  # most common wrong prefix and, when it is one of the known ranks, its rank.
  other_letters <- prefix_letters[!prefix_letters %in% accepted_letters]
  letter_counts <- sort(table(other_letters), decreasing = TRUE)
  found_letter <- names(letter_counts)[1]
  rank_of_letter <- c(d = "domain", k = "kingdom", p = "phylum", c = "class",
                      o = "order", f = "family", g = "genus", s = "species")
  found_text <- paste0(found_letter, "__")
  if (found_letter %in% names(rank_of_letter)) {
    found_text <- paste0(found_text, " (", rank_of_letter[[found_letter]], ")")
  }
  stop(sprintf(paste0(
    "Column '%s' of the taxon table holds mostly values with ",
    "the prefix %s, not %s (%d of %d non-empty values). The rank columns ",
    "look shifted, e.g. after splitting a taxonomy string with an extra rank ",
    "above the genus into columns by position. Name each column after the rank ",
    "its prefixes show, or remove the rank columns and give a 'taxonomy' column ",
    "instead, which is read by its prefixes."),
    column_name, found_text, taxonomy_rank_prefixes[[rank_key]],
    as.integer(letter_counts[[1]]), n_values), call. = FALSE)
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
#         it (species_from_genus_and_cell()). Stops when a rank column holds
#         mostly another rank's prefix (check_rank_column_prefixes()).
# Called by build_feature_matrix() (steps 05 and 18) when counts are summed to
# a rank; the result goes straight into aggregate_counts_by_taxon().
taxon_assignments_at_rank <- function(taxa_df, rank_key) {
  rank_key <- tolower(rank_key)
  if (!rank_key %in% names(taxonomy_rank_positions)) {
    stop("Unknown taxonomic rank: ", rank_key)
  }

  # Case-insensitive lookup of the rank columns: "Genus" and "genus" both work.
  # find_col_name() gives the column's name as written (NULL if none), for
  # the messages; find_col() gives its values.
  find_col_name <- function(name) {
    hit <- which(tolower(names(taxa_df)) == tolower(name))
    if (length(hit)) names(taxa_df)[hit[1]] else NULL
  }
  find_col <- function(name) {
    col_name <- find_col_name(name)
    if (is.null(col_name)) NULL else taxa_df[[col_name]]
  }

  rank_col <- find_col(rank_key)

  if (!is.null(rank_col)) {
    if (rank_key == "species") {
      # The Species column holds the epithet (DADA2) or the whole name
      # (MetaFlux, UNITE, GTDB); species_from_genus_and_cell() handles both.
      # Either way the genus is needed, so a table without it stops here
      # with a clear message. (count_features_named_per_rank() recognises
      # this message by its words "but no 'Genus' column"; keep them.)
      genus_col <- find_col("genus")
      if (is.null(genus_col)) {
        stop("Taxon table has a 'Species' column but no 'Genus' column; ",
             "species names are built from both.")
      }
      # Both columns must hold their own rank: in shifted columns the Genus
      # column holds families and the Species column genera.
      check_rank_column_prefixes(genus_col, find_col_name("genus"), "genus")
      check_rank_column_prefixes(rank_col, find_col_name("species"), "species")
      return(species_from_genus_and_cell(clean_taxon_labels(genus_col),
                                         clean_taxon_labels(rank_col)))
    }
    # The column must hold the rank its name says (stops if it looks shifted).
    check_rank_column_prefixes(rank_col, find_col_name(rank_key), rank_key)
    return(clean_taxon_labels(rank_col))
  }

  # No column for this rank: read it from the taxonomy string instead
  # (taxonomy_field() cleans each field itself).
  # (count_features_named_per_rank() recognises the stop below by its words
  # "nor a 'taxonomy' column"; keep them.)
  tax_col <- find_col("taxonomy")
  if (is.null(tax_col)) {
    stop("Taxon table has neither a '", rank_key, "' column nor a 'taxonomy' column.")
  }
  taxon_from_taxonomy_string(tax_col, rank_key)
}

# ── Early rank check for the multi-level wrapper ──────────────────────────────
# The wrapper (scripts/run_multi_tax_levels.R) runs the levels listed in
# dataset.tax_level one after another and stops at the first that fails.
# Whether the input names any feature at a rank (e.g. species, which many
# 16S classifiers never reach) is otherwise first known in that level's
# step 05, after every earlier level has run in full. These two functions let
# the wrapper read the training taxonomy once and stop before any level runs.

# Read the training taxonomy, for the wrapper's early rank check.
#
# Input:  input_cfg    - the config's input section (input.counts_path,
#                        input.taxa_path, input.asv_path), input.source
#                        "files" only (the wrapper skips cFMD input);
#         project_root - the project folder: a relative path is read from
#                        it, as step 03 does (resolve_input_path()).
# What it does: three-file layout (counts_path + taxa_path set): reads the
#         whole taxon table with read_id_table(), as step 05 does. Single-file layout (asv_path):
#         reads the column names first, then only the column named
#         'taxonomy' (any case, as step 05 finds it), which keeps a large
#         count table quick to check.
# Output: the taxonomy as a data frame (rank columns and/or a 'taxonomy'
#         column, one row per feature), or NULL when there is nothing to
#         check here: no layout or both layouts set, a missing or unreadable
#         file, or a single table without a taxonomy column. Steps 03 and 05
#         stop with their own clear message in each of those cases, so a NULL
#         here only means "leave it to them".
# Needs data.table (fread(), as step 05). Called by the wrapper, which passes
# the result to count_features_named_per_rank().
read_taxonomy_for_rank_check <- function(input_cfg, project_root) {
  # One path from the config as text; "" when the key is missing or empty.
  config_text <- function(x) {
    if (is.null(x) || !length(x) || is.na(x[[1]])) return("")
    trimws(as.character(x[[1]]))
  }
  # A full path (starting with "/" or a drive letter such as "C:") stays as
  # written; a relative one counts from the project folder.
  full_path <- function(path) {
    if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(project_root, path)
  }

  counts_path <- config_text(input_cfg$counts_path)
  taxa_path <- config_text(input_cfg$taxa_path)
  asv_path <- config_text(input_cfg$asv_path)

  # Exactly one layout must be set, as step 03 requires; otherwise step 03
  # explains the problem, so there is nothing to check here.
  three_file_layout <- nzchar(counts_path) && nzchar(taxa_path)
  single_file_layout <- nzchar(asv_path)
  if (three_file_layout == single_file_layout) return(NULL)

  if (three_file_layout) {
    taxa_file <- full_path(taxa_path)
    if (!file.exists(taxa_file)) return(NULL)
    # read_id_table() is the reader step 05 uses for this file (first
    # column kept as text, a missing header found), so both see the same table.
    taxa_table <- tryCatch(
      read_id_table(taxa_file, showProgress = FALSE),
      error = function(e) NULL
    )
    if (is.null(taxa_table)) return(NULL)
    return(as.data.frame(taxa_table))
  }

  # Single table: find the taxonomy column from the column names alone
  # (nrows = 0 reads no data rows), then read that one column.
  asv_file <- full_path(asv_path)
  if (!file.exists(asv_file)) return(NULL)
  column_names <- tryCatch(
    names(data.table::fread(asv_file, nrows = 0, check.names = FALSE)),
    error = function(e) NULL
  )
  taxonomy_column <- column_names[tolower(column_names) == "taxonomy"]
  # No taxonomy column: step 05 stops at a rank with its own message.
  if (!length(taxonomy_column)) return(NULL)
  taxonomy_table <- tryCatch(
    data.table::fread(asv_file, select = taxonomy_column[1], check.names = FALSE,
                      showProgress = FALSE),
    error = function(e) NULL
  )
  if (is.null(taxonomy_table)) return(NULL)
  as.data.frame(taxonomy_table)
}

# Count the features the taxonomy names at each requested rank.
#
# Input:  taxa_df   - the taxonomy from read_taxonomy_for_rank_check();
#         rank_keys - the requested ranks in lowercase ("genus", "species").
# What it does: per rank, takes each feature's taxon name with
#         taxon_assignments_at_rank(), the function step 05 uses, and counts
#         the names that are not NA (placeholders such as "uncultured" or a
#         bare "s__" count as unnamed, as in step 05).
# Output: a named integer vector, one count per rank, e.g.
#         c(genus = 120L, species = 0L). A rank the table cannot give at all
#         (e.g. species from a DADA2 table without a Species column and
#         without a taxonomy string) stops with a message naming the rank and
#         dataset.tax_level, instead of failing later in that level's step 05.
#         Any other stop from taxon_assignments_at_rank() is passed on as it
#         is: rank columns that look shifted (check_rank_column_prefixes())
#         are there but mislabelled, so that message's own advice (rename
#         the columns, or give a 'taxonomy' column) is the right one, and
#         "remove the level" would only move the stop to the next rank.
# Called by the wrapper, which prints the counts and stops when one is 0.
count_features_named_per_rank <- function(taxa_df, rank_keys) {
  named_counts <- integer(0)
  for (rank_key in rank_keys) {
    taxon_names <- tryCatch(
      taxon_assignments_at_rank(taxa_df, rank_key),
      error = function(e) {
        original_message <- conditionMessage(e)
        # The two stops of taxon_assignments_at_rank() that mean "this rank
        # is not in the table": no column for it and no taxonomy string, or
        # a Species column without the Genus column it is built from. These
        # two texts are matched here, so keep them in step with that function.
        rank_missing <- grepl("nor a 'taxonomy' column", original_message, fixed = TRUE) ||
          grepl("but no 'Genus' column", original_message, fixed = TRUE)
        if (!rank_missing) {
          stop(original_message, call. = FALSE)
        }
        stop(sprintf(
          paste0("dataset.tax_level: the '%s' level cannot be read from the taxonomy (%s). ",
                 "Remove it from dataset.tax_level, or add that rank to the taxon table."),
          rank_key, original_message
        ), call. = FALSE)
      }
    )
    named_counts[[rank_key]] <- sum(!is.na(taxon_names))
  }
  named_counts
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
    # clean_taxon_labels() strips one-letter prefixes ("g__") and SILVA 132
    # level numbers ("D_5__"); PR2's longer ones ("sbd__") are stripped
    # first, so a bare "sbd__" is empty too.
    named <- fields[!is.na(clean_taxon_labels(sub("^[a-z]{1,3}__", "", fields)))]
    if (!length(named)) return("unclassified")
    paste(utils::tail(named, n_ranks), collapse = "; ")
  }
  ranks_shown <- vapply(taxonomy_strings, deepest_named, character(1), USE.NAMES = FALSE)
  paste0(feature_ids, " (", ranks_shown, ")")
}

# ── Summing counts per taxon ──────────────────────────────────────────────────

# Explain why no feature is named at the requested rank.
#
# Why: when not a single feature gets a name at the rank, the run cannot go
# on. Two causes are common, and they need different changes:
#   * the classifier never reached this rank (SINTAX on SILVA stops at the
#     genus, so a species level names nothing): choose a higher rank;
#   * the taxonomy strings are not split by ";" (MetaPhlAn and Kraken2 "mpa"
#     exports use "|"), so each string is read as one field: change the
#     separator.
# aggregate_counts_by_taxon() gets only the taxon names and cannot tell them
# apart; this function looks at the taxon table itself.
#
# Input:  taxa_df  - the taxa table build_feature_matrix() (step 05) received:
#                    rank columns and/or a 'taxonomy' string column;
#         rank_key - the requested rank ("kingdom" ... "species");
#         label    - "Training" or "External test", the table at fault.
# Output: one message text. Three cases, in the order taxon_assignments_at_rank()
#         reads the table:
#           1. a column for the rank exists (rank columns win): it holds only
#              empty cells or placeholders (for species: no row has both a
#              named Genus and a named Species cell); no taxonomy string was
#              read, so none is shown;
#           2. the strings were read and none contains ";": the separator;
#           3. the strings were read but none names the rank: choose a higher
#              rank.
#         Cases 2 and 3 show the longest string, which shows how deep the
#         naming of the table goes.
# Called by build_feature_matrix() in step 05 (training data) and, through it,
# step 18 (external test set), which stops with this text.
no_taxon_at_rank_message <- function(taxa_df, rank_key, label) {
  rank_key <- tolower(rank_key)
  column_names <- tolower(names(taxa_df))
  opening <- sprintf("%s data: none of the %d features is named at the '%s' rank.",
                     label, nrow(taxa_df), rank_key)
  choose_higher <- "Choose a higher rank, or remove this one, in dataset.tax_level."

  # Case 1: a rank column was read. For a single rank the column itself is
  # empty. For species, a name needs both a named Genus cell and a named
  # Species cell in the same row; usually the genera are there and only the
  # Species column is empty, so the message says what is missing (no row with
  # both) instead of blaming the Genus column.
  if (rank_key %in% column_names) {
    rank_column <- names(taxa_df)[match(rank_key, column_names)]
    if (rank_key == "species") {
      genus_column <- names(taxa_df)[match("genus", column_names)]
      reason <- sprintf(paste0(
        "No row of the taxon table has both a named '%s' cell and a named '%s' ",
        "cell, and a species name is built from both (empty cells and ",
        "placeholders such as 'uncultured' count as unnamed)."),
        genus_column, rank_column)
    } else {
      reason <- sprintf(paste0(
        "The '%s' column of the taxon table holds only empty cells or ",
        "placeholders (such as 'uncultured')."), rank_column)
    }
    return(paste0(opening, " ", reason, " ", choose_higher))
  }

  # Cases 2 and 3: the 'taxonomy' strings were read. Empty strings are left out.
  lineages <- as.character(taxa_df[[match("taxonomy", column_names)]])
  lineages <- lineages[!is.na(lineages) & nzchar(trimws(lineages))]
  if (!length(lineages)) {
    return(paste0(opening, " The 'taxonomy' column of the taxon table is empty for every feature."))
  }
  longest <- lineages[which.max(nchar(lineages))]
  example_text <- sprintf(" Longest taxonomy string: '%s'.", longest)

  # Case 2: no string contains ";", so none was split into ranks.
  if (!any(grepl(";", lineages, fixed = TRUE))) {
    reason <- paste0("No taxonomy string contains ';'. TabFlux splits the ranks on ';' ",
                     "(d__Bacteria;p__Bacillota;...;g__Bacillus): change the separator ",
                     "in the taxon table (MetaPhlAn and Kraken2 'mpa' exports use '|').")
    return(paste0(opening, " ", reason, example_text))
  }

  # Case 3: the strings are split, but none names this rank. Say which field
  # was looked for: the rank's prefix, or its position in strings without
  # prefixes (a species needs both the genus and the species field; the
  # kingdom also accepts the domain prefix d__, as taxonomy_field() does).
  if (rank_key == "species") {
    looked_for <- "a g__ and an s__ field, or fields 6 and 7 in strings without prefixes"
  } else if (rank_key == "kingdom") {
    looked_for <- sprintf("a k__ or d__ field, or field %d in strings without prefixes",
                          taxonomy_rank_positions[["kingdom"]])
  } else {
    looked_for <- sprintf("a %s field, or field %d in strings without prefixes",
                          taxonomy_rank_prefixes[[rank_key]], taxonomy_rank_positions[[rank_key]])
  }
  reason <- sprintf("No taxonomy string names this rank (looked for %s). %s",
                    looked_for, choose_higher)
  paste0(opening, " ", reason, example_text)
}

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
# with a note, and stops the run when its feature cap
# (preprocessing.feat_to_keep < 1) leaves a sample without reads. Step 08
# calls this function as a guard just before normalizing and stops the run if
# one got through anyway, which only happens when steps ran out of order.
#
# Input:  data.frame/matrix, rows = samples, cols = features, raw counts
#         (feature columns only: no Sample/target/group/pta columns).
# Output: the row names of the empty samples (empty when none). A data.frame
#         without row names, as step 08 passes, gives row POSITIONS ("1",
#         "5") instead of sample IDs; step 08 looks the sample IDs up.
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


# ── Reading and checking the input tables (steps 05 and 18) ──────────────────

# Read a table whose first column holds IDs: a count table (feature IDs, or
# sample IDs in a samples x features table), a taxon table (feature IDs) or
# a metadata table (sample IDs).
#
# Why: line 1 of these tables is always the column names, and the IDs are
# labels, not numbers. fread() guesses both, and guesses wrong when the
# sample names are numbers such as 001, 002, ...:
#   * the type of each column: an ID column of numbers would become integers,
#     and "001" would turn into 1, which then no longer matches "001" in the
#     other files. So column 1 is always read as text
#     (colClasses = list(character = 1)).
#   * whether line 1 is a header: when every name on line 1 looks like a
#     number, fread() takes it for data and names the columns V1, V2, ...
#     Only in that case (the names are exactly V1, V2, ...) is the file read
#     again with header = TRUE.
# header = TRUE is not used on the first read on purpose: R's write.table()
# with row names writes a header one field shorter than the data rows, and
# only fread()'s own guess reads such a file correctly.
#
# Input:  path - a .csv / .tsv / .txt file, gzipped or not;
#         ...  - further fread() arguments, passed to both reads (e.g.
#                showProgress; count tables add integer64 = "double", so very
#                large counts are read as ordinary numbers: the integer64
#                type would be misread, without an error, by rowsum() and
#                as.matrix() further on).
# Output: a data.table, column 1 as text, column names as in the file
#         (check.names = FALSE).
# Used by step 05 for input.meta_path, input.counts_path, input.taxa_path and
# input.asv_path, and by step 18 for input.test_counts_path,
# input.test_taxa_path and input.test_meta_path, so the training and the
# external files compare their IDs the same way.
read_id_table <- function(path, ...) {
  table_read <- data.table::fread(path, colClasses = list(character = 1),
                                  check.names = FALSE, ...)
  # Names V1, V2, ... in that exact order mean fread() found no header.
  default_names <- paste0("V", seq_len(ncol(table_read)))
  if (identical(names(table_read), default_names)) {
    table_read <- data.table::fread(path, header = TRUE, colClasses = list(character = 1),
                                    check.names = FALSE, ...)
  }
  table_read
}

# Stop when a sample name appears more than once in a count table.
#
# Why: a column pasted twice (a spreadsheet slip, a library merged twice)
# passes fread() without a warning. Later, when the table is turned so that
# samples become rows, R renames ALL row names once one of them repeats
# ("pea SRR1" -> "pea.SRR1", the copy "SRR1" -> "SRR1.1"). The samples then no
# longer match the metadata: the run either stops with a message that blames
# the sample IDs, or drops some samples without a word.
#
# Input:  sample_names: the sample names as read (column names of a features
#         x samples table, or the first column of a samples x features
#         table); where: the file and config key, for the message.
# Output: nothing; stops the run when a name repeats, naming up to 5 of them.
# Called by step 05 for each count-table layout (and, through
# build_feature_matrix(), by step 18 for the external test counts).
stop_if_repeated_samples <- function(sample_names, where) {
  sample_names <- as.character(sample_names)
  repeated <- unique(sample_names[duplicated(sample_names)])
  if (length(repeated)) {
    stop(sprintf(paste0(
      "Sample name(s) appear more than once in %s: %s. ",
      "Keep one column (or row) per sample."),
      where, paste(head(repeated, 5), collapse = ", ")), call. = FALSE)
  }
  invisible(NULL)
}

# Find the count columns that hold text instead of numbers.
#
# Why: every column of a count table after the first must hold the raw counts
# of one sample. A 'sequence' or 'taxonomy' column left in the file, or one
# cell such as "n.d.", makes fread() read that column as text, and the first
# sum over the table then stops with a bare R error that names neither the
# file nor the column. This finds those columns so the caller can name them.
# A column with no value at all (fread() reads it as logical NA, e.g. from a
# separator at the end of every line) is NOT text: it is a sample with no
# counts, and TabFlux accepts it (that sample simply has no reads).
#
# Input:  counts: a features x samples data frame (the feature IDs already
#         moved to the row names).
# Output: a named character vector: one element per text column, named by the
#         column, holding its first value that is not a number (e.g. "n.d.");
#         empty when every column is a number column.
# Called by build_feature_matrix() (step 05, and step 18 for the external
# test counts) before it sums anything. Step 18 also calls it directly on the
# external counts, before it builds the external table, for a message that
# names input.test_counts_path.
find_text_count_columns <- function(counts) {
  first_bad_values <- character(0)
  for (column_name in names(counts)) {
    values <- counts[[column_name]]
    holds_numbers <- is.numeric(values)
    holds_nothing <- all(is.na(values))
    if (!holds_numbers && !holds_nothing) {
      values_as_text <- as.character(values)
      not_a_number <- is.na(suppressWarnings(as.numeric(values_as_text))) & !is.na(values_as_text)
      first_bad_values[column_name] <- values_as_text[not_a_number][1]
    }
  }
  first_bad_values
}

# Find sample IDs listed more than once in the metadata, and those whose rows
# disagree.
#
# Why: a sheet that lists a sample twice (e.g. a first row "Diseased" and a
# later, corrected row "Healthy") would otherwise pass without a message, and
# the first row would decide the sample's class. When the repeated rows hold
# the same values in the columns TabFlux uses, the first row can be kept
# safely; when they differ, only the user knows which one is right.
#
# Input:  meta_ids: the sample IDs of the metadata (first column), in file
#         order, as text; meta_values: a data frame with the same rows in the
#         same order, holding only the columns that matter (outcome, group,
#         PTA); ids_with_counts: the sample names of the count table. A
#         repeated ID without counts is ignored: it is not used anyway (a
#         master sheet covering several runs may list such samples twice).
# Output: list(
#   repeated_ids - repeated IDs that have counts
#   conflicts    - one text per repeated ID and column whose values differ,
#                  e.g. "'S1' (health: Diseased / Healthy)". Values that
#                  differ only by leading/trailing spaces count as equal.
# )
# Called by step 05 before the samples of the two files are matched.
find_repeated_metadata_ids <- function(meta_ids, meta_values, ids_with_counts) {
  meta_ids <- as.character(meta_ids)
  is_repeat_with_counts <- duplicated(meta_ids) & meta_ids %in% ids_with_counts
  repeated_ids <- unique(meta_ids[is_repeat_with_counts])

  conflicts <- character(0)
  for (sample_id in repeated_ids) {
    rows_of_sample <- meta_ids == sample_id
    for (column_name in names(meta_values)) {
      # Leading and trailing spaces are ignored: step 05 trims them from the
      # outcome labels further down (trim_class_labels()), so "Healthy" and
      # "Healthy " end up as one class and are not a real disagreement. The
      # group and PTA columns are compared the same way, for one simple rule;
      # only the first row of the ID is kept in any case.
      values_as_text <- trimws(as.character(meta_values[rows_of_sample, column_name]))
      values <- unique(values_as_text)
      if (length(values) > 1) {
        conflicts <- c(conflicts, sprintf("'%s' (%s: %s)", sample_id, column_name,
                                          paste(values, collapse = " / ")))
      }
    }
  }
  list(repeated_ids = repeated_ids, conflicts = conflicts)
}

# Class labels that usually mean "missing".
#
# Why: only an empty cell or NA counts as a missing class label. Spellings
# such as "N/A" or "unknown" are kept as classes: a binary health column with
# a few "unknown" cells becomes a three-class task, and the model learns to
# predict "unknown". The list holds the common spreadsheet spellings plus the
# missing-value terms of the INSDC / NCBI BioSample sheets, which public
# microbiome metadata often uses. Matched ignoring case.
#
# Input:  labels: the distinct class labels (text).
# Output: the labels that look like a missing value, as written.
# Called by step 05, which warns and keeps the samples.
find_missing_like_labels <- function(labels) {
  missing_words <- c("na", "n/a", "nan", "null", "none", "unknown", "-", "?",
                     "missing", "not applicable", "not collected",
                     "not provided", "restricted access")
  labels <- as.character(labels)
  labels[tolower(labels) %in% missing_words]
}

# Class labels that differ from another label only in upper/lower case.
#
# Why: "Healthy" and "healthy" are two different classes for R. They are
# most likely one class written two ways, and the smaller spelling is then
# dropped by the class-size filter (step 06) with its samples. Every member of
# such a group is returned, not only the second one, so the message can name
# them all.
#
# Input:  labels: the distinct class labels (text).
# Output: the labels that share their lower-case form with another label.
# Called by step 05, which warns and keeps the labels as they are.
find_case_variant_labels <- function(labels) {
  labels <- as.character(labels)
  lower_case <- tolower(labels)
  repeated_lower_case <- lower_case[duplicated(lower_case)]
  labels[lower_case %in% repeated_lower_case]
}

# Remove the spaces at either end of text class labels.
#
# Why: a label written "Healthy " (often from a quoted spreadsheet cell) is
# a different class from "Healthy" for R. Both the training outcome and the
# external labels must be trimmed the same way: if only one side were
# trimmed, a "Healthy " written in both files would no longer match, and
# the external samples would silently lose their scores. Spaces inside a
# label ("Not sick") are kept.
#
# Input:  labels: the class labels as read from the metadata (text; NA for
#         a missing label).
# Output: list(
#   labels    - the labels without spaces at either end (NA stays NA),
#   n_trimmed - how many cells changed, for the caller's note
# )
# Called by step 05 for the training outcome (text outcomes only; number
# codes are left as they are) and by step 18 for the external labels.
trim_class_labels <- function(labels) {
  labels_as_read <- as.character(labels)
  labels_trimmed <- trimws(labels_as_read)
  n_trimmed <- sum(!is.na(labels_trimmed) & labels_trimmed != labels_as_read)
  list(labels = labels_trimmed, n_trimmed = n_trimmed)
}

# A few IDs as examples for a message, each cut to a readable length.
#
# Why: messages about samples that do not match should show what the IDs look
# like (row numbers, "001" against "1", "-" against "_"). Sample names can be
# long (e.g. a whole DNA sequence), so each is cut.
#
# Input:  ids: the IDs; n: how many to show; max_chars: longest shown part.
# Output: one text, e.g. "S1, S2, S3".
# Called by step 05 for the sample-matching note and stop, and by
# build_feature_matrix() to show a count cell that is not a number.
example_ids <- function(ids, n = 3L, max_chars = 30L) {
  shown <- substr(as.character(head(ids, n)), 1, max_chars)
  paste(shown, collapse = ", ")
}


# ── External test set: checks of its files (step 18) ─────────────────────────
# Step 18 reads the input.test_* files only at the end of a run, after all
# training (with read_id_table(), above). These helpers turn the usual
# mistakes in them into messages that name the cause, instead of an R error
# after the training. A text column in the external counts is found by
# find_text_count_columns(), above, as for the training counts.

# Will build_feature_matrix() (step 05) name these features by their sequence?
#
# Why: at ASV level an external ASV can only be matched to a training ASV
# through its sequence (IDs like "ASV_12" are numbered per dataset).
# build_feature_matrix() takes the sequence from a 'sequence' column of the
# taxon table, or uses the feature IDs themselves when they are sequences
# (DADA2 and MetaFlux tables). This test applies the same two rules, so step
# 18 refuses exactly the tables that cannot be matched.
# Input:  taxa_info   - the taxon table (data frame), or NULL when there is none;
#         feature_ids - the feature IDs of the counts table (its first column).
# Output: TRUE or FALSE.
# Used by step 18 before it builds the external table at ASV level.
has_sequence_ids <- function(taxa_info, feature_ids) {
  has_sequence_column <- !is.null(taxa_info) && any(tolower(names(taxa_info)) == "sequence")
  has_sequence_column || looks_like_sequences(feature_ids)
}

# External samples whose ID is also a sample the final models were fit on.
#
# Why: an external test set is meant to be independent. A sample that was
# also in the training data was seen by the models, so its external score is
# not a test. Two datasets can also reuse a name (S1, Sample_1) for different
# samples, so step 18 only warns and drops nothing.
# Input:  external_ids  - the external sample names;
#         train_row_ids - the row ids of task_train (step 09): the samples the
#                         final models were fit on. Internal test samples
#                         (evaluation.test_split) are not among them;
#         sample_lookup - data.frame(row_id, Sample) from step 09, which turns
#                         row ids into sample names.
# Output: the external IDs that are also training sample names, in the
#         external order (character(0) when none).
# Used by step 18, which warns when this is not empty.
external_ids_in_training <- function(external_ids, train_row_ids, sample_lookup) {
  train_positions <- match(train_row_ids, sample_lookup$row_id)
  train_sample_ids <- as.character(sample_lookup$Sample[train_positions])
  intersect(as.character(external_ids), train_sample_ids)
}

# External labels that are not a training class.
#
# Why: only samples whose label is exactly a training class are scored; any
# other label makes the sample prediction-only. That is right for controls or
# an extra condition, but a spelling difference ("diseased" for "Diseased")
# would silently cost every external metric.
# Input:  labels       - the external labels (NA for samples without one);
#         class_levels - the training classes.
# Output: list(
#   other_counts - how many samples carry each label that is not a class
#                  (a named integer vector; blanks and NA left out),
#   near_match   - those of them that equal a class once upper/lower case
#                  and spaces at either end are ignored
# )
# Used by step 18: a note lists other_counts, a warning names near_match.
external_label_mismatches <- function(labels, class_levels) {
  labels <- as.character(labels)
  found_labels <- unique(labels[!is.na(labels)])
  other_labels <- setdiff(found_labels, c(class_levels, ""))
  # One count per label, in the order the labels first appear.
  other_counts <- vapply(other_labels, function(x) sum(labels == x, na.rm = TRUE), integer(1))
  # Compare both sides in lower case and without spaces at either end.
  simplified_classes <- tolower(trimws(class_levels))
  near_match <- other_labels[tolower(trimws(other_labels)) %in% simplified_classes]
  list(other_counts = other_counts, near_match = near_match)
}
