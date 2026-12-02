# Helpers for preparing abundance tables before modeling: stable feature IDs,
# taxonomic aggregation, per-sample normalization, and alignment of a new
# dataset (e.g. an external test set) to the training feature space.
#
# Every function here is stateless: nothing is estimated on one set of samples
# and re-applied to another, so each sample is transformed on its own. The same
# code path therefore works for the training data, an external test set and any
# single sample that arrives later, and test samples cannot leak into training.
#
# Sourced by analysis/tabflux.qmd alongside the other R/tabflux_*_helpers.R files.
# Where each function is used in the notebook (chunk names in quotes):
#   "import"        – build_feature_matrix() calls taxon_assignments_at_rank()
#                     + aggregate_counts_by_taxon() when a rank is requested,
#                     or looks_like_sequences() + sequence_based_feature_ids()
#                     at ASV level. Same helper for the external test set.
#                     At ASV level it also keeps one taxonomy string per ASV
#                     (taxonomy_string_per_feature()), which
#                     feature_labels_with_taxonomy() turns into the figure
#                     labels ("ASV_... (f__...; g__...)").
#   "normalize"     – find_empty_samples() as a guard, then
#                     normalize_abundance() on the training table.
#   "external test" – align_features_to_reference(), then normalize_abundance()
#                     with the same method/pseudocount as training.
# tests/test_data_helpers.R exercises every function with tiny toy tables.


# ── Stable feature identifiers ────────────────────────────────────────────────

# Turn ASV nucleotide sequences into short, deterministic feature IDs.
#
# Why: IDs like "ASV_12" are numbered per dataset in input order, so the same
# name means a different organism in two independently processed datasets and
# joining on it silently matches unrelated features. The sequence is the only
# identity an ASV has, but too long for a column name.
#
# A hash (md5 here) is a fixed-length fingerprint computed from the text: the
# same sequence always gives the same fingerprint, and two different sequences
# almost never share one. So the ID is short and comes out the same in any
# dataset, with no coordination between them. Sequences are upper-cased and
# trimmed first, so "acgt" and "ACGT " give one ID.
#
# Input:  character vector of DNA sequences (one per feature), from the
#         'sequence' column of the taxa table or from feature names that are
#         themselves sequences (DADA2 style).
# Output: character vector like "ASV_3f9c1a8b0e2d" (12 hex chars of the md5).
#         12 hex chars = 48 bits: chance of any collision among ~400k sequences
#         is < 0.1%, and uniqueness is asserted anyway. These become the column
#         names of the modeling matrix (after sanitize_feature_names() in the
#         notebook) and are what an ASV-level external test set is aligned on.
sequence_based_feature_ids <- function(sequences, prefix = "ASV_", n_chars = 12L) {
  sequences <- toupper(trimws(as.character(sequences)))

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

# Decide whether feature names are nucleotide sequences (canonical DADA2 output
# uses the sequence itself as the name) rather than short IDs like "ASV_12".
#
# Input:  the feature_id column of the counts table.
# Output: one TRUE/FALSE for the whole vector — every name must be at least
#         min_length letters long and contain only A/C/G/T/U/N (either case).
#         50 is well below any real amplicon length, well above any ID.
# Used by build_feature_matrix() ("import" chunk) when the taxa table has no
# 'sequence' column, to decide whether the names can be hashed into stable IDs
# or must stay dataset-local labels.
looks_like_sequences <- function(x, min_length = 50L) {
  x <- as.character(x)
  all(nchar(x) >= min_length & grepl("^[ACGTUNacgtun]+$", x))
}


# ── Taxonomic aggregation ─────────────────────────────────────────────────────

# Position of each rank in a semicolon-delimited taxonomy string WITHOUT rank
# prefixes ("Bacteria;Pseudomonadota;Gammaproteobacteria;...").
# Field 1 is called "kingdom" here although SILVA labels it Domain
# (Bacteria/Archaea); the position is what matters. The names double as the
# accepted rank keys (dataset.tax_level minus "asv"), which both taxon_*
# functions below validate against.
taxonomy_rank_positions <- c(
  kingdom = 1L, phylum = 2L, class = 3L, order = 4L,
  family = 5L, genus = 6L, species = 7L
)

# The prefix that marks each rank in a PREFIXED taxonomy string
# ("d__Bacteria;p__Pseudomonadota;...;g__Luteimonas"), as QIIME 2, GTDB,
# MetaFlux, UNITE and Kraken2-based tables write them.
# Why prefixes beat positions: reference databases do not agree on how many
# ranks sit above the genus. SILVA 144 adds a kingdom after the domain
# (d__;k__;p__;...), PR2 has supergroup, division and subdivision
# (d__;sg__;dv__;sbd__;c__;...), and the gyrB reference starts with a bare gene
# tag ("gyrB" or "other"). Counted by position, the sixth field of those strings
# is the family or the order, not the genus. A prefix names its rank wherever
# the field sits.
# Only the ranks TabFlux can model are listed. Other prefixes (PR2's sg__, dv__,
# sbd__; MetaPhlAn's t__) and unprefixed fields (the gyrB gene tag) are never
# looked up. The kingdom also accepts the domain (d__): see taxonomy_field().
taxonomy_rank_prefixes <- c(
  kingdom = "k__", phylum = "p__", class = "c__", order = "o__",
  family = "f__", genus = "g__", species = "s__"
)

# Turn placeholder taxon labels into NA and strip QIIME rank prefixes.
#
# Why: "uncultured", "unassigned" or a bare "g__" are not taxa — they mean the
# classifier could not name the organism. Kept as names, every unnamed genus in
# the dataset would pool into one fake taxon "uncultured". They become NA here,
# which the aggregation step drops and reports. Real prefixed names
# ("g__Bacillus") keep the name itself.
#
# Input:  character vector of labels — one rank column of the taxa table, or
#         one field of a taxonomy string.
# Output: same length; NA for placeholders, otherwise the cleaned name.
# Called only from taxonomy_field() and taxon_assignments_at_rank().
# Placeholders are matched case-insensitively; extend the list if a new
# classifier or database introduces another "no name" label.
clean_taxon_labels <- function(x) {
  x <- trimws(as.character(x))
  # QIIME-style prefixes: "g__Bacillus" -> "Bacillus"; a bare "g__" -> "".
  x <- sub("^[a-zA-Z]__", "", x)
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
#   * The epithet only ("niveus"), as DADA2's addSpecies writes it and as the
#     cFMD loader stores it. The same epithet recurs in unrelated genera, so it
#     is paired with the genus: "Streptomyces niveus". Merging on the bare
#     epithet would pool unrelated organisms.
#   * The whole name ("Candida_haemuloni", "Bacteroides fragilis"), as MetaFlux,
#     UNITE, GTDB and Kraken2 write it. It is kept as it is: pairing it with the
#     genus again would give "Candida Candida_haemuloni".
# A cell holds the whole name when it starts with the genus followed by a space
# or an underscore. The comparison is case-sensitive, so the genus "Bacillus"
# never matches an epithet that happens to begin with "bacillus". Two
# decorations are ignored for this comparison only (the names themselves are
# never changed):
#   * SILVA 144's "--other" after a genus ("a clade that does not contain the
#     type of the genus"): MetaFlux writes g__Lactobacillus--other next to
#     s__Lactobacillus iners;
#   * a leading "Candidatus " (provisional names), which NCBI and Kraken2 put
#     on the species but not always on the genus: g__Filomicrobium next to
#     s__Candidatus Filomicrobium marinum.
# Whole names whose first word is another genus (NCBI keeps some species under
# a former genus: g__Halopseudomonas, s__Pseudomonas denitrificans) are still
# paired with the genus. The label is longer than needed but still unique, so
# no two taxa are merged.
#
# Input:  genus, species_cell – character vectors of the same length, already
#         cleaned by clean_taxon_labels() (NA = unassigned).
# Output: character vector of species names; NA where the genus or the species
#         cell is missing (an epithet without its genus names nothing).
# Called by taxon_from_taxonomy_string() and taxon_assignments_at_rank(), so the
# two input forms (taxonomy string, rank columns) build species the same way.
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
# Called only by taxon_from_taxonomy_string(), once per string.
taxonomy_field <- function(taxonomy_string, rank_key) {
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
    # start with d__ and have no k__, and the top rank is what "kingdom" has
    # always meant in TabFlux (see taxonomy_rank_positions).
    if (rank_key == "kingdom" && is.na(value)) value <- field_with("d__")
    return(value)
  }

  # By position. Fields are indexed strictly by POSITION. Removing empty fields
  # first would silently shift every deeper rank up one slot whenever a middle
  # rank is blank (e.g. "Bacteria;;Gammaproteobacteria"), aggregating counts
  # under the wrong taxon. An empty field at the requested rank simply means
  # "unassigned there" -> NA. A string too short to reach the rank -> NA.
  position <- taxonomy_rank_positions[[rank_key]]
  if (length(parts) < position) return(NA_character_)
  clean_taxon_labels(parts[[position]])
}

# Extract the taxon name at one rank from taxonomy strings.
#
# Input:  character vector of semicolon-delimited taxonomy strings, and a rank
#         key ("kingdom" ... "species"). Each string is read by its rank
#         prefixes when it has them, otherwise by position (taxonomy_field()).
# Output: character vector of taxon names; NA where the string does not name
#         that rank. For "species" the genus and the species field are combined
#         by species_from_genus_and_cell(): "<Genus> <epithet>" (e.g.
#         "Streptomyces niveus"), or the whole name when the field holds it.
# Called by taxon_assignments_at_rank() when the taxa table has no column for
# the REQUESTED rank, even if it has others: a table with a Genus but no Species
# column comes here at species level. Usually a legacy single-file layout with a
# trailing 'taxonomy' column (the shape of MetaFlux's asv_table.txt), or a
# three-file taxa table carrying only that string.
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

# Extract the taxon name at one rank from a taxon table.
#
# Input:  a data.frame from the three-file input layout. It may carry explicit
#         rank columns (Kingdom ... Species, as MetaFlux writes them), a
#         "taxonomy" string column, or both. Rank columns win: they are already
#         parsed and unambiguous.
# Output: character vector of taxon names (NA = unassigned at that rank), one
#         per row of the table. Species is "<Genus> <epithet>", or the whole
#         name when the Species column already holds it (see
#         species_from_genus_and_cell()). Row order
#         must match the counts table; the notebook lines the two up by
#         feature_id before calling build_feature_matrix(), which passes this
#         vector straight into aggregate_counts_by_taxon().
taxon_assignments_at_rank <- function(taxa_df, rank_key) {
  rank_key <- tolower(rank_key)
  if (!rank_key %in% names(taxonomy_rank_positions)) {
    stop("Unknown taxonomic rank: ", rank_key)
  }

  # Case-insensitive lookup of the rank columns so "Genus" and "genus" both work.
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

  # No rank columns: fall back to parsing the taxonomy string
  # (which applies clean_taxon_labels to each field itself).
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
#         ("import" chunk) receives it: a 'taxonomy' string column, rank columns
#         (Kingdom ... Species, as DADA2's assignTaxonomy writes them), or both.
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
# Called by build_feature_matrix() at ASV level only.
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
# deepest two ranks the classifier could name:
#   "ASV_a0b1f105f827 (f__Comamonadaceae; g__Variovorax)"
#   "ASV_2743823e7602 (o__Hyphomicrobiales--other; f__Rhizobiaceae)"   (named to family only)
# The deepest named rank differs from ASV to ASV, so the rank prefixes stay:
# they tell whether the last name is a genus, a family or an order.
# A field counts as named when clean_taxon_labels() keeps it, the same rule as
# for the aggregation: empty fields, bare prefixes ("g__", PR2's "sbd__") and
# placeholders ("g__uncultured", "Unassigned") are skipped. Strings without
# prefixes show their last two named fields as written ("Luteimonas;
# terricola").
# Input:  feature_ids      - the feature names, before sanitize_feature_names();
#         taxonomy_strings - one semicolon-delimited taxonomy per ID, same
#                            order (from taxonomy_string_per_feature()); NA
#                            allowed;
#         n_ranks          - how many of the deepest named ranks to show.
# Output: character vector of labels, same order as feature_ids;
#         "<ID> (unclassified)" when a string names no rank at all.
# Used by the "import" chunk to fill feature_name_map$feature_label, which the
# importance figures show on their axes.
feature_labels_with_taxonomy <- function(feature_ids, taxonomy_strings, n_ranks = 2L) {
  feature_ids <- as.character(feature_ids)
  taxonomy_strings <- as.character(taxonomy_strings)
  if (length(feature_ids) != length(taxonomy_strings)) {
    stop("feature_labels_with_taxonomy: one taxonomy string is needed per feature ID.")
  }

  # deepest_named(s): the last n_ranks named fields of one string, joined by "; ".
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

# Sum feature counts into taxon counts at one rank.
#
# Input:  counts    – data.frame/matrix, rows = features, cols = samples,
#                     raw integer counts.
#         taxon     – character vector, one taxon name per feature row (from
#                     taxon_assignments_at_rank); NA = unassigned.
# What it does: drops unassigned features — their reads are lost here, and the
#         caller reports how many — then sums the counts of all features
#         sharing a taxon name.
# Output: list(counts = data.frame rows = taxa, cols = samples;
#              n_features_used, n_features_dropped)
#         build_feature_matrix() ("import" chunk) turns `counts` into the
#         samples x taxa modeling matrix and uses the counters plus the read
#         totals for the "% of reads retained" message. The external test set
#         takes the same path, so both tables lose reads to "unassigned at this
#         rank" in exactly the same way, which keeps the two figures comparable.
aggregate_counts_by_taxon <- function(counts, taxon) {
  counts <- as.data.frame(counts)
  taxon <- as.character(taxon)
  if (length(taxon) != nrow(counts)) {
    stop("aggregate_counts_by_taxon: 'taxon' must have one entry per feature row.")
  }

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
# be 0/0. The notebook drops these with a message before calling
# normalize_abundance(), which refuses them outright.
#
# Input:  data.frame/matrix, rows = samples, cols = features, raw counts
#         (feature columns only — no Sample/target/group/pta columns).
# Output: character vector, the row names of the offending samples (empty when
#         none) — row POSITIONS ("1", "5") when the table has no row names, as
#         in the "normalize" chunk.
# Used in the "normalize" chunk as a guard that only fires if chunks were run
# out of order; the "pre-process" chunk already removes such samples.
find_empty_samples <- function(abundance) {
  totals <- rowSums(as.matrix(abundance))
  rownames(abundance)[totals == 0]
}

# Normalize raw counts for sequencing depth, one sample at a time.
#
# Input:  abundance – data.frame/matrix, rows = samples, cols = features,
#                     raw counts (the aggregated table from the import step).
#         method    – "none"    keep raw counts (no depth correction)
#                     "tss"     total-sum scaling: divide each sample's counts
#                               by that sample's total = relative abundance
#                     "tss_log" log10(relative abundance + pseudocount)  [default]
#                     "tss_clr" centred log-ratio on the relative abundances
#         pseudocount – small constant added before logs so zeros are defined.
#                     On the *proportion* scale, and fixed rather than estimated
#                     from the data: a data-derived value would depend on which
#                     samples are present and break the stateless rule above.
#         totals    – what each sample's counts are divided by. NULL (default)
#                     = the row sums: the sample's reads in this table, i.e. at
#                     the modelled level (config preprocessing.relative_to:
#                     "level"). With relative_to: "all_reads" the notebook
#                     passes one number per sample: every read of the sample,
#                     counted before the aggregation to a rank dropped the reads
#                     not named there. The proportions then sum to the share of
#                     reads kept instead of to 1, so a sample that lost most of
#                     its reads to "not named at this rank" no longer has every
#                     remaining taxon inflated. Still one number per sample,
#                     taken from that sample alone, so the stateless rule holds.
#
# Why TSS always comes first: dividing by the sample total removes sequencing
# depth exactly. Logs afterwards make a doubling the same size step for rare and
# abundant taxa alike. CLR (on the proportions) also subtracts each sample's
# mean log-abundance, giving log-ratios to that sample's "average taxon" — the
# usual transform for sequencing data, which is compositional: the total is set
# by depth, not by the community, so only ratios between taxa carry information.
# CLR on sparse raw *counts* is a trap: the pseudocount then dominates the
# geometric mean and most of the depth effect survives.
#
# Output: list(data = data.frame, same shape and dimnames as the input;
#              library_sizes = named numeric, what each sample was divided by
#              (its reads in the table, or the given totals): kept for QC and
#              for the SHAP export, which shows count / library size).
#
# Called twice in the notebook with the same method/pseudocount (both from
# config preprocessing.*): "normalize" chunk on the training table (the result
# replaces the raw counts in `tab`; library_sizes feed the depth report and the
# per-group depth comparison), and "external test" chunk on the aligned test
# counts. Method and pseudocount also go to normalization.json so a future
# sample can be transformed identically.
normalize_abundance <- function(abundance,
                                method = c("tss_log", "none", "tss", "tss_clr"),
                                pseudocount = 1e-6,
                                totals = NULL) {
  method <- match.arg(method)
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

# Reshape a new dataset (external test set, future samples) onto the feature
# space the model was trained on.
#
# Input:  abundance          – data.frame, rows = samples, cols = features,
#                              RAW counts, feature names on the same naming
#                              scheme as the reference (taxon names at the
#                              modeled rank, or sequence-derived ASV IDs).
#         reference_features – character vector: every feature of the TRAINING
#                              data at that rank, before feature selection.
#
# What it does:
#   * features in the reference but absent here  -> added as zero columns
#     (the model expects the column; no evidence means a zero count)
#   * features here but not in the reference     -> dropped
#     (the model has no coefficient/split for them, and they would only distort
#     the normalization denominator)
#   * columns reordered to match the reference exactly.
# Alignment runs BEFORE normalization, so TSS/CLR denominators cover the same
# feature space as in training, and BEFORE subsetting to the selected features,
# so the denominator does not depend on which features survived selection.
#
# Output: list(
#   data                 – aligned raw counts (samples x reference features)
#   novel_features       – dropped feature names
#   missing_features     – reference features that were zero-filled
#   reads_total          – per sample: raw reads before alignment
#   reads_covered        – per sample: reads falling inside the reference space
#   pct_reads_covered    – per sample: 100 * covered / total. LOW VALUES ARE A
#                          WARNING SIGN: the model then sees only part of that
#                          sample's community and predicts on thin evidence.
#                          Exported next to the predictions as QC.
# )
#
# Called once, in the notebook "external test" chunk. `abundance` comes from
# build_feature_matrix() on the test files; `reference_features` are the
# training feature names saved to reference_features.csv in the "normalize"
# chunk, translated back to original taxon names through feature_name_map. The
# aligned counts then get the model's sanitized column names, go through
# normalize_abundance(), and are predicted; the three read counters go into the
# per-sample QC table.
align_features_to_reference <- function(abundance, reference_features) {
  abundance <- as.data.frame(abundance)
  reference_features <- as.character(reference_features)

  novel <- setdiff(names(abundance), reference_features)
  missing <- setdiff(reference_features, names(abundance))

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
    # pmax(..., 1) avoids 0/0 for a sample with no reads at all; such samples
    # get 0% here and are flagged separately by the caller.
    pct_reads_covered = 100 * reads_covered / pmax(reads_total, 1)
  )
}
