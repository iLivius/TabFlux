# Unit tests for R/tabflux_data_helpers.R — plain script, no test framework.
# Run from the repository root:  Rscript tests/test_data_helpers.R
# Every test stops the script on failure, so a clean run prints only PASS lines.
# These cover the properties the analysis depends on: stable sequence-derived
# feature IDs, taxonomy parsing (by rank prefix when a string has prefixes,
# strictly by position when it has none), placeholder cleaning, the ASV labels
# of the figures (ID + last two named ranks),
# that every TSS-based normalization gives the same result whatever the
# sequencing depth, and feature alignment.
source(file.path("R", "tabflux_data_helpers.R"))

# Tiny assertion helper: `cond` must be TRUE, otherwise stopifnot() aborts
# the script showing the failing expression; on success print the label.
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

# 1. sequence_based_feature_ids: deterministic, refuses duplicates
#    The notebook reads one counts table (merging several datasets happens
#    before TabFlux) and uses these IDs to line up the
#    EXTERNAL test set with the training features at ASV level ("external
#    test" chunk). So the same ASV sequence must always get the same ID
#    whatever a dataset's spelling (upper/lower case), and a table listing
#    one sequence twice must be caught: its counts would otherwise be split
#    over two identical columns.
ids1 <- sequence_based_feature_ids(c("ACGT", "TTTT"))
ok("hash deterministic", identical(ids1, sequence_based_feature_ids(c("acgt", "tttt"))))
ok("hash format", all(grepl("^ASV_[0-9a-f]{12}$", ids1)))
ok("duplicate sequences refused",
   inherits(try(sequence_based_feature_ids(c("ACGT", "acgt")), silent = TRUE), "try-error"))

# 2. looks_like_sequences: the notebook uses this to decide whether an input
#    table names its features by DNA sequence (then hash them, test 1) or by
#    an already-assigned ID. A wrong guess would either hash "ASV_1" or
#    leave 250-bp sequences as column names.
ok("detects sequences", looks_like_sequences(strrep("ACGT", 20)))
ok("rejects ASV ids", !looks_like_sequences(c("ASV_1", "ASV_2")))

# 3. taxon_from_taxonomy_string: species = genus + epithet; NA below depth;
#    strictly positional (an empty middle rank must NOT shift deeper ranks);
#    placeholder labels and QIIME prefixes cleaned per field.
#    These strings are what the aggregation step groups ASVs by, so a parsing
#    slip silently merges or splits taxa: if an empty phylum field shifted
#    the rest, "Gammaproteobacteria" would be filed as a phylum and every
#    level would be wrong for that study. Species is "Genus epithet" because
#    the bare epithet ("terricola") is shared across unrelated genera.
tx <- c("Bacteria;Pseudomonadota;Gamma;Lyso;Lysob;Luteimonas;terricola",
        "Bacteria;Actinomycetota;Actino;Micro;Microb;Salinibacterium",
        "Bacteria")
ok("genus extraction", identical(taxon_from_taxonomy_string(tx, "genus"),
                                 c("Luteimonas", "Salinibacterium", NA)))
ok("species = genus+epithet", identical(taxon_from_taxonomy_string(tx, "species"),
                                        c("Luteimonas terricola", NA, NA)))
tx_gap <- "Bacteria;;Gammaproteobacteria;Lysobacterales"
ok("empty middle rank stays positional",
   is.na(taxon_from_taxonomy_string(tx_gap, "phylum")) &&
   identical(taxon_from_taxonomy_string(tx_gap, "class"), "Gammaproteobacteria") &&
   identical(taxon_from_taxonomy_string(tx_gap, "order"), "Lysobacterales"))
tx_qiime <- "d__Bacteria;p__Pseudomonadota;c__Gamma;o__Lyso;f__Lysob;g__Luteimonas;s__"
ok("QIIME prefixes stripped", identical(taxon_from_taxonomy_string(tx_qiime, "genus"), "Luteimonas"))
ok("bare QIIME prefix = unassigned", is.na(taxon_from_taxonomy_string(tx_qiime, "species")))
ok("placeholders blocked", is.na(clean_taxon_labels("uncultured")) &&
                           is.na(clean_taxon_labels("Unassigned")) &&
                           identical(clean_taxon_labels("g__Bacillus"), "Bacillus"))

# 3b. Prefixed strings are read BY PREFIX, whatever the number of ranks.
#     Real strings as MetaFlux writes them. Databases disagree on the ranks
#     above the genus, so the sixth field is not always the genus: read by
#     position, SILVA 144's sixth field is the family, PR2's the order. Each
#     check below failed with the positional reader of TabFlux 1.6.0, which
#     filed every ASV under the wrong taxon without any warning.
silva144 <- "d__Bacteria;k__Pseudomonadati;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Pantoea"
pr2 <- "d__Eukaryota;sg__Amoebozoa;dv__Evosea-Evosea_X;c__Variosea;o__Variosea_X;f__Variosea_XX;g__Angulamoeba;s__Angulamoeba_microcystivorans"
gyrb <- "other;p__Bacillota;c__Bacilli;o__Lactobacillales;f__Lactobacillaceae;g__Weissella;s__Weissella_viridescens"
ok("SILVA 144 (extra kingdom rank): genus and family by prefix",
   identical(taxon_from_taxonomy_string(silva144, "genus"), "Pantoea") &&
   identical(taxon_from_taxonomy_string(silva144, "family"), "Enterobacteriaceae") &&
   identical(taxon_from_taxonomy_string(silva144, "kingdom"), "Pseudomonadati"))
ok("PR2 (supergroup, division): genus and class by prefix, no phylum",
   identical(taxon_from_taxonomy_string(pr2, "genus"), "Angulamoeba") &&
   identical(taxon_from_taxonomy_string(pr2, "class"), "Variosea") &&
   is.na(taxon_from_taxonomy_string(pr2, "phylum")))
ok("gyrB (bare gene tag first): genus by prefix, tag is not a kingdom",
   identical(taxon_from_taxonomy_string(gyrb, "genus"), "Weissella") &&
   is.na(taxon_from_taxonomy_string(gyrb, "kingdom")))
# The kingdom falls back to the domain when there is no k__ (SILVA 138, GTDB,
# PR2), so "kingdom" keeps meaning "the top rank", as it did by position.
ok("kingdom falls back to the domain",
   identical(taxon_from_taxonomy_string(pr2, "kingdom"), "Eukaryota"))
# An empty prefixed rank is unassigned and does not shift the others.
ok("bare middle prefix = unassigned, deeper ranks unaffected",
   is.na(taxon_from_taxonomy_string("d__Bacteria;p__Bacillota;c__;o__;f__;g__Bacillus", "class")) &&
   identical(taxon_from_taxonomy_string("d__Bacteria;p__Bacillota;c__;o__;f__;g__Bacillus", "genus"), "Bacillus"))

# 3c. Species: the epithet is paired with the genus, the whole name is kept.
#     MetaFlux, UNITE, GTDB and Kraken2 write the whole name in the species
#     slot; 1.6.0 pasted the genus in front of it again
#     ("Angulamoeba Angulamoeba_microcystivorans"). DADA2-style epithets
#     ("terricola", test 3) must still be paired with the genus. GTDB genus
#     names carry suffixes ("Bacillus_A"), which must not upset the comparison.
gtdb <- "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae_G;g__Bacillus_A;s__Bacillus_A cereus"
kraken <- "d__Eukaryota;k__Metazoa;p__Chordata;c__Mammalia;o__Primates;f__Hominidae;g__Homo;s__Homo sapiens"
ok("whole species names kept (PR2, gyrB, GTDB, Kraken2)", identical(
  taxon_from_taxonomy_string(c(pr2, gyrb, gtdb, kraken), "species"),
  c("Angulamoeba_microcystivorans", "Weissella_viridescens", "Bacillus_A cereus", "Homo sapiens")))
ok("prefixed epithet still paired with the genus", identical(
  taxon_from_taxonomy_string("d__Bacteria;p__P;c__C;o__O;f__F;g__Luteimonas;s__terricola", "species"),
  "Luteimonas terricola"))
# Decorations that must not hide a whole name: SILVA 144's "--other" on the
# genus (MetaFlux builds the binomial from the plain genus), and "Candidatus"
# on the species only (Kraken2). Both strings are copied from real output.
ok("SILVA --other genus and Candidatus species: whole name kept", identical(
  taxon_from_taxonomy_string(c(
    "d__Bacteria;k__Bacillati;p__Bacillota;c__Bacilli;o__Lactobacillales;f__Lactobacillaceae;g__Lactobacillus--other;s__Lactobacillus iners",
    "k__Bacteria;p__Pseudomonadota;c__Alphaproteobacteria;o__Hyphomicrobiales;f__Hyphomicrobiaceae;g__Filomicrobium;s__Candidatus Filomicrobium marinum"
  ), "species"),
  c("Lactobacillus iners", "Candidatus Filomicrobium marinum")))

# 4. taxon_assignments_at_rank: rank columns win; epithet paired with genus.
#    Some studies ship a parsed taxonomy table (Kingdom ... Species columns),
#    others only the semicolon string, some both. The parsed columns are the
#    trusted source when present; the string here deliberately disagrees
#    ("WRONG") to prove it is ignored. Row "c" has an epithet but no genus
#    and must come back NA, not "NA orphan".
taxa_df <- data.frame(
  feature_id = c("a", "b", "c"),
  Genus = c("Streptomyces", "Nocardia", NA),
  Species = c("niveus", NA, "orphan"),
  taxonomy = c("Bacteria;X;Y;Z;W;WRONG;wrongsp", "Bacteria;X", "Bacteria;X"),
  stringsAsFactors = FALSE
)
ok("rank column beats string", identical(taxon_assignments_at_rank(taxa_df, "genus"),
                                         c("Streptomyces", "Nocardia", NA)))
ok("species needs both parts", identical(taxon_assignments_at_rank(taxa_df, "species"),
                                         c("Streptomyces niveus", NA, NA)))
# string fallback when no rank columns
ok("string fallback", identical(
  taxon_assignments_at_rank(data.frame(taxonomy = tx), "phylum"),
  c("Pseudomonadota", "Actinomycetota", NA)))
# Rank columns follow the same species rule as strings (test 3c): MetaFlux's
# taxon_seq_table.txt and UNITE-based tables hold the whole name in Species.
taxa_whole <- data.frame(
  Genus = c("Candida", "Streptomyces", "Bacillus_A"),
  Species = c("Candida_haemuloni", "niveus", "Bacillus_A cereus"),
  stringsAsFactors = FALSE
)
ok("rank columns: whole name kept, epithet paired", identical(
  taxon_assignments_at_rank(taxa_whole, "species"),
  c("Candida_haemuloni", "Streptomyces niveus", "Bacillus_A cereus")))
ok("Species column without Genus column refused", inherits(try(
  taxon_assignments_at_rank(data.frame(Species = "niveus"), "species"), silent = TRUE), "try-error"))

# 4b. Figure labels at ASV level: the ID plus the last two named ranks.
#     An ASV ID names no organism, so the importance figures show
#     "ASV_... (f__...; g__...)". The two ranks must be the deepest NAMED ones:
#     an ASV named only to family (the field pea symbiont) shows order and
#     family; placeholders, bare prefixes and empty fields are skipped as in
#     the aggregation. First the string each label is read from:
#     taxonomy_string_per_feature() returns the 'taxonomy' column as it is, or
#     builds a prefixed string from rank columns (DADA2's assignTaxonomy table).
ranks_only <- data.frame(
  Kingdom = c("Bacteria", "Bacteria"),
  Family = c("Comamonadaceae", "f__Rhizobiaceae"),   # second cell already prefixed
  Genus = c("Variovorax", NA),
  stringsAsFactors = FALSE
)
ok("taxonomy string from rank columns: prefixed, NA left out", identical(
  taxonomy_string_per_feature(ranks_only),
  c("k__Bacteria;f__Comamonadaceae;g__Variovorax", "k__Bacteria;f__Rhizobiaceae")))
ok("taxonomy column used as it is when present", identical(
  taxonomy_string_per_feature(data.frame(Genus = "X", taxonomy = "d__Bacteria;g__Y")),
  "d__Bacteria;g__Y"))
ok("no rank columns and no taxonomy column: NULL",
   is.null(taxonomy_string_per_feature(data.frame(sequence = "ACGT"))))

label_strings <- c(
  "d__Bacteria;k__Pseudomonadati;p__Pseudomonadota;c__Gammaproteobacteria;o__Burkholderiales;f__Comamonadaceae;g__Variovorax",
  "d__Bacteria;k__Pseudomonadati;p__Pseudomonadota;c__Alphaproteobacteria;o__Hyphomicrobiales--other;f__Rhizobiaceae",
  "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Chitinophagales;f__Chitinophagaceae;g__uncultured;s__",
  "d__Eukaryota;sg__TSAR;dv__Stramenopiles;sbd__",
  "Bacteria;Pseudomonadota;Gammaproteobacteria;Lysobacterales;Lysobacteraceae;Luteimonas;terricola",
  "d__Bacteria;p__Actinomycetota;c__Actinomycetes;o__Mycobacteriales;f__Nocardiaceae;g__Rhodococcus--other",
  "d__Bacteria",
  NA,
  "Unassigned"
)
labels_out <- feature_labels_with_taxonomy(paste0("ASV_", 1:9), label_strings)
ok("label: ID + family and genus", labels_out[1] == "ASV_1 (f__Comamonadaceae; g__Variovorax)")
ok("label: named to family only -> order and family",
   labels_out[2] == "ASV_2 (o__Hyphomicrobiales--other; f__Rhizobiaceae)")
ok("label: placeholder genus and bare species skipped",
   labels_out[3] == "ASV_3 (o__Chitinophagales; f__Chitinophagaceae)")
ok("label: bare PR2 prefix (sbd__) skipped",
   labels_out[4] == "ASV_4 (sg__TSAR; dv__Stramenopiles)")
ok("label: string without prefixes shows its last two fields",
   labels_out[5] == "ASV_5 (Luteimonas; terricola)")
ok("label: SILVA '--other' genus kept as written",
   labels_out[6] == "ASV_6 (f__Nocardiaceae; g__Rhodococcus--other)")
ok("label: only one named rank -> one rank shown", labels_out[7] == "ASV_7 (d__Bacteria)")
ok("label: NA or a placeholder -> unclassified",
   identical(labels_out[8:9], c("ASV_8 (unclassified)", "ASV_9 (unclassified)")))
ok("label: one taxonomy string needed per ID", inherits(try(
  feature_labels_with_taxonomy(c("a", "b"), "d__Bacteria"), silent = TRUE), "try-error"))

# 5. aggregate_counts_by_taxon: sums by group, drops NA, preserves totals.
#    This is the step that turns the ASV table into a genus/family/... table
#    for the multi-level runs: rows 1 and 3 both belong to taxon "A" and are
#    summed per sample; the unassigned row (NA) is dropped and counted
#    (n_features_dropped) so the notebook can report the loss at that rank.
cnt <- data.frame(s1 = c(1, 2, 4, 8), s2 = c(0, 1, 0, 3))
agg <- aggregate_counts_by_taxon(cnt, c("A", "B", "A", NA))
ok("aggregation sums", identical(as.numeric(agg$counts["A", ]), c(5, 0)) &&
                       identical(as.numeric(agg$counts["B", ]), c(2, 1)))
ok("aggregation drop count", agg$n_features_dropped == 1)

# 6. normalize_abundance: core property — same composition at different depth
#    must give IDENTICAL rows after every TSS-based method.
#    Why it matters: studies are often sequenced to very different
#    depths, and an external test set to yet another. If depth leaked into
#    the features the classifier could learn "which study" instead of
#    the class label. Two samples with identical proportions, one 100x
#    deeper, are the minimal test of that. The remaining checks pin down
#    each method's definition (tss rows sum to 1, clr rows are centred,
#    "none" changes nothing) and that library sizes are kept for QC.
ab <- data.frame(t1 = c(10, 1000), t2 = c(30, 3000), t3 = c(60, 6000))
rownames(ab) <- c("shallow", "deep")   # deep = 100x the reads, same composition
for (m in c("tss", "tss_log", "tss_clr")) {
  nm <- normalize_abundance(ab, m)$data
  ok(paste("depth-invariance:", m), max(abs(as.numeric(nm[1, ]) - as.numeric(nm[2, ]))) < 1e-12)
}
ok("none is identity", identical(normalize_abundance(ab, "none")$data, ab))
ok("tss rows sum to 1", abs(sum(normalize_abundance(ab, "tss")$data[1, ]) - 1) < 1e-12)
ok("library sizes kept", identical(unname(normalize_abundance(ab, "tss")$library_sizes), c(100, 10000)))
# clr rows are centred (mean 0)
ok("clr centred", abs(mean(as.numeric(normalize_abundance(ab, "tss_clr")$data[1, ]))) < 1e-12)
# A sample with zero reads has no composition (0/0). The notebook finds these
# with find_empty_samples() and drops them; normalize_abundance() must refuse
# them rather than produce NaN rows that would train silently or crash later.
z <- rbind(ab, empty = c(0, 0, 0))
ok("empty sample detected", identical(find_empty_samples(z), "empty"))
ok("normalize refuses empty", inherits(try(normalize_abundance(z, "tss"), silent = TRUE), "try-error"))

# 6b. normalize_abundance(totals = ...): config preprocessing.relative_to
#     "all_reads". The totals are each sample's reads before the aggregation to
#     a rank, so they are at least the reads in the row. Here both samples kept
#     half their reads (totals 200 and 20,000 for rows of 100 and 10,000):
#     proportions must then sum to 0.5, depth must still cancel for every TSS
#     method, and a total below the reads in the row must be refused (it would
#     give proportions above 1). Without totals nothing changes.
ab_half <- normalize_abundance(ab, "tss", totals = c(200, 20000))
ok("totals: proportions are divided by the given totals",
   abs(sum(ab_half$data[1, ]) - 0.5) < 1e-12 &&
   identical(unname(ab_half$library_sizes), c(200, 20000)))
for (m in c("tss", "tss_log", "tss_clr")) {
  nm <- normalize_abundance(ab, m, totals = c(200, 20000))$data
  ok(paste("totals: depth-invariance:", m), max(abs(as.numeric(nm[1, ]) - as.numeric(nm[2, ]))) < 1e-12)
}
ok("totals smaller than the reads in the row are refused",
   inherits(try(normalize_abundance(ab, "tss", totals = c(50, 20000)), silent = TRUE), "try-error"))
ok("totals need one value per sample",
   inherits(try(normalize_abundance(ab, "tss", totals = 200), silent = TRUE), "try-error"))
ok("no totals = the row sums, as before",
   identical(normalize_abundance(ab, "tss_log")$data, normalize_abundance(ab, "tss_log", totals = NULL)$data))

# 7. align_features_to_reference: zero-fill, drop, order, coverage.
#    Used when the external test set (or any new sample) is pushed through a
#    trained model: its taxa must be laid out exactly like the training
#    columns A, B, C. Taxon D was never seen in training -> dropped; C is
#    absent here -> a zero column; column order fixed to the reference.
#    Coverage (share of a sample's reads inside the training feature space)
#    is exported next to the predictions as a warning sign: here half of
#    each sample's reads sit in the dropped taxon D, hence 50 %.
new <- data.frame(B = c(5, 0), D = c(5, 10), A = c(0, 10))   # D is novel; C missing
rownames(new) <- c("x", "y")
al <- align_features_to_reference(new, c("A", "B", "C"))
ok("aligned column order", identical(names(al$data), c("A", "B", "C")))
ok("novel dropped", identical(al$novel_features, "D"))
ok("missing zero-filled", identical(al$missing_features, "C") && all(al$data$C == 0))
ok("coverage math", identical(unname(al$pct_reads_covered), c(50, 50)))

cat("\nAll data-helper tests passed.\n")
