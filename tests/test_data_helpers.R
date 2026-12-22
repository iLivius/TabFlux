# Tests for R/tabflux_data_helpers.R — plain R script, no test framework.
#
# Why: these functions decide what each feature column of the model is and
# what its values mean. A bug in them would mostly raise no error: the model
# would be built on the wrong taxa, or learn sequencing depth instead of
# biology. Each check runs a tiny table whose right answer is known by hand.
# Covered, by the step that uses the functions:
#   - step 05 (scripts/steps/05_import_data.R): ASV IDs from sequences (tests
#     1-2), taxon names from taxonomy strings or rank columns (3-4), ASV
#     labels for the figures (4b), counts summed per taxon (5), the stop for
#     rank columns shifted by a rank (8), SILVA 132 level-number prefixes
#     (9), the message and the step 05 stop when no feature is named at
#     the rank (10);
#   - step 08 (08_normalize_abundances.R): correction for sequencing depth
#     (6, 6b);
#   - step 18 (18_external_test.R): the external test set, built with step
#     05's code (tests 1-5), lined up with the training taxa (7), then
#     normalized like the training data (6, 6b);
#   - steps 05 and 18, reading and checking the input tables: the shared
#     reader for tables with numbers as sample names (11), repeated sample
#     names (12), text in count columns (13), repeated metadata IDs (14),
#     doubtful class labels (15), spaces around class labels (16), example
#     IDs in the sample-matching messages (17);
#   - step 18 again, its checks of the external test set: its ASV IDs (18),
#     sample IDs shared with training (19) and near-miss labels (20);
#   - the multi-level wrapper (scripts/run_multi_tax_levels.R): the early
#     check that each requested rank names some feature (21).
#
# Run from the repository root (needs base R and the digest and data.table
# packages):
#   Rscript tests/test_data_helpers.R
# or in the TabFlux image, with nothing installed:
#   docker run --rm -v "$PWD:/work" ghcr.io/ilivius/tabflux:1.7.0 \
#     Rscript tests/test_data_helpers.R
# Result: one "PASS: <check>" line per check, then "All data-helper tests
# passed." (exit status 0). The first failure stops the script (exit status
# 1): a check that is FALSE gives 'Error in ok("<check>", ...) : cond is not
# TRUE'; a function that stops with its own error (or a missing digest
# package) prints that error, and the last PASS line shows where it stopped.
# Nothing is skipped. CI (.github/workflows/ci.yml) runs this file inside the
# image it has just built.

# Load the functions under test. The path is relative, so the script must
# start in the repository root.
source(file.path("R", "tabflux_data_helpers.R"))

# ok(label, cond): one check. Prints "PASS: <label>" when cond is TRUE;
# otherwise stopifnot() stops the script with the error described in the
# header. In the loops of tests 6 and 6b that error shows paste(..., m), not
# the method; the last PASS line tells where it stopped.
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

# 1. sequence_based_feature_ids(): an ASV sequence becomes "ASV_" + the first
#    12 characters (0-9, a-f) of its md5 hash (a fixed-length fingerprint
#    of the text). At ASV level step 18 matches the external test set to the
#    training features by these IDs, so one sequence must give one ID in any
#    dataset and in either letter case; step 18 recognises such IDs by this
#    exact pattern. A table listing one sequence twice (here "ACGT" and
#    "acgt") must be refused: its counts would be split over two identical
#    columns. try(..., silent = TRUE) catches the expected error without
#    printing it; inherits(..., "try-error") is then TRUE.
ids1 <- sequence_based_feature_ids(c("ACGT", "TTTT"))
ok("hash deterministic", identical(ids1, sequence_based_feature_ids(c("acgt", "tttt"))))
ok("hash format", all(grepl("^ASV_[0-9a-f]{12}$", ids1)))
ok("duplicate sequences refused",
   inherits(try(sequence_based_feature_ids(c("ACGT", "acgt")), silent = TRUE), "try-error"))

# 2. looks_like_sequences(): are the feature names DNA sequences (every name
#    50+ letters, only A/C/G/T/U/N) or short IDs? build_feature_matrix() in
#    step 05 asks at ASV level when the taxa table has no 'sequence' column.
#    The amplicon demo is such a case when run with tax_level: "asv" (its
#    config uses "genus"): step 05 reads the first column of its single
#    table (headed "sequence") as the feature IDs and passes on only the
#    'taxonomy' column as the taxa table. Sequences are then hashed (test 1).
#    A wrong answer would hash IDs such as "ASV_1", or keep 250-bp sequences
#    as column names.
ok("detects sequences", looks_like_sequences(strrep("ACGT", 20)))
ok("rejects ASV ids", !looks_like_sequences(c("ASV_1", "ASV_2")))

# 3. taxon_from_taxonomy_string(): strings without rank prefixes are read by
#    position (field 1 = kingdom ... field 6 = genus, field 7 = species); a
#    string too short to reach the requested rank gives NA (string 3 for the
#    genus; strings 2 and 3 for the species).
#    The names returned are what step 05 sums ASVs by, so a parsing slip
#    merges or splits taxa without an error. An empty field must stay in
#    place: if "Bacteria;;Gammaproteobacteria" lost its empty phylum field,
#    Gammaproteobacteria would become the phylum and every deeper rank would
#    be off by one. Species is "Genus epithet", because the same epithet
#    ("terricola") occurs in unrelated genera.
tx <- c("Bacteria;Pseudomonadota;Gamma;Lyso;Lysob;Luteimonas;terricola",
        "Bacteria;Actinomycetota;Actino;Micro;Microb;Salinibacterium",
        "Bacteria")
ok("genus extraction", identical(taxon_from_taxonomy_string(tx, "genus"),
                                 c("Luteimonas", "Salinibacterium", NA)))
ok("species = genus+epithet", identical(taxon_from_taxonomy_string(tx, "species"),
                                        c("Luteimonas terricola", NA, NA)))
# An empty phylum field: phylum NA, class and order still in their place.
tx_gap <- "Bacteria;;Gammaproteobacteria;Lysobacterales"
ok("empty middle rank stays positional",
   is.na(taxon_from_taxonomy_string(tx_gap, "phylum")) &&
   identical(taxon_from_taxonomy_string(tx_gap, "class"), "Gammaproteobacteria") &&
   identical(taxon_from_taxonomy_string(tx_gap, "order"), "Lysobacterales"))
# QIIME-style prefixes are removed; a bare "s__" means no species.
tx_qiime <- "d__Bacteria;p__Pseudomonadota;c__Gamma;o__Lyso;f__Lysob;g__Luteimonas;s__"
ok("QIIME prefixes stripped", identical(taxon_from_taxonomy_string(tx_qiime, "genus"), "Luteimonas"))
ok("bare QIIME prefix = unassigned", is.na(taxon_from_taxonomy_string(tx_qiime, "species")))
# clean_taxon_labels(): placeholders such as "uncultured" become NA, so
# unnamed genera are not pooled into one fake taxon; a real name loses only
# its prefix.
ok("placeholders blocked", is.na(clean_taxon_labels("uncultured")) &&
                           is.na(clean_taxon_labels("Unassigned")) &&
                           identical(clean_taxon_labels("g__Bacillus"), "Bacillus"))

# 3b. Strings with rank prefixes ("g__" = genus) are read by prefix, wherever
#     the field sits. Reference databases differ in the ranks above the genus:
#     the strings below, as MetaFlux writes them, come from SILVA 144 (an
#     extra k__ kingdom), PR2 (sg__ supergroup, dv__ division) and gyrB (a
#     bare gene tag first). Read by position, the sixth field of the SILVA 144
#     and PR2 strings is the family, not the genus, and the gyrB tag would be
#     taken as the kingdom, all without a warning.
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
# Without a k__ field (SILVA 138, GTDB, PR2) the kingdom is the domain (d__),
# so "kingdom" means the top rank, as field 1 does in unprefixed strings.
ok("kingdom falls back to the domain",
   identical(taxon_from_taxonomy_string(pr2, "kingdom"), "Eukaryota"))
# A bare prefix ("c__") means unassigned at that rank; deeper ranks are still
# read by their own prefix.
ok("bare middle prefix = unassigned, deeper ranks unaffected",
   is.na(taxon_from_taxonomy_string("d__Bacteria;p__Bacillota;c__;o__;f__;g__Bacillus", "class")) &&
   identical(taxon_from_taxonomy_string("d__Bacteria;p__Bacillota;c__;o__;f__;g__Bacillus", "genus"), "Bacillus"))

# 3c. Species names. MetaFlux, UNITE, GTDB and Kraken2 write the whole name
#     in the species field; it is kept as it is (pairing it with the genus
#     again would give "Angulamoeba Angulamoeba_microcystivorans"). A bare
#     epithet (DADA2 style: "terricola", test 3) is still paired with the
#     genus. The field counts as a whole name when it starts with the genus
#     followed by a space or "_"; GTDB genus suffixes ("Bacillus_A") must not
#     upset this comparison.
gtdb <- "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae_G;g__Bacillus_A;s__Bacillus_A cereus"
kraken <- "d__Eukaryota;k__Metazoa;p__Chordata;c__Mammalia;o__Primates;f__Hominidae;g__Homo;s__Homo sapiens"
ok("whole species names kept (PR2, gyrB, GTDB, Kraken2)", identical(
  taxon_from_taxonomy_string(c(pr2, gyrb, gtdb, kraken), "species"),
  c("Angulamoeba_microcystivorans", "Weissella_viridescens", "Bacillus_A cereus", "Homo sapiens")))
ok("prefixed epithet still paired with the genus", identical(
  taxon_from_taxonomy_string("d__Bacteria;p__P;c__C;o__O;f__F;g__Luteimonas;s__terricola", "species"),
  "Luteimonas terricola"))
# Two decorations must not hide a whole name: SILVA 144's "--other" on the
# genus (a clade that does not contain the type of the genus), as in
# g__Lactobacillus--other next to s__Lactobacillus iners, and "Candidatus"
# on the species only (Kraken2). Both strings are from real output.
ok("SILVA --other genus and Candidatus species: whole name kept", identical(
  taxon_from_taxonomy_string(c(
    "d__Bacteria;k__Bacillati;p__Bacillota;c__Bacilli;o__Lactobacillales;f__Lactobacillaceae;g__Lactobacillus--other;s__Lactobacillus iners",
    "k__Bacteria;p__Pseudomonadota;c__Alphaproteobacteria;o__Hyphomicrobiales;f__Hyphomicrobiaceae;g__Filomicrobium;s__Candidatus Filomicrobium marinum"
  ), "species"),
  c("Lactobacillus iners", "Candidatus Filomicrobium marinum")))

# 4. taxon_assignments_at_rank(): the taxa table may have rank columns
#    (Kingdom ... Species), a 'taxonomy' string, or both. A column for the
#    requested rank wins over the string: the string below says "WRONG" on
#    purpose and must be ignored. Row "c" has an epithet but no genus and
#    must give NA, not "NA orphan".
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
# No rank columns: the 'taxonomy' string is parsed instead (test 3).
ok("string fallback", identical(
  taxon_assignments_at_rank(data.frame(taxonomy = tx), "phylum"),
  c("Pseudomonadota", "Actinomycetota", NA)))
# A Species column follows the species rule of the strings (test 3c): whole
# names (MetaFlux's taxon_seq_table.txt, UNITE-based tables) are kept,
# epithets are paired with the genus. Without a Genus column the call stops.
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

# 4b. ASV labels for the figures. An ASV ID names no organism, so step 05
#     labels each ASV "<ID> (<last two named ranks>)", and step 19 shows
#     these labels on the importance figures. An ASV named only to family
#     (the Rhizobiaceae root symbiont of the field pea demo) shows order and
#     family; placeholders, bare prefixes and empty fields are skipped, as in
#     the aggregation. The checks start with taxonomy_string_per_feature(),
#     which gives the string each label is read from: the 'taxonomy' column
#     as it is, or a prefixed string built from rank columns (DADA2's
#     assignTaxonomy table).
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

# feature_labels_with_taxonomy() on nine strings, one case each (ASV_1 ...
# ASV_9 in the checks below).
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

# 5. aggregate_counts_by_taxon(): at a rank (genus, family, ...) step 05 sums
#    the counts of every ASV of a taxon. Rows 1 and 3 are both taxon "A" and
#    are summed per sample; the unassigned row (NA) is dropped and counted
#    (n_features_dropped), which step 05 reports ("... of ... features
#    assigned"). The external test set (step 18) goes through the same code.
cnt <- data.frame(s1 = c(1, 2, 4, 8), s2 = c(0, 1, 0, 3))
agg <- aggregate_counts_by_taxon(cnt, c("A", "B", "A", NA))
ok("aggregation sums", identical(as.numeric(agg$counts["A", ]), c(5, 0)) &&
                       identical(as.numeric(agg$counts["B", ]), c(2, 1)))
ok("aggregation drop count", agg$n_features_dropped == 1)

# 6. normalize_abundance(): the key property is depth invariance. Studies,
#    and an external test set, are often sequenced to very different depths;
#    if depth leaked into the features, a model could learn "which study"
#    instead of the class. So two samples with the same composition, one with
#    100x the reads, must give identical rows after every TSS-based method
#    (TSS, total-sum scaling: each count divided by the sample's total). The
#    other checks pin down each method ("none" changes nothing, tss rows sum
#    to 1, tss_clr rows have mean 0) and the library sizes returned (what
#    each sample was divided by; step 19's SHAP export uses them).
ab <- data.frame(t1 = c(10, 1000), t2 = c(30, 3000), t3 = c(60, 6000))
rownames(ab) <- c("shallow", "deep")   # deep = 100x the reads, same composition
for (m in c("tss", "tss_log", "tss_clr")) {
  nm <- normalize_abundance(ab, m)$data
  ok(paste("depth-invariance:", m), max(abs(as.numeric(nm[1, ]) - as.numeric(nm[2, ]))) < 1e-12)
}
ok("none is identity", identical(normalize_abundance(ab, "none")$data, ab))
ok("tss rows sum to 1", abs(sum(normalize_abundance(ab, "tss")$data[1, ]) - 1) < 1e-12)
ok("library sizes kept", identical(unname(normalize_abundance(ab, "tss")$library_sizes), c(100, 10000)))
# tss_clr (centred log-ratio): each row has mean 0.
ok("clr centred", abs(mean(as.numeric(normalize_abundance(ab, "tss_clr")$data[1, ]))) < 1e-12)
# A sample with zero reads has no composition (0/0). Step 06 drops such
# samples and step 08 stops if find_empty_samples() still finds one;
# normalize_abundance() must refuse them too, rather than return NaN rows.
z <- rbind(ab, empty = c(0, 0, 0))
ok("empty sample detected", identical(find_empty_samples(z), "empty"))
ok("normalize refuses empty", inherits(try(normalize_abundance(z, "tss"), silent = TRUE), "try-error"))

# 6b. normalize_abundance(totals = ...): with preprocessing.relative_to:
#     "all_reads", steps 08 and 18 divide each sample by all its reads,
#     counted by build_feature_matrix() before the reads not named at the
#     rank were dropped; a total is therefore at least the reads in the row.
#     Here both samples kept half their reads (totals 200 and 20,000 for rows
#     of 100 and 10,000): proportions must sum to 0.5 and depth must still
#     cancel. A total below the reads in its row (it would give proportions
#     above 1) or a wrong number of totals must be refused. Without totals
#     (relative_to: "level", the default) each row is divided by its own sum.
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

# 7. align_features_to_reference(): step 18 lays the external test set out
#    exactly like the training columns (every taxon before feature selection;
#    here A, B, C) before normalizing it. D was never seen in training ->
#    dropped; C is absent here -> a zero column; the column order follows the
#    reference. Coverage, the share of a sample's reads inside the training
#    taxa, is a warning sign written next to the predictions
#    (pct_reads_in_reference in metrics/external_predictions.csv): here half
#    of each sample's reads are in D, hence 50 %.
new <- data.frame(B = c(5, 0), D = c(5, 10), A = c(0, 10))   # D is novel; C missing
rownames(new) <- c("x", "y")
al <- align_features_to_reference(new, c("A", "B", "C"))
ok("aligned column order", identical(names(al$data), c("A", "B", "C")))
ok("novel dropped", identical(al$novel_features, "D"))
ok("missing zero-filled", identical(al$missing_features, "C") && all(al$data$C == 0))
ok("coverage math", identical(unname(al$pct_reads_covered), c(50, 50)))

# 8. check_rank_column_prefixes(), through taxon_assignments_at_rank(): rank
#    columns are read by their names, so a table whose columns are one rank
#    off would give a family-level model reported as genus. That happens when
#    a SILVA 144 string (d__ and k__) is split into Kingdom ... Species
#    columns by position: Kingdom holds d__, Phylum k__, ..., Genus f__ and
#    Species g__. The prefixes show it, and the run must stop naming the
#    column. Correctly named columns, a Kingdom column holding the domain
#    (d__), unprefixed columns and a Genus column with a few cells filled in
#    from the family must all still be read as before.
shifted <- data.frame(
  Kingdom = c("d__Bacteria", "d__Bacteria"),
  Phylum = c("k__Bacillati", "k__Pseudomonadati"),
  Family = c("o__Bacillales", "o__Enterobacterales"),
  Genus = c("f__Bacillaceae", "f__Enterobacteriaceae"),
  Species = c("g__Bacillus", "g__Pantoea"),
  stringsAsFactors = FALSE
)
shifted_genus <- try(taxon_assignments_at_rank(shifted, "genus"), silent = TRUE)
ok("shifted rank columns: genus stops and names the column and the prefix found",
   inherits(shifted_genus, "try-error") &&
   grepl("Column 'Genus'", shifted_genus, fixed = TRUE) &&
   grepl("f__ (family), not g__", shifted_genus, fixed = TRUE))
ok("shifted rank columns: species and phylum stop too",
   inherits(try(taxon_assignments_at_rank(shifted, "species"), silent = TRUE), "try-error") &&
   inherits(try(taxon_assignments_at_rank(shifted, "phylum"), silent = TRUE), "try-error"))
ok("Kingdom column holding the domain (d__) is accepted",
   identical(taxon_assignments_at_rank(shifted, "kingdom"), c("Bacteria", "Bacteria")))
named_right <- data.frame(
  Genus = c("g__Bacillus", "g__Pantoea", "g__Weissella", "f__Rhizobiaceae"),
  Species = c("s__Bacillus subtilis", "s__", NA, ""),
  stringsAsFactors = FALSE
)
ok("correct prefixes, and a minority of family fill-ins, are read as before",
   identical(taxon_assignments_at_rank(named_right, "genus"),
             c("Bacillus", "Pantoea", "Weissella", "Rhizobiaceae")) &&
   identical(taxon_assignments_at_rank(named_right, "species"),
             c("Bacillus subtilis", NA, NA, NA)))
# Genus names without a prefix, plus a few cells filled in from the family:
# the f__ values are the only prefixed ones, but they are a small minority of
# the cells, so the column is not shifted and is read as it is.
unprefixed_genus <- data.frame(
  Genus = c("Bacillus", "Pantoea", "Weissella", "Lactobacillus", "f__Rhizobiaceae"),
  stringsAsFactors = FALSE
)
ok("unprefixed genera with a few family fill-ins are read as before",
   identical(taxon_assignments_at_rank(unprefixed_genus, "genus"),
             c("Bacillus", "Pantoea", "Weissella", "Lactobacillus", "Rhizobiaceae")))

# 9. SILVA 132 strings, as older QIIME 2 classifiers write them: level numbers
#    D_0__ ... D_6__ instead of rank letters. They are read by position (D_0
#    to D_6 are the seven positions) and the "D_5__" must be stripped like a
#    "g__". Otherwise every name keeps its prefix, and "D_5__uncultured" in
#    two unrelated families is summed into one fake genus.
silva132 <- c(
  "D_0__Bacteria;D_1__Firmicutes;D_2__Bacilli;D_3__Bacillales;D_4__Bacillaceae;D_5__Bacillus",
  "D_0__Bacteria;D_1__Proteobacteria;D_2__Gammaproteobacteria;D_3__Betaproteobacteriales;D_4__Burkholderiaceae;D_5__uncultured",
  "D_0__Bacteria;D_1__Chloroflexi;D_2__Anaerolineae;D_3__SBR1031;D_4__A4b;D_5__uncultured",
  "D_0__Bacteria;D_1__Firmicutes;D_2__Clostridia;D_3__Clostridiales;D_4__Lachnospiraceae;D_5__Ambiguous_taxa"
)
ok("SILVA 132: genus prefix stripped, 'uncultured' and 'Ambiguous_taxa' unassigned",
   identical(taxon_from_taxonomy_string(silva132, "genus"), c("Bacillus", NA, NA, NA)))
ok("SILVA 132: family read at its position, prefix stripped",
   identical(taxon_from_taxonomy_string(silva132[2:3], "family"), c("Burkholderiaceae", "A4b")))
ok("SILVA 132: species from the genus and a whole-name species field",
   identical(taxon_from_taxonomy_string(
     "D_0__Bacteria;D_1__Firmicutes;D_2__Bacilli;D_3__Lactobacillales;D_4__Lactobacillaceae;D_5__Lactobacillus;D_6__Lactobacillus iners",
     "species"), "Lactobacillus iners"))
ok("SILVA 132: ASV label skips the unnamed genus",
   feature_labels_with_taxonomy("ASV_3", silva132[3]) == "ASV_3 (D_3__SBR1031; D_4__A4b)")

# 10. no_taxon_at_rank_message(): when no feature is named at the requested
#     rank, step 05 stops with this text. It must name the rank and the
#     table, and tell the two common causes apart: strings not split by ';'
#     (a '|' export) and a classifier that never reached the rank. A rank
#     column with only empty cells or placeholders must not get the ';' hint.
pipe_table <- data.frame(taxonomy = c("d__Bacteria|p__Bacillota|c__Bacilli|g__Bacillus", "d__Bacteria"))
pipe_message <- no_taxon_at_rank_message(pipe_table, "genus", "Training")
ok("no taxon at rank: '|' strings get the separator hint and the longest string",
   startsWith(pipe_message, "Training data: none of the 2 features is named at the 'genus' rank.") &&
   grepl("contains ';'", pipe_message, fixed = TRUE) &&
   grepl("d__Bacteria|p__Bacillota|c__Bacilli|g__Bacillus'", pipe_message, fixed = TRUE))
no_species_table <- data.frame(taxonomy = c(silva144, "d__Bacteria;p__Bacillota"))
no_species_message <- no_taxon_at_rank_message(no_species_table, "species", "External test")
ok("no taxon at rank: ';' strings without the rank get 'choose a higher rank'",
   startsWith(no_species_message, "External test data: none of the 2 features") &&
   grepl("g__ and an s__ field", no_species_message, fixed = TRUE) &&
   grepl("dataset.tax_level", no_species_message, fixed = TRUE) &&
   !grepl("contains ';'", no_species_message, fixed = TRUE))
empty_column_message <- no_taxon_at_rank_message(
  data.frame(Genus = c("g__", "uncultured"), taxonomy = c("x|y", "x|y")), "genus", "Training")
ok("no taxon at rank: an empty rank column is named, without the ';' hint",
   grepl("'Genus' column", empty_column_message, fixed = TRUE) &&
   !grepl("';'", empty_column_message, fixed = TRUE))
# Species from rank columns: the genera are named, only the Species column is
# empty. The message must not say the Genus column is empty; it says that no
# row has both a named Genus and a named Species cell.
genus_only_message <- no_taxon_at_rank_message(
  data.frame(Genus = c("g__Bacillus", "g__Lactobacillus"), Species = c(NA, "s__")),
  "species", "Training")
ok("no taxon at rank: species with named genera does not blame the Genus column",
   grepl("both a named 'Genus' cell and a named 'Species' cell", genus_only_message, fixed = TRUE) &&
   !grepl("hold only", genus_only_message, fixed = TRUE))
# Kingdom: the message lists the domain prefix d__ too, as it is read.
no_kingdom_message <- no_taxon_at_rank_message(
  data.frame(taxonomy = c(";p__Bacillota;c__Bacilli", ";p__Pseudomonadota")), "kingdom", "Training")
ok("no taxon at rank: kingdom lists both the k__ and the d__ prefix",
   grepl("a k__ or d__ field", no_kingdom_message, fixed = TRUE))

# The stop itself sits in build_feature_matrix() in step 05 (step 18 uses the
# same function). Read that one function out of the step file and run it on a
# toy table where no feature is named at the genus: it must stop with the
# message above, not with the shorter fallback of aggregate_counts_by_taxon().
# The function reads three objects of the R session that steps 03 and 05 make
# (aggregate_requested, tax_level_key, input_source); they are set here.
step05_expressions <- parse(file.path("scripts", "steps", "05_import_data.R"), keep.source = FALSE)
step05_env <- new.env()
for (expression in step05_expressions) {
  is_assignment <- is.call(expression) && identical(expression[[1]], as.name("<-"))
  if (is_assignment && identical(expression[[2]], as.name("build_feature_matrix"))) {
    eval(expression, envir = step05_env)
  }
}
step05_env$aggregate_requested <- TRUE
step05_env$tax_level_key <- "genus"
step05_env$input_source <- "files"
toy_counts <- data.frame(S1 = c(5, 3), S2 = c(0, 7))
toy_taxa <- data.frame(taxonomy = c("d__Bacteria|p__Bacillota|g__Bacillus", "d__Bacteria|p__Bacillota"))
step05_error <- try(step05_env$build_feature_matrix(toy_counts, c("f1", "f2"), toy_taxa, "Training"),
                    silent = TRUE)
ok("step 05: build_feature_matrix() stops with the no-taxon-at-rank message",
   inherits(step05_error, "try-error") &&
   grepl("Training data: none of the 2 features is named at the 'genus' rank.", step05_error, fixed = TRUE) &&
   grepl("contains ';'", step05_error, fixed = TRUE))

# 11. read_id_table(): the one reader for tables whose first column holds
#     IDs. Step 05 reads the training metadata, counts and taxon tables with
#     it, step 18 the external ones, so both sides compare IDs the same way.
#     Sample names that are numbers (001, 002, ...) must keep their header
#     and their leading zeros. fread()'s own guesses would take a header of
#     numbers for a data row (columns V1, V2, ...) and read an ID column of
#     numbers as integers ("001" -> 1); the samples would then no longer
#     match the metadata, and part of them or all would be lost. The files
#     are written to R's temporary folder (tempfile()) and removed at the end
#     of the test. Count tables are read as steps 05 and 18 read them, with
#     integer64 = "double".
#     (a) every sample name a number, feature IDs numbers too: checks that the
#         feature IDs keep their leading zeros and the counts stay numbers
#         (with a column of numbers below it, fread() happens to keep this
#         header on its own);
#     (a2) every sample name a number over text feature IDs (ASV_1, ASV_2),
#         the usual shape of an amplicon table: here fread() alone loses the
#         header, so this checks the second read with header = TRUE; the same
#         with a 'taxonomy' column at the end, as in the single-file layout;
#     (b) one text name among number names (a control "NC"): fread() keeps
#         the header, but the feature IDs must still stay text;
#     (c) a header one field short, as R's write.table() writes it with row
#         names: still read with fread()'s own header guess (an explicit
#         header = TRUE would take the first data row for the header);
#     (d) the amplicon demo's table (text sample names) reads exactly as with
#         a plain fread(), so the shipped run does not change;
#     (e) a metadata table with zero-padded sample IDs: the IDs stay text.
numeric_header_file <- tempfile(fileext = ".tsv")
writeLines(c("feature_id\t001\t002\t003",
             "001\t5\t0\t2",
             "002\t1\t7\t0"), numeric_header_file)
numeric_header_dt <- read_id_table(numeric_header_file, showProgress = FALSE,
                                   integer64 = "double")
ok("number sample names: line 1 stays the header",
   identical(names(numeric_header_dt), c("feature_id", "001", "002", "003")))
ok("number sample names: no data row lost", nrow(numeric_header_dt) == 2)
ok("number sample names: the counts below stay numbers",
   is.numeric(numeric_header_dt[["001"]]))
ok("number feature IDs keep their leading zeros",
   identical(numeric_header_dt[[1]], c("001", "002")))

text_ids_file <- tempfile(fileext = ".tsv")
writeLines(c("feature_id\t001\t002\t003",
             "ASV_1\t5\t0\t2",
             "ASV_2\t1\t7\t0"), text_ids_file)
text_ids_dt <- read_id_table(text_ids_file, showProgress = FALSE, integer64 = "double")
ok("number sample names over text feature IDs: line 1 stays the header",
   identical(names(text_ids_dt), c("feature_id", "001", "002", "003")))
ok("number sample names over text feature IDs: no data row lost",
   nrow(text_ids_dt) == 2)

single_file_table <- tempfile(fileext = ".tsv")
writeLines(c("feature_id\t001\t002\ttaxonomy",
             "ASV_1\t5\t0\tk__Bacteria; g__Bacillus",
             "ASV_2\t1\t7\tk__Bacteria; g__Lactobacillus"), single_file_table)
single_file_dt <- read_id_table(single_file_table, showProgress = FALSE, integer64 = "double")
ok("single-file layout with number sample names: header kept",
   identical(names(single_file_dt), c("feature_id", "001", "002", "taxonomy")))
ok("single-file layout with number sample names: no data row lost",
   nrow(single_file_dt) == 2)

mixed_header_file <- tempfile(fileext = ".tsv")
writeLines(c("feature_id\tNC\t001\t002",
             "001\t5\t0\t2",
             "002\t1\t7\t0"), mixed_header_file)
mixed_header_dt <- read_id_table(mixed_header_file, showProgress = FALSE, integer64 = "double")
ok("one text sample name: header kept",
   identical(names(mixed_header_dt), c("feature_id", "NC", "001", "002")))
ok("one text sample name: feature IDs stay text",
   identical(mixed_header_dt[[1]], c("001", "002")))

short_header_file <- tempfile(fileext = ".tsv")
short_header_counts <- data.frame(`001` = c(5, 1), `002` = c(0, 7),
                                  row.names = c("ASV_1", "ASV_2"), check.names = FALSE)
utils::write.table(short_header_counts, short_header_file, sep = "\t", quote = FALSE)
# fread() warns here that the header has one field fewer than the data
# rows and that it names the first column itself. That is exactly the
# write.table() layout under test, so the warning is expected and hidden.
short_header_dt <- suppressWarnings(read_id_table(short_header_file, showProgress = FALSE,
                                                  integer64 = "double"))
ok("short header: both data rows kept", nrow(short_header_dt) == 2)
ok("short header: feature IDs in column 1",
   identical(short_header_dt[[1]], c("ASV_1", "ASV_2")))
ok("short header: sample names kept",
   identical(names(short_header_dt)[2:3], c("001", "002")))

demo_table_file <- file.path("tests", "data", "metaflux_PRJNA562911", "asv_table_seqs.txt.gz")
ok("amplicon demo table reads as before",
   identical(read_id_table(demo_table_file, showProgress = FALSE, integer64 = "double"),
             data.table::fread(demo_table_file, check.names = FALSE, showProgress = FALSE,
                               integer64 = "double")))

numeric_meta_file <- tempfile(fileext = ".tsv")
writeLines(c("sample\thealth", "001\tHealthy", "002\tDiseased"), numeric_meta_file)
numeric_meta <- read_id_table(numeric_meta_file, showProgress = FALSE)
ok("metadata: zero-padded sample IDs stay text", identical(numeric_meta$sample, c("001", "002")))
unlink(c(numeric_header_file, text_ids_file, single_file_table, mixed_header_file,
         short_header_file, numeric_meta_file))

# 12. stop_if_repeated_samples(): a sample column given twice must stop the
#     run with its name. Otherwise R renames every sample when the table is
#     turned round, and the samples no longer match the metadata. Names that
#     differ only by a space or a dot are different samples and must pass.
repeat_error <- tryCatch(stop_if_repeated_samples(c("pea S1", "S2", "pea S1"), "counts.csv"),
                         error = function(e) conditionMessage(e))
ok("repeated sample name stops the run", is.character(repeat_error))
ok("the stop names the repeated sample and the file",
   grepl("pea S1", repeat_error, fixed = TRUE) && grepl("counts.csv", repeat_error, fixed = TRUE))
ok("distinct sample names pass",
   is.null(stop_if_repeated_samples(c("pea S1", "pea.S1", "S2"), "counts.csv")))

# 13. find_text_count_columns(): count columns that hold text (a 'taxonomy'
#     column left in the counts file, or one "n.d." cell) are found and named
#     with their first value that is not a number, so the run can stop with a
#     clear message instead of a bare R error. build_feature_matrix() (step
#     05) checks the training counts with it; step 18 checks the external
#     counts with it after removing a 'taxonomy' column. A column with no
#     value at all (a separator at the end of every line; read as missing
#     TRUE/FALSE values) is a sample with no counts, not text, and must not
#     be reported; neither must number columns.
counts_with_text <- data.frame(
  S1 = c(5, 0, 2),
  S2 = c("3", "n.d.", "1"),
  taxonomy = c("k__Bacteria", "k__Bacteria", "k__Archaea"),
  V5 = c(NA, NA, NA),
  stringsAsFactors = FALSE
)
text_columns <- find_text_count_columns(counts_with_text)
ok("text count columns found", identical(names(text_columns), c("S2", "taxonomy")))
ok("first bad value shown", identical(unname(text_columns), c("n.d.", "k__Bacteria")))
ok("number columns and an all-empty column give nothing",
   length(find_text_count_columns(counts_with_text[, c("S1", "V5")])) == 0)
ok("all-number table gives nothing",
   length(find_text_count_columns(data.frame(S1 = c(1, 2), S2 = c(0L, 4L)))) == 0)

# 14. find_repeated_metadata_ids(): a sample listed twice in the metadata.
#     S1 is listed twice with different classes: a conflict, named with the
#     column and both values. S2 is listed twice with the same values: no
#     conflict, but reported as repeated. S9 is listed twice with different
#     classes but has no counts, so it is ignored (it is not used anyway).
meta_ids_example <- c("S1", "S2", "S1", "S2", "S9", "S9", "S3")
meta_values_example <- data.frame(
  health = c("Diseased", "Healthy", "Healthy", "Healthy", "Healthy", "Diseased", "Healthy"),
  field = c("1", "2", "1", "2", "3", "3", "3"),
  stringsAsFactors = FALSE
)
repeated_example <- find_repeated_metadata_ids(meta_ids_example, meta_values_example,
                                               ids_with_counts = c("S1", "S2", "S3"))
ok("repeated IDs with counts found", identical(repeated_example$repeated_ids, c("S1", "S2")))
ok("conflicting rows named with column and values",
   identical(repeated_example$conflicts, "'S1' (health: Diseased / Healthy)"))
no_repeat_example <- find_repeated_metadata_ids(c("S1", "S2"), meta_values_example[1:2, ],
                                                ids_with_counts = c("S1", "S2"))
ok("no repeated ID, nothing reported",
   length(no_repeat_example$repeated_ids) == 0 && length(no_repeat_example$conflicts) == 0)
# A label that differs only by a trailing space ("Healthy " from a quoted
# spreadsheet cell) is the same class once step 05 trims it: no conflict.
spaced_values <- data.frame(health = c("Healthy", "Healthy "), stringsAsFactors = FALSE)
spaced_example <- find_repeated_metadata_ids(c("S1", "S1"), spaced_values, ids_with_counts = "S1")
ok("values that differ only by spaces are not a conflict",
   identical(spaced_example$repeated_ids, "S1") && length(spaced_example$conflicts) == 0)

# 15. find_missing_like_labels() and find_case_variant_labels(): class labels
#     that are probably slips. "N/A" and "unknown" usually mean missing;
#     "Healthy" and "healthy" are probably one class. Step 05 warns about
#     them and keeps them as they are. Every member of a case group is named.
#     Ordinary labels must not be reported.
example_labels <- c("Diseased", "Healthy", "healthy", "N/A", "unknown")
ok("missing-like labels found",
   identical(find_missing_like_labels(example_labels), c("N/A", "unknown")))
ok("case variants found, both spellings",
   identical(find_case_variant_labels(example_labels), c("Healthy", "healthy")))
ok("ordinary labels not reported",
   length(find_missing_like_labels(c("Diseased", "Healthy"))) == 0 &&
     length(find_case_variant_labels(c("Diseased", "Healthy"))) == 0)

# 16. trim_class_labels(): text class labels lose the spaces at either end,
#     and the number of changed cells is returned for the note. Step 05 trims
#     the training outcome and step 18 the external labels with it, so a
#     label written "Healthy " (often from a quoted spreadsheet cell) in
#     either file is the class "Healthy" in both. Spaces inside a label and
#     NA are left as they are.
trimmed_example <- trim_class_labels(c("Healthy ", " Diseased", "Healthy", "Not sick", NA))
ok("labels lose the spaces at either end only",
   identical(trimmed_example$labels, c("Healthy", "Diseased", "Healthy", "Not sick", NA)))
ok("changed cells counted (NA not counted)", identical(trimmed_example$n_trimmed, 2L))

# 17. example_ids(): the sample-matching note and stop of step 05 show at
#     most three IDs, each cut to 30 characters (a sample name can be a whole
#     DNA sequence).
long_id <- strrep("ACGT", 20)
ok("at most three examples", identical(example_ids(c("a", "b", "c", "d")), "a, b, c"))
ok("long IDs cut to 30 characters", identical(example_ids(long_id), substr(long_id, 1, 30)))

# 18. has_sequence_ids(): at ASV level step 18 accepts an external set only
#     when build_feature_matrix() will name its ASVs by sequence: a
#     'sequence' column in the taxon table, or feature IDs that are the
#     sequences themselves (DADA2 and MetaFlux tables, which have no such
#     column). IDs like ASV_1 without sequences must be refused.
seq_a <- strrep("ACGT", 15)
seq_b <- strrep("TTGA", 15)
ok("sequences as feature IDs, no taxon table", has_sequence_ids(NULL, c(seq_a, seq_b)))
ok("sequences as feature IDs, taxon table without a sequence column",
   has_sequence_ids(data.frame(taxonomy = c("x", "y")), c(seq_a, seq_b)))
ok("a 'Sequence' column (any case) is enough",
   has_sequence_ids(data.frame(Sequence = c(seq_a, seq_b)), c("ASV_1", "ASV_2")))
ok("numbered IDs without sequences are refused", !has_sequence_ids(NULL, c("ASV_1", "ASV_2")))

# 19. external_ids_in_training(): step 18 warns when an external sample has
#     the ID of a sample the final models were fit on. Those are the rows of
#     task_train; an internal test sample (evaluation.test_split) was not fit
#     on and must not be named. Here rows 1-4 are training, row 5 (S5) is an
#     internal test sample.
lookup <- data.frame(row_id = 1:5, Sample = c("S1", "S2", "S3", "S4", "S5"),
                     stringsAsFactors = FALSE)
shared_ids <- external_ids_in_training(c("X1", "S3", "S5", "S1"), 1:4, lookup)
ok("training IDs found, in the external order", identical(shared_ids, c("S3", "S1")))
ok("no shared ID gives an empty result",
   length(external_ids_in_training(c("X1", "X2"), 1:4, lookup)) == 0)

# 20. external_label_mismatches(): external labels that are not a training
#     class make their samples prediction-only. Step 18 lists them with their
#     sample counts, and warns about those that differ from a class only in
#     upper/lower case or spaces at either end. Blank labels and NA are not
#     listed. (Step 18 trims the labels first with trim_class_labels(), test
#     16, so in a run only the case differences are left to flag.)
ext_labels <- c("Diseased", "diseased", "diseased", "Healthy ", "Unknown", "", NA)
label_check <- external_label_mismatches(ext_labels, c("Diseased", "Healthy"))
ok("labels that are not a class, with sample counts",
   identical(label_check$other_counts,
             c(diseased = 2L, "Healthy " = 1L, Unknown = 1L)))
ok("case and space differences flagged, other labels not",
   identical(label_check$near_match, c("diseased", "Healthy ")))
ok("labels that all match give nothing to report",
   length(external_label_mismatches(c("Diseased", NA), c("Diseased", "Healthy"))$other_counts) == 0)

# 21. The multi-level wrapper's early rank check:
#     read_taxonomy_for_rank_check() reads the training taxonomy named in the
#     config's input section, and count_features_named_per_rank() counts the
#     features named at each requested rank. The wrapper stops before any
#     level runs when a count is 0. Without the check, a level list such as
#     [genus, species] on data classified only down to genus ran the whole
#     genus level and then stopped in the species level's step 05.
#     The toy files go to a temporary folder that stands in for the project
#     folder, so the relative paths are read from it as step 03 reads them.
project_dir <- tempfile("rank_check_project_")
dir.create(file.path(project_dir, "input"), recursive = TRUE)
# Three-file layout: a taxon table with rank columns, the Species column
# empty (a classifier that stops at genus); one genus is a placeholder.
utils::write.csv(data.frame(feature_id = c("f1", "f2", "f3"),
                            Genus = c("Bacillus", "uncultured", "Pantoea"),
                            Species = c("", "", ""), stringsAsFactors = FALSE),
                 file.path(project_dir, "input", "taxa.csv"), row.names = FALSE)
three_file_cfg <- list(counts_path = "input/counts.csv", taxa_path = "input/taxa.csv",
                       asv_path = "")
three_file_taxa <- read_taxonomy_for_rank_check(three_file_cfg, project_dir)
ok("rank check: the three-file taxon table is read from the project folder",
   is.data.frame(three_file_taxa) && nrow(three_file_taxa) == 3)
ok("rank check: genus counts named features only (a placeholder is unnamed); species 0",
   identical(count_features_named_per_rank(three_file_taxa, c("genus", "species")),
             c(genus = 2L, species = 0L)))
# Single-file layout: a features x samples table whose taxonomy column is
# named "Taxonomy" (any case counts, as in step 05). Only that column is read.
writeLines(c("id\tsample1\tsample2\tTaxonomy",
             "f1\t5\t0\td__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__",
             "f2\t1\t2\td__Bacteria;p__Bacillota;c__;o__;f__;g__;s__"),
           file.path(project_dir, "input", "asv.tsv"))
single_file_taxa <- read_taxonomy_for_rank_check(list(asv_path = "input/asv.tsv"), project_dir)
ok("rank check: the single table gives only its taxonomy column",
   is.data.frame(single_file_taxa) && identical(names(single_file_taxa), "Taxonomy") &&
     nrow(single_file_taxa) == 2)
ok("rank check: counts from taxonomy strings (phylum 2, genus 1, species 0)",
   identical(count_features_named_per_rank(single_file_taxa, c("phylum", "genus", "species")),
             c(phylum = 2L, genus = 1L, species = 0L)))
# Cases left to steps 03 and 05, which stop with their own message: NULL,
# so the wrapper skips the check and adds no new way to fail.
both_layouts_cfg <- list(counts_path = "input/counts.csv", taxa_path = "input/taxa.csv",
                         asv_path = "input/asv.tsv")
writeLines(c("sample\tf1\tf2", "s1\t1\t2"), file.path(project_dir, "input", "no_taxonomy.tsv"))
ok("rank check: skipped when both layouts are set",
   is.null(read_taxonomy_for_rank_check(both_layouts_cfg, project_dir)))
ok("rank check: skipped when no layout is set",
   is.null(read_taxonomy_for_rank_check(list(), project_dir)))
ok("rank check: skipped when the file is missing",
   is.null(read_taxonomy_for_rank_check(list(asv_path = "input/missing.tsv"), project_dir)))
ok("rank check: skipped for a single table without a taxonomy column",
   is.null(read_taxonomy_for_rank_check(list(asv_path = "input/no_taxonomy.tsv"), project_dir)))
# A rank the table cannot give at all (rank columns down to genus, no Species
# column, no taxonomy string, as in a DADA2 table without species): a stop
# naming the level and dataset.tax_level, not an R error from deep inside.
no_species_table <- data.frame(feature_id = "f1", Genus = "Bacillus", stringsAsFactors = FALSE)
no_species_error <- tryCatch(count_features_named_per_rank(no_species_table, "species"),
                             error = function(e) conditionMessage(e))
ok("rank check: a rank missing from the table stops with a message naming it and dataset.tax_level",
   is.character(no_species_error) && grepl("dataset.tax_level", no_species_error, fixed = TRUE) &&
     grepl("'species'", no_species_error, fixed = TRUE))
# Rank columns that look shifted (the table 'shifted' from test 8): the rank
# is there but mislabelled, so the early check must pass on test 8's message
# (rename the columns, or give a 'taxonomy' column) unchanged, without the
# "Remove it from dataset.tax_level" advice meant for a missing rank.
shifted_error <- tryCatch(count_features_named_per_rank(shifted, "genus"),
                          error = function(e) conditionMessage(e))
ok("rank check: shifted rank columns stop with the shifted-columns advice only",
   is.character(shifted_error) &&
     grepl("look shifted", shifted_error, fixed = TRUE) &&
     grepl("give a 'taxonomy' column instead", shifted_error, fixed = TRUE) &&
     !grepl("Remove it from dataset.tax_level", shifted_error, fixed = TRUE))

# Reached only when every check above has passed.
cat("\nAll data-helper tests passed.\n")
