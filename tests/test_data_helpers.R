# Tests for R/tabflux_data_helpers.R — plain R script, no test framework.
#
# Why: these functions decide what each feature column of the model is and
# what its values mean. A bug in them would mostly raise no error: the model
# would be built on the wrong taxa, or learn sequencing depth instead of
# biology. Each check runs a tiny table whose right answer is known by hand.
# Covered, by the step that uses the functions:
#   - step 05 (scripts/steps/05_import_data.R): ASV IDs from sequences (tests
#     1-2), taxon names from taxonomy strings or rank columns (3-4), ASV
#     labels for the figures (4b), counts summed per taxon (5);
#   - step 08 (08_normalize_abundances.R): correction for sequencing depth
#     (6, 6b);
#   - step 18 (18_external_test.R): the external test set, built with step
#     05's code (tests 1-5), lined up with the training taxa (7), then
#     normalized like the training data (6, 6b).
#
# Run from the repository root (needs base R and the digest package):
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

# Reached only when every check above has passed.
cat("\nAll data-helper tests passed.\n")
