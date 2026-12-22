# =============================================================================
# Tests for the cFMD input helpers (R/tabflux_cfmd_helpers.R)
# =============================================================================
# Why: with input.source = "cfmd" (the image's default config_cfmd_demo.yaml
#   and the case study config_cfmd_category.yaml), step 03 rewrites a public
#   cFMD release as TabFlux's three input files (counts, taxa, metadata).
#   cFMD's profile files changed layout between releases, and TabFlux must
#   read every layout. The four sections check:
#   1. cfmd_read_profile(): each profile layout seen up to cFMD v1.3.2;
#   2. cfmd_lineage_to_taxa(): MetaPhlAn 4 lineages -> taxa table, feature IDs;
#   3. optional, needs internet: the real release v1.3.2, two datasets;
#   4. cfmd_prepare_inputs() from the cache with GitHub unreachable, and its
#      report note, which must not show where the cache sits on the machine.
# Run from the repository root, in the tabflux-r environment:
#   Rscript tests/test_cfmd_helpers.R
# or in the image, on the copy of the code built into it (its working folder
#   /work); to test your checkout instead, add -v "$PWD:/work" after --rm:
#   docker run --rm ghcr.io/ilivius/tabflux:1.7.0 \
#     Rscript tests/test_cfmd_helpers.R
# Section 3 runs only with TABFLUX_CFMD_NETWORK_TESTS=1 set (docker: add
#   -e TABFLUX_CFMD_NETWORK_TESTS=1); skipped, it prints nothing (no SKIP
#   line). CI does not set it, so CI never runs section 3.
# Result: one "PASS: <check>" line per check, then "All cFMD-helper tests
#   passed." A failed check stops the script ("Error in ok(...) : cond is not
#   TRUE", exit status 1). Every file the tests write goes to R's temporary
#   folder, removed when R exits.
# =============================================================================

# data.table reads and writes the tables; jsonlite parses GitHub's file
# listing (section 3).
suppressMessages({ library(data.table); library(jsonlite) })
# report_note() and write_complete_file(), which the cFMD helpers call, live
# in the config helpers.
source(file.path("R", "tabflux_config_helpers.R"))
source(file.path("R", "tabflux_cfmd_helpers.R"))
# ok(): one check. Prints "PASS: <label>" when `cond` is TRUE, otherwise stops
# the script with an error.
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }
# Folder for every file the tests write (fixtures, i.e. small input files made
# for the tests, and the caches of sections 3 and 4), in R's temporary folder.
tmp <- file.path(tempdir(), "cfmd_fixtures"); dir.create(tmp, showWarnings = FALSE)

# Three MetaPhlAn 4 lineages, the row labels of a cFMD profile: one name per
# rank (k__ kingdom ... s__ species), then t__ = the code of the species-level
# genome bin (SGB). lin1 and lin2 are named species; lin3 is a bin known only
# by its codes (GGB = genus-level genome bin).
lin1 <- "k__Bacteria|p__Firmicutes|c__Bacilli|o__Lactobacillales|f__Streptococcaceae|g__Lactococcus|s__Lactococcus_lactis|t__SGB7985"
lin2 <- "k__Bacteria|p__Pseudomonadota|c__Gammaproteobacteria|o__Enterobacterales|f__Erwiniaceae|g__Pantoea|s__Pantoea_dispersa|t__SGB10172"
lin3 <- "k__Bacteria|p__Firmicutes|c__Bacilli|o__Lactobacillales|f__Lactobacillaceae|g__GGB1234|s__GGB1234_SGB5678|t__SGB5678"

# ── 1. profile variants ──────────────────────────────────────────────────────
# cfmd_read_profile() returns a `lineage` column plus one numeric column per
# sample, lineage rows only. Every layout below must give the same lineages.

# Write a small profile file in cFMD's layout and return its path. Rows: an
# optional line above the header (extra_top), the header (first cell `header`,
# then two sample columns), optional metadata rows, then lin1 and lin2 with
# relative abundances in percent (each sample sums to 100). Every fixture uses
# the sample names dsA__S1 and dsA__S2, so the tables can be compared.
write_profile <- function(path, header, extra_top = NULL, meta_rows = NULL) {
  lines <- c(extra_top,
             paste(c(header, "dsA__S1", "dsA__S2"), collapse = "\t"),
             meta_rows,
             paste(c(lin1, "60.5", "0.0"), collapse = "\t"),
             paste(c(lin2, "39.5", "100.0"), collapse = "\t"))
  writeLines(lines, path); path
}
# One fixture per layout seen in cFMD releases up to v1.3.2:
#   p_plain  first column named "sample" (most datasets)
#   p_clade  first column named "clade_name" (datasets added in v1.3.2)
#   p_meta   metadata rows under the header (profiles up to v1.3.0;
#            HeilCS_2018 still in v1.3.2)
#   p_130    an extra header line above the real one, first cell empty (v1.3.0)
p_plain <- write_profile(file.path(tmp, "dsA_taxonomic_profiles.tsv"), "sample")
p_clade <- write_profile(file.path(tmp, "dsB_taxonomic_profiles.tsv"), "clade_name")
p_meta  <- write_profile(file.path(tmp, "dsC_taxonomic_profiles.tsv"), "sample",
                         meta_rows = c("macrocategory\tfood\tfood", "category\tdairy\tdairy", "country\tITA\tITA"))
p_130   <- write_profile(file.path(tmp, "dsD_taxonomic_profiles.tsv"), "sample", extra_top = "\tdsD\tdsD")

# Plain layout: two lineage rows; columns `lineage` and the samples, named as
# in the file, with numeric values.
a <- cfmd_read_profile(p_plain, "dsA")
ok("plain header: two lineage rows, numeric sample columns",
   nrow(a) == 2 && identical(names(a), c("lineage", "dsA__S1", "dsA__S2")) && is.numeric(a$dsA__S1) && a$dsA__S1[1] == 60.5)
# "clade_name" layout: the first column is taken by position, not by name, so
# the table matches the plain one.
b <- cfmd_read_profile(p_clade, "dsB")
ok("clade_name header read by position, same result", identical(b$lineage, a$lineage) && identical(b$dsA__S2, a$dsA__S2))
# Metadata rows do not start with "k__" and are dropped. suppressMessages()
# hides the note about it (report_note() gives a plain message outside a run).
m <- suppressMessages(cfmd_read_profile(p_meta, "dsC"))
ok("embedded metadata rows dropped, lineages kept", nrow(m) == 2 && all(startsWith(m$lineage, "k__")))
# v1.3.0 layout: fread() takes the extra line as the header, so the real header
# line becomes a row and is dropped like a metadata row. Only the lineages are
# checked: the sample columns take their names from the extra line, both "dsD",
# so the result keeps one column, "dsD", with the first sample's values only.
d <- suppressMessages(cfmd_read_profile(p_130, "dsD"))
ok("v1.3.0 extra header line survives as a dropped row", nrow(d) == 2 && identical(d$lineage, a$lineage))
# A profile with no lineage row (a header and one metadata row) gives NULL;
# cfmd_prepare_inputs() then skips that dataset.
writeLines("sample\tdsE__S1\nmacrocategory\tfood", file.path(tmp, "dsE_taxonomic_profiles.tsv"))
ok("file with no lineage rows gives NULL", is.null(suppressMessages(cfmd_read_profile(file.path(tmp, "dsE_taxonomic_profiles.tsv"), "dsE"))))

# ── 2. lineage -> taxa table ─────────────────────────────────────────────────
# cfmd_lineage_to_taxa() turns each lineage into the rank columns Kingdom to
# Species, a `taxonomy` string and a feature ID (the name of the count row).
# Rows of tx: lin1, lin2, lin3, and a lineage cut after the phylum.
tx <- cfmd_lineage_to_taxa(c(lin1, lin2, lin3, "k__Bacteria|p__Firmicutes"))
# Each rank column holds the name after its prefix (p__ -> Phylum, ...).
ok("rank columns filled from the lineage", tx$Phylum[1] == "Firmicutes" && tx$Genus[2] == "Pantoea" && tx$Kingdom[4] == "Bacteria")
# Species holds the epithet only; the data helpers rebuild "<Genus> <epithet>"
# from the two columns (species_from_genus_and_cell(),
# R/tabflux_data_helpers.R).
ok("species column holds the epithet only (genus prefix stripped)", tx$Species[1] == "lactis" && tx$Species[2] == "dispersa")
# A bin with no name: its genus code "GGB1234_" is stripped like a genus name,
# so Species is the SGB code.
ok("unnamed species keeps its label", tx$Species[3] == "SGB5678" && tx$Genus[3] == "GGB1234")
# Feature ID = <Genus>_<epithet>__<SGB code>: the SGB code identifies the bin,
# the names make the ID readable in plots.
ok("feature ids are <Genus>_<species>__<SGB>, unique",
   identical(tx$feature_id[1:3], c("Lactococcus_lactis__SGB7985", "Pantoea_dispersa__SGB10172", "GGB1234_SGB5678__SGB5678")) && !anyDuplicated(tx$feature_id))
# The lineage cut after the phylum: deeper ranks stay empty and, with no SGB
# code, the ID is "lineage_<row number>" (here "lineage_4").
ok("truncated lineage leaves deeper ranks empty and gets a lineage id",
   tx$Class[4] == "" && tx$Species[4] == "" && startsWith(tx$feature_id[4], "lineage_"))
# The taxonomy string always has seven ";"-separated fields (Kingdom to
# Species), empty ones included. Count the separators rather than split:
# strsplit() drops a last field that is empty, so "Bacteria;Firmicutes;;;;;"
# would split into six fields, not seven.
ok("taxonomy string has seven fields (six separators), also when truncated",
   all(nchar(gsub("[^;]", "", tx$taxonomy)) == 6L))
# The same lineage twice still gets two IDs (make.unique() appends "_dup1").
dup <- cfmd_lineage_to_taxa(c(lin1, lin1))
ok("duplicate lineages get distinct ids", !anyDuplicated(dup$feature_id))

# ── 3. network (optional) ────────────────────────────────────────────────────
# Runs only with TABFLUX_CFMD_NETWORK_TESTS=1, and needs internet: two GitHub
# API calls (60 per hour are allowed without a token), then two profiles and
# cFMD_metadata.tsv downloaded into a new cache in the fixture folder.
# HeilCS_2018 is the one v1.3.2 profile that still carries metadata rows.
if (identical(Sys.getenv("TABFLUX_CFMD_NETWORK_TESTS"), "1")) {
  # The listing (anonymous call) holds cFMD_metadata.tsv at the root and 100 or
  # more dataset profiles.
  files <- cfmd_list_release_files("SegataLab/cFMD", "v1.3.2")
  ok("release listing has the root metadata and per-dataset profiles",
     "cFMD_metadata.tsv" %in% files$path && sum(grepl("_taxonomic_profiles\\.tsv$", files$path)) >= 100)
  # Two datasets -> the three input files. min_samples_per_dataset = 1 keeps
  # both, whatever their size.
  out <- cfmd_prepare_inputs(ref = "v1.3.2", datasets = c("AlmeidaO_2020", "HeilCS_2018"),
                             min_samples_per_dataset = 1L, cache_dir = file.path(tmp, "cache"))
  ok("two small datasets produce the three files", all(file.exists(c(out$counts_path, out$taxa_path, out$meta_path))) && out$n_datasets == 2)
}

# ── 4. from a cached release, without network: the note on the files ────────
# With GitHub unreachable (rate limit, no connection), cfmd_prepare_inputs()
# reads the release's file list from manifest.rds in the cache and reuses each
# cached file listed there, so a run whose files are cached goes on. Its note
# on the written files goes into the report, so it must name their folder
# relative to the cache ("<ref>/subsets/<key>"), not by its full path, which
# would show where the cache sits on the machine.

# A cache for a test release "v_test", laid out as cfmd_prepare_inputs()
# expects: <cache_dir>/<ref>/ holds the downloaded files and manifest.rds.
# Its one dataset is dsA, the plain profile of section 1 (two samples, two
# taxa).
offline_cache <- file.path(tmp, "offline_cache")
offline_ref_dir <- file.path(offline_cache, "v_test")
dir.create(offline_ref_dir, recursive = TRUE, showWarnings = FALSE)
invisible(file.copy(p_plain, file.path(offline_ref_dir, "dsA_taxonomic_profiles.tsv"), overwrite = TRUE))
# cFMD_metadata.tsv: dataset_name and sample_id are required (pasted with "__"
# they give the profile's sample columns, "dsA__S1"), plus one class column.
writeLines(c("dataset_name\tsample_id\tcategory", "dsA\tS1\tdairy", "dsA\tS2\tmeat"),
           file.path(offline_ref_dir, "cFMD_metadata.tsv"))
# manifest.rds: release path -> file hash (a fingerprint of the content). The
# hashes are placeholders: with no GitHub listing they are compared only with
# themselves, so both files count as up to date and nothing is downloaded.
saveRDS(c("cFMD_data/dsA/dsA_taxonomic_profiles.tsv" = "hash_of_profile",
          "cFMD_metadata.tsv" = "hash_of_metadata"),
        file.path(offline_ref_dir, "manifest.rds"))
# Replace the GitHub listing with one that always fails (put back below);
# cfmd_prepare_inputs() calls this version, as both sit in the global
# environment.
github_listing <- cfmd_list_release_files
cfmd_list_release_files <- function(repo, ref, token = "") stop("no network in this test")
# report_note() prints into the report (with cat()) only while the option
# knitr.in.progress is TRUE, as the step runner sets it for a whole run
# (prepare_render_like_session(), R/tabflux_runner_helpers.R). Set here so
# that capture.output() catches the notes.
previous_options <- options(knitr.in.progress = TRUE)
# suppressMessages(): the "Continuing from the cached release in <full path>"
# message is a plain message(); during a run it goes to the console and the
# log, never into the report.
printed_notes <- capture.output(suppressMessages(
  offline <- cfmd_prepare_inputs(ref = "v_test", min_samples_per_dataset = 1L, cache_dir = offline_cache)
))
# Put the option and the real GitHub listing back.
options(previous_options)
cfmd_list_release_files <- github_listing
# The three input files exist and hold both samples and both taxa.
ok("from a cached release without network, the three input files are written",
   all(file.exists(c(offline$counts_path, offline$taxa_path, offline$meta_path))) &&
     offline$n_samples == 2 && offline$n_features == 2)
# One note reads "... written to v_test/subsets/<key> in the cFMD cache"
# (<key>: the first 12 characters of a hash of the datasets and filter
# settings), and no note contains the cache's full path.
ok("the note names the files' folder relative to the cache, not by its full path",
   any(grepl("^cFMD v_test: 2 samples x 2 taxa from 1 datasets written to v_test/subsets/[0-9a-f]{12} in the cFMD cache",
             printed_notes)) &&
     !any(grepl(offline_cache, printed_notes, fixed = TRUE)))
# Reached only when every check above passed.
cat("\nAll cFMD-helper tests passed.\n")
