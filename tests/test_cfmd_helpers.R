# =============================================================================
# Tests for the cFMD input helpers (R/tabflux_cfmd_helpers.R)
# =============================================================================
# Why: with input.source = "cfmd" (the image's default config_cfmd_demo.yaml
#   and the case study config_cfmd_category.yaml), step 03 rewrites a public
#   cFMD release as TabFlux's three input files (counts, taxa, metadata).
#   cFMD's profile files changed layout between releases, and TabFlux must
#   read every layout. The eight sections check:
#   1. cfmd_read_profile(): each profile layout seen up to cFMD v1.3.2;
#   2. cfmd_lineage_to_taxa(): MetaPhlAn 4 lineages -> taxa table, feature IDs;
#   3. optional, needs internet: the real release v1.3.2, two datasets;
#   4. cfmd_prepare_inputs() from the cache with GitHub unreachable, and its
#      report notes, which must not show where the cache sits on the machine;
#   5. GitHub unreachable and the cache partly filled: a requested dataset
#      that is not cached stops the run, never silently left out;
#   6. with the release listed: a misspelt dataset name, and filters that
#      leave no sample, stop with a message naming the setting; the
#      completeness filter allows for rounding and names what it drops;
#   7. a damaged cached file is detected by its hash, not reused;
#   8. the reasons and advice given when GitHub cannot be listed or a
#      download fails.
# Sections 4-8 need no network: GitHub's listing is replaced by a stand-in,
#   and downloads are sent to a closed local port, so they fail at once.
# Run from the repository root, in the tabflux-r environment:
#   Rscript tests/test_cfmd_helpers.R
# or in the image, on the copy of the code built into it (its working folder
#   /work); to test your checkout instead, add -v "$PWD:/work" after --rm:
#   docker run --rm ghcr.io/ilivius/tabflux:1.8.0 \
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
# v1.3.0 layout: the stray line above the real header (first cell empty, the
# dataset name over every sample) is skipped, so the sample names come from
# the real header and every sample keeps its own values. Read as the header,
# that line would name both sample columns "dsD", and only the first sample
# would come back, matching no metadata row.
d <- suppressMessages(cfmd_read_profile(p_130, "dsD"))
ok("v1.3.0 stray first line skipped, sample names and values kept",
   nrow(d) == 2 && identical(d$lineage, a$lineage) && identical(names(d), names(a)) && identical(d$dsA__S2, a$dsA__S2))
# An empty file (0 bytes) has no first line to test: it still gives NULL, as
# before, rather than an error.
invisible(file.create(file.path(tmp, "dsZ_taxonomic_profiles.tsv")))
ok("empty profile file gives NULL",
   is.null(suppressWarnings(suppressMessages(cfmd_read_profile(file.path(tmp, "dsZ_taxonomic_profiles.tsv"), "dsZ")))))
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

# ── 4. from a cached release, without network: the notes on the files ───────
# With GitHub unreachable (rate limit, no connection), cfmd_prepare_inputs()
# reads the release's file list from manifest.rds in the cache and reuses each
# cached file listed there, so a run whose files are cached goes on. The
# report must say so: a note that the list came from the cache, counts "in
# the cFMD cache" (not "in the release"), and, with datasets [] (all), a
# warning that "all" could only mean the cached datasets. The note on the
# written files must name their folder relative to the cache
# ("<ref>/subsets/<key>"), not by its full path, which would show where the
# cache sits on the machine.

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
# manifest.rds: release path -> git hash of the file (a fingerprint of the
# content, as GitHub's listing gives it). Each cached file is reused only when
# its own hash equals the listed one, so the real hashes of the fixture files
# are recorded here, computed with cfmd_git_blob_sha().
offline_manifest <- c(
  "cFMD_data/dsA/dsA_taxonomic_profiles.tsv" = cfmd_git_blob_sha(file.path(offline_ref_dir, "dsA_taxonomic_profiles.tsv")),
  "cFMD_metadata.tsv" = cfmd_git_blob_sha(file.path(offline_ref_dir, "cFMD_metadata.tsv")))
saveRDS(offline_manifest, file.path(offline_ref_dir, "manifest.rds"))
# Replace the GitHub listing with one that always fails (put back at the end
# of section 7); cfmd_prepare_inputs() calls this version, as both sit in the
# global environment.
github_listing <- cfmd_list_release_files
listing_fails <- function(repo, ref, token = "") stop("no network in this test")
cfmd_list_release_files <- listing_fails
# report_note() and report_warning() print into the report (with cat()) only
# while the option knitr.in.progress is TRUE, as the step runner sets it for
# a whole run (prepare_render_like_session(), R/tabflux_runner_helpers.R). Set
# here, for sections 4-7, so that capture.output() catches the notes.
previous_options <- options(knitr.in.progress = TRUE)
# run_prepare(): call cfmd_prepare_inputs() with the given settings and keep
# what it printed into the report and, when it stopped, its message.
# Returns list(result, printed, error); error is "" when it did not stop.
run_prepare <- function(...) {
  printed <- capture.output(outcome <- tryCatch(cfmd_prepare_inputs(...), error = function(e) e))
  error_text <- ""
  if (inherits(outcome, "error")) error_text <- conditionMessage(outcome)
  list(result = outcome, printed = printed, error = error_text)
}

offline_run <- run_prepare(ref = "v_test", min_samples_per_dataset = 1L, cache_dir = offline_cache)
offline <- offline_run$result
printed_notes <- offline_run$printed
# The three input files exist and hold both samples and both taxa.
ok("from a cached release without network, the three input files are written",
   all(file.exists(c(offline$counts_path, offline$taxa_path, offline$meta_path))) &&
     offline$n_samples == 2 && offline$n_features == 2)
# Each is written under a temporary name and renamed once complete
# (write_complete_file()), so that a run that reads the same selection at that
# moment never meets a file cut short. No temporary file may stay behind.
ok("... and no temporary file is left next to them",
   setequal(list.files(dirname(offline$counts_path)),
            c(basename(c(offline$counts_path, offline$taxa_path, offline$meta_path)), "selection.txt")))
# One note reads "... written to v_test/subsets/<key> in the cFMD cache"
# (<key>: the first 12 characters of a hash of the datasets and filter
# settings), and no note contains the cache's full path.
ok("the note names the files' folder relative to the cache, not by its full path",
   any(grepl("^cFMD v_test: 2 samples x 2 taxa from 1 datasets written to v_test/subsets/[0-9a-f]{12} in the cFMD cache",
             printed_notes)) &&
     !any(grepl(offline_cache, printed_notes, fixed = TRUE)))
# The report says the list came from the cache, counts the datasets "in the
# cFMD cache", and warns that "all" meant the cached datasets only.
ok("without GitHub, the report notes the cache fallback and counts datasets in the cache",
   any(grepl("The run uses only the files already in the cFMD cache", printed_notes, fixed = TRUE)) &&
     any(grepl("(1 in the cFMD cache)", printed_notes, fixed = TRUE)) &&
     !any(grepl("in the release", printed_notes, fixed = TRUE)))
ok("without GitHub, datasets [] gives a warning that 'all' means the cached datasets",
   any(grepl("^Warning: cFMD: the release 'v_test' could not be listed from GitHub, so input.cfmd.datasets: \\[\\] \\(all\\)",
             printed_notes)))

# ── 5. GitHub unreachable, cache partly filled: stop, never a silent subset ──
# The manifest lists only what this cache has downloaded, not the whole
# release. A requested dataset that is not cached must stop the run with a
# message naming it, not be skipped with a note (the run would then finish
# on fewer studies than asked for).

# copy_offline_cache(): a fresh copy of the section-4 cache under a new name,
# so each check below can damage its own copy. Returns the new cache folder.
copy_offline_cache <- function(name) {
  new_cache <- file.path(tmp, name)
  dir.create(new_cache, showWarnings = FALSE)
  invisible(file.copy(offline_ref_dir, new_cache, recursive = TRUE))
  new_cache
}

# A requested dataset that was never downloaded: the stop names it and says
# that GitHub could not be reached to check it.
not_cached <- run_prepare(ref = "v_test", datasets = c("dsA", "dsB"), min_samples_per_dataset = 1L,
                          cache_dir = copy_offline_cache("cache_not_cached"))
ok("without GitHub, a requested dataset that is not cached stops the run, named",
   grepl("not in the cFMD cache", not_cached$error, fixed = TRUE) && grepl("dsB", not_cached$error, fixed = TRUE) &&
     grepl("input.cfmd.datasets", not_cached$error, fixed = TRUE))

# A file listed in the manifest but deleted from the cache counts as not
# cached: same stop, instead of a download attempt that fails offline.
deleted_cache <- copy_offline_cache("cache_deleted_file")
deleted_manifest <- c(offline_manifest, "cFMD_data/dsB/dsB_taxonomic_profiles.tsv" = "hash_of_a_deleted_file")
saveRDS(deleted_manifest, file.path(deleted_cache, "v_test", "manifest.rds"))
deleted_run <- run_prepare(ref = "v_test", datasets = c("dsA", "dsB"), min_samples_per_dataset = 1L, cache_dir = deleted_cache)
ok("without GitHub, a cached file deleted by hand gives the same clear stop, not a download error",
   grepl("not in the cFMD cache", deleted_run$error, fixed = TRUE) && !grepl("Download failed", deleted_run$error, fixed = TRUE))

# cFMD_metadata.tsv deleted from the cache: the stop says it is missing from
# the cache, not that the release has none.
no_meta_cache <- copy_offline_cache("cache_no_metadata")
unlink(file.path(no_meta_cache, "v_test", "cFMD_metadata.tsv"))
no_meta_run <- run_prepare(ref = "v_test", min_samples_per_dataset = 1L, cache_dir = no_meta_cache)
ok("without GitHub, a deleted cFMD_metadata.tsv is reported as missing from the cache",
   grepl("cFMD_metadata.tsv of release 'v_test' is not in the cFMD cache", no_meta_run$error, fixed = TRUE))

# A manifest.rds that cannot be read (here plain text, not an R file): a note
# names it, and, without GitHub to rebuild it, the stop gives that reason
# instead of R's bare "error reading from connection" or "unknown input format".
bad_index_cache <- copy_offline_cache("cache_bad_index")
writeLines("not an R data file", file.path(bad_index_cache, "v_test", "manifest.rds"))
bad_index_run <- run_prepare(ref = "v_test", min_samples_per_dataset = 1L, cache_dir = bad_index_cache)
ok("an unreadable manifest.rds is named in a note, and the stop gives the reason",
   any(grepl("v_test/manifest.rds in the cFMD cache (input.cfmd.cache_dir) cannot be read", bad_index_run$printed, fixed = TRUE)) &&
     grepl("could not be read", bad_index_run$error, fixed = TRUE))

# No cache for the ref at all, and GitHub answers 404 (a ref that does not
# exist, here typed without its "v"): the advice is about the ref, and the
# release already cached ("v_test") is named; not the rate-limit advice.
cfmd_list_release_files <- function(repo, ref, token = "") {
  stop("Could not list the cFMD release '", ref, "' from GitHub (cannot open URL 'x': HTTP status was '404 Not Found').")
}
wrong_ref_run <- run_prepare(ref = "_test", min_samples_per_dataset = 1L, cache_dir = offline_cache)
ok("a ref GitHub does not know gets advice about input.cfmd.ref, naming the cached releases",
   grepl("check input.cfmd.ref", wrong_ref_run$error, fixed = TRUE) &&
     grepl("Releases already in the cFMD cache (input.cfmd.cache_dir): v_test", wrong_ref_run$error, fixed = TRUE) &&
     !grepl("rate limit", wrong_ref_run$error, fixed = TRUE))
cfmd_list_release_files <- listing_fails

# ── 6. release listed: misspelt names and filters that leave no sample ──────
# Here the GitHub listing is replaced by a stand-in that "answers" with a
# fixed list of files and their hashes, as GitHub would. The cache holds dsA
# and a second dataset dsF: its sample R1 sums to 99.9999 % (complete, only
# rounded below 100), its sample R2 to 50 % (half the profile missing).
listed_cache <- file.path(tmp, "listed_cache")
listed_ref_dir <- file.path(listed_cache, "v_test")
dir.create(listed_ref_dir, recursive = TRUE, showWarnings = FALSE)
invisible(file.copy(p_plain, file.path(listed_ref_dir, "dsA_taxonomic_profiles.tsv"), overwrite = TRUE))
writeLines(c(paste(c("sample", "dsF__R1", "dsF__R2"), collapse = "\t"),
             paste(c(lin1, "60.4999", "25.0"), collapse = "\t"),
             paste(c(lin2, "39.5", "25.0"), collapse = "\t")),
           file.path(listed_ref_dir, "dsF_taxonomic_profiles.tsv"))
writeLines(c("dataset_name\tsample_id\tcategory", "dsA\tS1\tdairy", "dsA\tS2\tmeat", "dsF\tR1\tdairy", "dsF\tR2\tmeat"),
           file.path(listed_ref_dir, "cFMD_metadata.tsv"))
# The stand-in listing: every cached file with its real hash.
listed_paths <- c("cFMD_data/dsA/dsA_taxonomic_profiles.tsv", "cFMD_data/dsF/dsF_taxonomic_profiles.tsv", "cFMD_metadata.tsv")
release_files <- data.frame(path = listed_paths,
                            sha = vapply(file.path(listed_ref_dir, basename(listed_paths)), cfmd_git_blob_sha, character(1)),
                            size = NA_integer_, stringsAsFactors = FALSE, row.names = NULL)
cfmd_list_release_files <- function(repo, ref, token = "") release_files

# A name that matches no dataset of the release stops the run, naming the
# closest release names; it is not skipped with a plain note, which would let
# the run go on with one study fewer than asked for.
typo_run <- run_prepare(ref = "v_test", datasets = c("dsA", "dsG"), min_samples_per_dataset = 1L, cache_dir = listed_cache)
ok("a requested name that the release lacks stops the run, with close names suggested",
   grepl("no profile file in release 'v_test': dsG (did you mean dsA or dsF?)", typo_run$error, fixed = TRUE))
# The suggestions compare whole names, within two letters, case ignored: a
# short typo does not suggest every longer name containing it.
release_names <- c("QuigleyL_2016", "LeechJ_2020", "YuY_2022", "DuR_2020", "LiYM_2020")
ok("close names: within two letters of the whole name, case ignored",
   identical(cfmd_close_dataset_names("Quigley_2016", release_names), "QuigleyL_2016") &&
     identical(cfmd_close_dataset_names("YuY_202", release_names), "YuY_2022") &&
     identical(cfmd_close_dataset_names("quigleyl_2016", release_names), "QuigleyL_2016") &&
     length(cfmd_close_dataset_names("KawaiT_2012", release_names)) == 0)

# Completeness threshold 100: R1 (99.9999 %) is kept, as it misses 100 only
# through rounding; R2 (50 %) is dropped, and a warning names the dataset.
complete_run <- run_prepare(ref = "v_test", datasets = c("dsA", "dsF"), completeness_threshold = 100,
                            min_samples_per_dataset = 1L, cache_dir = listed_cache)
ok("completeness threshold 100 keeps a profile that only rounds below 100",
   complete_run$result$n_samples == 3)
ok("the completeness warning gives the share dropped and names the dataset",
   any(grepl("Warning: cFMD: 1 of 4 samples sum below input.cfmd.completeness_threshold = 100 % (lowest sum 50) and are dropped: dsF 1.",
             complete_run$printed, fixed = TRUE)))

# Filters that leave no sample stop with the setting's name, not with R's
# "non-character argument" further down.
too_complete <- run_prepare(ref = "v_test", datasets = c("dsA"), completeness_threshold = 101,
                            min_samples_per_dataset = 1L, cache_dir = listed_cache)
ok("no sample reaching the completeness threshold stops, naming the setting",
   grepl("no sample reaches input.cfmd.completeness_threshold = 101", too_complete$error, fixed = TRUE))
too_small <- run_prepare(ref = "v_test", datasets = c("dsA", "dsF"), min_samples_per_dataset = 3L, cache_dir = listed_cache)
ok("no dataset reaching min_samples_per_dataset stops, naming the setting and the largest dataset",
   grepl("no dataset has input.cfmd.min_samples_per_dataset = 3 samples or more (the largest, dsA, has 2)",
         too_small$error, fixed = TRUE))
# A metadata table whose keys match no profiled sample (stand-in listing with
# the hash of the new file): the stop blames the metadata, not
# min_samples_per_dataset.
mismatch_cache <- file.path(tmp, "mismatch_cache")
dir.create(mismatch_cache, showWarnings = FALSE)
invisible(file.copy(listed_ref_dir, mismatch_cache, recursive = TRUE))
writeLines(c("dataset_name\tsample_id\tcategory", "dsX\tS1\tdairy"), file.path(mismatch_cache, "v_test", "cFMD_metadata.tsv"))
release_files_listed <- release_files
release_files$sha[release_files$path == "cFMD_metadata.tsv"] <- cfmd_git_blob_sha(file.path(mismatch_cache, "v_test", "cFMD_metadata.tsv"))
no_match <- run_prepare(ref = "v_test", datasets = c("dsA"), min_samples_per_dataset = 1L, cache_dir = mismatch_cache)
release_files <- release_files_listed
ok("profiles that match no metadata row stop with a message about the metadata",
   grepl("none of the profiled samples has a row in cFMD_metadata.tsv", no_match$error, fixed = TRUE))

# ── 7. a damaged cached file is not reused ───────────────────────────────────
# A cached profile cut short outside TabFlux (a copy of the cache that
# stopped, a full disk) must not be read as it is: its own git hash no longer
# equals the listed one, so a note names it and it is downloaded again.
# Downloads go to a closed port on this machine (a proxy address nobody
# listens on), so the new download fails at once and the run stops; without
# the check, the cut file would be read and the run would go on.
# The hash itself: a file holding "hello" and a line break has git's hash
# ce013625... (what "git hash-object" prints for it).
hello_file <- file.path(tmp, "hello.txt")
writeLines("hello", hello_file)
ok("git blob hash of a small file equals git's own (git hash-object)",
   identical(cfmd_git_blob_sha(hello_file), "ce013625030ba8dba906f756967f9e9ca394464a"))
damaged_cache <- file.path(tmp, "damaged_cache")
dir.create(damaged_cache, showWarnings = FALSE)
invisible(file.copy(listed_ref_dir, damaged_cache, recursive = TRUE))
damaged_profile <- file.path(damaged_cache, "v_test", "dsA_taxonomic_profiles.tsv")
profile_bytes <- readBin(damaged_profile, what = "raw", n = file.size(damaged_profile))
writeBin(profile_bytes[seq_len(length(profile_bytes) %/% 2)], damaged_profile)
previous_proxy <- Sys.getenv("https_proxy", unset = NA)
Sys.setenv(https_proxy = "http://127.0.0.1:9")
damaged_run <- run_prepare(repo = "no-such/repo", ref = "v_test", datasets = c("dsA"), min_samples_per_dataset = 1L,
                           cache_dir = damaged_cache)
ok("a cut cached profile is named in a note and downloaded again, not read as it is",
   any(grepl("the cached dsA_taxonomic_profiles.tsv does not match release v_test", damaged_run$printed, fixed = TRUE)) &&
     grepl("Download failed", damaged_run$error, fixed = TRUE))

# Put the option and the real GitHub listing back (the proxy setting is still
# needed in section 8 and is put back at its end).
options(previous_options)
cfmd_list_release_files <- github_listing

# ── 8. reasons and advice when GitHub cannot be listed or a download fails ──
# R gives the cause of a failed call (HTTP status, no connection) only in a
# warning; the error says just "cannot open URL". These checks protect the
# reason that reaches the user and the advice chosen from it.

# cfmd_failure_reason(): with the image's libcurl a 404 first warns about the
# length, then gives the status in a second warning; the status is kept.
ok("failure reason: the warning with the HTTP status wins over the length warning and the error",
   identical(cfmd_failure_reason(c("downloaded length 0 != reported length 14",
                                   "cannot open URL 'u': HTTP status was '404 Not Found'"), "cannot open URL 'u'"),
             "cannot open URL 'u': HTTP status was '404 Not Found'"))
ok("failure reason: without a status, all warnings and the error are kept",
   identical(cfmd_failure_reason("some warning", "some error"), "some warning; some error") &&
     identical(cfmd_failure_reason(character(0), "some error"), "some error"))
# cfmd_http_status(): only the quoted "'NNN " form counts, so digits in the
# URL (a commit ref such as 4038a1f0c2) are not read as a status.
ok("HTTP status read from its quoted form only",
   identical(cfmd_http_status("URL '.../trees/4038a1f0c2': HTTP status was '404 Not Found'"), 404L) &&
     identical(cfmd_http_status("HTTP status was '429 Unknown Error'"), 429L) &&
     is.na(cfmd_http_status("URL '.../trees/v1.3.2': status was 'Couldn't resolve host name'")))
# cfmd_listing_advice(): the rate-limit advice only for a refusal, with the
# token advice that fits; other causes get their own advice.
ok("listing advice depends on the cause",
   grepl("cFMD tags start with 'v'", cfmd_listing_advice(404L, "1.3.2", "SegataLab/cFMD", FALSE)) &&
     grepl("or set GITHUB_TOKEN", cfmd_listing_advice(403L, "v1.3.2", "SegataLab/cFMD", FALSE)) &&
     grepl("check that GITHUB_TOKEN is still valid", cfmd_listing_advice(403L, "v1.3.2", "SegataLab/cFMD", TRUE)) &&
     grepl("check the network", cfmd_listing_advice(NA_integer_, "v1.3.2", "SegataLab/cFMD", FALSE)) &&
     grepl("try again later", cfmd_listing_advice(502L, "v1.3.2", "SegataLab/cFMD", FALSE)))
# The real listing, sent to the closed port: the stop carries R's reason
# ("status was 'Couldn't connect to server'"), not just "cannot open the
# connection"; and with a token set, a failure that is not a refusal makes no
# second, anonymous call (no "GitHub refused the GITHUB_TOKEN" message).
messages_seen <- character(0)
listing_error <- tryCatch(
  withCallingHandlers(cfmd_list_release_files("SegataLab/cFMD", "v1.3.2", token = "not-a-real-token"),
                      message = function(m) {
                        messages_seen <<- c(messages_seen, conditionMessage(m))
                        invokeRestart("muffleMessage")
                      }),
  error = function(e) conditionMessage(e))
ok("a failed listing keeps R's reason, and only a refusal retries without the token",
   grepl("status was", listing_error, fixed = TRUE) && !any(grepl("refused the GITHUB_TOKEN", messages_seen, fixed = TRUE)))
# The download, sent to the closed port, into an empty folder: the stop
# carries R's reason. A closed port gives one warning only, so this check
# does not show that the HTTP status is found when it comes in a second
# warning; the next check does.
download_folder <- file.path(tmp, "download_test")
dir.create(download_folder, showWarnings = FALSE)
download_error <- tryCatch(cfmd_download_file("no-such/repo", "v_test", "cFMD_metadata.tsv", "no_hash", download_folder),
                           error = function(e) conditionMessage(e))
ok("a failed download names its reason",
   grepl("^Download failed: .*status was", download_error))
# A 404 answer with a body, as the image's libcurl reports it: first a
# warning about the length, then a warning with the HTTP status, then the
# error "cannot open URL". A stand-in for utils::download.file() raises
# exactly these three, so no server or network is needed. cfmd_download_file()
# must look past the first warning and give the status. The stand-in is put
# into R's utils package for this one call (assignInNamespace() replaces a
# function inside an installed package for the current R session only) and
# the real function is put back right after.
real_download_file <- utils::download.file
fake_404_download <- function(url, destfile, ...) {
  warning("downloaded length 0 != reported length 14")
  warning("cannot open URL '", url, "': HTTP status was '404 Not Found'")
  stop("cannot open URL '", url, "'")
}
assignInNamespace("download.file", fake_404_download, ns = "utils")
two_warning_error <- tryCatch(cfmd_download_file("no-such/repo", "v_test", "cFMD_metadata.tsv", "no_hash", download_folder),
                              error = function(e) conditionMessage(e))
assignInNamespace("download.file", real_download_file, ns = "utils")
ok("a failed download gives the HTTP status from a later warning, not the length warning",
   grepl("HTTP status was '404 Not Found'", two_warning_error, fixed = TRUE) &&
     !grepl("downloaded length", two_warning_error, fixed = TRUE))
# Put the proxy setting back as it was.
if (is.na(previous_proxy)) Sys.unsetenv("https_proxy") else Sys.setenv(https_proxy = previous_proxy)

# Reached only when every check above passed.
cat("\nAll cFMD-helper tests passed.\n")
