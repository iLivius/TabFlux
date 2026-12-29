# =============================================================================
# cFMD input: a public release of food metagenomes as TabFlux's three input
# files (R/tabflux_cfmd_helpers.R)
# =============================================================================
# Why: the curated Food Metagenomic Data (cFMD, github.com/SegataLab/cFMD)
#   give TabFlux a public case study that needs no local data. Release v1.3.2
#   lists 109 datasets (about 4,000 food metagenomes); 107 of them ship a
#   MetaPhlAn 4 profile of species-level genome bins (SGBs). These functions
#   download one release, cache it, and rewrite it as TabFlux's three input
#   files (counts, taxa, metadata), so the rest of the analysis reads it like
#   a user's own files.
# Design choices:
#   - one pinned release tag (input.cfmd.ref): v1.3.0 re-profiled every sample
#     with a newer MetaPhlAn database (vJan25), so taxon names differ between
#     releases; never mix them;
#   - downloads are cached by content hash, and each cached file is checked
#     against that hash on every run (a damaged copy is downloaded again);
#     when GitHub cannot be reached, only the datasets already in the cache
#     can be used, and the report says so;
#   - class labels come from cFMD_metadata.tsv only;
#   - values stay percentages, not read counts: the tss methods of step 08
#     (default tss_log) divide each sample by its total, which here only
#     turns percentages into proportions.
# Used by: step 02 (scripts/steps/02_methods_and_libraries.R) sources this
#   file; step 03 (scripts/steps/03_set_parameters.R) calls
#   cfmd_prepare_inputs() when input.source is "cfmd" and uses the three paths
#   it returns as input.counts_path / taxa_path / meta_path; step 05 (Import
#   Data) reads the files. Tests: tests/test_cfmd_helpers.R.
# Main function: cfmd_prepare_inputs(); its input.cfmd settings and their
#   defaults are listed above it. With cFMD, set dataset.target to a metadata
#   column such as "category", "type", "subtype", "country" or "fermented",
#   and dataset.group to "dataset", so one dataset's samples never sit on
#   both sides of a fold boundary.
# =============================================================================


# ── GitHub access ─────────────────────────────────────────────────────────────
# Two kinds of network call: one listing of the release through the GitHub API
# each time step 03 runs (once per taxonomic level), and one download per file
# not yet in the cache, from raw.githubusercontent.com.

# List every file of one release with its git blob SHA (git's hash of the
# file's content: it changes whenever the content changes).
# Input:  repo ("SegataLab/cFMD"), ref (tag, branch or commit), token
#         (GITHUB_TOKEN; may be empty), all from cfmd_prepare_inputs().
# Output: data.frame(path, sha, size), files only -> cfmd_prepare_inputs()
#         picks the profiles and cFMD_metadata.tsv from it and hands each SHA
#         to cfmd_download_file(), which reuses a cached file whose own hash
#         equals that SHA.
# Stops when GitHub cannot be reached or refuses the call; the stop message
# carries R's reason (e.g. "HTTP status was '404 Not Found'", or "Couldn't
# resolve host name"), which cfmd_prepare_inputs() uses to choose its advice.
cfmd_list_release_files <- function(repo, ref, token = "") {
  # GitHub's "git trees" API with recursive=1 lists the whole release in one
  # call. The ref is URL-encoded (characters such as "/" escaped).
  url <- sprintf("https://api.github.com/repos/%s/git/trees/%s?recursive=1", repo, utils::URLencode(ref, reserved = TRUE))
  # One request to that address (with_token = TRUE adds the token). Returns
  # the parsed JSON answer, whose $tree is a table of every file and folder.
  # R's url() gives the reason for a failure only as a warning ("HTTP status
  # was '404 Not Found'", "Couldn't resolve host name"); the error that
  # follows says only "cannot open the connection". So every warning is kept
  # (withCallingHandlers() sees each warning; "muffleWarning" then lets the
  # reading go on), and on an error the stop carries the reason picked by
  # cfmd_failure_reason() (below) instead of the bare error text.
  fetch_tree <- function(with_token) {
    headers <- c(Accept = "application/vnd.github+json")
    if (with_token) headers <- c(headers, Authorization = paste("Bearer", token))
    con <- url(url, headers = headers)
    on.exit(close(con), add = TRUE)
    warnings_seen <- character(0)
    lines <- tryCatch(
      withCallingHandlers(readLines(con, warn = FALSE), warning = function(w) {
        warnings_seen <<- c(warnings_seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
      error = function(e) stop(cfmd_failure_reason(warnings_seen, conditionMessage(e)), call. = FALSE))
    jsonlite::fromJSON(paste(lines, collapse = "\n"))
  }
  # A stale or revoked GITHUB_TOKEN must not stop a public download: try the
  # token first (higher rate limit), fall back to an anonymous call. Only a
  # refusal (HTTP 401 unauthorised, 403 forbidden, 429 too many requests) can
  # be the token's fault; after any other failure (no network, a ref that
  # does not exist) a second, anonymous call cannot work and would only use
  # up one of the 60 anonymous calls an hour, so the listing stops at once.
  tree <- tryCatch(fetch_tree(nzchar(token)), error = function(e) {
    status <- cfmd_http_status(conditionMessage(e))
    token_refused <- nzchar(token) && status %in% c(401L, 403L, 429L)
    if (token_refused) {
      message("cFMD: GitHub refused the GITHUB_TOKEN (", conditionMessage(e), "); retrying anonymously.")
      tryCatch(fetch_tree(FALSE), error = function(e2) {
        stop("Could not list the cFMD release '", ref, "' from GitHub (", conditionMessage(e2), ").", call. = FALSE)
      })
    } else {
      stop("Could not list the cFMD release '", ref, "' from GitHub (", conditionMessage(e), ").", call. = FALSE)
    }
  })
  # GitHub cuts a very large listing short and marks it as truncated; a
  # partial listing would silently miss datasets, so stop.
  if (isTRUE(tree$truncated)) stop("GitHub truncated the file list of '", ref, "'; the release is larger than the API allows in one call.")
  # Keep the files ("blob"), not the folders ("tree").
  files <- tree$tree[tree$tree$type == "blob", c("path", "sha", "size"), drop = FALSE]
  rownames(files) <- NULL
  files
}

# Pick the most useful reason from the warnings and the error of a failed
# GitHub call, for the stop message.
# Why: R's download.file() and url() name the cause in a warning ("HTTP
#   status was '404 Not Found'", "status was 'Couldn't resolve host name'"),
#   and their error then says only "cannot open URL" or "cannot open the
#   connection". With the image's libcurl (8.5.0, the download library), an
#   HTTP error whose answer has a body first warns "downloaded length 0 !=
#   reported length N", and the status comes in a second warning.
# Input:  warnings_seen (every warning text of the call, in order) and
#         error_text (the error's text, "" when there was none), from
#         fetch_tree() in cfmd_list_release_files() and from
#         cfmd_download_file().
# Output: one text: the first warning that holds "status was" (the HTTP
#         status or the connection problem); otherwise all warnings and the
#         error, joined by "; "; otherwise the error text.
cfmd_failure_reason <- function(warnings_seen, error_text) {
  status_warnings <- warnings_seen[grepl("status was", warnings_seen, fixed = TRUE)]
  if (length(status_warnings)) return(status_warnings[1])
  if (!nzchar(error_text)) error_text <- character(0)
  all_texts <- c(warnings_seen, error_text)
  paste(all_texts, collapse = "; ")
}

# The HTTP status number in a failure text, e.g. 404 in "... HTTP status was
# '404 Not Found'"; NA when there is none, which means GitHub was never
# reached (no network, "Couldn't resolve host name", a timeout).
# Input:  a failure text (cfmd_failure_reason(), carried by the stop of
#         cfmd_list_release_files()).
# Output: an integer, or NA -> the token retry in cfmd_list_release_files()
#         and cfmd_listing_advice().
# Only the quoted form "'<3 digits> " is read: the text also holds the URL,
# and with it the ref, which may contain digits (a commit such as
# "4038a1f0c2"), and R prints some statuses with no name ("429 Unknown
# Error"), so searching for "403" or for words would mislead.
cfmd_http_status <- function(reason) {
  hit <- regmatches(reason, regexpr("'[0-9]{3} ", reason))
  if (!length(hit)) return(NA_integer_)
  as.integer(substr(hit, 2, 4))
}

# What to do when the release could not be listed and nothing is cached:
# the advice depends on why the listing failed.
# Input:  status (cfmd_http_status() of the failure text); ref and repo
#         (input.cfmd.ref, input.cfmd.repo); token_set (TRUE when
#         GITHUB_TOKEN is set); cached_refs (releases that already have a
#         filled folder in input.cfmd.cache_dir), all from
#         cfmd_prepare_inputs().
# Output: one or two sentences, appended to the stop in cfmd_prepare_inputs().
#   404 / 422  GitHub answered but has no such ref (or repository): a ref
#              typed without its "v" is the usual cause;
#   403 / 429  GitHub refused the call: the hourly limit of anonymous calls;
#   NA         GitHub was never reached: no network;
#   other      GitHub answered with an error of its own (e.g. 502): retry.
cfmd_listing_advice <- function(status, ref, repo, token_set, cached_refs = character(0)) {
  if (status %in% c(404L, 422L)) {
    advice <- paste0("GitHub has no tag, branch or commit '", ref, "' in ", repo,
                     ": check input.cfmd.ref (cFMD tags start with 'v', e.g. 'v1.3.2') and input.cfmd.repo.")
    if (length(cached_refs)) {
      advice <- paste0(advice, " Releases already in the cFMD cache (input.cfmd.cache_dir): ",
                       paste(cached_refs, collapse = ", "), ".")
    }
    return(advice)
  }
  if (status %in% c(403L, 429L)) {
    # With a token set, the token was refused first (see the token retry in
    # cfmd_list_release_files()), so checking it is the useful advice.
    token_advice <- "set GITHUB_TOKEN"
    if (token_set) token_advice <- "check that GITHUB_TOKEN is still valid"
    return(paste0("GitHub refused the call: anonymous calls are limited to 60 an hour per public IP address. ",
                  "Wait for the limit to reset, or ", token_advice, "."))
  }
  if (is.na(status)) {
    return(paste0("GitHub could not be reached: check the network. On a machine without internet access, ",
                  "copy input.cfmd.cache_dir from a machine that has run the same input.cfmd.ref."))
  }
  "GitHub answered with an error; try again later."
}

# Git's hash of a file's content (its "blob SHA"), computed on the local
# copy: the SHA-1 of the text "blob <size in bytes>", a zero byte, then the
# file's bytes. GitHub's listing gives the same hash for each file of the
# release, so the two are equal exactly when the local copy is complete and
# unchanged.
# Input:  path of a cached file (cfmd_download_file()).
# Output: 40 hexadecimal characters, compared with the listed SHA.
# digest is already a TabFlux package (R/tabflux_data_helpers.R uses it).
cfmd_git_blob_sha <- function(path) {
  file_bytes <- readBin(path, what = "raw", n = file.size(path))
  blob_header <- charToRaw(paste0("blob ", length(file_bytes)))
  digest::digest(c(blob_header, as.raw(0), file_bytes), algo = "sha1", serialize = FALSE)
}

# Download one file of the release into the cache, unless the cached copy
# is already complete and unchanged.
# Input:  repo, ref; path and sha (one row of cfmd_list_release_files(), or
#         of manifest.rds when GitHub could not be reached); cache_dir (here
#         the release's folder, ref_dir in cfmd_prepare_inputs()); token
#         (accepted but not sent, see below).
# Output: the local path, <release folder>/<file name>: one flat folder, as
#         each profile's file name carries its dataset name. Read next by
#         cfmd_read_profile() (profiles) or cfmd_prepare_inputs() (metadata).
cfmd_download_file <- function(repo, ref, path, sha, cache_dir, token = "") {
  local <- file.path(cache_dir, basename(path))
  # A cached copy is reused only when its own git hash equals the listed SHA.
  # A copy cut short or changed outside TabFlux (a copy or sync of out/ that
  # stopped, a full disk) would otherwise be read on every later run, and
  # samples and taxa would silently go missing. Such a copy is named in a
  # note and downloaded again; the download below replaces it.
  if (file.exists(local)) {
    if (identical(cfmd_git_blob_sha(local), sha)) return(local)
    report_note("cFMD: the cached ", basename(local), " does not match release ", ref,
                " (damaged or changed); downloading it again.")
  }
  raw_url <- sprintf("https://raw.githubusercontent.com/%s/%s/%s", repo, ref, path)
  # Download under a temporary name (<file>.part), renamed only when
  # complete, so a stopped download never leaves a file cut short under the
  # real name.
  tmp <- paste0(local, ".part")
  # raw.githubusercontent.com serves public files without a token, and these
  # downloads do not count against the API limit, so no token is sent here
  # (a bad one could only get the download refused).
  # Every warning of download.file() is collected, not only the first: it
  # names the cause in a warning before its error "cannot open URL", and
  # with the image's libcurl the HTTP status comes in the second warning
  # (see cfmd_failure_reason()). "muffleWarning" lets the download go on, so
  # later warnings are seen too. failure = "" when the download worked,
  # otherwise the error text.
  warnings_seen <- character(0)
  failure <- tryCatch({
    withCallingHandlers(
      utils::download.file(raw_url, tmp, quiet = TRUE, mode = "wb"),
      warning = function(w) {
        warnings_seen <<- c(warnings_seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    ""
  }, error = function(e) conditionMessage(e))
  # Any warning still means the download failed, as an error does; the
  # reason shown is the HTTP status when there is one.
  if (length(warnings_seen) || nzchar(failure)) failure <- cfmd_failure_reason(warnings_seen, failure)
  if (!nzchar(failure) && !file.exists(tmp)) failure <- "no file was written"
  if (nzchar(failure)) {
    if (file.exists(tmp)) unlink(tmp)
    # A cache folder that cannot be written fails here exactly like a network
    # problem, and needs a different fix, so say which one it is.
    # file.access() mode 2 tests write permission (0 = allowed).
    if (file.access(cache_dir, 2) != 0) failure <- paste0("the cache folder is not writable: ", cache_dir)
    stop("Download failed: ", raw_url, " (", failure, ")")
  }
  # Complete: give the file its real name, replacing an older copy.
  file.rename(tmp, local)
  local
}


# ── Parsing ───────────────────────────────────────────────────────────────────
# From downloaded files to tables. A lineage is MetaPhlAn's full name of a
# taxon, one field per rank:
# "k__Bacteria|p__...|c__...|o__...|f__...|g__...|s__...|t__SGBnnnn"
# (eukaryotes, mostly yeasts and moulds: "t__EUKnnnn").

# Read one dataset's profile file into a lineage x sample table.
# Input:  local_tsv (the cached <dataset>_taxonomic_profiles.tsv, from
#         cfmd_download_file()); dataset (its name, for the notes).
# Output: data.frame with `lineage` and one numeric column per sample (in
#         percent), named as in the file ("<dataset>__<sample_id>"); NULL
#         when the file holds no lineage row. cfmd_prepare_inputs() merges
#         these tables on `lineage`.
# Release differences it absorbs (cFMD up to v1.3.2):
#   - the first column is "sample", or "clade_name" in the datasets added in
#     v1.3.2: it is taken by position, not by name;
#   - up to v1.3.0 the profiles carried six metadata rows (category, type,
#     ...); v1.3.1 removed them, except in HeilCS_2018. Rows not starting
#     with "k__" are dropped, so they do no harm;
#   - v1.3.0 profiles (all but HeilCS_2018) start with a stray line above
#     the real header (empty first cell, the dataset name over each sample):
#     it is skipped before reading, so the sample names come from the real
#     header.
cfmd_read_profile <- function(local_tsv, dataset) {
  # The stray v1.3.0 line starts with a tab (its first cell is empty). Read
  # as the header, it would name every sample column after the dataset, and
  # only the first sample would come back, matching no metadata row. So that
  # one line is skipped. isTRUE(): an empty file has no first line, so
  # nothing is skipped and it is read as it is.
  first_line <- readLines(local_tsv, n = 1L, warn = FALSE)
  lines_to_skip <- 0L
  if (isTRUE(startsWith(first_line, "\t"))) lines_to_skip <- 1L
  # Every column is read as text, since metadata rows put words into the
  # sample columns; those become numbers at the end, once only lineage rows
  # are left.
  dt <- data.table::fread(local_tsv, sep = "\t", header = TRUE, skip = lines_to_skip, check.names = FALSE,
                          showProgress = FALSE, colClasses = "character")
  if (!ncol(dt) || !nrow(dt)) return(NULL)
  # Lineage rows start with "k__" (kingdom); any other row is a metadata row,
  # and their number goes into a note.
  first <- names(dt)[1]
  lineage <- as.character(dt[[first]])
  keep <- startsWith(lineage, "k__")
  if (!any(keep)) {
    report_note("cFMD: no lineage rows in ", dataset, " (", basename(local_tsv), "); skipped.")
    return(NULL)
  }
  dropped <- sum(!keep)
  if (dropped) report_note("cFMD: ", dataset, ": ", dropped, " non-lineage row(s) dropped (metadata rows).")
  # On a data.table, dt[keep] keeps rows (on a data.frame it would pick
  # columns). A sample value that is not a number becomes NA here, and 0
  # after the merge in cfmd_prepare_inputs().
  dt <- dt[keep]
  out <- data.frame(lineage = lineage[keep], stringsAsFactors = FALSE)
  for (col in setdiff(names(dt), first)) {
    out[[col]] <- suppressWarnings(as.numeric(dt[[col]]))
  }
  out
}

# Split MetaPhlAn lineages into TabFlux's taxa table, one row per lineage.
# Input:  lineages, the row names of the merged abundance matrix in
#         cfmd_prepare_inputs(), e.g.
#         "k__Bacteria|p__Firmicutes|...|s__Lactococcus_lactis|t__SGB7985".
# Output: data.frame(feature_id, Kingdom, Phylum, Class, Order, Family, Genus,
#         Species, sgb, taxonomy, lineage), in input order. feature_id names
#         the rows of the counts file; feature_id, the seven ranks and
#         taxonomy go to the taxa file (sgb and lineage are not written).
#   - Species holds the epithet ("lactis") when the species name starts with
#     the genus, as in almost all lineages; otherwise the whole name stays
#     ("Candida_inconspicua" under genus Pichia). At tax_level species,
#     step 05 pairs it with the genus ("Lactococcus lactis";
#     taxon_assignments_at_rank(), R/tabflux_data_helpers.R);
#   - taxonomy = the seven ranks joined by ";". For cFMD input TabFlux never
#     reads it: aggregation to a rank takes the rank columns, which win over
#     the string (taxon_assignments_at_rank(), R/tabflux_data_helpers.R), and
#     at SGB level step 05 skips it for cFMD;
#   - a rank missing from a lineage stays "", which clean_taxon_labels()
#     (R/tabflux_data_helpers.R) treats as unassigned.
cfmd_lineage_to_taxa <- function(lineages) {
  # MetaPhlAn's one-letter rank prefixes -> TabFlux's rank columns. The t__
  # field (SGB or EUK code) has no rank column; it goes to `sgb`.
  ranks <- c(k = "Kingdom", p = "Phylum", c = "Class", o = "Order", f = "Family", g = "Genus", s = "Species")
  parts <- strsplit(lineages, "|", fixed = TRUE)
  # The name at one rank of one split lineage, without its "x__" prefix; ""
  # when the lineage has no field for that rank.
  get_rank <- function(p, letter) {
    hit <- p[startsWith(p, paste0(letter, "__"))]
    if (length(hit)) sub("^[a-z]__", "", hit[1]) else ""
  }
  tab <- data.frame(lineage = lineages, stringsAsFactors = FALSE)
  for (letter in names(ranks)) tab[[ranks[[letter]]]] <- vapply(parts, get_rank, character(1), letter = letter)
  tab$sgb <- vapply(parts, get_rank, character(1), letter = "t")
  # Species: strip the leading "<Genus>_" so only the epithet remains
  # ("Lactococcus_lactis" -> "lactis"; a placeholder species
  # "GGB1234_SGB5678" under genus GGB1234 -> "SGB5678"). Characters with a
  # meaning in a search pattern (".", "(", ...) are escaped in the genus
  # name, so it is matched as plain text.
  genus_prefix <- paste0("^", gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", tab$Genus), "_")
  has_genus <- nzchar(tab$Genus) & nzchar(tab$Species)
  tab$Species[has_genus] <- mapply(function(sp, pat) sub(pat, "", sp), tab$Species[has_genus], genus_prefix[has_genus])
  # One ";"-separated string of the seven ranks (empty fields kept).
  tab$taxonomy <- apply(tab[, unname(ranks), drop = FALSE], 1, paste, collapse = ";")
  # Feature ID: the code after t__ (SGBnnnn, or EUKnnnn for eukaryotes) is
  # MetaPhlAn 4's own identifier of the taxon, the same organism in every
  # profile made with the same database version. "SGB7985" alone is
  # unreadable in a SHAP plot, so the finest name available goes in front:
  #   Lactococcus_lactis__SGB7985   genus and species named
  #   GGB1234_SGB5678__SGB5678      placeholder names (GGB: genus-level bin)
  #   Pantoea__SGB10172             species field empty
  #   SGB5678                       genus field empty
  # A lineage without a t__ field gets "lineage_<row number>" in place of the
  # code. In v1.3.2 every lineage names all ranks down to t__, so only the
  # first two forms occur. make.unique() adds "_dup1", "_dup2", ... to an ID
  # that repeats.
  name_part <- ifelse(nzchar(tab$Genus) & nzchar(tab$Species), paste0(tab$Genus, "_", tab$Species),
                ifelse(nzchar(tab$Genus), tab$Genus, ""))
  base_id <- ifelse(nzchar(tab$sgb), tab$sgb, paste0("lineage_", seq_along(lineages)))
  tab$feature_id <- make.unique(ifelse(nzchar(name_part), paste0(name_part, "__", base_id), base_id), sep = "_dup")
  tab[, c("feature_id", unname(ranks), "sgb", "taxonomy", "lineage")]
}


# ── Checking the requested datasets ───────────────────────────────────────────

# Release datasets whose names are within two letters of a requested name
# that matched none, offered as "did you mean" suggestions.
# Input:  name (one name from input.cfmd.datasets); available (the datasets
#         of the release, or of the cache, that have a profile file), from
#         cfmd_prepare_inputs().
# Output: the close names (possibly none) -> cfmd_unknown_datasets_message().
# utils::adist() counts the letters to insert, delete or change to turn one
# name into the other; case is ignored, so "quigleyl_2016" finds
# QuigleyL_2016. Whole names are compared, so a short name does not match
# every longer name that contains it.
cfmd_close_dataset_names <- function(name, available) {
  letters_changed <- utils::adist(name, available, ignore.case = TRUE)[1, ]
  available[letters_changed <= 2]
}

# The stop message for names in input.cfmd.datasets that match no dataset.
# Input:  unknown (the names that matched none), available, ref, data_path,
#         and listed_from_cache (TRUE when GitHub could not be reached and
#         the list of files came from the cache), from cfmd_prepare_inputs().
# Output: one message, each name followed by the closest release names when
#         there are any. From the cache, a misspelt name and a dataset not
#         downloaded yet look the same, so that message names both causes.
cfmd_unknown_datasets_message <- function(unknown, available, ref, data_path, listed_from_cache) {
  named <- character(length(unknown))
  for (i in seq_along(unknown)) {
    close_names <- cfmd_close_dataset_names(unknown[i], available)
    named[i] <- unknown[i]
    if (length(close_names)) {
      named[i] <- paste0(unknown[i], " (did you mean ", paste(close_names, collapse = " or "), "?)")
    }
  }
  name_list <- paste(named, collapse = ", ")
  if (listed_from_cache) {
    return(paste0("cFMD: input.cfmd.datasets names ", length(unknown), " dataset(s) that are not in the cFMD cache ",
                  "(input.cfmd.cache_dir), and release '", ref, "' could not be listed from GitHub to check them: ",
                  name_list, ". Without GitHub, a misspelt name and a dataset not downloaded yet cannot be told apart. ",
                  "Correct the names, run again when GitHub can be reached (60 anonymous API calls an hour; ",
                  "GITHUB_TOKEN raises the limit), or remove them from input.cfmd.datasets."))
  }
  paste0("cFMD: input.cfmd.datasets names ", length(unknown), " dataset(s) that have no profile file in release '",
         ref, "': ", name_list, ". Names are case-sensitive and must match a folder under ", data_path,
         "/ of the release. Correct or remove them in input.cfmd.datasets.")
}


# ── Entry point ───────────────────────────────────────────────────────────────

# Download (or reuse) one cFMD release and write TabFlux's three input files.
# Input: the input.cfmd settings, passed by step 03. Defaults (the same in
#   tabflux_default_config(), R/tabflux_config_helpers.R):
#   repo                     "SegataLab/cFMD"    GitHub repository
#   ref                      "v1.3.2"            release tag to read
#   data_path                "cFMD_data"         folder of the profiles
#   datasets                 [] = all            dataset folders to keep
#   completeness_threshold   99                  minimum sum per sample, %
#   min_samples_per_dataset  10                  smaller datasets are dropped
#   cache_dir                "input/cfmd_cache"  downloads + written files
#   token is not a config setting: the environment variable GITHUB_TOKEN.
# What it does: lists the release; downloads cFMD_metadata.tsv and the
#   selected profiles into <cache_dir>/<ref>/ (only files not yet cached
#   intact); merges the profiles on the lineage; drops incomplete samples,
#   samples without metadata, small datasets and taxa absent from all kept
#   samples; writes the three files to <cache_dir>/<ref>/subsets/<key>/, one
#   folder per selection. Stops when a requested dataset is not available
#   or when no sample is left after a filter, naming the setting.
# Output: list(counts_path, taxa_path, meta_path, n_samples, n_features,
#   n_datasets, datasets) -> step 03 uses the three paths as the training
#   input and prints the numbers. Side effects: the downloads and
#   manifest.rds in the cache, and notes and warnings in the report
#   (report_note(), report_warning(), R/tabflux_config_helpers.R).
cfmd_prepare_inputs <- function(repo = "SegataLab/cFMD", ref = "v1.3.2", data_path = "cFMD_data",
                                datasets = NULL, completeness_threshold = 99, min_samples_per_dataset = 10L,
                                cache_dir = "input/cfmd_cache", token = Sys.getenv("GITHUB_TOKEN")) {
  # One cache folder per release, <cache_dir>/<ref> (characters other than
  # letters, digits, ".", "_" and "-" replaced by "_"). Its manifest.rds maps
  # the path of each cached file to its SHA; empty on a first run.
  ref_dir <- file.path(cache_dir, gsub("[^A-Za-z0-9._-]", "_", ref))
  dir.create(ref_dir, recursive = TRUE, showWarnings = FALSE)
  manifest_path <- file.path(ref_dir, "manifest.rds")
  # manifest.rds is only an index of the cached files and their SHAs, and
  # the GitHub listing can rebuild it. One that cannot be read (cut short or
  # damaged outside TabFlux) is therefore ignored with a note, instead of
  # stopping the run with R's bare "error reading from connection".
  # manifest_unreadable lets the stop below (GitHub unreachable, nothing to
  # fall back on) give the real reason.
  manifest <- character(0)
  manifest_unreadable <- FALSE
  if (file.exists(manifest_path)) {
    manifest_read <- tryCatch(readRDS(manifest_path), error = function(e) e)
    if (inherits(manifest_read, "error")) {
      manifest_unreadable <- TRUE
      report_note("cFMD: the cache index ", basename(ref_dir), "/manifest.rds in the cFMD cache (input.cfmd.cache_dir) ",
                  "cannot be read (", conditionMessage(manifest_read), "); it is ignored and rebuilt from the ",
                  "GitHub listing, which needs GitHub to be reachable.")
    } else {
      manifest <- manifest_read
    }
  }

  # Listing the release needs one GitHub API call (60 per hour without a
  # token, counted per public IP address). A rate limit or no connection must
  # not break a run whose files are already cached, so the manifest then
  # stands in for the listing. The manifest lists only the files this cache
  # has downloaded so far, NOT the whole release, so the run can then use
  # only those. listed_from_cache records this: the checks below can then
  # tell "not in the release" from "not downloaded yet", and the report says
  # where the list came from. (tryCatch() returns the error itself, so the
  # two cases are told apart with inherits().)
  listing <- tryCatch(cfmd_list_release_files(repo, ref, token), error = function(e) e)
  listed_from_cache <- inherits(listing, "error")
  if (!listed_from_cache) {
    files <- listing
  } else {
    listing_problem <- conditionMessage(listing)
    if (!length(manifest)) {
      # Nothing cached to fall back on: stop. The advice depends on why the
      # listing failed (cfmd_listing_advice(): a ref that does not exist, the
      # rate limit, no network). Releases already cached in other folders of
      # the cache are named, for a ref typed differently from the cached one.
      cache_folders <- list.dirs(cache_dir, recursive = FALSE)
      has_manifest <- file.exists(file.path(cache_folders, "manifest.rds"))
      cached_refs <- setdiff(basename(cache_folders[has_manifest]), basename(ref_dir))
      advice <- cfmd_listing_advice(cfmd_http_status(listing_problem), ref, repo, nzchar(token), cached_refs)
      no_cache_text <- paste0("No cached copy of '", ref, "' exists in ", ref_dir, ", so there is nothing to fall back on. ")
      if (manifest_unreadable) {
        no_cache_text <- paste0("The cache index manifest.rds of '", ref, "' could not be read (see the note above), ",
                                "so the cached files cannot be used until GitHub rebuilds it. ")
      }
      stop(listing_problem, "\n", no_cache_text, advice, call. = FALSE)
    }
    # The report (not only the log) says that the list of files came from the
    # cache, so the counts and checks below read "in the cFMD cache".
    report_note("cFMD: ", listing_problem, " The run uses only the files already in the cFMD cache (input.cfmd.cache_dir).")
    # Keep only the manifest entries whose file is still in the cache: a file
    # deleted by hand would otherwise be downloaded, which fails offline with
    # a bare download error naming one file.
    cached_paths <- names(manifest)
    still_cached <- file.exists(file.path(ref_dir, basename(cached_paths)))
    files <- data.frame(path = cached_paths[still_cached], sha = unname(manifest[still_cached]),
                        size = NA_integer_, stringsAsFactors = FALSE)
  }
  # Pick the profile files: <data_path>/<dataset>/ holds
  # <dataset>_taxonomic_profiles.tsv, and the folder name is the dataset
  # name. Then check that the release has its metadata table.
  profile_paths <- files$path[grepl(paste0("^", data_path, "/[^/]+/[^/]+_taxonomic_profiles\\.tsv$"), files$path)]
  meta_path_remote <- "cFMD_metadata.tsv"
  if (!meta_path_remote %in% files$path) {
    if (listed_from_cache) {
      stop("cFMD: cFMD_metadata.tsv of release '", ref, "' is not in the cFMD cache (input.cfmd.cache_dir), ",
           "and GitHub could not be reached to download it. Run again when GitHub can be reached.", call. = FALSE)
    }
    stop("cFMD release '", ref, "' has no cFMD_metadata.tsv at the root.")
  }
  dataset_of <- function(p) basename(dirname(p))
  available <- dataset_of(profile_paths)
  # Every name in input.cfmd.datasets must match a dataset of the release
  # that has a profile file. A name that matches none is a typo (names are
  # case-sensitive), a dataset of another release, one of the two datasets
  # with metadata but no profile (in v1.3.2: KawaiT_2012 and RippF_2014),
  # or, with the list taken from the cache, a dataset not downloaded yet.
  # Going on without it would run on fewer studies than the config asks
  # for, so the run stops here, seconds in, naming each one with the closest
  # release names (cfmd_unknown_datasets_message()).
  # With datasets empty ("all") and the list taken from the cache, "all"
  # can only mean the cached datasets: a warning in the report says so.
  if (length(datasets)) {
    unknown_datasets <- setdiff(datasets, available)
    if (length(unknown_datasets)) {
      stop(cfmd_unknown_datasets_message(unknown_datasets, available, ref, data_path, listed_from_cache), call. = FALSE)
    }
    profile_paths <- profile_paths[available %in% datasets]
  } else if (listed_from_cache) {
    report_warning("cFMD: the release '", ref, "' could not be listed from GitHub, so input.cfmd.datasets: [] (all) ",
                   "was taken to mean the ", length(available), " dataset(s) in the cFMD cache. ",
                   "Whether the release holds more could not be checked. To use every dataset of the ",
                   "release, run again when GitHub can be reached; to use only these, name them in ",
                   "input.cfmd.datasets.")
  }
  if (!length(profile_paths)) stop("cFMD: no profile files selected for release '", ref, "'.")
  where_counted <- "in the release"
  if (listed_from_cache) where_counted <- "in the cFMD cache"
  report_note(sprintf("cFMD %s: %d dataset profile(s) to load (%d %s).", ref, length(profile_paths), length(available), where_counted))

  # local_of(): download one file (or reuse its cached copy) and record its
  # SHA in the manifest after every file, so a stopped run resumes where it
  # stopped. `<<-` updates the manifest of this function, not a copy inside
  # local_of(). write_complete_file() (R/tabflux_config_helpers.R) saves the
  # manifest under a temporary name and renames it when complete, so the
  # readRDS() above never meets a manifest cut short.
  local_of <- function(path) {
    sha <- files$sha[files$path == path]
    local <- cfmd_download_file(repo, ref, path, sha, ref_dir, token)
    manifest[path] <<- sha
    write_complete_file(saveRDS, manifest, manifest_path)
    local
  }
  # The metadata table first, then each profile, read right after its
  # download; a profile without lineage rows (NULL) is left out.
  meta_local <- local_of(meta_path_remote)
  profiles <- list()
  for (p in profile_paths) {
    ds <- dataset_of(p)
    prof <- cfmd_read_profile(local_of(p), ds)
    if (!is.null(prof)) profiles[[ds]] <- prof
  }
  if (!length(profiles)) stop("cFMD: no profile could be read.")

  # Merge all datasets on the lineage, keeping every lineage of any dataset:
  # a taxon absent from a dataset is 0 there (so is a value that was not a
  # number). abundance: lineages x samples, in percent.
  merged <- Reduce(function(a, b) merge(a, b, by = "lineage", all = TRUE), profiles)
  sample_cols <- setdiff(names(merged), "lineage")
  merged[sample_cols][is.na(merged[sample_cols])] <- 0
  abundance <- as.matrix(merged[, sample_cols, drop = FALSE])
  rownames(abundance) <- merged$lineage

  # Completeness: a sample summing to less than completeness_threshold
  # (percent) misses part of its profile; older releases left the
  # UNCLASSIFIED share out of the file. Dividing by the sample total in
  # step 08 would then inflate the taxa present, so such samples are
  # dropped. Recent releases sum to 100 per sample up to the rounding of
  # the published values (a few ten-thousandths of a percent either way),
  # so at the default of 99 none is dropped. The margin of 0.001 keeps
  # profiles that miss the threshold only through that rounding: without
  # it, a threshold of 100 would drop many complete profiles.
  sums <- colSums(abundance)
  keep_sample <- sums >= completeness_threshold - 1e-3
  # A drop changes the data the models see, so it is a warning in the
  # report, with the number dropped per dataset (the dataset is the part of
  # each sample column's name before "__").
  if (any(!keep_sample)) {
    dropped_by_dataset <- table(sub("__.*$", "", colnames(abundance)[!keep_sample]))
    dropped_text <- paste0(names(dropped_by_dataset), " ", as.integer(dropped_by_dataset), collapse = ", ")
    report_warning("cFMD: ", sum(!keep_sample), " of ", length(sums), " samples sum below input.cfmd.completeness_threshold = ",
                   completeness_threshold, " % (lowest sum ", format(min(sums), digits = 7), ") and are dropped: ",
                   dropped_text, ". Lower input.cfmd.completeness_threshold to keep them.")
  }
  abundance <- abundance[, keep_sample, drop = FALSE]
  # No sample left: stop here and name the setting. (Without this stop, the
  # empty table would fail further down with R's "non-character argument".)
  if (ncol(abundance) == 0) {
    stop("cFMD: no sample reaches input.cfmd.completeness_threshold = ", completeness_threshold,
         " (the highest sample sum is ", format(max(sums), digits = 8), "). ",
         "Lower input.cfmd.completeness_threshold (percent, default 99).", call. = FALSE)
  }

  # Metadata: one row per sample, keyed as "<dataset_name>__<sample_id>", the
  # column names of the profiles. Only samples present in both are kept, and
  # the metadata rows are put in the order of the abundance columns.
  meta <- data.table::fread(meta_local, sep = "\t", header = TRUE, check.names = FALSE,
                            showProgress = FALSE, colClasses = "character")
  meta <- as.data.frame(meta, stringsAsFactors = FALSE)
  if (!all(c("dataset_name", "sample_id") %in% names(meta))) stop("cFMD_metadata.tsv lacks dataset_name / sample_id columns.")
  meta_key <- paste0(meta$dataset_name, "__", meta$sample_id)
  common <- intersect(colnames(abundance), meta_key)
  no_meta <- setdiff(colnames(abundance), meta_key)
  if (length(no_meta)) report_note("cFMD: ", length(no_meta), " profiled sample(s) without a metadata row dropped.")
  abundance <- abundance[, common, drop = FALSE]
  meta <- meta[match(common, meta_key), , drop = FALSE]
  # No profiled sample has a metadata row: the release's profiles and its
  # metadata table do not match, and there would be no class to predict.
  # Stopping here also keeps the dataset-size check below from blaming
  # input.cfmd.min_samples_per_dataset for it.
  if (ncol(abundance) == 0) {
    stop("cFMD: none of the profiled samples has a row in cFMD_metadata.tsv of release '", ref,
         "' (matched on dataset_name and sample_id). Check input.cfmd.ref.", call. = FALSE)
  }

  # Drop small datasets (a held-out fold needs enough samples to be scored),
  # counted after the filters above.
  n_by_ds <- table(meta$dataset_name)
  small <- names(n_by_ds)[n_by_ds < min_samples_per_dataset]
  if (length(small)) {
    report_note("cFMD: dataset(s) with fewer than ", min_samples_per_dataset, " samples dropped: ", paste(small, collapse = ", "))
    keep <- !(meta$dataset_name %in% small)
    abundance <- abundance[, keep, drop = FALSE]
    meta <- meta[keep, , drop = FALSE]
  }
  # No dataset is big enough: nothing would be left to train on. Stop and
  # name the largest dataset, so the user sees how far the setting is off.
  if (ncol(abundance) == 0) {
    stop("cFMD: no dataset has input.cfmd.min_samples_per_dataset = ", min_samples_per_dataset,
         " samples or more (the largest, ", names(which.max(n_by_ds)), ", has ", max(n_by_ds), "). ",
         "Lower input.cfmd.min_samples_per_dataset or add larger datasets to input.cfmd.datasets.", call. = FALSE)
  }
  # Taxa never seen in the kept samples are dropped.
  abundance <- abundance[rowSums(abundance) > 0, , drop = FALSE]

  # Output tables in TabFlux's three-file layout: taxa and counts share the
  # row order (one row per lineage) and the feature_id.
  taxa <- cfmd_lineage_to_taxa(rownames(abundance))
  counts <- data.frame(feature_id = taxa$feature_id, abundance, check.names = FALSE, stringsAsFactors = FALSE)
  # A "/" in a metadata column name becomes "_":
  # "fermented/non-fermented" -> "fermented_non-fermented".
  names(meta) <- gsub("/", "_", names(meta), fixed = TRUE)
  # The curated fermentation flag (codes "F" / "NF") can serve as a binary
  # target. A `fermented` column spells the classes out, so the target, the
  # class labels in every plot and dataset.positive_class read "fermented" /
  # "non_fermented". Any other code gives "" (in v1.3.2 every sample is F or
  # NF). Skipped when the release has no such column.
  ferm_col <- grep("^fermented_non", names(meta), value = TRUE)[1]
  if (!is.na(ferm_col)) {
    meta$fermented <- c(F = "fermented", NF = "non_fermented")[as.character(meta[[ferm_col]])]
    meta$fermented[is.na(meta$fermented)] <- ""
  }
  # The metadata file: `sample` (the profile column name, also used by the
  # counts file), `dataset` (cFMD's dataset_name, the grouping column), then
  # every other cFMD column. Its rows were aligned with the abundance columns
  # above and filtered with them, so the order matches.
  meta_out <- data.frame(sample = colnames(abundance),
                         dataset = meta$dataset_name, meta[, setdiff(names(meta), c("dataset_name")), drop = FALSE],
                         check.names = FALSE, stringsAsFactors = FALSE)

  # Each selection gets its own folder, <ref>/subsets/<key>; the key is the
  # first 12 characters of a hash of the selection settings (datasets,
  # completeness_threshold, min_samples_per_dataset). Every taxonomic level of
  # a run calls this function again and rewrites the files; with one folder
  # for all selections, two runs sharing a cache with different selections (a
  # demo and a full run, say) could overwrite each other's input mid-run.
  # selection.txt in the folder records the selection and when it was written.
  selection <- list(datasets = if (is.null(datasets)) "all" else sort(datasets),
                    completeness_threshold = completeness_threshold,
                    min_samples_per_dataset = min_samples_per_dataset)
  subset_dir <- file.path(ref_dir, "subsets", substr(rlang::hash(selection), 1, 12))
  dir.create(subset_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(c(sprintf("datasets: %s", paste(selection$datasets, collapse = ", ")),
               sprintf("completeness_threshold: %s", completeness_threshold),
               sprintf("min_samples_per_dataset: %s", min_samples_per_dataset),
               sprintf("written: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))),
             file.path(subset_dir, "selection.txt"))
  # The three files, named after the ref:
  #   cfmd_<ref>_counts.csv.gz  feature_id + one column per sample (percent)
  #   cfmd_<ref>_taxa.csv.gz    feature_id, Kingdom ... Species, taxonomy
  #   cfmd_<ref>_meta.csv       sample, dataset, then the other cFMD columns
  stem <- file.path(subset_dir, paste0("cfmd_", gsub("[^A-Za-z0-9._-]", "_", ref)))
  # Each is written under a temporary name and renamed once complete
  # (write_complete_file()), so that another run, or a check, that reads the
  # same selection at this moment never meets a file cut short.
  counts_path <- paste0(stem, "_counts.csv.gz"); taxa_path <- paste0(stem, "_taxa.csv.gz"); meta_path <- paste0(stem, "_meta.csv")
  taxa_columns <- c("feature_id", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species", "taxonomy")
  write_complete_file(data.table::fwrite, counts, counts_path, compress = "gzip")
  write_complete_file(data.table::fwrite, taxa[, taxa_columns], taxa_path, compress = "gzip")
  write_complete_file(data.table::fwrite, meta_out, meta_path)
  # The note names the folder relative to the cache (input.cfmd.cache_dir),
  # "<ref>/subsets/<key>" (basename(ref_dir) is the ref's folder name): the
  # full path would show where the cache sits on this machine, which a
  # reader of the report does not need.
  subset_in_cache <- file.path(basename(ref_dir), "subsets", basename(subset_dir))
  report_note(sprintf("cFMD %s: %d samples x %d taxa from %d datasets written to %s in the cFMD cache (input.cfmd.cache_dir)",
                      ref, ncol(abundance), nrow(abundance),
                      length(unique(meta_out$dataset)), subset_in_cache))
  # -> step 03: the three paths, and the numbers it prints.
  list(counts_path = counts_path, taxa_path = taxa_path, meta_path = meta_path,
       n_samples = ncol(abundance), n_features = nrow(abundance),
       n_datasets = length(unique(meta_out$dataset)), datasets = sort(unique(meta_out$dataset)))
}
