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
#   - downloads are cached by content hash: a rerun downloads nothing, and
#     falls back on the cache when GitHub cannot be reached;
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
#         to cfmd_download_file(), which skips a file cached with that SHA.
# Stops when GitHub cannot be reached; cfmd_prepare_inputs() handles that.
cfmd_list_release_files <- function(repo, ref, token = "") {
  # GitHub's "git trees" API with recursive=1 lists the whole release in one
  # call. The ref is URL-encoded (characters such as "/" escaped).
  url <- sprintf("https://api.github.com/repos/%s/git/trees/%s?recursive=1", repo, utils::URLencode(ref, reserved = TRUE))
  # One request to that address (with_token = TRUE adds the token). Returns
  # the parsed JSON answer, whose $tree is a table of every file and folder.
  fetch_tree <- function(with_token) {
    headers <- c(Accept = "application/vnd.github+json")
    if (with_token) headers <- c(headers, Authorization = paste("Bearer", token))
    con <- url(url, headers = headers)
    on.exit(close(con), add = TRUE)
    jsonlite::fromJSON(paste(suppressWarnings(readLines(con, warn = FALSE)), collapse = "\n"))
  }
  # A stale or revoked GITHUB_TOKEN must not stop a public download: try the
  # token first (higher rate limit), fall back to an anonymous call.
  tree <- tryCatch(fetch_tree(nzchar(token)), error = function(e) {
    if (nzchar(token)) {
      message("cFMD: GitHub refused the GITHUB_TOKEN (", conditionMessage(e), "); retrying anonymously.")
      tryCatch(fetch_tree(FALSE), error = function(e2) {
        stop("Could not list the cFMD release '", ref, "' from GitHub (", conditionMessage(e2), ").")
      })
    } else {
      stop("Could not list the cFMD release '", ref, "' from GitHub (", conditionMessage(e), ").")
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

# Download one file of the release into the cache, unless the cached copy
# has the same SHA in the manifest.
# Input:  repo, ref; path and sha (one row of cfmd_list_release_files());
#         cache_dir (here the release's folder, ref_dir in
#         cfmd_prepare_inputs()); manifest (named vector path -> SHA of the
#         files cached so far, kept as manifest.rds); token (accepted but
#         not sent, see below).
# Output: the local path, <release folder>/<file name>: one flat folder, as
#         each profile's file name carries its dataset name. Read next by
#         cfmd_read_profile() (profiles) or cfmd_prepare_inputs() (metadata).
cfmd_download_file <- function(repo, ref, path, sha, cache_dir, manifest, token = "") {
  local <- file.path(cache_dir, basename(path))
  # Same content already cached: nothing to download.
  if (file.exists(local) && identical(unname(manifest[path]), sha)) return(local)
  raw_url <- sprintf("https://raw.githubusercontent.com/%s/%s/%s", repo, ref, path)
  # Download under a temporary name (<file>.part), renamed only when
  # complete, so a stopped download never leaves a file cut short under the
  # real name.
  tmp <- paste0(local, ".part")
  # raw.githubusercontent.com serves public files without a token, and these
  # downloads do not count against the API limit, so no token is sent here
  # (a bad one could only get the download refused).
  # failure = "" when the download worked, otherwise the text of the first
  # warning or error. Warnings are caught because download.file() names the
  # cause in a warning before its error "cannot open URL": "Couldn't resolve
  # host name", or an HTTP status such as 404. Only the first warning is
  # kept, and in the TabFlux image (libcurl 8.5.0, the download library) an
  # HTTP error with an error page first warns "downloaded length 0 !=
  # reported length ...", so there the status does not reach the message.
  failure <- tryCatch({
    utils::download.file(raw_url, tmp, quiet = TRUE, mode = "wb")
    ""
  }, error = function(e) conditionMessage(e), warning = function(w) conditionMessage(w))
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
#     with "k__" are dropped, so they do no harm.
# Not absorbed: v1.3.0 profiles (all but HeilCS_2018) start with a stray
# line (empty first cell, the dataset name over each sample). fread() takes
# it as the header, so the sample IDs are lost: only the first sample comes
# back, in a column named after the dataset that matches no metadata row,
# so ref v1.3.0 gives no usable sample.
cfmd_read_profile <- function(local_tsv, dataset) {
  # Every column is read as text, since metadata rows put words into the
  # sample columns; those become numbers at the end, once only lineage rows
  # are left.
  dt <- data.table::fread(local_tsv, sep = "\t", header = TRUE, check.names = FALSE,
                          showProgress = FALSE, colClasses = "character")
  if (!ncol(dt) || !nrow(dt)) return(NULL)
  # Lineage rows start with "k__" (kingdom); any other row is a metadata row
  # or a header line, and their number goes into a note.
  first <- names(dt)[1]
  lineage <- as.character(dt[[first]])
  keep <- startsWith(lineage, "k__")
  if (!any(keep)) {
    report_note("cFMD: no lineage rows in ", dataset, " (", basename(local_tsv), "); skipped.")
    return(NULL)
  }
  dropped <- sum(!keep)
  if (dropped) report_note("cFMD: ", dataset, ": ", dropped, " non-lineage row(s) dropped (metadata rows or stray header).")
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
#   selected profiles into <cache_dir>/<ref>/ (only files not yet cached);
#   merges the profiles on the lineage; drops incomplete samples, samples
#   without metadata, small datasets and taxa absent from all kept samples;
#   writes the three files to <cache_dir>/<ref>/subsets/<key>/, one folder
#   per selection.
# Output: list(counts_path, taxa_path, meta_path, n_samples, n_features,
#   n_datasets, datasets) -> step 03 uses the three paths as the training
#   input and prints the numbers. Side effects: the downloads and
#   manifest.rds in the cache, and notes in the report (report_note(),
#   R/tabflux_config_helpers.R).
cfmd_prepare_inputs <- function(repo = "SegataLab/cFMD", ref = "v1.3.2", data_path = "cFMD_data",
                                datasets = NULL, completeness_threshold = 99, min_samples_per_dataset = 10L,
                                cache_dir = "input/cfmd_cache", token = Sys.getenv("GITHUB_TOKEN")) {
  # One cache folder per release, <cache_dir>/<ref> (characters other than
  # letters, digits, ".", "_" and "-" replaced by "_"). Its manifest.rds maps
  # the path of each cached file to its SHA; empty on a first run.
  ref_dir <- file.path(cache_dir, gsub("[^A-Za-z0-9._-]", "_", ref))
  dir.create(ref_dir, recursive = TRUE, showWarnings = FALSE)
  manifest_path <- file.path(ref_dir, "manifest.rds")
  manifest <- if (file.exists(manifest_path)) readRDS(manifest_path) else character(0)

  # Listing the release needs one GitHub API call (60 per hour without a
  # token, counted per public IP address). A rate limit or no connection must
  # not break a run whose files are already cached: the manifest then stands
  # in for the listing (the same path -> SHA pairs), so nothing is downloaded.
  # Only cached files are known then: with `datasets` empty the run uses the
  # cached datasets only, and a requested dataset that was never downloaded
  # is reported as having no profile file.
  files <- tryCatch(cfmd_list_release_files(repo, ref, token), error = function(e) {
    if (length(manifest)) {
      message("cFMD: GitHub is unreachable (", conditionMessage(e),
              "). Continuing from the cached release in ", ref_dir, ".")
      data.frame(path = names(manifest), sha = unname(manifest),
                 size = NA_integer_, stringsAsFactors = FALSE)
    } else {
      stop(conditionMessage(e), "\nNo cached copy of '", ref, "' exists in ", ref_dir,
           ", so there is nothing to fall back on. Wait for the rate limit to reset ",
           "(60 anonymous calls per hour) or set GITHUB_TOKEN.")
    }
  })
  # Pick the profile files: <data_path>/<dataset>/ holds
  # <dataset>_taxonomic_profiles.tsv, and the folder name is the dataset
  # name. Then check that the release has its metadata table. A requested
  # dataset without a profile file (in v1.3.2: KawaiT_2012 and RippF_2014)
  # is named in a note and skipped.
  profile_paths <- files$path[grepl(paste0("^", data_path, "/[^/]+/[^/]+_taxonomic_profiles\\.tsv$"), files$path)]
  meta_path_remote <- "cFMD_metadata.tsv"
  if (!meta_path_remote %in% files$path) stop("cFMD release '", ref, "' has no cFMD_metadata.tsv at the root.")
  dataset_of <- function(p) basename(dirname(p))
  available <- dataset_of(profile_paths)
  if (length(datasets)) {
    missing <- setdiff(datasets, available)
    if (length(missing)) report_note("cFMD: requested dataset(s) without a profile file, skipped: ", paste(missing, collapse = ", "))
    profile_paths <- profile_paths[available %in% datasets]
  }
  if (!length(profile_paths)) stop("cFMD: no profile files selected for release '", ref, "'.")
  report_note(sprintf("cFMD %s: %d dataset profile(s) to load (%d in the release).", ref, length(profile_paths), length(available)))

  # local_of(): download one file (or reuse its cached copy) and record its
  # SHA in the manifest after every file, so a stopped run resumes where it
  # stopped. `<<-` updates the manifest of this function, not a copy inside
  # local_of(). write_complete_file() (R/tabflux_config_helpers.R) saves the
  # manifest under a temporary name and renames it when complete, so the
  # readRDS() above never meets a manifest cut short.
  local_of <- function(path) {
    sha <- files$sha[files$path == path]
    local <- cfmd_download_file(repo, ref, path, sha, ref_dir, manifest, token)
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
  # dropped. In v1.3.2 every sample sums to 100 and none is dropped.
  sums <- colSums(abundance)
  keep_sample <- sums >= completeness_threshold
  if (any(!keep_sample)) report_note("cFMD: ", sum(!keep_sample), " sample(s) below the completeness threshold dropped.")
  abundance <- abundance[, keep_sample, drop = FALSE]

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
  counts_path <- paste0(stem, "_counts.csv.gz"); taxa_path <- paste0(stem, "_taxa.csv.gz"); meta_path <- paste0(stem, "_meta.csv")
  data.table::fwrite(counts, counts_path, compress = "gzip")
  data.table::fwrite(taxa[, c("feature_id", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species", "taxonomy")], taxa_path, compress = "gzip")
  data.table::fwrite(meta_out, meta_path)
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
