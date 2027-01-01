#!/usr/bin/env Rscript

# =============================================================================
# Multi-level wrapper (scripts/run_multi_tax_levels.R)
# =============================================================================
# Why: this is the command that runs TabFlux. The 19 steps model ONE
#   taxonomic level: the finest unit of the input (ASV, or SGB = species-level
#   genome bin, for shotgun profiles) or the counts summed to one rank
#   (phylum ... species). To compare levels, the wrapper runs each level
#   listed in dataset.tax_level in turn, then stacks their metrics into
#   cross-level tables.
# Per level, one "child run":
#   1. a copy of the config with this one level (and feature importance off
#      if importance.levels leaves the level out) goes to a temporary file;
#   2. the step runner (scripts/tabflux_run_level.R), a new R process, runs
#      the 19 step files of scripts/steps/: all the computing. A new process
#      starts each level in an empty R session (no objects from earlier
#      levels) and picks up the TabPFN library path set below. What each step
#      prints and draws is saved in <run folder>/report_parts/<step>/;
#   3. only if every step ran, the "child render": Quarto renders the report
#      template (analysis/tabflux.qmd), which computes nothing and lays out
#      report_parts/. The HTML then moves to the output folder.
#   The first level that fails stops the wrapper. Before the first level it
#   stops if a requested rank names no feature, if output.dir cannot be
#   written, or if folders an earlier run left in output.dir cannot be
#   written. When it ends, it adds a row to the outcome file (below).
# Used by: users; the container image (its default command, with
#   config_cfmd_demo.yaml); CI (.github/workflows/ci.yml);
#   tests/test_summary_helpers.R.
#
# Usage, from the project root (every argument is optional):
#   Rscript scripts/run_multi_tax_levels.R [config.yaml] [analysis/tabflux.qmd] [--check]
# The second argument is the report template. A notebook from TabFlux 1.6.0
# or earlier does not belong there: it computes, so the analysis would run a
# second time. Several levels: set dataset.tax_level: [family, genus, species].
# --check tests a config before a long run: the stops above, then steps 01 to
# 10 of every level (all that comes before the first model) on the real input.
# These steps write into a temporary folder, deleted at the end, so the
# results of earlier runs in output.dir stay as they are. (cFMD input is
# downloaded into its cache, input.cfmd.cache_dir, where the run finds it.)
# It ends with "Check passed" (exit status 0), or with the error on which the
# run would stop too (exit status 1).
#
# Writes, in output.dir (empty = the project root). <run date> is
# output.run_date or, when empty, the day the wrapper starts; <id>, <version>
# are dataset.id, dataset.version; <target> is dataset.target made file-safe
# (make_target_slug() below); <level> is asv, sgb or the rank.
#   <run date>_<id>_<version>_target_<target>_tax_<level>_saved_learners/
#       one run folder per level, made by its step 03 (models, metrics/,
#       report_parts/, ...)
#   <template>_<version>_<level>.html   one report per level, e.g.
#                                       tabflux_demo_sgb.html
#   <run date>_<id>_<version>_multi_tax_results/, filled after the last level
#   from each run folder's metrics/ (performance_metrics_long.csv of step 17,
#   which must exist; fold_metrics.csv and lodo_metrics.csv of step 14):
#     performance_metrics_all_tax_levels.csv/.rds  all levels' metrics
#     fold_metrics_all_tax_levels.csv     one row per level x method x fold
#     lodo_metrics_all_tax_levels.csv     per held-out group, or per fold
#                                         under grouped cross-validation (only
#                                         with dataset.group); .png/.svg figure
#     lodo_metrics_all_tax_levels_wide.csv  balanced accuracy and AUC (two
#                                           classes only), one block per method
#                                           and metric, groups/folds x levels
#     multi_tax_run_manifest.csv          where each level's files are
#   A later run with the same date, id and version replaces these files, and
#   one with the same version and level replaces the report (a note says so).
#   logs/run_outcome.tsv   the outcome file: one row per run with the time it
#                          ended, success, failure or stopped (Ctrl+C), the
#                          step that failed and its log. Rows are only added
#                          (add_run_outcome_row(), R/tabflux_wrapper_helpers.R)
#   <run folder>.lock/   one per run folder while the wrapper runs (a second
#                        run into the same folder stops); removed at the end
# =============================================================================

# ── Command line and project root ─────────────────────────────────────────────
# Arguments as typed: 1 = config file (default config.yaml), 2 = report
# template (default analysis/tabflux.qmd). The functions below find the
# project root and turn both into full paths (config_path, qmd_path).
# --check may stand anywhere among them; it is taken out first, so that the
# other two keep their places. check_only: TRUE = a check (header), no run.
args <- commandArgs(trailingOnly = TRUE)
check_only <- "--check" %in% args
args <- args[args != "--check"]
config_arg <- if (length(args) >= 1) args[[1]] else "config.yaml"
qmd_arg <- if (length(args) >= 2) args[[2]] else file.path("analysis", "tabflux.qmd")
# The folder the command was started in: the outcome file names a failed
# step's log relative to it (find_failed_step(), R/tabflux_wrapper_helpers.R).
start_folder <- normalizePath(getwd(), winslash = "/")

# Full path of a file named on the command line (config or report template).
# Input: the path as typed; base_dir = the project root (find_project_root()).
# Tries the path as given (from the shell's folder), then from the project
# root; stops, naming the path, when neither exists.
# Output: absolute path -> config_path / qmd_path.
resolve_existing_path <- function(path, base_dir = getwd()) {
  candidate_paths <- unique(c(path, file.path(base_dir, path)))
  for (candidate_path in candidate_paths) {
    if (file.exists(candidate_path)) {
      return(normalizePath(candidate_path, winslash = "/", mustWork = TRUE))
    }
  }

  stop(sprintf("Path not found: %s", path))
}

# Full path of this script, from the "--file=<path>" argument that Rscript
# passes to R; "" when there is none (code run from an R console).
# find_project_root() also searches from the script's folder, so the wrapper
# works when the shell sits elsewhere; it skips "".
# Rscript writes each space in that path as ~+~ (R undoes this itself only
# when it opens the file), so they are turned back here; otherwise a TabFlux
# folder with a space in its path is not found from the script's folder.
get_script_path <- function() {
  script_arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (!length(script_arg)) {
    return("")
  }

  script_path <- sub("^--file=", "", script_arg[[1]])
  script_path <- gsub("~+~", " ", script_path, fixed = TRUE)
  normalizePath(script_path, winslash = "/", mustWork = FALSE)
}

# TRUE when `path` is the project root: it holds config.yaml, R/, input/ and
# analysis/. Step 01 has its own copy (is_project_root() inside
# resolve_project_root(), scripts/steps/01_project_setup.R) without
# analysis/, which only the wrapper needs (for the report template). Keep the
# three shared conditions the same, or the two can disagree on where the
# project is.
is_project_root <- function(path) {
  file.exists(file.path(path, "config.yaml")) &&
    dir.exists(file.path(path, "R")) &&
    dir.exists(file.path(path, "input")) &&
    dir.exists(file.path(path, "analysis"))
}

# The project root: walks up one folder at a time from the shell's working
# folder, then from the script's folder (scripts/) and its parent, and returns
# the first folder that passes is_project_root(); stops with a hint if none
# does. So the wrapper works from the project root or started by its path.
# Output: `workdir` below. R/, scripts/ and a relative output.dir are found
# from it, and each child run gets it as TABFLUX_WORKDIR.
find_project_root <- function() {
  seed_paths <- unique(c(
    getwd(),
    dirname(get_script_path()),
    dirname(dirname(get_script_path()))
  ))
  seed_paths <- seed_paths[nzchar(seed_paths)]

  for (seed_path in seed_paths) {
    candidate_path <- normalizePath(seed_path, winslash = "/", mustWork = FALSE)
    repeat {
      if (is_project_root(candidate_path)) {
        return(candidate_path)
      }

      parent_path <- dirname(candidate_path)
      if (identical(parent_path, candidate_path)) {
        break
      }
      candidate_path <- parent_path
    }
  }

  stop(
    "Could not find the project root (a folder holding config.yaml, R/, input/ ",
    "and analysis/). Run this script from the repository root, or by its path ",
    "inside the repository."
  )
}

# ── Level names and run-folder names ──────────────────────────────────────────
# The wrapper names each level's run folder before the level runs: it passes
# the path to the child run (TABFLUX_RUN_DIR) and reads the metrics from it
# afterwards. Step 03 (scripts/steps/03_set_parameters.R) creates that folder
# with its own copies of these helpers (all but
# normalize_tax_level_for_config()): keep each pair the same. If the two
# folder names differ, the step runner stops after step 03 and prints both
# (check_run_folder() in R/tabflux_runner_helpers.R).

# dataset.tax_level as a character vector, one entry per level. YAML gives a
# string for one level and a list for several; both work. Missing or empty
# gives "" (no aggregation). Output -> canonical_tax_level_value(), per entry.
normalize_tax_levels_input <- function(x) {
  if (is.null(x)) {
    return("")
  }

  if (is.list(x)) {
    x <- unlist(x, recursive = TRUE, use.names = FALSE)
  }

  x <- trimws(as.character(x))
  x <- x[!is.na(x)]
  if (!length(x)) {
    return("")
  }

  x
}

# Checks one level name and returns its lowercase key ("Genus" -> "genus",
# "ASV" -> "asv"; missing or blank -> ""); any other name stops the run with
# the list of allowed values. "", "asv" and "sgb" all mean "no aggregation,
# keep the finest unit of the input"; "sgb" is for shotgun profiles, whose
# finest unit is a species-level genome bin, not an ASV. The three helpers
# below spell the key as label, slug (the form used in file and folder
# names) and config value.
canonical_tax_level_value <- function(x = "") {
  valid_tax_levels <- c("", "asv", "sgb", "phylum", "class", "order", "family", "genus", "species")

  if (is.null(x) || length(x) == 0) {
    return("")
  }

  tax_level_value <- trimws(as.character(x[[1]]))
  if (is.na(tax_level_value) || !nzchar(tax_level_value)) {
    return("")
  }

  tax_level_key <- tolower(tax_level_value)
  if (!(tax_level_key %in% valid_tax_levels)) {
    stop(
      "Parameter 'tax_level' must be one of: \"\", \"ASV\", \"SGB\", \"phylum\", \"class\", ",
      "\"order\", \"family\", \"genus\", or \"species\"."
    )
  }

  tax_level_key
}

# Spelling 1 of 3, the label: "ASV" or "SGB" in capitals, else the rank name.
# Used in console messages, the run manifest and, through it, the tax_level
# column of the stacked fold and per-group tables.
format_tax_level_label <- function(x = "") {
  tax_level_key <- canonical_tax_level_value(x)
  if (identical(tax_level_key, "sgb")) {
    return("SGB")
  }
  if (!nzchar(tax_level_key) || identical(tax_level_key, "asv")) {
    return("ASV")
  }

  tax_level_key
}

# Spelling 2 of 3, the slug: the label in lowercase ("asv", "sgb", "genus").
# Used in the temporary config's name, the report name, the tax_<slug> part
# of the run folder name, the match against importance.levels and the
# manifest's tax_level_key column.
make_tax_level_slug <- function(x = "") {
  tolower(format_tax_level_label(x))
}

# Spelling 3 of 3, the value written into each level's config: "" for the
# ASV level (step 03 reads "" as ASV), "sgb", or the rank name.
normalize_tax_level_for_config <- function(x = "") {
  tax_level_key <- canonical_tax_level_value(x)
  if (identical(tax_level_key, "sgb")) {
    return("sgb")
  }
  if (!nzchar(tax_level_key) || identical(tax_level_key, "asv")) {
    return("")
  }

  tax_level_key
}

# The target column (dataset.target) as a folder-name part: lowercase, each
# run of characters other than A-Z, a-z and 0-9 replaced by "-" (accented
# letters included), none at either end; empty -> "unspecified". Same result
# as make_target_slug() in step 03.
make_target_slug <- function(x = "") {
  value <- trimws(as.character(if (length(x)) x[[1]] else ""))
  if (!nzchar(value)) value <- "unspecified"
  value <- gsub("[^A-Za-z0-9]+", "-", value)
  value <- gsub("^-+|-+$", "", value)
  tolower(value)
}

# Name of one level's run folder, built as step 03 builds it:
#   <run_date>_<ds>_<ver>_target_<target>_tax_<level>_saved_learners
#   e.g. 2026-09-23_TabFlux_demo_target_category_tax_sgb_saved_learners
# ds, ver and target are dataset.id, dataset.version and dataset.target. The
# loop below puts the name inside output_dir and passes the full path to the
# child run as TABFLUX_RUN_DIR; after the run it reads <folder>/metrics/.
build_tax_level_save_dir <- function(run_date, ds, ver, tax_level = "", target = "") {
  paste(
    run_date,
    ds,
    ver,
    paste0("target_", make_target_slug(target)),
    paste0("tax_", make_tax_level_slug(tax_level)),
    "saved_learners",
    sep = "_"
  )
}

# ── Set-up: project, config, levels ───────────────────────────────────────────
# The project root and the full paths of the two inputs.
workdir <- find_project_root()
config_path <- resolve_existing_path(config_arg, base_dir = workdir)
qmd_path <- resolve_existing_path(qmd_arg, base_dir = workdir)

# The yaml package reads the config and writes each level's copy of it.
if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("Package 'yaml' is required to run the multi-tax wrapper.")
}

# The config helpers that step 02 loads too (R/tabflux_config_helpers.R), so
# the wrapper and the steps read the YAML the same way: load_tabflux_config()
# fills keys left out with the defaults and stops if the file is missing. The
# `%||%` used below ("x, or y when x is NULL or empty") comes from it too.
source(file.path(workdir, "R", "tabflux_config_helpers.R"))

# pivot_lodo_metrics_wide() and plot_lodo_metrics_by_level(): the wide
# group-by-level table and the per-group figure at the end of this script.
source(file.path(workdir, "R", "tabflux_summary_helpers.R"))

# How a run ended and the check before a run: add_run_outcome_row(),
# find_failed_step(), run_child_process(), nearest_existing_folder() and
# copy_saved_results_for_check().
source(file.path(workdir, "R", "tabflux_wrapper_helpers.R"))

# Read the config and list its levels. canonical_tax_level_value() checks
# every name before anything runs; unique() drops names that differ only in
# case ("Genus" and "genus"), so such a level runs once.
tabflux_config <- load_tabflux_config(config_path)
tax_levels <- normalize_tax_levels_input(tabflux_config$dataset$tax_level)
tax_levels <- unique(vapply(tax_levels, canonical_tax_level_value, character(1)))
# Repeats are also dropped by slug (the form used in folder and file names),
# because "" and "asv" are different keys for the same level: both give the
# slug "asv", the same run folder, the same report name and the same child
# config value "". Kept as two levels, the ASV level ran twice into one run
# folder and appeared twice in the stacked fold and per-group tables. The
# first spelling in the list is kept; either gives the same run.
tax_level_slugs <- vapply(tax_levels, make_tax_level_slug, character(1))
tax_levels <- tax_levels[!duplicated(tax_level_slugs)]

# ── Early check: does the taxonomy name any feature at each requested rank? ──
# A level list runs one level after another and stops at the first level
# that fails. Whether the input names any feature at a rank is otherwise
# first known in that level's step 05, after every earlier level has run in
# full; e.g. [genus, species] with a classifier that stops at genus ran the
# whole genus level, then stopped, and no cross-level tables were written.
# So the training taxonomy is read once here, before any level runs, and the
# features named at each requested rank are counted (helpers in
# R/tabflux_data_helpers.R; taxon_assignments_at_rank() is the function
# step 05 uses). Only for input.source "files" and only for ranks (phylum ...
# species): cFMD input always carries all seven ranks, and the ASV and SGB
# levels sum nothing. When the input cannot be read here (no layout or both
# set, a missing file, a single table without a taxonomy column),
# read_taxonomy_for_rank_check() returns NULL and the check is skipped:
# steps 03 and 05 then stop with their own message.
# Output: one console line with the counts; a stop, naming every empty rank,
# before any level runs.
source(file.path(workdir, "R", "tabflux_data_helpers.R"))
rank_levels <- c("phylum", "class", "order", "family", "genus", "species")
requested_ranks <- tax_levels[tax_levels %in% rank_levels]
input_source <- tolower(as.character(tabflux_config$input$source[[1]] %||% "files"))
if (identical(input_source, "files") && length(requested_ranks) > 0) {
  taxonomy_for_check <- read_taxonomy_for_rank_check(tabflux_config$input, workdir)
  if (!is.null(taxonomy_for_check)) {
    n_features_in_taxonomy <- nrow(taxonomy_for_check)
    features_named <- count_features_named_per_rank(taxonomy_for_check, requested_ranks)
    message("Features named per level: ",
            paste(sprintf("%s %d of %d", names(features_named), features_named,
                          n_features_in_taxonomy),
                  collapse = ", "))
    # Every rank with no named feature, all named in one message.
    empty_ranks <- names(features_named)[features_named == 0]
    if (length(empty_ranks) > 0) {
      empty_rank_list <- paste0("'", empty_ranks, "'", collapse = ", ")
      stop(sprintf(
        paste0("dataset.tax_level: no feature is named at %s (0 of %d features in the ",
               "taxonomy), so no level was run. Remove it from dataset.tax_level, or choose ",
               "a higher rank: your taxonomic classifier did not assign names that deep."),
        empty_rank_list, n_features_in_taxonomy
      ), call. = FALSE)
    }
  }
}

# ── TabPFN only: library path for the step runner ─────────────────────────────
# The TabPFN v2.5 environment (tabflux-tabpfn-gpu) uses the conda-forge
# PyTorch, linked against Intel MKL (a maths library) inside the environment.
# Python embedded in R finds those libraries only through LD_LIBRARY_PATH (the
# folders Linux searches for shared libraries), which a process cannot change
# for itself once started: step 02's Sys.setenv() reaches only the worker
# processes it starts later. The step runner is a child of this process, so
# setting it here makes the import work. The default 3.5 environment (pip
# PyTorch) and the report render do not need it; there it does no harm. The
# folder is appended, so R's own libraries (its BLAS, the library R does its
# matrix maths with) still come first.
# Which environment, in the order of step 02's resolve_tabpfn_runtime()
# (config.yaml runtime.tabpfn, then the TABPFN_* variables, then detection):
#   - TabPFN's Python given directly (<env>/bin/python): its environment is
#     two folders up;
#   - otherwise the Conda environment named by env_name.
# Only a Conda environment (it has a conda-meta/ folder) gets its lib/ added.
# The container gives a plain Python environment (/opt/venv) through
# TABPFN_PYTHON, so this block adds and prints nothing there.
if ("tabpfn" %in% unlist(tabflux_config$methods$pick)) {
  tabpfn_cfg <- tabflux_config$runtime$tabpfn
  # The first argument that is not NULL, NA or blank, as text; "" if none.
  # Arguments in order: config value, environment variable, fallback.
  first_non_empty <- function(...) {
    for (v in list(...)) if (length(v) && !is.na(v[[1]]) && nzchar(trimws(as.character(v[[1]])))) return(as.character(v[[1]]))
    ""
  }
  # TabPFN's Python given directly: runtime.tabpfn.python, then TABPFN_PYTHON.
  python_given <- first_non_empty(tabpfn_cfg$python, Sys.getenv("TABPFN_PYTHON"))
  if (nzchar(python_given)) {
    env_dir <- dirname(dirname(python_given))          # <env>/bin/python -> <env>
  } else {
    # Conda route: the Conda root (config, TABPFN_CONDA_ROOT, then `conda info
    # --base`) and the environment name (config, TABPFN_ENV_NAME, then
    # tabflux-tabpfn35-gpu). An env_name that is an existing folder is the
    # environment itself.
    conda_root <- first_non_empty(tabpfn_cfg$conda_root, Sys.getenv("TABPFN_CONDA_ROOT"),
                                  tryCatch(system2("conda", c("info", "--base"), stdout = TRUE, stderr = FALSE)[1],
                                           error = function(e) ""))
    env_name <- first_non_empty(tabpfn_cfg$env_name, Sys.getenv("TABPFN_ENV_NAME"), "tabflux-tabpfn35-gpu")
    env_dir <- if (dir.exists(env_name)) env_name else file.path(conda_root, "envs", env_name)
  }
  # Add <env>/lib for a Conda environment only, and only if LD_LIBRARY_PATH
  # does not hold it yet.
  env_lib <- file.path(env_dir, "lib")
  if (dir.exists(file.path(env_dir, "conda-meta")) && dir.exists(env_lib)) {
    ld_now <- Sys.getenv("LD_LIBRARY_PATH", unset = "")
    if (!grepl(env_lib, ld_now, fixed = TRUE)) {
      Sys.setenv(LD_LIBRARY_PATH = paste(c(if (nzchar(ld_now)) ld_now, env_lib), collapse = .Platform$path.sep))
    }
    message("TabPFN environment libraries appended to LD_LIBRARY_PATH for the step runner: ", env_lib)
  } else if (!nzchar(python_given)) {
    # Conda route, but no environment where env_name points: say so now;
    # step 02 stops with the exact problem if the TabPFN import then fails.
    message("TabPFN Conda environment not found (", env_dir, "); step 02 will report the exact problem if the import fails.")
  }
}

# Safety net: no level at all means one run without aggregation ("" = ASV).
if (!length(tax_levels)) {
  tax_levels <- ""
}

# Quarto renders each level's report: stop before any computing if the
# quarto command is not on the PATH.
quarto_bin <- Sys.which("quarto")
if (!nzchar(quarto_bin)) {
  stop("Quarto CLI not found in PATH. Install it before running this wrapper.")
}

# One run date for all levels: output.run_date, or today when it is empty. It
# goes into every level's config, so all run folders share one date prefix
# even when the levels run past midnight. Otherwise step 03 could date its
# folder differently from the one the wrapper expects (TABFLUX_RUN_DIR), and
# the step runner would stop after step 03.
run_date <- as.character(tabflux_config$output$run_date[[1]])
if (!nzchar(run_date) || is.na(run_date)) {
  run_date <- as.character(Sys.Date())
}

# dataset.id and dataset.version: parts of every output folder name;
# dataset.target only of the run folders, not of multi_tax_results/. Two
# runs with the same run date, id and version but a different target share
# that folder, and the later run writes over the earlier one's tables.
ds     <- as.character(tabflux_config$dataset$id[[1]])
ver    <- as.character(tabflux_config$dataset$version[[1]])
target <- as.character(tabflux_config$dataset$target[[1]])

# Output folder (output.dir), resolved as step 03 resolves it: empty = the
# project root; an absolute path (starting with "/" or a drive letter) as
# written; a relative one from the project root. A missing folder is created,
# as step 03 does, so a new results folder or an empty mounted volume needs
# no mkdir. Each level's step 03 makes its run folder in this folder too.
# A leading ~ is the home folder: path.expand() writes it out before the
# test below, as step 03 does, so both agree on the run folder (otherwise
# "~/runs" would become a folder literally named ~ in the project root).
output_dir_raw <- as.character(tabflux_config$output$dir[[1]] %||% "")
# Inside the TabFlux container HOME is /tmp (set in the Dockerfile), so a ~
# output.dir would put the results in the container's /tmp, which is deleted
# with the container (docker run --rm). Stop before any work instead.
if (startsWith(output_dir_raw, "~") && identical(Sys.getenv("HOME"), "/tmp")) {
  stop("output.dir starts with '~', which inside the TabFlux container is /tmp ",
       "and is deleted with the container. Set output.dir to /work/out.",
       call. = FALSE)
}
output_dir_cfg <- path.expand(output_dir_raw)
if (!nzchar(output_dir_cfg)) {
  output_dir <- workdir
} else if (grepl("^(/|[A-Za-z]:)", output_dir_cfg)) {
  output_dir <- output_dir_cfg
} else {
  output_dir <- file.path(workdir, output_dir_cfg)
}
if (!check_only) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
}
if (!dir.exists(output_dir)) {
  # A check creates nothing here, so the folder may be missing: enough if a
  # run could create it, i.e. if the closest parent folder that exists can
  # be written.
  run_could_create_it <- check_only && file.access(nearest_existing_folder(output_dir), 2) == 0
  if (!run_could_create_it) {
    stop(sprintf("output.dir '%s' does not exist and could not be created.", output_dir))
  }
}
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = FALSE)
# The folder must also be writable. Without this check the first write into
# it is the lock folder below, whose dir.create() fails on a read-only folder
# too, and the run would stop saying that another run holds the lock, which
# hides the real cause. Same test and same message as step 03 (which the
# wrapper never reaches when this fails): file.access() mode 2 tests write
# permission (0 = allowed) and cannot tell the causes apart, so the message
# names them all.
if (dir.exists(output_dir) && file.access(output_dir, 2) != 0) {
  stop("Cannot write to the output folder '", output_dir, "' (output.dir). ",
       "It is read-only (a :ro mount, or the image's /work when output.dir is empty) ",
       "or belongs to another user. In the container set output.dir to the writable mount, ",
       "e.g. \"/work/out\"; if that folder belongs to root, see 'Container outputs are owned by root' ",
       "in the troubleshooting page.", call. = FALSE)
}

# ── One run at a time per run folder: lock folders ───────────────────────────
# Two runs started at the same time with the same output.run_date (empty =
# today), dataset.id, dataset.version, dataset.target and level, in the same
# output.dir, would write into one run folder: the steps of one would
# overwrite those of the other, and the report and tables left at the end
# would mix both runs without an error. So before anything runs, this run
# claims each of its run folders with a lock: an empty folder
# "<run folder>.lock" next to the run folder (not inside it: creating the run
# folder now would turn step 03's "Created new directory" into "Using
# existing directory" in every fresh report). dir.create() succeeds for only
# one of two runs that try to create the same folder, so only one run gets
# each lock; the other stops here, before step 01, naming the folder.
# Every lock is claimed before the first level runs and kept until this
# script ends, because the cross-level tables at the end read every level's
# metrics/ again.
# The locks are removed when this script ends: normally, after an error or
# after Ctrl+C. reg.finalizer(..., onexit = TRUE) asks R to run the clean-up
# at exit (a top-level script has no on.exit()). Only the locks this run
# created are removed (run_folder_locks), never one that another run holds.
# Not covered: a run ended by docker stop, docker kill or kill -9 runs no
# more R code and leaves its locks behind; the stop message below says to
# delete them then.
# During the run the step runner writes the name of the step it is running
# into the level's lock folder (running_step.txt), for the outcome file.
# A check (--check) claims no lock, as it writes into none of these folders;
# it stops, like a run, when another run holds one.
run_folder_locks <- character(0)   # the lock folders THIS run created
lock_cleanup <- new.env()          # an object whose clean-up R runs at exit
invisible(reg.finalizer(lock_cleanup, function(e) unlink(run_folder_locks, recursive = TRUE), onexit = TRUE))
for (tax_level_j in tax_levels) {
  run_folder_j <- file.path(output_dir, build_tax_level_save_dir(
    run_date = run_date, ds = ds, ver = ver, tax_level = tax_level_j, target = target
  ))
  lock_dir <- paste0(run_folder_j, ".lock")
  if (check_only) {
    lock_is_free <- !dir.exists(lock_dir)
  } else {
    lock_is_free <- dir.create(lock_dir, showWarnings = FALSE)
  }
  if (!lock_is_free) {
    # Who holds it: the line the other run wrote into info.txt (below). It
    # may not have written it yet, if it started a moment ago.
    info_file <- file.path(lock_dir, "info.txt")
    lock_holder <- "no details saved yet"
    if (file.exists(info_file)) {
      lock_holder <- paste(readLines(info_file, warn = FALSE), collapse = " ")
    }
    stop("Another TabFlux run is using the run folder '", basename(run_folder_j), "' (",
         lock_holder, "). Wait for it to finish, or give this run its own dataset.version ",
         "(in quotes, e.g. \"2\"). If no other run is active (a run ended with docker stop, ",
         "docker kill or kill -9 leaves its lock behind), delete the folder '", basename(lock_dir),
         "' in output.dir (", output_dir, ") and start again.", call. = FALSE)
  }
  if (check_only) next   # nothing to claim: look at the next level's lock
  run_folder_locks <- c(run_folder_locks, lock_dir)
  # Who holds the lock, for whoever finds it. The machine (host) belongs to
  # the process number: on a disk that several machines share, the number
  # alone does not say where to look whether that run is still going. In a
  # container the host is the container's ID, which docker ps lists.
  writeLines(sprintf("config %s, started %s, process %d, host %s", basename(config_path),
                     format(Sys.time(), "%Y-%m-%d %H:%M:%S"), Sys.getpid(), Sys.info()[["nodename"]]),
             file.path(lock_dir, "info.txt"))
}

# The cross-level folder: created now (not by a check), filled after the last
# level.
combined_dir <- file.path(output_dir, paste(run_date, ds, ver, "multi_tax_results", sep = "_"))
if (!check_only) {
  dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)
}
# Its name has no dataset.target, so an earlier run with the same date, id
# and version (another target, or an ordinary rerun) left its tables there.
# Say so now, before the long child runs, while they can still be copied
# away; they are replaced only once the last level has finished (below).
if (file.exists(file.path(combined_dir, "multi_tax_run_manifest.csv"))) {
  message("Note: ", basename(combined_dir), " already holds the cross-level tables of an earlier run; ",
          "the run replaces them after its last level. If they belong to a run with another ",
          "dataset.target, copy the folder away now.")
}

# ── Early check: can this run write into what earlier runs left here? ────────
# Run folders and the cross-level folder are named from the run date,
# dataset.id, dataset.version (and, for run folders, target and level), so a
# rerun on the same day reuses the folders an earlier run made. When that
# earlier run wrote as another user (usually root: a docker run without
# --user), this run cannot write into them. Without this check the wrapper
# computed whole levels first, then stopped at a later level's run folder or
# at the stacked tables after the last level, with R's bare "cannot open the
# connection".
# Checked: the cross-level folder and the run folder of every level still to
# run, each with everything inside it (a folder made by a --user run can hold
# a report_parts/ that a later root run made again as root). A path that does
# not exist yet is fine: this run creates it. output.dir itself is not
# checked here: the output folder block above has already stopped, naming
# output.dir, if this run cannot write into it. The reports in output.dir
# are not checked either: the move after each render deletes an old report
# before copying the new one, which needs write access to output.dir only.
# file.access(mode = 2) tests write permission: 0 = allowed.
# Output: a stop, before any level runs, listing up to five such paths.
find_unwritable_paths <- function(path) {
  if (!file.exists(path)) return(character(0))
  paths_inside <- list.files(path, recursive = TRUE, full.names = TRUE,
                             include.dirs = TRUE, all.files = TRUE, no.. = TRUE)
  all_paths <- c(path, paths_inside)
  all_paths[file.access(all_paths, 2) != 0]
}
paths_to_check <- combined_dir
for (level_to_check in tax_levels) {
  level_run_dir <- file.path(output_dir, build_tax_level_save_dir(
    run_date = run_date, ds = ds, ver = ver, tax_level = level_to_check, target = target
  ))
  paths_to_check <- c(paths_to_check, level_run_dir)
}
unwritable_paths <- character(0)
for (path_to_check in paths_to_check) {
  unwritable_paths <- c(unwritable_paths, find_unwritable_paths(path_to_check))
}
if (length(unwritable_paths) > 0) {
  stop("This run must write into folders or files that an earlier run left in output.dir ",
       "and that your user cannot change (usually a docker run without --user, which ",
       "writes as root; or a read-only mount). ", length(unwritable_paths),
       " such path(s), e.g.:\n  ",
       paste(utils::head(unwritable_paths, 5), collapse = "\n  "),
       "\nNo level was run. Give them back to your user (sudo chown -R; see the ",
       "troubleshooting page) or delete them, then run again.",
       call. = FALSE)
}

# ── The outcome file: how the run ended ──────────────────────────────────────
# <output.dir>/logs/run_outcome.tsv gets one row per run
# (add_run_outcome_row(), R/tabflux_wrapper_helpers.R). The row is written in
# one place only, a clean-up that R runs when this script ends, like the one
# of the locks above: after the last line, after an error or after Ctrl+C.
# It is set up here, after all the checks above: a start that one of them
# stopped has computed nothing and adds no row.
# run_end holds what the row will say; the code below keeps it up to date:
#   outcome    - "failure" until the last line of this script says "success";
#                "stopped" after Ctrl+C or a plain kill of the step runner;
#   failed_job - the part of the run under way, which is the one that failed
#                if the run ends there: the step runner and then the report of
#                a level, last the cross-level tables;
#   job_log    - the log of that part, "-" for none.
# No row either: a check, and a wrapper that is itself killed (kill, kill -9,
# docker stop, a closed terminal), which runs no more R code.
outcome_file <- file.path(output_dir, "logs", "run_outcome.tsv")
run_end <- new.env()
run_end$outcome <- "failure"
run_end$failed_job <- "-"
run_end$job_log <- "-"
write_outcome_row <- function(run_end) {
  add_run_outcome_row(outcome_file, run_end$outcome, run_end$failed_job, run_end$job_log)
}
if (!check_only) {
  invisible(reg.finalizer(run_end, write_outcome_row, onexit = TRUE))
}
# Ctrl+C while this script itself computes (e.g. the cross-level tables) ends
# it as an error does. globalCallingHandlers() has R call the function given
# here first, which notes that it was a stop. While a step or the report
# runs, R does not see Ctrl+C: run_child_process() returns status 130 then.
globalCallingHandlers(interrupt = function(condition) run_end$outcome <- "stopped")

# An outcome file that cannot be written (e.g. another user's run made it in a
# shared output.dir) does not stop the run, whose results do not depend on
# it: say now that the row will be missing. Tested: the file or, when there
# is none yet, its folder logs/.
outcome_path <- if (file.exists(outcome_file)) outcome_file else dirname(outcome_file)
if (file.exists(outcome_path) && file.access(outcome_path, 2) != 0) {
  message("Note: your user cannot write to ", outcome_path, ", so the outcome of the run will ",
          "not be recorded there. The run itself is not affected.")
}

# ── Where the steps write: output.dir, or a temporary folder in a check ──────
# In a check, each level gets a run folder in a temporary folder, with copies
# of what steps 01 to 10 look up from an earlier run into the real one
# (copy_saved_results_for_check(), R/tabflux_wrapper_helpers.R), and the lock
# folder that holds the name of the running step. R deletes its temporary
# folder when this script ends.
steps_output_dir <- output_dir
if (check_only) {
  steps_output_dir <- tempfile("tabflux_check_")
  for (level_to_check in tax_levels) {
    level_folder_name <- build_tax_level_save_dir(
      run_date = run_date, ds = ds, ver = ver, tax_level = level_to_check, target = target
    )
    check_run_folder <- file.path(steps_output_dir, level_folder_name)
    dir.create(paste0(check_run_folder, ".lock"), recursive = TRUE)
    copy_saved_results_for_check(file.path(output_dir, level_folder_name), check_run_folder)
  }
}

# Console: what is about to run.
if (check_only) {
  message("Check only: steps 01 to 10 of each level, in a temporary folder. Nothing is trained, ",
          "and no earlier result is changed.")
}
message("Wrapper config: ", config_path)
message("Report template: ", qmd_path)
message("Taxonomic levels: ", paste(vapply(tax_levels, format_tax_level_label, character(1)), collapse = ", "))

# Two collectors, one slot per level, filled in the loop:
#   combined_metrics - each level's metrics/performance_metrics_long.csv (one
#                      row per method x data split x metric), named by slug;
#   run_manifest     - one row per level: label, slug and the paths of its
#                      metrics table, run folder and report, so a number in
#                      the stacked table can be traced to its level's files.
combined_metrics <- vector("list", length(tax_levels))
run_manifest <- vector("list", length(tax_levels))
names(combined_metrics) <- vapply(tax_levels, make_tax_level_slug, character(1))

# First part of each level's temporary config name: the config's file name
# without extension (e.g. "config_metaflux_demo"), cut to 50 characters,
# every character other than A-Z, a-z, 0-9, ".", "_" or "-" replaced by "_"
# (one "_" per byte: "é" gives "__"). Any config name thus gives a short file
# name that is valid on every system. useBytes = TRUE works on the raw bytes,
# so a name in another text encoding cannot stop the wrapper (a plain gsub()
# stops on it: "input string 1 is invalid"). The replacement comes before the
# extension is cut, because file_path_sans_ext() can stop on such a name too.
config_file_stem <- gsub("[^A-Za-z0-9._-]", "_", basename(config_path), useBytes = TRUE)
config_file_stem <- tools::file_path_sans_ext(config_file_stem)
config_file_stem <- substr(config_file_stem, 1, 50)

# ── One child run per level ───────────────────────────────────────────────────
# Each pass: write a one-level config -> run the steps -> render the report ->
# move the HTML -> read the level's metrics into the collectors. Levels run
# one after another; the first failure stops the wrapper. In a check each
# pass ends after the steps.
for (i in seq_along(tax_levels)) {
  # This level as key (from tax_levels), label and slug (helpers above).
  tax_level_i <- tax_levels[[i]]
  tax_level_i_label <- format_tax_level_label(tax_level_i)
  tax_level_i_slug <- make_tax_level_slug(tax_level_i)

  # For the outcome file: this level's steps are now the part under way.
  run_end$failed_job <- sprintf("step_runner (level=%s)", tax_level_i_slug)

  # This level's config: the full config with this one level (step 03 stops
  # when it finds several) and the shared run date; in a check also the
  # temporary output folder.
  child_config <- tabflux_config
  child_config$output$run_date <- run_date
  child_config$dataset$tax_level <- normalize_tax_level_for_config(tax_level_i)
  if (check_only) {
    child_config$output$dir <- steps_output_dir
  }

  # Feature importance is the most expensive optional step (SHAP on TabPFN
  # costs one TabPFN call per explained sample; on the GPU workstation, TabFlux
  # 1.7.0, about 14 s in the amplicon demo and about 19 s in the cFMD case
  # study, step 19's time divided by its calls). importance.levels lists the
  # levels that keep it, matched in lowercase against the slug (asv, sgb,
  # genus, ...); every other level gets importance.method "none", so step 19
  # only prints a skip note. An empty list keeps it on for every level.
  importance_levels <- tolower(unlist(tabflux_config$importance$levels, use.names = FALSE))
  if (length(importance_levels) && !(tax_level_i_slug %in% importance_levels)) {
    child_config$importance$method <- "none"
    message(sprintf(
      "Feature importance switched off for '%s' (importance.levels = %s).",
      tax_level_i_label, paste(importance_levels, collapse = ", ")
    ))
  }

  # Write the level's config to <config name>_<slug>.yaml, e.g.
  # config_metaflux_demo_genus.yaml: step 02 prints this file name in the
  # report ("Config source:"). Each level's file goes into a new, empty folder
  # of its own (tempfile() names it, inside R's temporary folder), so the name
  # needs no random part. The child run finds the file through TABFLUX_CONFIG
  # (set below). R deletes its temporary folder when the wrapper ends, so the
  # config you passed is the only record of the settings.
  child_config_dir <- tempfile("tabflux_level_config_")
  dir.create(child_config_dir)
  child_config_path <- file.path(child_config_dir,
                                 paste0(config_file_stem, "_", tax_level_i_slug, ".yaml"))
  yaml::write_yaml(child_config, child_config_path)

  # Where this level's outputs will be, known before it runs: its run folder
  # (steps_output_dir + build_tax_level_save_dir()), the metrics table stacked
  # later (performance_metrics_long.csv, written by step 17,
  # scripts/steps/17_save_metrics.R) and the report's file name.
  child_save_dir <- file.path(
    steps_output_dir,
    build_tax_level_save_dir(
      run_date = run_date,
      ds = ds,
      ver = ver,
      tax_level = tax_level_i,
      target = target
    )
  )
  child_metrics_path <- file.path(child_save_dir, "metrics", "performance_metrics_long.csv")
  # Report name: <template name>_<dataset.version>_<slug>.html, e.g.
  # tabflux_demo_sgb.html. The version keeps apart the reports of two runs
  # with different dataset.version values. Run date, dataset.id and
  # dataset.target are not in the name: a later run with the same template,
  # version and level replaces the earlier report in output.dir.
  child_output_filename <- sprintf(
    "%s_%s_%s.html",
    tools::file_path_sans_ext(basename(qmd_path)),
    ver,
    tax_level_i_slug
  )
  # Quarto writes the --output file into the folder it is started in. The
  # loop starts it in the template's folder (analysis/), where the template's
  # embed-resources setting (it packs figures, styles and scripts into the
  # HTML file itself) finds the companion _files/ folder; started elsewhere,
  # the render fails. The loop then moves the HTML to the output folder.
  child_output_in_analysis <- file.path(dirname(qmd_path), child_output_filename)
  child_output_final <- file.path(output_dir, child_output_filename)
  # A report of that name is already there (from an ordinary rerun, or from
  # a run with another dataset.target or dataset.id under the same version):
  # say so before the long child run, while it can still be copied away.
  # Rebuilding it later needs no computing, from its run folder. The rebuild
  # command names the template this run renders (qmd_path), written as it is
  # typed from the project root (analysis/<template file>), not as a full
  # path inside this machine or container.
  if (file.exists(child_output_final)) {
    rebuild_template <- file.path("analysis", basename(qmd_path))
    message("Note: ", child_output_filename, " already exists in output.dir; the run's report will ",
            "replace it. If it belongs to a run with another dataset.target or dataset.id, copy it ",
            "away now, or rebuild it later from its run folder (TABFLUX_RUN_DIR=<full path of the ",
            "run folder> quarto render ", rebuild_template, ").")
  }

  # Progress line: a child run can take a while.
  what_runs <- if (check_only) "Checking the input and settings" else "Running full pipeline"
  message(sprintf(
    "%s for taxonomic level '%s' (%d/%d).",
    what_runs,
    tax_level_i_label,
    i,
    length(tax_levels)
  ))

  # Run the level as two child processes, both started in the template's
  # folder (analysis/):
  #   1. the step runner (scripts/tabflux_run_level.R): the 19 step files in
  #      one R process; each step's printed text and figures are saved in
  #      <child_save_dir>/report_parts/<step>/;
  #   2. only when part 1 succeeded, and never in a check: Quarto renders the
  #      report template (qmd_path), which shows those saved outputs.
  # Why analysis/: Quarto writes the HTML and its _files/ folder there, and R
  # reads its start-up files (.Renviron, .Rprofile) first from the folder it
  # starts in, so both parts read the same ones.
  # Settings reach both parts through five environment variables:
  #   TABFLUX_CONFIG         the one-level config written above (read by
  #                          step 02)
  #   TABFLUX_WORKDIR        the project root: last fallback of step 01's
  #                          resolve_project_root(); fallback of the step
  #                          runner and the report, which first look one
  #                          folder above their own (scripts/, analysis/)
  #   TABFLUX_NOTEBOOK_PATH  the report template: step 01 starts its search
  #                          for the project root in its folder
  #   TABFLUX_RUN_DIR        child_save_dir: the step runner stops if step 03
  #                          makes a different run folder; the report reads
  #                          report_parts/ from it
  #   TABFLUX_CHECK          "1" in a check, else empty: the step runner then
  #                          stops after step 10, and step 02 installs no
  #                          R package
  # They are set in this R process, so both children inherit them.
  # system2()'s own `env =` argument is not used because on Windows it does
  # not reach Rscript or quarto (see ?system2).
  # status: the two exit codes (0 = success), $run for the steps and $render
  # for the report (NA when no render was tried: the steps failed, or a
  # check).
  status <- local({
    # Work in the template's folder. Keep the current folder and the five
    # variables' values (NA = unset): on.exit() puts them back when this block
    # ends, also after an error.
    old_wd <- setwd(dirname(qmd_path))
    old_env <- Sys.getenv(c("TABFLUX_CONFIG", "TABFLUX_WORKDIR", "TABFLUX_NOTEBOOK_PATH",
                            "TABFLUX_RUN_DIR", "TABFLUX_CHECK"),
                          unset = NA)
    on.exit({
      setwd(old_wd)
      for (var in names(old_env)) {
        if (is.na(old_env[[var]])) {
          Sys.unsetenv(var)
        } else {
          # Sys.setenv() wants name = value arguments; build them from the
          # variable name held in `var`.
          do.call(Sys.setenv, as.list(stats::setNames(old_env[[var]], var)))
        }
      }
    })
    # The five variables for both child processes (list above).
    Sys.setenv(
      TABFLUX_CONFIG = child_config_path,
      TABFLUX_WORKDIR = workdir,
      TABFLUX_NOTEBOOK_PATH = qmd_path,
      TABFLUX_RUN_DIR = child_save_dir,
      TABFLUX_CHECK = if (check_only) "1" else ""
    )

    # Part 1, the computing: every step of this level, in a new R process
    # (the Rscript of the R running this wrapper). The step runner prints a
    # start and an end line per step, and the steps' own output, to the
    # console; printed text can arrive late, in bursts (run_step() in
    # R/tabflux_runner_helpers.R). Exit status 0 = every step ran; anything
    # else = the run stopped (a step failed, step 03 made a different run
    # folder, the run could not start, or it was stopped from outside), and
    # its last lines say why. run_child_process()
    # (R/tabflux_wrapper_helpers.R) also tells Ctrl+C from a failure.
    step_runner_path <- file.path(workdir, "scripts", "tabflux_run_level.R")
    run_status <- run_child_process(file.path(R.home("bin"), "Rscript"), step_runner_path)

    # Part 2, the report: only after a complete run; NA = not attempted.
    # --output names the HTML file; Quarto writes it in its start folder,
    # analysis/.
    # Quarto renders a private copy of the template, with a random name, in
    # the same analysis/ folder. Quarto names its temporary files after the
    # file it renders (<name>.rmarkdown, <name>.knit.md, <name>_files/) and
    # deletes them when the render ends. Two runs started from one TabFlux
    # folder (one container or one checkout) whose reports started within
    # about a second shared these files: one render stopped with "cannot
    # open file 'tabflux.qmd'", and the other could show the other run's
    # results. With a copy each render has its own temporary files. The copy
    # is identical to the template, so the report comes out the same, and
    # child_output_filename (built from the template's own name) still names
    # the HTML. on.exit() deletes the copy when this block ends, also after
    # an error, with its <copy name>_files/ folder: the shipped template
    # packs everything into the HTML and Quarto removes that folder itself,
    # but a template without embed-resources would leave one per run (its
    # HTML, moved to output.dir below, cannot use it there anyway). Also
    # deleted: <copy name>.rmarkdown, which Quarto leaves behind when Ctrl+C
    # ends the render. A Quarto error message names the copy; its line numbers
    # are those of the template.
    render_status <- NA
    if (identical(run_status, 0L) && !check_only) {
      run_end$failed_job <- sprintf("report (level=%s)", tax_level_i_slug)
      template_stem <- tools::file_path_sans_ext(basename(qmd_path))
      render_copy <- tempfile(pattern = paste0(template_stem, "_render_"),
                              tmpdir = dirname(qmd_path), fileext = ".qmd")
      render_copy_files <- paste0(tools::file_path_sans_ext(render_copy), c("_files", ".rmarkdown"))
      if (!file.copy(qmd_path, render_copy)) {
        stop("Could not copy the report template to ", render_copy,
             ": the folder of the report template must be writable.", call. = FALSE)
      }
      on.exit(unlink(c(render_copy, render_copy_files), recursive = TRUE), add = TRUE)
      render_status <- run_child_process(
        quarto_bin,
        c("render", render_copy, "--output", child_output_filename)
      )
    }

    list(run = run_status, render = render_status)
  })

  # Stop at the first failed level, so the cross-level tables never mix
  # finished and unfinished levels (earlier levels keep their run folders and
  # reports). One message per case:
  #   "Run stopped" ("Check stopped" in a check): someone stopped it, with
  #     Ctrl+C or a plain kill.
  #   "Child run failed" ("Check failed" in a check): the step runner stopped.
  #     Its last lines, just above, say why: a step's code or figures failed,
  #     step 03 made a different run folder from child_save_dir, or the runner
  #     could not start (e.g. the evaluate or knitr package is missing). A
  #     step that failed after step 03 had made the run folder saved its
  #     output, error included, in report_parts/<step>/output.txt; an earlier
  #     failure saved nothing (a report_parts/ folder already there is from an
  #     earlier run). No report.
  #     Not so when the step runner was killed from outside (status 137,
  #     below): it could print nothing, and the second line of the message
  #     says what that usually means instead.
  #   "Child render failed": every step ran, but Quarto could not build the
  #     report (its error is printed above). All step outputs are saved, so
  #     the report can be rebuilt without computing, from the project root:
  #       TABFLUX_RUN_DIR=<full path of the run folder> \
  #         quarto render analysis/tabflux.qmd
  # First, for the outcome file: the step that was running and its log.
  if (!identical(status$run, 0L)) {
    failed <- find_failed_step(child_save_dir, start_folder)
    run_end$failed_job <- sprintf("%s (level=%s)", failed$step, tax_level_i_slug)
    run_end$job_log <- failed$log
  }
  # Status 130 = Ctrl+C, 143 = a plain kill, of the step runner or of Quarto
  # (run_child_process(), R/tabflux_wrapper_helpers.R).
  if (any(c(status$run, status$render) %in% c(130L, 143L))) {
    run_end$outcome <- "stopped"
    what_stopped <- if (check_only) "Check" else "Run"
    stop(what_stopped, " stopped by Ctrl+C or kill at ", run_end$failed_job, ".", call. = FALSE)
  }
  if (!identical(status$run, 0L)) {
    # Status 137 (= 128 + 9): something outside stopped the step runner with
    # signal 9 (SIGKILL, a stop the process cannot catch), so it could not
    # print a reason itself. A failed step gives status 1, never this number.
    # The usual sender is the system's out-of-memory killer: the step runner
    # plus its worker R processes (each with its own copy of the data) needed
    # more memory than the machine, Docker or the job scheduler allows. docker
    # stop or a job's time limit also give 137.
    if (identical(status$run, 137L)) {
      failure_explanation <- paste0(
        "Status ", status$run, " means the step runner was killed from outside, most often ",
        "by the system for lack of memory (docker stop or a job's time limit also do this). ",
        "The last '== Step ... started' line above names the step. Each parallel worker is ",
        "a separate R process with its own copy of the data: lower execution.num_jobs ",
        "(tuning, steps 13-14) or execution.num_threads (feature importance, step 19), ",
        "or run with more memory (Docker Desktop: Settings > Resources; raise any ",
        "docker --memory or job scheduler limit)."
      )
    } else if (check_only) {
      failure_explanation <- paste0(
        "Its last lines above say why. A file they name in the check's temporary folder ",
        "is deleted now."
      )
    } else {
      failure_explanation <-
        "Its last lines above say why and, when the failed step's output was saved, where."
    }
    what_failed <- if (check_only) "Check" else "Child run"
    stop(
      sprintf("%s failed for taxonomic level '%s': the step runner stopped with status %s.\n",
              what_failed, tax_level_i_label, status$run),
      failure_explanation
    )
  }
  # A check ends here for this level: no report, no metrics.
  if (check_only) next
  if (!identical(status$render, 0L)) {
    stop(sprintf("Child render failed for taxonomic level '%s'.", tax_level_i_label))
  }

  # Move the finished HTML from analysis/ to the output folder. file.rename()
  # fails across file systems ("Invalid cross-device link"), which is the
  # container case: code in the image, output on a mounted volume. Then copy
  # and delete instead. suppressWarnings() hides the warning file.rename()
  # gives in that case, since the next lines handle it.
  # Before the copy, delete a report of the same name already in the output
  # folder (an earlier run with the same template, dataset.version and
  # level). The copy cannot write over a file that belongs to another user,
  # typically root after a docker run without --user; deleting it needs
  # write access to the output folder only, which the wrapper and step 03
  # have checked. Without the delete, the old report would keep the expected
  # name, the manifest would point to it, and the new one would be lost with
  # the container. unlink() of a missing file does nothing, so a first run
  # is unchanged.
  # If the copy still fails, the run stops: every step ran and the run folder
  # is complete, so the report can be rebuilt from it without computing.
  if (!suppressWarnings(file.rename(child_output_in_analysis, child_output_final))) {
    unlink(child_output_final)
    if (file.copy(child_output_in_analysis, child_output_final, overwrite = TRUE)) {
      unlink(child_output_in_analysis)
    } else {
      stop("Could not write the report to ", child_output_final, ". ",
           "Every step ran and the run folder ", child_save_dir, " is complete: once the ",
           "output folder can be written again, rebuild the report from it without ",
           "computing ('Rebuild the report' in the documentation).", call. = FALSE)
    }
  }

  # The level's metrics table (step 17) must exist before the level counts as
  # done.
  if (!file.exists(child_metrics_path)) {
    stop(sprintf(
      "Expected metrics file for taxonomic level '%s' was not created at '%s'.",
      tax_level_i_label,
      child_metrics_path
    ))
  }

  # Read the level's long metrics table into its slot. Step 17 already added
  # the tax_level and tax_level_key columns, so the levels stay apart after
  # stacking. check.names = FALSE keeps the column names as written.
  combined_metrics[[tax_level_i_slug]] <- utils::read.csv(
    child_metrics_path,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  # The level's manifest row: label, slug, and the paths of its metrics table,
  # run folder and report. The paths start from the folder the manifest is
  # saved in (combined_dir); the run folders and reports sit next to it in
  # output.dir, so each path starts with "../", e.g.
  # ../<run folder>/metrics/performance_metrics_long.csv. They still lead to
  # the files when output.dir is moved or copied, and do not show where it sat
  # on the machine of the run.
  level_run_folder <- file.path("..", basename(child_save_dir))
  run_manifest[[i]] <- data.frame(
    tax_level = tax_level_i_label,
    tax_level_key = tax_level_i_slug,
    metrics_path = file.path(level_run_folder, "metrics", basename(child_metrics_path)),
    save_dir = level_run_folder,
    output_file = file.path("..", basename(child_output_final)),
    stringsAsFactors = FALSE
  )
}

# A check is over: steps 01 to 10 of every level ran. quit() ends the script
# here, before the cross-level tables.
if (check_only) {
  message("Check passed: steps 01 to 10 ran for every taxonomic level. Not tested: the training ",
          "and all that follows it (steps 11 to 19), its memory and time, and the report.")
  quit(save = "no", status = 0)
}

# ── Cross-level tables ────────────────────────────────────────────────────────
# For the outcome file: the part now under way.
run_end$failed_job <- "cross_level_tables"

# Stack the per-level tables into one long table, one row per level x method
# x data split x metric (columns tax_level, tax_level_key, data_split, target,
# n_samples, n_features, method, learner_id, metric, value, sd, ci_low,
# ci_high), and the manifest rows into one table. The stacked table answers
# the cross-level question: which level gives the best classifier?
performance_metrics_all_tax_levels <- do.call(rbind, combined_metrics)
run_manifest_df <- do.call(rbind, run_manifest)

# Clear the earlier run's cross-level files before writing this run's (the
# note before the level loop said they would be replaced). The folder is
# shared by every run with the same date, dataset.id and dataset.version, and
# the per-group (LODO) files below are written only when some level has
# dataset.group set: without this, an ungrouped run would leave a grouped
# run's per-group table and figure next to its own tables, with nothing to
# tell them apart (they have no target column). Done here, after every level
# has finished: a failed child run stops the wrapper before this point and
# leaves the earlier tables whole. Only files this script writes are
# removed; anything else in the folder stays.
unlink(file.path(combined_dir, c(
  "fold_metrics_all_tax_levels.csv",
  "lodo_metrics_all_tax_levels.csv",
  "lodo_metrics_all_tax_levels_wide.csv",
  "lodo_metrics_all_tax_levels.png",
  "lodo_metrics_all_tax_levels.svg"
)))

combined_metrics_path <- file.path(combined_dir, "performance_metrics_all_tax_levels.csv")
combined_metrics_rds_path <- file.path(combined_dir, "performance_metrics_all_tax_levels.rds")
manifest_path <- file.path(combined_dir, "multi_tax_run_manifest.csv")

# Save the stacked table as CSV (to read) and RDS (keeps the column types),
# and the manifest as CSV.
utils::write.csv(
  performance_metrics_all_tax_levels,
  combined_metrics_path,
  row.names = FALSE
)
saveRDS(performance_metrics_all_tax_levels, combined_metrics_rds_path)
utils::write.csv(run_manifest_df, manifest_path, row.names = FALSE)

# ── Fold-level and per-group metrics across levels ────────────────────────────
# Step 14 of each level (scripts/steps/14_benchmark.R) also writes
# metrics/fold_metrics.csv (one row per method x outer fold) and, when
# dataset.group is set, metrics/lodo_metrics.csv (the same rows labelled with
# the held-out group or groups). Stacked across levels, they show the spread
# behind the averaged scores, per fold and per group.

# Stack one metrics file across levels.
# Input: a file name inside each level's metrics/ folder; the run folders come
#   from run_manifest_df ("../<run folder>", read from combined_dir).
# Output: one data frame with tax_level and tax_level_key as its first two
#   columns, or NULL when no level has the file. A level without it is
#   skipped (e.g. lodo_metrics.csv in a run without dataset.group).
# check.names = FALSE keeps metric columns such as "balanced accuracy" as
# written: read.csv() would make it "balanced.accuracy", which the wide table
# and the figure below do not find.
read_level_metrics <- function(file_name) {
  tables <- list()
  for (i in seq_len(nrow(run_manifest_df))) {
    path <- file.path(combined_dir, run_manifest_df$save_dir[i], "metrics", file_name)
    if (!file.exists(path)) next   # e.g. lodo_metrics.csv in an ungrouped run
    table_i <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    table_i$tax_level <- run_manifest_df$tax_level[i]
    table_i$tax_level_key <- run_manifest_df$tax_level_key[i]
    tables[[i]] <- table_i[, c("tax_level", "tax_level_key",
                               setdiff(names(table_i), c("tax_level", "tax_level_key")))]
  }
  if (!length(tables)) return(NULL)
  do.call(rbind, tables)
}

# Fold-level table: one row per level x method x outer fold, with n_test and
# the class counts of each fold's test part.
fold_metrics_all <- read_level_metrics("fold_metrics.csv")
if (!is.null(fold_metrics_all)) {
  fold_all_path <- file.path(combined_dir, "fold_metrics_all_tax_levels.csv")
  utils::write.csv(fold_metrics_all, fold_all_path, row.names = FALSE)
  message("Saved fold-level metrics for all levels to: ", fold_all_path)
}

# Per-group table: the fold rows labelled with the held-out group(s), column
# heldout_dataset. Under LODO (leave-one-dataset-out, evaluation.outer
# "lodo") each fold holds out one group; under grouped cross-validation, a
# slice of the groups. The files are named lodo_* in both cases; the console
# messages below say "per-group", which is true under both. Skipped when
# no level wrote lodo_metrics.csv (dataset.group empty).
lodo_metrics_all <- read_level_metrics("lodo_metrics.csv")
if (!is.null(lodo_metrics_all)) {
  lodo_all_path <- file.path(combined_dir, "lodo_metrics_all_tax_levels.csv")
  utils::write.csv(lodo_metrics_all, lodo_all_path, row.names = FALSE)
  message("Saved per-group fold metrics for all levels to: ", lodo_all_path)

  # Levels in the order the config lists them: the column order of the wide
  # table and the panel order of the figure.
  level_order <- unique(run_manifest_df$tax_level)

  # Wide view: for balanced accuracy and AUC (AUC only for two classes), one
  # block per method and metric: held-out groups down the rows, levels across
  # the columns, a "mean" row at the bottom; an empty cell = not scored at
  # that level. Under LODO it answers "which level transfers to which group".
  # Under grouped cross-validation a row is one fold, "fold <i> (<k> groups)"
  # when it holds out several (the long CSV lists them), "<group> (fold <i>)"
  # when a repeated design holds out one group in several folds. Each level
  # draws its own folds (step 09), so a row joins the levels only where their
  # folds held out the same groups: at a level that dropped samples (no reads
  # at that level, step 06), a fold with other groups gets its own row, its
  # label followed by the levels that ran it in brackets.
  lodo_wide <- pivot_lodo_metrics_wide(lodo_metrics_all, level_order = level_order)
  lodo_wide_path <- file.path(combined_dir, "lodo_metrics_all_tax_levels_wide.csv")
  utils::write.csv(lodo_wide, lodo_wide_path, row.names = FALSE, na = "")
  message("Saved wide group-by-rank table to: ", lodo_wide_path)

  # Per-group figure: balanced accuracy per held-out group (per fold under
  # grouped cross-validation; evaluation.outer sets title and axis to match),
  # one panel per level, one bar colour per method, a dotted line at chance
  # (1 / number of classes). The subtitle says whether the bars are nested
  # estimates (evaluation.nested TRUE) or non-nested ones, so the figure reads
  # correctly on its own. Needs ggplot2 (no figure without it); the long CSV
  # above is always written, so plot_lodo_metrics_by_level() can draw it later.
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    # selecting: already TRUE or FALSE (load_tabflux_config() checked it),
    # read with isTRUE() as step 03 does, so the subtitle names feature
    # selection only when the levels ran it.
    lodo_plot <- plot_lodo_metrics_by_level(
      lodo_metrics_all, level_order = level_order,
      nested = isTRUE(tabflux_config$evaluation$nested),
      outer = as.character(tabflux_config$evaluation$outer[[1]]),
      selecting = isTRUE(tabflux_config$preprocessing$selecting[[1]])
    )
    lodo_plot_path <- file.path(combined_dir, "lodo_metrics_all_tax_levels.png")
    ggplot2::ggsave(lodo_plot_path, lodo_plot, width = 12, height = 9, dpi = 300, bg = "white")
    # Vector copy next to it (needs svglite), for a figure to scale or edit.
    if (requireNamespace("svglite", quietly = TRUE)) {
      ggplot2::ggsave(sub("\\.png$", ".svg", lodo_plot_path), lodo_plot,
                      width = 12, height = 9, device = svglite::svglite, bg = "white")
    }
    message("Saved per-group figure to: ", lodo_plot_path)
  }
}

# Console: where the cross-level files are, then the stacked table itself.
message("Saved combined metrics to: ", combined_metrics_path)
message("Saved run manifest to: ", manifest_path)
print(performance_metrics_all_tax_levels)

# Nothing is left to do: the row that the clean-up now adds to the outcome
# file says "success".
run_end$outcome <- "success"
run_end$failed_job <- "-"
