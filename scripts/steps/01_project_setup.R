# =============================================================================
# Step 01 of 19: Project Setup
# =============================================================================
# Why this step
#   Steps 02 and 03 build the paths to the config, the helpers in R/, the input
#   files and the output folder from the project folder (the one that holds
#   config.yaml, R/ and input/), not from R's working folder: the step runner
#   (scripts/tabflux_run_level.R) runs every step in analysis/, and a run by
#   hand may start anywhere. This step finds the project folder and stores it
#   as WORKDIR.
#
# Takes in (first step: nothing from earlier steps; no file is read)
#   - TABFLUX_NOTEBOOK_PATH, TABFLUX_WORKDIR: optional environment variables
#     (settings handed to R by the shell or a script), set by the wrapper
#     (scripts/run_multi_tax_levels.R) for every taxonomic level
#   - R's working folder
# What it does: looks for the project folder in this order
#   1. Picks a starting file: TABFLUX_NOTEBOOK_PATH (a file inside the project;
#      the wrapper sets it to the report template, by default
#      analysis/tabflux.qmd); else the file knitr (the R package Quarto uses
#      to run R code) is rendering, none under the step runner; else the file
#      in the active editor tab (RStudio, Positron, VS Code's R extension).
#   2. Walks up from that file's folder, one parent folder at a time, to the
#      first folder that holds config.yaml, R/ and input/.
#   3. Without a starting file, or when the walk finds nothing: tries R's
#      working folder, its parent, then TABFLUX_WORKDIR (the project folder
#      itself). If none qualifies, stops with "Could not resolve the project
#      root".
#   4. Stores the folder found as WORKDIR and makes it R's working folder.
# Produces
#   - WORKDIR -> step 02 (config file, helper files in R/, the project's
#     .Renviron for TabPFN) and step 03 (relative paths in the config: input
#     files, input.cfmd.cache_dir, output.dir; also the default output
#     folder). No later step uses it.
#   - Files: none (step 03 makes the run folder).
#   - In the report: nothing; the section shows only its heading and text.
# Run by hand: nothing has to run before it. It finds the project when R works
#   in the project folder or a folder directly inside it (e.g. analysis/), when
#   this file is in the active editor tab (RStudio, Positron, VS Code), or when
#   TABFLUX_WORKDIR is set (docs/getting-started/interactive.md); normally the
#   step runner runs all 19.
# Former notebook chunk: "setting wd" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# Find the project folder, trying the ways listed in the header in that order.
# Input: no arguments; reads TABFLUX_NOTEBOOK_PATH, TABFLUX_WORKDIR and R's
#   working folder, and asks knitr and the editor (discover_notebook_path()).
# Returns: the project folder's path, stored as WORKDIR at the end of this
#   step; stops with an error when no folder qualifies. The function stays in
#   the R session after the step, but nothing calls it again.
resolve_project_root <- function() {

  # TRUE when `path` is the project folder: it holds config.yaml, R/ and
  # input/. Used by both searches below. scripts/run_multi_tax_levels.R has its
  # own copy of this test that also requires analysis/, because only the
  # wrapper needs the report template. Keep the three shared conditions
  # identical, or the wrapper and this step can disagree on the project folder.
  is_project_root <- function(path) {
    file.exists(file.path(path, "config.yaml")) &&
      dir.exists(file.path(path, "R")) &&
      dir.exists(file.path(path, "input"))
  }

  # The file the upward search starts from: the first of these that is set
  # ("" = not available; a lookup that fails with an error also gives ""):
  #   1. TABFLUX_NOTEBOOK_PATH, set by the wrapper;
  #   2. the file knitr is rendering, as a full path (dir = TRUE), else as a
  #      bare name; knitr gives nothing outside a render;
  #   3. the file in the active editor tab, through the rstudioapi package.
  #      RStudio, Positron and VS Code's R extension (by default) answer it,
  #      so a file from another TabFlux folder open there wins over R's
  #      working folder. Empty under Rscript (how the wrapper starts the step
  #      runner) or without that package.
  # Returns that path, or "" when none is set. Used once, just below.
  discover_notebook_path <- function() {
    candidates <- c(
      Sys.getenv("TABFLUX_NOTEBOOK_PATH", unset = ""),
      tryCatch(knitr::current_input(dir = TRUE), error = function(e) ""),
      tryCatch(knitr::current_input(), error = function(e) ""),
      tryCatch({
        if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
          rstudioapi::getSourceEditorContext()$path
        } else {
          ""
        }
      }, error = function(e) "")
    )

    # Keep the ones that are set; the first one wins.
    candidates <- candidates[nzchar(candidates)]
    if (!length(candidates)) {
      return("")
    }

    normalizePath(candidates[[1]], winslash = "/", mustWork = FALSE)
  }

  notebook_path <- discover_notebook_path()

  # Search 1: walk up from the folder of the starting file (notebook_path; a
  # folder given as the starting point is used as it is), one parent folder at
  # a time, and return the first folder that qualifies.
  if (nzchar(notebook_path)) {
    notebook_dir <- if (dir.exists(notebook_path)) notebook_path else dirname(notebook_path)
    search_path <- notebook_dir

    repeat {
      if (is_project_root(search_path)) {
        return(search_path)
      }

      parent_path <- dirname(search_path)
      if (identical(parent_path, search_path)) {
        # Top of the file system (dirname() returns the same folder) and no
        # folder qualified: go on to search 2.
        break
      }
      search_path <- parent_path
    }
  }

  # Search 2, the fallbacks, in this order: R's working folder (the project
  # folder when R works there), its parent (when R works in a folder directly
  # inside the project, e.g. analysis/; listed twice, as dirname() and ".."),
  # and TABFLUX_WORKDIR, the project folder named outright (set it yourself
  # when a run by hand stops below).
  candidate_paths <- c(
    getwd(),
    dirname(getwd()),
    file.path(getwd(), ".."),
    Sys.getenv("TABFLUX_WORKDIR", unset = "")
  )

  # Drop an unset TABFLUX_WORKDIR, write each path in full (normalizePath())
  # and drop duplicates, such as the parent listed twice.
  candidate_paths <- unique(vapply(candidate_paths[nzchar(candidate_paths)], function(path) {
    normalizePath(path, winslash = "/", mustWork = FALSE)
  }, character(1)))

  # Return the first fallback that qualifies.
  for (candidate_path in candidate_paths) {
    if (is_project_root(candidate_path)) {
      return(candidate_path)
    }
  }

  # No folder qualified: stop, and name the fix in the message.
  stop("Could not resolve the project root. Set TABFLUX_WORKDIR before running the steps.")
}

# Store the project folder as WORKDIR (read by steps 02 and 03) and make it R's
# working folder. Under the step runner that lasts only until this step ends:
# the runner runs every step in analysis/. Run by hand, it stays. No step
# relies on the working folder: steps 02 and 03 build their paths from
# WORKDIR, and later steps use the paths step 03 builds.
WORKDIR <- resolve_project_root()
setwd(WORKDIR)
# ---- End of step code ----
