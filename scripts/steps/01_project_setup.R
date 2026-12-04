# =============================================================================
# Step 01 of 19: Project Setup
# =============================================================================
# Report section "Project Setup". This code was the chunk "setting wd" of the
# former notebook analysis/tabflux.qmd; it is copied below unchanged, apart from
# one message, reworded so it no longer speaks of the notebook or of rendering.
#
# What it is for
#   Finds the project folder: the one that holds config.yaml, the helper functions
#   in R/ and the input data in input/. Steps 02 and 03 build the paths to the
#   config, the helpers and the input files from it, so those paths do not depend
#   on the folder R happens to be working in. No data is read here.
#
# Takes in
#   - nothing from earlier steps: this is the first step
#   - two optional environment variables (settings handed to R by the shell or by
#     a script); scripts/run_multi_tax_levels.R sets both for each level:
#       TABFLUX_NOTEBOOK_PATH  a file inside the project (normally
#                              analysis/tabflux.qmd); the search starts in its folder
#       TABFLUX_WORKDIR        the project folder itself, the last fallback
#   - the folder R is working in (another fallback)
#   - files: none read; it only checks whether config.yaml, R/ and input/ exist in
#     each folder it tries
#
# What it does
#   1. Picks a starting point: TABFLUX_NOTEBOOK_PATH, else the file knitr is
#      rendering (only during a Quarto render, as when this code was a notebook
#      chunk; under scripts/tabflux_run_level.R there is none), else the file
#      open in the RStudio editor.
#   2. Walks up from there one parent folder at a time until a folder holds
#      config.yaml, R/ and input/.
#   3. If that finds nothing, tries the working folder, its parent and
#      TABFLUX_WORKDIR; if none qualifies, stops and asks for TABFLUX_WORKDIR.
#   4. Stores the answer as WORKDIR and makes it the working folder (setwd).
#
# Produces
#   - WORKDIR: the project folder -> step 02 Methods and Libraries (config file,
#     helper files in R/ and, for TabPFN, the project's .Renviron) and step 03 Set
#     Parameters (relative paths in the config: input files, the cFMD download
#     folder and output.dir; also the default output folder). No step after 03
#     uses it.
#   - resolve_project_root(): the search itself; it stays in the session, but
#     nothing calls it again
#   - the working folder: the project folder, but only until this step ends.
#     scripts/tabflux_run_level.R runs every step in analysis/ and puts the
#     working folder back after each one, as knitr did between chunks.
#   - files in the run folder: none (step 03 creates the run folder)
#   - in the report: nothing; the section shows only its heading and text
#
# Random numbers
#   None.
#
# To run it by hand: nothing has to run before it. Start R in the project folder or
# in analysis/, run it from this file open in RStudio, or set TABFLUX_WORKDIR first.
# Run by hand, the working folder stays at the project folder afterwards; no later
# step depends on that. Normally scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md).
# =============================================================================

# ---- Step code (moved from the notebook chunk "setting wd") ----
# Find the repository root. The notebook lives in analysis/; config.yaml, the
# R/ helpers and the input/ data sit at the root.
# Output: WORKDIR. Every later chunk builds its paths from it, because knitr
# resets the working directory between chunks.
# Two optional environment variables steer the search, both set by
# scripts/run_multi_tax_levels.R for each child render (along with
# TABFLUX_CONFIG, which the next chunk reads):
#   TABFLUX_NOTEBOOK_PATH  – this .qmd; the search starts there and walks up
#                            one parent folder at a time
#   TABFLUX_WORKDIR  – the root itself (last-resort fallback)
resolve_project_root <- function() {

  # A directory is the project root if it contains config.yaml, R/, and input/.
  # scripts/run_multi_tax_levels.R has its own copy of this test that also
  # requires analysis/ (it must find the .qmd to render); this one leaves
  # analysis/ out on purpose. Keep the three shared conditions identical.
  is_project_root <- function(path) {
    file.exists(file.path(path, "config.yaml")) &&
      dir.exists(file.path(path, "R")) &&
      dir.exists(file.path(path, "input"))
  }

  # Try multiple sources to locate the current notebook file, in priority order:
  # 1. Explicit env var  2. knitr (with/without dir)  3. RStudio API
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

    candidates <- candidates[nzchar(candidates)]
    if (!length(candidates)) {
      return("")
    }

    normalizePath(candidates[[1]], winslash = "/", mustWork = FALSE)
  }

  notebook_path <- discover_notebook_path()

  # Walk up the directory tree from the notebook location until the root is found.
  if (nzchar(notebook_path)) {
    notebook_dir <- if (dir.exists(notebook_path)) notebook_path else dirname(notebook_path)
    search_path <- notebook_dir

    repeat {
      if (is_project_root(search_path)) {
        return(search_path)
      }

      parent_path <- dirname(search_path)
      if (identical(parent_path, search_path)) {
        # Reached the filesystem root without finding the project root.
        break
      }
      search_path <- parent_path
    }
  }

  # Fallback: check the current working directory, its parent, and the
  # TABFLUX_WORKDIR env var (useful for non-interactive rendering).
  candidate_paths <- c(
    getwd(),
    dirname(getwd()),
    file.path(getwd(), ".."),
    Sys.getenv("TABFLUX_WORKDIR", unset = "")
  )

  candidate_paths <- unique(vapply(candidate_paths[nzchar(candidate_paths)], function(path) {
    normalizePath(path, winslash = "/", mustWork = FALSE)
  }, character(1)))

  for (candidate_path in candidate_paths) {
    if (is_project_root(candidate_path)) {
      return(candidate_path)
    }
  }

  stop("Could not resolve the project root. Set TABFLUX_WORKDIR before running the steps.")
}

# setwd() only holds for this chunk under knitr, which restores the directory
# afterwards. That is why later chunks always write file.path(WORKDIR, ...).
WORKDIR <- resolve_project_root()
setwd(WORKDIR)
# ---- End of step code ----
