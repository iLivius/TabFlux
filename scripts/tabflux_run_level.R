# =============================================================================
# Run every step of one taxonomic level (the computing half of a TabFlux run)
# =============================================================================
#
# What it does
# ------------
# Runs the 19 step files of scripts/steps/ one after another, in this one R
# process, and saves what each step printed and drew in
# <run folder>/report_parts/<step>/. The report template (analysis/tabflux.qmd)
# is rendered afterwards and only shows those saved outputs. All the work is
# done by run_level() in R/tabflux_runner_helpers.R; this file finds that file
# (and R/tabflux_config_helpers.R, whose write_complete_file() the runner uses
# to save each step's output), calls run_level(), and turns its answer into an
# exit status.
#
# How it is started
# -----------------
# scripts/run_multi_tax_levels.R starts it once per taxonomic level, from the
# analysis/ folder, just before it renders the report:
#     cd analysis
#     Rscript ../scripts/tabflux_run_level.R
# Starting in analysis/ matters: R looks for its start-up files (.Renviron,
# .Rprofile) first in the folder it starts in, then in the home folder. So an
# analysis/.Renviron or analysis/.Rprofile, if there is one, is read exactly as
# by the R process Quarto started there for the old notebook. (The TabPFN token
# search in R/tabflux_config_helpers.R reads ~/.Renviron and the project's
# .Renviron itself, so it does not depend on the start folder.)
#
# Environment variables
# ---------------------
#   TABFLUX_CONFIG         the config file the steps read (config.yaml when
#                          unset; read by step 02)
#   TABFLUX_WORKDIR        the project root (optional): this script's fallback
#                          when its own folder is unknown (see below), and
#                          step 01's last fallback for the project root
#   TABFLUX_NOTEBOOK_PATH  step 01's first choice for finding the project root
#   TABFLUX_RUN_DIR        the run folder the wrapper expects (optional; the run
#                          stops if step 03 makes a different one)
#
# Exit status: 0 when every step ran; 1 when a step failed or the run could not
# go on (the last lines it printed say why). A step that failed after step 03
# had made the run folder also saved its output, error included, in
# <run folder>/report_parts/<step>/output.txt. An earlier failure is only in
# the console, because nothing may be written before step 03.
#
# The whole script sits inside local({ ... }): its own variables then
# disappear when it ends and never become global objects. That matters because
# the step code checks with exists() whether some global objects are already
# there (target, dataset_attr, positive_class, task_train_base, best_model_id,
# learners_best), as the notebook's chunks did.

local({
  # Find the project root: the first of these folders that holds this script
  # and the two helper files it loads below (the runner helpers and
  # R/tabflux_config_helpers.R):
  #   1. the folder above scripts/, where this script sits. Rscript names the
  #      script it runs among R's start-up arguments, as --file=<path>;
  #   2. TABFLUX_WORKDIR, for when there is no --file= argument (e.g. the
  #      script was source()d from an R console);
  #   3. the current folder, then its parent (started in analysis/).
  # The script's own folder comes first so that the step files and helpers
  # always come from the same copy of TabFlux as this script. R reads the
  # .Renviron file when it starts, and its values replace the variables the
  # wrapper set: a TABFLUX_WORKDIR line left there, naming another copy (e.g.
  # a second clone), would otherwise mix the code of two versions.
  script_root <- ""
  script_argument <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script_argument) > 0) {
    script_path <- sub("^--file=", "", script_argument[1])
    script_path <- normalizePath(script_path, winslash = "/", mustWork = FALSE)
    script_root <- dirname(dirname(script_path))
  }
  candidates <- c(script_root, Sys.getenv("TABFLUX_WORKDIR", unset = ""),
                  getwd(), dirname(getwd()))
  candidates <- candidates[nzchar(candidates)]
  project_root <- NULL
  for (candidate in candidates) {
    this_script <- file.path(candidate, "scripts", "tabflux_run_level.R")
    helpers <- file.path(candidate, "R", "tabflux_runner_helpers.R")
    config_helpers <- file.path(candidate, "R", "tabflux_config_helpers.R")
    if (file.exists(this_script) && file.exists(helpers) && file.exists(config_helpers)) {
      project_root <- normalizePath(candidate, winslash = "/")
      break
    }
  }
  if (is.null(project_root)) {
    cat("Could not find the TabFlux folder from '", getwd(), "'. Start this script ",
        "in the analysis/ folder, or set TABFLUX_WORKDIR to the project root.\n",
        sep = "", file = stderr())
    quit(save = "no", status = 1)
  }

  # Load the runner helpers into a private environment rather than the global
  # one, so the steps see none of the runner's objects. Its parent is base R:
  # a step that defines a global object named like a base R function cannot
  # change what the runner calls.
  # R/tabflux_config_helpers.R goes into the same environment, first: the
  # runner saves each step's output.rds and output.txt with its
  # write_complete_file() (under a temporary name, renamed once complete).
  # That file holds only function definitions, none named like a runner
  # helper. Step 02 sources it too, into the global environment, for the
  # steps; the runner keeps its own copy, so that what it calls does not
  # depend on what the steps define or change.
  runner <- new.env(parent = baseenv())
  sys.source(file.path(project_root, "R", "tabflux_config_helpers.R"), envir = runner)
  sys.source(file.path(project_root, "R", "tabflux_runner_helpers.R"), envir = runner)

  # Run the steps. A step's own error is handled inside run_level() (it
  # returns FALSE); an error here means the run could not go on, e.g. the run
  # folder is not the one the wrapper expects.
  every_step_ran <- tryCatch(
    runner$run_level(project_root),
    error = function(e) {
      cat("The run stopped: ", conditionMessage(e), "\n", sep = "", file = stderr())
      FALSE
    }
  )
  if (!isTRUE(every_step_ran)) {
    quit(save = "no", status = 1)
  }
})
