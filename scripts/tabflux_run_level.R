# =============================================================================
# Step runner: runs the 19 steps of one taxonomic level
# (scripts/tabflux_run_level.R)
# =============================================================================
# Why: the computing half of a TabFlux run. It runs the 19 step files of
#   scripts/steps/ in order, in this one R process, so each step finds the
#   objects the earlier ones made, and saves what each step prints and draws.
#   Quarto then renders the report template (analysis/tabflux.qmd), which
#   computes nothing and only shows those saved parts. The work is done by
#   run_level() (R/tabflux_runner_helpers.R); this file finds the project,
#   loads the helpers, calls run_level() and sets the exit status.
# Used by: scripts/run_multi_tax_levels.R (the wrapper), once per taxonomic
#   level, before the report render. Tests: tests/test_runner_helpers.R and
#   tests/test_runner_fidelity.R start it on toy projects;
#   tests/test_summary_helpers.R runs it through the wrapper.
# Usage: the wrapper starts it in analysis/; to start it yourself, from the
#   project folder:
#     cd analysis
#     Rscript ../scripts/tabflux_run_level.R
#   Started there, R reads analysis/.Renviron and analysis/.Rprofile if they
#   exist (else the home folder's), as the report render does. TabPFN's
#   tokens (HF_TOKEN, TABPFN_TOKEN) work from any start folder when kept in
#   ~/.Renviron or the project's .Renviron: step 02 reads both in TabPFN runs.
#   It takes no arguments (one given stops it); the config comes from
#   TABFLUX_CONFIG.
# Environment variables, set by the wrapper; all optional when you start it
#   yourself (docs/reference/configuration.md):
#   TABFLUX_CONFIG         config file the steps read (step 02); unset =
#                          config.yaml in the project folder
#   TABFLUX_WORKDIR        project root: a fallback here and in step 01
#   TABFLUX_NOTEBOOK_PATH  report template; step 01 searches for the project
#                          root from its folder upward
#   TABFLUX_RUN_DIR        run folder the wrapper expects; the run stops if
#                          step 03 makes a different one (unset: no check)
#   TABFLUX_CHECK          "1" = a check (the wrapper's option --check): only
#                          steps 01 to 10 run, and step 02 installs nothing
# Writes: <run folder>/report_parts/<step>/ for every step it ran, a failed
#   one included, once step 03 has made the run folder and it matches
#   TABFLUX_RUN_DIR (when set): output.rds (read by the report), output.txt
#   (readable log, messages and warnings included) and fig_01.png,
#   fig_02.png, ... An older report_parts/ in that run folder is removed
#   first. Everything else in the run folder comes from the steps. Also, while
#   the wrapper runs, the name of the step under way in
#   <run folder>.lock/running_step.txt.
# Exit status: 0 = every step ran; 1 = the run stopped, and the last lines it
#   printed say why (see the end of this file).
# =============================================================================

# The whole script sits inside local({ ... }): its own variables (runner,
# project_root, ...) exist only while it runs and never become global
# objects. The steps run in the global environment, and some check with
# exists() whether an object is already there (target, dataset_attr,
# positive_class, task_train_base, best_model_id, learners_best, and in
# steps 14 and 19 <method>_tuned_learner, taken before the saved .rds file),
# so the global environment must hold the steps' own objects only.
local({
  # Find the project root (the TabFlux folder): the first of these folders
  # that holds this script and the two helper files loaded below
  # (R/tabflux_runner_helpers.R and R/tabflux_config_helpers.R):
  #   1. the folder above scripts/, where this script sits;
  #   2. TABFLUX_WORKDIR, for when there is no --file= argument (e.g. the
  #      script was source()d from an R console);
  #   3. the current folder, then its parent (the root when started in
  #      analysis/).
  # The script's own folder comes first, so the steps and helpers always come
  # from the same copy of TabFlux as this script. R reads the .Renviron file
  # when it starts, and its values replace the variables the wrapper set: a
  # TABFLUX_WORKDIR line left there, naming another copy (e.g. a second
  # clone), would otherwise mix the code of two versions.

  # 1. Rscript hands R the script's path as typed (relative in the header's
  #    Usage command) in the start-up argument --file=<path> (each space in
  #    that path arrives as ~+~ and is turned back below). normalizePath()
  #    makes it a full path; two dirname() calls then go from
  #    <root>/scripts/tabflux_run_level.R to <root>. Stays "" without --file=.
  script_root <- ""
  script_argument <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script_argument) > 0) {
    script_path <- sub("^--file=", "", script_argument[1])
    # Rscript writes each space in the script's path as ~+~ (R undoes this
    # itself only when it opens the file). Turn them back, or a TabFlux folder
    # with a space in its path (e.g. "My Projects/TabFlux") is never found
    # here, and the search below falls back to TABFLUX_WORKDIR, which may name
    # another copy.
    script_path <- gsub("~+~", " ", script_path, fixed = TRUE)
    script_path <- normalizePath(script_path, winslash = "/", mustWork = FALSE)
    script_root <- dirname(dirname(script_path))
  }

  # The step runner takes no command-line arguments. Its config comes only
  # from TABFLUX_CONFIG (read by step 02; config.yaml when unset). A config
  # file given as an argument, as the wrapper takes it, would otherwise be
  # ignored without a word and config.yaml run instead. So stop before any
  # step runs and say which two commands do take a config. The check runs
  # only when Rscript started this very file (the --file= argument found
  # above names tabflux_run_level.R). An R session, or another script started
  # with its own arguments, that source()s this file is left alone. The two
  # commands in the message are written as typed from the project folder.
  extra_args <- commandArgs(trailingOnly = TRUE)
  started_as_runner <- length(script_argument) > 0 &&
    basename(script_path) == "tabflux_run_level.R"
  if (started_as_runner && length(extra_args) > 0) {
    cat("scripts/tabflux_run_level.R takes no arguments (given: ",
        paste(extra_args, collapse = " "), "). It reads its config from TABFLUX_CONFIG. ",
        "From the project folder, to run this config with its report: Rscript scripts/run_multi_tax_levels.R ",
        extra_args[1], " ; to run only its steps: TABFLUX_CONFIG=", extra_args[1],
        " Rscript scripts/tabflux_run_level.R\n", sep = "", file = stderr())
    quit(save = "no", status = 1)
  }

  # The candidates in that order; empty ones (no --file= argument,
  # TABFLUX_WORKDIR unset) are dropped.
  candidates <- c(script_root, Sys.getenv("TABFLUX_WORKDIR", unset = ""),
                  getwd(), dirname(getwd()))
  candidates <- candidates[nzchar(candidates)]
  # The first candidate that holds all three files wins: a folder missing one
  # of them is skipped, so the two sys.source() calls below find their files.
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
  # No folder qualifies: stop before any step runs, with exit status 1.
  if (is.null(project_root)) {
    cat("Could not find the TabFlux folder from '", getwd(), "'. Start this script ",
        "in the analysis/ folder, or set TABFLUX_WORKDIR to the project root.\n",
        sep = "", file = stderr())
    quit(save = "no", status = 1)
  }

  # Load the runner's functions into a private environment, not the global
  # one, so the steps never see them. Its parent is base R (baseenv()), not
  # the global environment: any other name these functions use (setwd(),
  # file.path(), ...) is looked up in base R only, so a step that makes a
  # global object named like a base R function cannot change what the runner
  # calls. Because of this, the two files loaded below call every other
  # package's function as pkg::fun() (e.g. grDevices::png()): without the
  # pkg:: prefix the call fails in the runner with "could not find function".
  # R/tabflux_config_helpers.R goes in first: the runner saves each step's
  # output.rds and output.txt with its write_complete_file() (written under
  # a temporary name, renamed once complete). That file holds only function
  # definitions, none named like a runner helper. Step 02 also sources it,
  # into the global environment, for the steps; the runner keeps its own
  # copy, so nothing a step defines or changes alters what the runner calls.
  runner <- new.env(parent = baseenv())
  sys.source(file.path(project_root, "R", "tabflux_config_helpers.R"), envir = runner)
  sys.source(file.path(project_root, "R", "tabflux_runner_helpers.R"), envir = runner)

  # Which steps: all 19, or only the first ten in a check (tabflux_steps and
  # tabflux_check_steps, R/tabflux_runner_helpers.R).
  steps_to_run <- runner$tabflux_steps
  if (identical(Sys.getenv("TABFLUX_CHECK"), "1")) {
    steps_to_run <- runner$tabflux_check_steps
  }

  # Run the steps. A failing step is handled inside run_level(), which prints
  # "Step <step> failed: <message>" and returns FALSE. An error that reaches
  # the tryCatch() here means the run could not go on (e.g. step 03 made a
  # different run folder from TABFLUX_RUN_DIR, or the evaluate or knitr
  # package is missing); it is printed and counts as a failure.
  every_step_ran <- tryCatch(
    runner$run_level(project_root, steps = steps_to_run),
    error = function(e) {
      cat("The run stopped: ", conditionMessage(e), "\n", sep = "", file = stderr())
      FALSE
    }
  )
  # Exit status 1 tells the wrapper this level failed: it renders no report and
  # stops ("Child run failed"). A step that failed once step 03 had made the
  # run folder has its error in report_parts/<step>/output.txt; any other error
  # is only in the console. quit() ends the whole R process: if this script was
  # source()d from an R console, a failure closes that R session.
  if (!isTRUE(every_step_ran)) {
    quit(save = "no", status = 1)
  }
})
