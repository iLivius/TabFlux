# =============================================================================
# How a run ended, and the check before a run (R/tabflux_wrapper_helpers.R)
# =============================================================================
# Why: two jobs of the wrapper (scripts/run_multi_tax_levels.R) that are not
#   part of the analysis:
#   - the outcome file, <output.dir>/logs/run_outcome.tsv: one row per run,
#     with the time it ended, how it ended (success, failure or stopped), the
#     step that failed and that step's log. It answers "did last night's run
#     finish, and if not, where did it stop?" without reading the console;
#   - the check (the wrapper's option --check): steps 01 to 10 on the real
#     input, in a temporary folder. A wrong path, column name or setting shows
#     within seconds, before hours of training and without touching results.
# Used by: scripts/run_multi_tax_levels.R only; no step loads this file.
#   tests/test_wrapper_helpers.R checks each function,
#   tests/test_summary_helpers.R (section 6) the wrapper that calls them.
# Main functions, in the order the wrapper calls them:
#   nearest_existing_folder()      - could output.dir be created? (--check)
#   copy_saved_results_for_check() - what a check needs from an earlier run
#   run_child_process()            - start a program, wait, tell Ctrl+C from
#                                    a failure
#   find_failed_step()             - the step that failed and its log
#   add_run_outcome_row()          - one row in the outcome file
# Terms: exit status - the number a program hands back when it ends; 0 means
#   success, any other number that it ended early.
# =============================================================================


# ── The check (--check) ───────────────────────────────────────────────────────

# The closest folder that exists already: the path itself, else its parent,
# else the parent's parent, and so on.
# Why: a check must not create output.dir. When output.dir does not exist yet,
#   the wrapper tests whether this folder can be written: if so, a run could
#   create output.dir inside it.
# Input:  path - a full path, which may not exist.
# Output: the path of an existing folder. At the top of the file system
#   dirname() returns the same path again, which ends the search.
nearest_existing_folder <- function(path) {
  while (!dir.exists(path) && dirname(path) != path) {
    path <- dirname(path)
  }
  path
}

# Give the temporary run folder of a check what steps 01 to 10 look up from an
# earlier run in the real run folder.
# Why: a rerun into a run folder that holds saved results stops in step 03
#   when the input files or settings differ, and in step 09 when the inner
#   folds differ; step 10 leaves out learners that are tuned already. In an
#   empty folder none of this would show: the check would pass and the rerun
#   would then stop.
# Input:  run_folder       - the real run folder (may not exist: then there is
#                            nothing to do). It is only read;
#         check_run_folder - the folder that takes its place in the check.
# What it does:
#   1. copies the files the steps read: input_record.csv (step 03) and each
#      learner's saved tuning, <learner>_tuned_instance.rds (step 09);
#   2. makes the outer_fold_NN/ folders and, for the other saved tunings,
#      models and fold predictions, empty files with the same names: the steps
#      only ask whether these exist, and the real ones can be large.
# Output: nothing; stops when a file cannot be copied (e.g. a full disk).
copy_saved_results_for_check <- function(run_folder, check_run_folder) {
  if (!dir.exists(run_folder)) {
    return(invisible(NULL))
  }
  dir.create(check_run_folder, recursive = TRUE, showWarnings = FALSE)

  # 1. The files the steps read.
  files_to_copy <- list.files(run_folder,
                              pattern = "^input_record[.]csv$|_tuned_instance[.]rds$")
  copied <- file.copy(file.path(run_folder, files_to_copy), check_run_folder)
  if (!all(copied)) {
    stop("The check could not copy ", paste(files_to_copy[!copied], collapse = ", "),
         " from ", run_folder, " into its temporary folder ", check_run_folder,
         " (is the disk full?).", call. = FALSE)
  }

  # 2. The files whose presence is enough. recursive = TRUE also lists the
  #    files inside outer_fold_NN/, as "outer_fold_01/<file>".
  outer_folds <- list.files(run_folder, pattern = "^outer_fold_[0-9]+$")
  for (outer_fold in outer_folds) {
    dir.create(file.path(check_run_folder, outer_fold), showWarnings = FALSE)
  }
  saved_results <- list.files(run_folder, recursive = TRUE,
                              pattern = "_tuned_(instance|learner)[.]rds$|^predictions_.+[.]rds$")
  presence_only <- setdiff(saved_results, files_to_copy)
  file.create(file.path(check_run_folder, presence_only))
  invisible(NULL)
}


# ── How a run ended ───────────────────────────────────────────────────────────

# Start one program of a run (the step runner, or Quarto for the report), wait
# until it ends and return its exit status. What it prints goes to the console.
# Why the shell command around it: a terminal sends Ctrl+C to every program of
#   the run at once. R ignores it while it waits for a program, so all the
#   wrapper sees is that program's exit status, and a step cut short by Ctrl+C
#   ends with status 1, like a step that failed. The line
#   trap 'exit 130' INT tells the shell that starts the program to answer
#   Ctrl+C with status 130, once the program has ended (130 is what shells use
#   for Ctrl+C). All other statuses pass through unchanged:
#     0   the program ran to its end
#     1   it stopped with an error
#     137 it was killed with signal 9, e.g. by the system for lack of memory
#     143 it was told to stop with a plain kill
#   Windows has no such shell: the program is started directly there, and a
#   Ctrl+C looks like a failure.
# Input:  program   - full path of the program;
#         arguments - its arguments. shQuote() puts each one in quotes, so a
#                     path with a space stays one argument.
# Output: the exit status, a whole number.
run_child_process <- function(program, arguments) {
  if (.Platform$OS.type == "windows") {
    return(system2(program, shQuote(arguments), stdout = "", stderr = ""))
  }
  command <- paste(shQuote(c(program, arguments)), collapse = " ")
  system(paste("trap 'exit 130' INT;", command))
}

# The step that was running when the step runner ended early, and its log.
# How it is known: before each step the step runner writes the step's name
#   into <run folder>.lock/running_step.txt (note_running_step(),
#   R/tabflux_runner_helpers.R). So the name is there even when the step
#   runner was killed, or when a step failed before step 03 had made the run
#   folder.
# Input:  run_folder   - the level's run folder, as the wrapper expects it;
#         start_folder - the folder the wrapper was started in.
# Output: list(step, log).
#   step - e.g. "13_train_models"; "step_runner" when no step had started
#          (e.g. an R package the step runner needs is missing).
#   log  - path of the step's report_parts/<step>/output.txt, relative to
#          start_folder when it lies inside it (path_from_folder(), below);
#          "-" when this run did not write one: the step runner was killed, or
#          the step failed before the run folder was there. An output.txt
#          older than running_step.txt comes from an earlier run into the same
#          folder and does not count.
find_failed_step <- function(run_folder, start_folder) {
  running_step_file <- file.path(paste0(run_folder, ".lock"), "running_step.txt")
  step <- character(0)
  if (file.exists(running_step_file)) {
    step <- readLines(running_step_file, n = 1, warn = FALSE)
  }
  if (length(step) == 0) {   # no file, or an empty one (e.g. a full disk)
    return(list(step = "step_runner", log = "-"))
  }

  step_log <- file.path(run_folder, "report_parts", step, "output.txt")
  written_by_this_run <- file.exists(step_log) &&
    file.mtime(step_log) >= file.mtime(running_step_file)
  if (!written_by_this_run) {
    return(list(step = step, log = "-"))
  }
  list(step = step, log = path_from_folder(step_log, start_folder))
}

# A path as seen from a folder: relative when it lies inside that folder,
# unchanged otherwise.
# Why: the container sees output.dir as /work/out, a path that does not exist
#   outside it; seen from the start folder (/work) it is out/..., which is
#   also right on the machine that started the container.
# Input:  path, folder - two full paths, written with "/" (normalizePath()).
# Output: the path. Used by find_failed_step().
path_from_folder <- function(path, folder) {
  folder_prefix <- paste0(sub("/+$", "", folder), "/")
  if (startsWith(path, folder_prefix)) {
    path <- substring(path, nchar(folder_prefix) + 1)
  }
  path
}

# Add one row to the outcome file, <output.dir>/logs/run_outcome.tsv.
# Input:  outcome_file - its full path;
#         outcome      - "success", "failure" or "stopped" (Ctrl+C or a kill);
#         failed_job   - what failed or was cut short, "<step> (level=<level>)",
#                        e.g. "13_train_models (level=species)"; "-" for none;
#         job_log      - that step's log (find_failed_step()); "-" for none.
# The table: tab-separated text, one header line, the latest row last. Rows
#   are only ever added. The five columns are those Snakemake workflows use
#   for the same file, so one reader fits all; snakemake_log, the log of
#   Snakemake itself, is always "-" here. Keep the names and their order:
#   scripts read them.
# What it does: makes logs/ if needed, writes the header when the file is new
#   or empty, adds the row. A tab or line break inside a value would break the
#   table and becomes a space.
# Output: nothing. A row that cannot be written (e.g. a full disk) gives a
#   note on the console and no error: the results of the run are not affected.
add_run_outcome_row <- function(outcome_file, outcome, failed_job = "-", job_log = "-") {
  row <- c(
    finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),   # local time
    outcome = outcome,
    failed_jobs = failed_job,
    job_logs = job_log,
    snakemake_log = "-"
  )
  header_line <- paste(names(row), collapse = "\t")
  row_line <- paste(gsub("[\t\r\n]+", " ", row), collapse = "\t")

  # Any error or warning while writing becomes the text `problem`.
  problem <- tryCatch({
    dir.create(dirname(outcome_file), showWarnings = FALSE)
    file_is_new <- !file.exists(outcome_file) || file.size(outcome_file) == 0
    new_lines <- if (file_is_new) c(header_line, row_line) else row_line
    cat(paste0(new_lines, "\n"), file = outcome_file, sep = "", append = TRUE)
    NULL
  },
  warning = function(w) conditionMessage(w),
  error = function(e) conditionMessage(e))

  if (!is.null(problem)) {
    message("Note: the outcome of this run (", outcome, ") could not be added to ",
            outcome_file, ": ", problem)
  }
  invisible(NULL)
}
