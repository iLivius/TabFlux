# =============================================================================
# Tests for the outcome file and the check before a run
# (R/tabflux_wrapper_helpers.R)
# =============================================================================
# Why: the outcome file (<output.dir>/logs/run_outcome.tsv) is read by people
#   and by scripts to learn whether a run finished. A wrong row would call a
#   failed run finished, or name a step or log that has nothing to do with the
#   failure. The check (the wrapper's option --check) may only read an earlier
#   run's results, never change them. Sections (plain script, no test
#   framework; everything is written to R's temporary folder):
#   1. add_run_outcome_row(): the header once, one row per call, no broken
#      row, no error when the file cannot be written;
#   2. run_child_process(): the exit status of a program that ends well, fails,
#      is killed or is stopped with Ctrl+C;
#   3. find_failed_step(): the step that was running, and its log only when
#      this run wrote it;
#   4. path_from_folder(): relative inside the folder, unchanged outside it;
#   5. nearest_existing_folder();
#   6. copy_saved_results_for_check(): what is copied, what is only named, and
#      that the earlier run's folder stays as it was.
#   tests/test_summary_helpers.R (section 6, cases 14-18) checks the wrapper
#   that calls these functions, on a throw-away project.
# Run from the repository root:
#   Rscript tests/test_wrapper_helpers.R
# or in the image, on this repository:
#   docker run --rm -v "$PWD:/work" ghcr.io/ilivius/tabflux:1.8.0 \
#     Rscript tests/test_wrapper_helpers.R
# Result: one "PASS: <check>" line per check, then "All wrapper-helper tests
#   passed." A failed check stops the script with an R error (exit status 1).
#   "SKIP: ..." marks a check this machine cannot run.
# Needs: base R only; the Ctrl+C check needs the command setsid (Linux).
# =============================================================================

source(file.path("R", "tabflux_wrapper_helpers.R"))
# ok(): one check. Prints "PASS: <label>" when `cond` is TRUE, otherwise stops
# the script with an error.
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

# A folder of its own for each section, inside R's temporary folder.
new_folder <- function(name) {
  folder <- tempfile(paste0(name, "_"))
  dir.create(folder)
  normalizePath(folder, winslash = "/")
}

# ── 1. add_run_outcome_row() ─────────────────────────────────────────────────
# The five columns, in the order the scripts that read the file expect.
outcome_columns <- c("finished", "outcome", "failed_jobs", "job_logs", "snakemake_log")
outcome_file <- file.path(new_folder("outcome"), "logs", "run_outcome.tsv")

# First row: logs/ and the file are made, the header comes first.
before <- Sys.time()
add_run_outcome_row(outcome_file, "success")
after <- Sys.time()
first_table <- readLines(outcome_file)
first_row <- strsplit(first_table[2], "\t", fixed = TRUE)[[1]]
ok("a new outcome file: logs/ is made, one header line, one row",
   length(first_table) == 2 && identical(first_table[1], paste(outcome_columns, collapse = "\t")))
ok("a run that finished: success, and '-' in the columns that name a failure",
   identical(first_row[2:5], c("success", "-", "-", "-")))
# The time is local, to the second, written like 2026-11-27T14:05:09.
finished <- as.POSIXct(first_row[1], format = "%Y-%m-%dT%H:%M:%S")
ok("the time is this moment, in local time, as <date>T<time>",
   grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}$", first_row[1]) &&
     finished >= before - 1 && finished <= after)

# Second row: added below the first, which stays as it was; no second header.
add_run_outcome_row(outcome_file, "failure", "13_train_models (level=species)", "out/run 1/output.txt")
second_table <- readLines(outcome_file)
ok("a second run adds its row below the first and leaves the first as it was",
   length(second_table) == 3 && identical(second_table[1:2], first_table))
ok("a failed run: the step with its level, and the step's log",
   identical(strsplit(second_table[3], "\t", fixed = TRUE)[[1]][2:5],
             c("failure", "13_train_models (level=species)", "out/run 1/output.txt", "-")))

# An empty file (e.g. left by a full disk) gets the header, as a new one does.
empty_file <- file.path(new_folder("empty"), "logs", "run_outcome.tsv")
dir.create(dirname(empty_file))
invisible(file.create(empty_file))
add_run_outcome_row(empty_file, "stopped", "11_feature_selection (level=genus)")
ok("an empty outcome file gets the header first",
   identical(readLines(empty_file)[1], paste(outcome_columns, collapse = "\t")) &&
     length(readLines(empty_file)) == 2)

# A tab or a line break in a value would shift the columns or cut the row.
broken_file <- file.path(new_folder("broken"), "logs", "run_outcome.tsv")
add_run_outcome_row(broken_file, "failure", "a\tb", "folder\nwith a line break/output.txt")
broken_table <- utils::read.delim(broken_file, stringsAsFactors = FALSE)
ok("a tab or line break inside a value becomes a space, so the table keeps its shape",
   nrow(broken_table) == 1 && identical(names(broken_table), outcome_columns) &&
     broken_table$failed_jobs == "a b" && broken_table$job_logs == "folder with a line break/output.txt")

# The file cannot be written: here "logs" is a file, so there is no folder to
# write into. The run must not fail for it: a note on the console, no error.
blocked_folder <- new_folder("blocked")
writeLines("not a folder", file.path(blocked_folder, "logs"))
blocked_note <- character(0)
withCallingHandlers(
  add_run_outcome_row(file.path(blocked_folder, "logs", "run_outcome.tsv"), "success"),
  message = function(m) {
    blocked_note <<- c(blocked_note, conditionMessage(m))
    invokeRestart("muffleMessage")
  }
)
ok("an outcome file that cannot be written gives a note, not an error",
   length(blocked_note) == 1 &&
     grepl("the outcome of this run (success) could not be added", blocked_note, fixed = TRUE))

# ── 2. run_child_process() ───────────────────────────────────────────────────
# Each case starts a small R script, as the wrapper starts the step runner.
# Statuses are compared with identical(): the wrapper does the same.
script_folder <- new_folder("scripts with a space")
rscript <- file.path(R.home("bin"), "Rscript")
write_script <- function(name, code) {
  path <- file.path(script_folder, name)
  writeLines(code, path)
  path
}
ok("a program that ends well gives 0, also with a space in its path",
   identical(run_child_process(rscript, write_script("ends well.R", "invisible(1)")), 0L))
ok("a program that fails gives its own status",
   identical(run_child_process(rscript, write_script("fails.R", "quit(status = 1)")), 1L))
# Arguments must arrive as they were given: spaces, quotes and $ included.
odd_arguments <- c("two words", "it's", "$HOME", "a;b")
arguments_file <- file.path(script_folder, "arguments.txt")
arguments_script <- write_script("arguments.R",
                                 'args <- commandArgs(TRUE); writeLines(args[-1], args[1])')
arguments_status <- run_child_process(rscript, c(arguments_script, arguments_file, odd_arguments))
ok("arguments with spaces, quotes, $ and ; reach the program unchanged",
   identical(arguments_status, 0L) && identical(readLines(arguments_file), odd_arguments))

if (.Platform$OS.type == "windows") {
  cat("SKIP: killed and stopped programs (Windows has no such exit statuses)\n")
} else {
  # The script ends its own process with a signal. The shell that waits for
  # it may print "Killed" or "Terminated" on the console.
  ok("a program killed with signal 9 (e.g. lack of memory) gives 137",
     identical(run_child_process(rscript, write_script("killed.R", "tools::pskill(Sys.getpid(), 9)")), 137L))
  ok("a program stopped with a plain kill gives 143",
     identical(run_child_process(rscript, write_script("told_to_stop.R",
                                                       "tools::pskill(Sys.getpid(), 15); Sys.sleep(5)")), 143L))
}

# Ctrl+C. A terminal sends it to every program of the run at once: to the
# process group, i.e. the programs started together. The outer script stands
# for the wrapper: it calls run_child_process() and writes the status into a
# file. The inner script stands for a step: half a second after its start it
# sends Ctrl+C (signal INT) to the whole group ("kill -INT 0"). setsid gives
# them a group of their own; without it this test would stop itself too.
if (!nzchar(Sys.which("setsid"))) {
  cat("SKIP: Ctrl+C gives 130 (needs the command setsid)\n")
} else {
  status_file <- file.path(script_folder, "status.txt")
  inner_script <- write_script("inner.R",
                               'system("(sleep 0.5; kill -INT 0) &"); Sys.sleep(20); quit(status = 0)')
  outer_script <- write_script("outer.R", c(
    sprintf('source("%s")', normalizePath(file.path("R", "tabflux_wrapper_helpers.R"), winslash = "/")),
    sprintf('status <- run_child_process("%s", "%s")', rscript, inner_script),
    sprintf('writeLines(as.character(status), "%s")', status_file)
  ))
  invisible(system2("setsid", c("--wait", shQuote(rscript), shQuote(outer_script)),
                    stdout = FALSE, stderr = FALSE))
  ok("Ctrl+C gives 130, and the program that waits goes on to note it",
     file.exists(status_file) && identical(readLines(status_file), "130"))
}

# ── 3. find_failed_step() ────────────────────────────────────────────────────
# A run folder and its lock folder, as they are when the step runner has ended
# early. start_folder: where the command was typed, two folders above.
start_folder <- new_folder("start")
run_folder <- file.path(start_folder, "out", "run_1")
lock_folder <- paste0(run_folder, ".lock")
running_step_file <- file.path(lock_folder, "running_step.txt")
dir.create(lock_folder, recursive = TRUE)

ok("no step had started: step_runner, no log",
   identical(find_failed_step(run_folder, start_folder), list(step = "step_runner", log = "-")))
invisible(file.create(running_step_file))
ok("an empty running_step.txt counts as no step",
   identical(find_failed_step(run_folder, start_folder), list(step = "step_runner", log = "-")))

writeLines("13_train_models", running_step_file)
ok("the step is known even when it wrote no log (killed, or no run folder yet)",
   identical(find_failed_step(run_folder, start_folder), list(step = "13_train_models", log = "-")))

# Its log, written after the step started.
step_log <- file.path(run_folder, "report_parts", "13_train_models", "output.txt")
dir.create(dirname(step_log), recursive = TRUE)
writeLines("Error: something", step_log)
ok("the step's log is given relative to the folder the run was started in",
   identical(find_failed_step(run_folder, start_folder),
             list(step = "13_train_models", log = "out/run_1/report_parts/13_train_models/output.txt")))
ok("... and by its full path when output.dir lies elsewhere",
   identical(find_failed_step(run_folder, new_folder("elsewhere"))$log, step_log))

# The same log, but an hour older than the start of the step: it belongs to an
# earlier run into the same folder.
invisible(Sys.setFileTime(step_log, Sys.time() - 3600))
ok("a log older than the start of the step (an earlier run's) is not given",
   identical(find_failed_step(run_folder, start_folder), list(step = "13_train_models", log = "-")))

# ── 4. path_from_folder() ────────────────────────────────────────────────────
ok("a path inside the folder becomes relative",
   path_from_folder("/work/out/run_1/output.txt", "/work") == "out/run_1/output.txt")
ok("... also when the folder is given with a trailing slash, or is the root /",
   path_from_folder("/work/out/a.txt", "/work/") == "out/a.txt" &&
     path_from_folder("/work/a.txt", "/") == "work/a.txt")
ok("a path outside the folder stays as it is, also next to a folder whose name starts the same",
   path_from_folder("/data/out/a.txt", "/work") == "/data/out/a.txt" &&
     path_from_folder("/work2/a.txt", "/work") == "/work2/a.txt")

# ── 5. nearest_existing_folder() ─────────────────────────────────────────────
existing <- new_folder("existing")
ok("an existing folder is returned as it is", nearest_existing_folder(existing) == existing)
ok("for a missing folder, the closest parent that exists",
   nearest_existing_folder(file.path(existing, "results", "2026", "run")) == existing)
ok("nothing on the way exists: the top of the file system",
   nearest_existing_folder("/no_such_folder_here/a/b") == "/")

# ── 6. copy_saved_results_for_check() ────────────────────────────────────────
# An earlier run's folder with everything the function looks for, and files
# it must leave out.
earlier_run <- file.path(new_folder("earlier"), "run_1")
dir.create(file.path(earlier_run, "outer_fold_01"), recursive = TRUE)
dir.create(file.path(earlier_run, "outer_fold_02"))
dir.create(file.path(earlier_run, "report_parts", "05_import_data"), recursive = TRUE)
writeLines(c("key,value", "execution.seed,1"), file.path(earlier_run, "input_record.csv"))
saveRDS("a saved tuning", file.path(earlier_run, "ranger_tuned_instance.rds"))
saveRDS("a saved model", file.path(earlier_run, "ranger_tuned_learner.rds"))
saveRDS("a fold's tuning", file.path(earlier_run, "outer_fold_01", "ranger_tuned_instance.rds"))
saveRDS("a fold's predictions", file.path(earlier_run, "outer_fold_01", "predictions_ranger.rds"))
writeLines("not needed", file.path(earlier_run, "normalization.json"))
writeLines("not needed", file.path(earlier_run, "report_parts", "05_import_data", "output.txt"))

# The state of a folder: every file with its checksum and the time it was last
# changed, and the names of the folders inside it.
folder_state <- function(folder) {
  files <- list.files(folder, recursive = TRUE, full.names = TRUE)
  list(files = files, md5 = tools::md5sum(files), changed = file.mtime(files),
       folders = list.dirs(folder))
}
state_before <- folder_state(earlier_run)
check_folder <- file.path(new_folder("check"), "run_1")
copy_saved_results_for_check(earlier_run, check_folder)

ok("input_record.csv and the saved tuning are copied in full (steps 03 and 09 read them)",
   identical(readLines(file.path(check_folder, "input_record.csv")), c("key,value", "execution.seed,1")) &&
     readRDS(file.path(check_folder, "ranger_tuned_instance.rds")) == "a saved tuning")
only_named <- file.path(check_folder, c("ranger_tuned_learner.rds",
                                        "outer_fold_01/ranger_tuned_instance.rds",
                                        "outer_fold_01/predictions_ranger.rds"))
ok("the other saved results are there as empty files (step 10 only asks whether they exist)",
   all(file.exists(only_named)) && all(file.size(only_named) == 0))
ok("every outer_fold_NN/ folder is there, also an empty one, and nothing else is",
   setequal(list.files(check_folder), c("input_record.csv", "outer_fold_01", "outer_fold_02",
                                        "ranger_tuned_instance.rds", "ranger_tuned_learner.rds")))
ok("the earlier run's folder keeps every file, its content and its time",
   identical(folder_state(earlier_run), state_before))

no_run_yet <- file.path(new_folder("fresh"), "run_1")
copy_saved_results_for_check(file.path(tempdir(), "no_such_run"), no_run_yet)
ok("no earlier run: nothing is made, so step 03 creates the folder as in a first run",
   !dir.exists(no_run_yet))

cat("\nAll wrapper-helper tests passed.\n")
