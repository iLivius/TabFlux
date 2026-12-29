# Tests for report_note(), report_warning(), write_complete_file(), the
# config reading and value checks, the TabPFN set-up helpers and the run
# folder's input record in R/tabflux_config_helpers.R, and for step 04's title
# block - plain script, no test framework, no network.
#
# What they protect and why
#   - report_note() / report_warning(): TabFlux's own notes and warnings
#     ("Config source: ...", a class missing from a fold) must reach the
#     report. The step runner puts printed text and figures into the report,
#     but messages and warnings only into the console and the step's
#     output.txt. So while the option knitr.in.progress is TRUE (the step
#     runner sets it for the whole run, as knitr does for a render) the two
#     print their text; otherwise (steps run by hand, tests, scripts) they
#     raise an ordinary message or warning, so tests that catch them by their
#     text keep working. Sections 1-2.
#   - write_complete_file() saves the files a rerun or the report reads back
#     (e.g. tuning archives, models, outer-fold predictions, stand_in.csv,
#     timings.csv, SHAP values, report_parts/<step>/output.rds). It writes
#     under a temporary name, reads the file back, and only then renames it:
#     a write that fails, is stopped, or meets a full disk leaves the earlier
#     file (or none) under the final name, never one cut short. Sections 3-5.
#   - Config value checks: YAML reads a quoted "true" as text and an unquoted
#     1.10 as the number 1.1, and some settings are counts whose wrong form
#     (0, "all") failed only late in a run. load_tabflux_config() turns the
#     on/off switches into TRUE/FALSE (section 6) and checks dataset.id /
#     dataset.version (section 7); read_whole_number_setting(), used by step
#     03 for cores, workers and SHAP counts, stops on a wrong count, naming
#     the key (section 8).
#   - methods.pick: a comma-separated line is split and a repeated learner
#     kept once (a repeat used to multiply its rows in every fold table).
#     Section 9.
#   - TabPFN set-up for step 02: a model version without the 'v' is
#     corrected; the setting that chose TabPFN's Python is recorded; the Conda
#     installation is found from the active conda before reticulate's guess
#     (which may be a micromamba folder without environments). Sections 10-12.
#   - A path starting with ~ is the home folder in step 03's path handling.
#     Section 13.
#   - tabflux_merge_config(): a section written as a single value or a plain
#     list stops with a message naming the key; a list with a blank entry
#     keeps its other entries. Section 14.
#   - load_tabflux_config(): misspelt or misplaced key names raise one
#     warning naming each with the key meant; the shipped configs raise
#     none. Section 15.
#   - step 04 (scripts/steps/04_report_title.R): the level's display name in
#     the title, a stop on a backslash in title or author, and the author in
#     the form Quarto shows on the page. Section 16.
#   - check_input_record() and the helpers around it: step 03 stops a rerun
#     into a run folder whose saved results were made from other input files
#     or data settings, before anything in it is overwritten. Section 17.
#   - stop_check_if_missing(): in a check (the wrapper's option --check) step
#     02 names missing R packages instead of installing them; in a run it
#     must not stop, because step 02 then installs them. Section 18.
#
# Run from the repository root (needs R with the readr, yaml and reticulate
# packages, as in the TabFlux image; CI runs it inside the image it has just
# built):
#   Rscript tests/test_config_helpers.R
# Each check prints "PASS: <what it checks>", and a clean run ends with "All
# config-helper tests passed.". The first check that fails stops the script
# with "Error in ok(...) : cond is not TRUE" (exit status 1). No check is
# skipped. Files are written only inside R's temporary folder.

# The functions under test.
source(file.path("R", "tabflux_config_helpers.R"))
# One check: stop the script unless `cond` is TRUE, otherwise print a PASS
# line with the label.
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

# 1. Outside a render (option knitr.in.progress unset): report_note() raises
#    an ordinary message and report_warning() an ordinary warning, each with
#    its pieces pasted together. A handler records the text and keeps it off
#    the console.
options(knitr.in.progress = NULL)
caught_message <- NULL
withCallingHandlers(
  report_note("Kept ", 3, " of 5 features."),
  message = function(m) { caught_message <<- conditionMessage(m); invokeRestart("muffleMessage") }
)
ok("outside a render, report_note() raises a message with the pasted text",
   identical(caught_message, "Kept 3 of 5 features.\n"))
caught_warning <- NULL
withCallingHandlers(
  report_warning("Fold ", 2, " lacks a class."),
  warning = function(w) { caught_warning <<- conditionMessage(w); invokeRestart("muffleWarning") }
)
ok("outside a render, report_warning() raises a warning with the pasted text",
   identical(caught_warning, "Fold 2 lacks a class."))
# report_warning() takes warning()'s call. argument, so a call written as
# warning(..., call. = FALSE) can switch to it unchanged; it returns the text.
ok("report_warning() accepts call. like warning() does",
   is.character(suppressWarnings(report_warning("x", call. = FALSE))))

# 2. During a render (option knitr.in.progress TRUE, as the step runner sets
#    it): both print their text, report_warning() with "Warning: " in front,
#    and raise no message or warning. capture.output() collects the printed
#    text; tryCatch() would return "message" or "warning" if one were raised.
options(knitr.in.progress = TRUE)
printed <- capture.output(
  raised <- tryCatch({ report_note("Config source: demo.yaml"); "none" },
                     message = function(m) "message")
)
ok("during a render, report_note() prints the text and raises no message",
   identical(printed, "Config source: demo.yaml") && identical(raised, "none"))
printed <- capture.output(
  raised <- tryCatch({ report_warning("dataset-local IDs"); "none" },
                     warning = function(w) "warning")
)
ok("during a render, report_warning() prints 'Warning: ' and raises no warning",
   identical(printed, "Warning: dataset-local IDs") && identical(raised, "none"))
# Unset the option again: the checks below run outside a render.
options(knitr.in.progress = NULL)

# 3. write_complete_file() with saveRDS, utils::write.csv and readr::write_csv:
#    the same file as the writer alone writes, and no temporary file left.
#    Every file of sections 3-5 goes into a fresh folder inside R's temporary
#    folder.
write_dir <- file.path(tempdir(), "write_complete_file")
unlink(write_dir, recursive = TRUE)
dir.create(write_dir)
# The temporary files of write_complete_file() still in that folder
# ("<file>.partial-<process id>-<random part>"); none must be left after any
# call.
temporary_files_left <- function() list.files(write_dir, pattern = "[.]partial-")
# A fingerprint of a file's bytes (its MD5 sum): equal fingerprints, same bytes.
file_fingerprint <- function(path) unname(tools::md5sum(path))

# A table shaped like stand_in.csv (the record of the majority-class
# stand-in), and an R object that holds it.
record <- data.frame(method = c("ranger", "kknn"), where = c("tuning", "test part"),
                     answered = c("2 of 12 fits", "none"), cause = c("a fit failed", ""))
saved_object <- list(table = record, numbers = seq(0.5, 10, by = 0.5))

# .rds: the same bytes as plain saveRDS(), and the same object read back.
plain_rds <- file.path(write_dir, "plain.rds")
complete_rds <- file.path(write_dir, "complete.rds")
saveRDS(saved_object, plain_rds)
write_complete_file(saveRDS, saved_object, complete_rds)
ok("saveRDS through write_complete_file(): the same bytes as plain saveRDS, read back unchanged",
   identical(file_fingerprint(complete_rds), file_fingerprint(plain_rds)) &&
     identical(readRDS(complete_rds), saved_object))

# .csv with utils::write.csv, the writer of stand_in.csv: an extra argument
# (row.names = FALSE) reaches the writer, and the lines are the same.
plain_csv <- file.path(write_dir, "plain.csv")
complete_csv <- file.path(write_dir, "complete.csv")
utils::write.csv(record, plain_csv, row.names = FALSE)
write_complete_file(utils::write.csv, record, complete_csv, row.names = FALSE)
ok("utils::write.csv through write_complete_file(), row.names = FALSE passed on: the same file",
   identical(readLines(complete_csv), readLines(plain_csv)) &&
     identical(readLines(complete_csv)[1], "\"method\",\"where\",\"answered\",\"cause\""))

# .csv with readr::write_csv, the writer of timings.csv: the same lines, as
# plain text.
plain_timings <- file.path(write_dir, "plain_timings.csv")
complete_timings <- file.path(write_dir, "complete_timings.csv")
timings <- data.frame(method = c("ranger", "kknn"), seconds = c(12.5, 3))
readr::write_csv(timings, plain_timings)
write_complete_file(readr::write_csv, timings, complete_timings)
ok("readr::write_csv through write_complete_file(): the same file, as plain text",
   identical(readLines(complete_timings), readLines(plain_timings)) &&
     identical(readLines(complete_timings)[1], "method,seconds"))

# The value returned (invisibly) is the final path.
ok("write_complete_file() returns the final path and leaves no temporary file",
   identical(write_complete_file(saveRDS, saved_object, complete_rds), complete_rds) &&
     length(temporary_files_left()) == 0)

# A save over an existing file replaces its content.
newer_object <- list(table = record[1, ], numbers = 1)
write_complete_file(saveRDS, newer_object, complete_rds)
ok("write_complete_file() replaces an existing file with the new content",
   identical(readRDS(complete_rds), newer_object) && length(temporary_files_left()) == 0)

# A temporary file left by a run killed outright (no R code runs then, so
# nothing deletes it). Containers often give R the same process id in every
# run, so the leftover can carry this process's id; the random part keeps the
# two names apart. The save must work and leave the leftover untouched (this
# test deletes it by hand afterwards).
leftover <- paste0(complete_rds, ".partial-", Sys.getpid(), "-0")
writeLines("cut short by a killed run", leftover)
write_complete_file(saveRDS, saved_object, complete_rds)
ok("a temporary file left by a killed run, with this process's id, does not get in the way",
   identical(readRDS(complete_rds), saved_object) &&
     identical(readLines(leftover), "cut short by a killed run"))
unlink(leftover)
# The temporary name, as the writer sees it: the final name, ".partial-", the
# process id and a random part, different for each call. recording_writer()
# notes each file name it is given, then saves with saveRDS().
names_used <- character()
recording_writer <- function(object, file, ...) {
  names_used <<- c(names_used, basename(file))
  saveRDS(object, file)
}
write_complete_file(recording_writer, saved_object, complete_rds)
write_complete_file(recording_writer, saved_object, complete_rds)
ok("the temporary name carries the process id and a random part, different for each call",
   all(startsWith(names_used, paste0("complete.rds.partial-", Sys.getpid(), "-"))) &&
     !identical(names_used[1], names_used[2]))

# 4. A write that fails halfway, or is stopped, must leave the file as it was
#    and no temporary file. Plain saveRDS() and write.csv() write straight
#    into the final file and leave the part written so far under its name;
#    with them in place of write_complete_file(), these checks fail.
old_fingerprint <- file_fingerprint(complete_rds)   # the file holds saved_object

# 4a. Saving an object fails halfway: saveRDS() first writes a long vector,
#     then meets an environment and calls the refhook (a function saveRDS()
#     calls for each environment it meets), which stops with an error. Plain
#     saveRDS() leaves the part written before the error under the file's
#     name, a file readRDS() cannot read.
half_saved_object <- list(seq(0, 1, length.out = 1e6), new.env())
stop_at_environment <- function(environment_met) stop("saving failed halfway")
failure <- tryCatch({
  write_complete_file(saveRDS, half_saved_object, complete_rds, refhook = stop_at_environment)
  "no error"
}, error = function(e) conditionMessage(e))
ok("a save that fails halfway: the error goes on to the caller unchanged",
   identical(failure, "saving failed halfway"))
ok("a save that fails halfway: the file keeps its old content, no temporary file is left",
   identical(file_fingerprint(complete_rds), old_fingerprint) &&
     identical(readRDS(complete_rds), saved_object) &&
     length(temporary_files_left()) == 0)

# The same failure on a first save, with no earlier file: no file may appear.
never_saved <- file.path(write_dir, "never_saved.rds")
try(write_complete_file(saveRDS, half_saved_object, never_saved, refhook = stop_at_environment),
    silent = TRUE)
ok("a first save that fails halfway: no file appears, no temporary file is left",
   !file.exists(never_saved) && length(temporary_files_left()) == 0)

# 4b. A table write that stops with an error after its first lines, as
#     utils::write.csv() can on a full disk ("No space left on device").
old_csv_lines <- readLines(complete_csv)
disk_full_writer <- function(object, file, ...) {
  writeLines(c("\"method\",\"where\",\"answered\",\"cause\"", "\"ranger\",\"tun"), file)
  stop("no space left on device")
}
try(write_complete_file(disk_full_writer, record, complete_csv), silent = TRUE)
ok("a table write that stops after its first lines: the file keeps its old content, no temporary file is left",
   identical(readLines(complete_csv), old_csv_lines) && length(temporary_files_left()) == 0)

# 4c. A write stopped by the user (Ctrl+C, or the Stop button of RStudio or
#     Positron). R then signals an "interrupt" condition (conditions are R's
#     signals: errors, warnings, messages, interrupts) and leaves every
#     function it is in. Here the writer signals it itself after the first
#     line; tryCatch() catches it outside write_complete_file(), which must
#     still delete its temporary file.
stopped_writer <- function(object, file, ...) {
  writeLines("\"method\",\"where\",\"answered\",\"cause\"", file)
  signalCondition(structure(class = c("interrupt", "condition"), list(message = "", call = NULL)))
  writeLines("not reached", file)
}
stopped <- tryCatch({
  write_complete_file(stopped_writer, record, complete_csv)
  "not stopped"
}, interrupt = function(i) "stopped")
ok("a write stopped by the user: the file keeps its old content, no temporary file is left",
   identical(stopped, "stopped") &&
     identical(readLines(complete_csv), old_csv_lines) && length(temporary_files_left()) == 0)

# 5. The writer ends normally, but the file it left cannot be read back in
#    full. On a full disk, saveRDS() and readr::write_csv() can end normally
#    after leaving an empty or cut-short file, and write.csv() can end with
#    only a warning. write_complete_file() reads the file back before the
#    rename, so it stops with an error and the old file stays.
old_fingerprint <- file_fingerprint(complete_rds)
# The bytes of a complete .rds file, to cut in half below.
full_bytes <- readBin(plain_rds, "raw", file.size(plain_rds))
# Two writers that end without an error: one leaves an empty file, the other
# the first half of a complete .rds file.
quiet_writers <- list(
  "an empty .rds file" = function(object, file, ...) file.create(file),
  "an .rds file cut short" = function(object, file, ...) {
    writeBin(full_bytes[seq_len(length(full_bytes) %/% 2)], file)
  }
)
# Each must make write_complete_file() stop with an error that names the final
# file and says it cannot be read back in full.
for (what in names(quiet_writers)) {
  failure <- tryCatch({
    write_complete_file(quiet_writers[[what]], saved_object, complete_rds)
    "no error"
  }, error = function(e) conditionMessage(e))
  ok(paste0("a writer that ends normally after leaving ", what, ": an error that names the file, the old file kept, no temporary file"),
     grepl(complete_rds, failure, fixed = TRUE) && grepl("cannot be read back in full", failure, fixed = TRUE) &&
       identical(file_fingerprint(complete_rds), old_fingerprint) && length(temporary_files_left()) == 0)
}
# The same for tables (`record` has 2 rows). A table cut at the end of a line
# reads back without an error but with 1 row instead of 2; one cut inside a
# line does not end with a newline. The second writer also warns, with the
# text R gives when it cannot close a file on a full disk. A writer's warning
# does not stop write_complete_file(); the error comes from reading the file
# back. suppressWarnings() below only keeps that expected warning out of the
# test output.
csv_writers <- list(
  "a table cut short at the end of a line" = function(object, file, ...) {
    writeLines(c("\"method\",\"where\",\"answered\",\"cause\"", "\"ranger\",\"tuning\",\"2 of 12 fits\",\"a fit failed\""), file)
  },
  "a table cut short inside a line, with a warning" = function(object, file, ...) {
    cat("\"method\",\"where\",\"answered\",\"cause\"\n\"ranger\",\"tun", file = file)
    warning("Problem closing connection: No space left on device")
  }
)
for (what in names(csv_writers)) {
  failure <- tryCatch(suppressWarnings({
    write_complete_file(csv_writers[[what]], record, complete_csv)
    "no error"
  }), error = function(e) conditionMessage(e))
  ok(paste0("a writer that leaves ", what, ": an error, the old file kept, no temporary file"),
     grepl("cannot be read back in full", failure, fixed = TRUE) &&
       identical(readLines(complete_csv), old_csv_lines) && length(temporary_files_left()) == 0)
}

# The error also gives R's own reason from reading the file back: for the
# empty .rds file above, what readRDS() says about an empty file (the test
# asks readRDS() for it rather than copying R's wording into the check). A
# reason such as "cannot allocate vector of size ..." (too little memory to
# read a file back) comes through the same way.
empty_rds <- file.path(write_dir, "empty.rds")
invisible(file.create(empty_rds))
empty_reason <- tryCatch({
  readRDS(empty_rds)
  "read without an error"
}, error = function(e) conditionMessage(e))
unlink(empty_rds)
failure <- tryCatch({
  write_complete_file(quiet_writers[["an empty .rds file"]], saved_object, complete_rds)
  "no error"
}, error = function(e) conditionMessage(e))
ok("the error gives the reason R gave when it read the file back",
   grepl(paste0("cannot be read back in full (", empty_reason, ")"), failure, fixed = TRUE))

# Two cuts of a longer table (12 rows) that plain read.csv() reads without an
# error and with all its rows: it looks for an incomplete last line only in
# the first five lines of a file, so neither the row count nor that warning
# shows them.
#   - A cut inside the last line, without a warning: the file does not end
#     with a newline, as every complete file does.
#   - A cut inside a quoted text of the last row, right after a line break in
#     that text: the file ends with a newline, but read.csv() warns "EOF
#     within quoted string", and a warning while reading back counts as a
#     failure.
# The tables: 12 rows like timings.csv, and 12 like stand_in.csv whose last
# cause has a line break inside its quotes.
long_table <- data.frame(method = sprintf("m%02d", 1:12), seconds = seq(10.5, 120.5, by = 10))
long_record <- data.frame(method = sprintf("m%02d", 1:12), where = "tuning", answered = "1 of 4 fits",
                          cause = c(rep("a fit failed", 11), "first line of the cause\nsecond line"))
# A writer that writes the table with readr::write_csv, then drops the last
# 3 bytes of the file.
cut_in_last_line <- function(object, file, ...) {
  readr::write_csv(object, file)
  all_bytes <- readBin(file, "raw", file.size(file))
  writeBin(all_bytes[seq_len(length(all_bytes) - 3)], file)   # drops ".5" and the newline: the last line reads "m12,120"
}
# A writer that writes the table with utils::write.csv, then keeps the file
# only up to the line break inside the last row's quoted cause.
cut_in_quoted_text <- function(object, file, ...) {
  utils::write.csv(object, file, row.names = FALSE)
  all_text <- readChar(file, file.size(file), useBytes = TRUE)
  first_line <- "first line of the cause\n"
  cut_after <- regexpr(first_line, all_text, fixed = TRUE) + nchar(first_line) - 1
  writeChar(substr(all_text, 1, cut_after), file, eos = NULL, useBytes = TRUE)
}
# read.csv() on a file, collecting its warnings instead of printing them.
# Returns the number of rows read and the warning texts.
read_with_warnings <- function(path) {
  warning_texts <- character()
  table_read <- withCallingHandlers(
    utils::read.csv(path, check.names = FALSE),
    warning = function(w) {
      warning_texts <<- c(warning_texts, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(rows = nrow(table_read), warnings = warning_texts)
}
# Each cut is first written here, to read it with plain read.csv().
scratch_csv <- file.path(write_dir, "scratch.csv")

# Cut inside the last line: plain read.csv() sees nothing wrong;
# write_complete_file() finds the missing final newline.
cut_in_last_line(long_table, scratch_csv)
plain_read <- read_with_warnings(scratch_csv)
ok("a 12-row table cut inside its last line: plain read.csv() finds all 12 rows and does not warn",
   plain_read$rows == 12 && length(plain_read$warnings) == 0)
failure <- tryCatch({
  write_complete_file(cut_in_last_line, long_table, complete_csv)
  "no error"
}, error = function(e) conditionMessage(e))
ok("... write_complete_file() stops (the file does not end with a newline), the old file kept, no temporary file",
   grepl("(its last line is cut short)", failure, fixed = TRUE) &&
     identical(readLines(complete_csv), old_csv_lines) && length(temporary_files_left()) == 0)

# Cut inside a quoted text: plain read.csv() only warns; write_complete_file()
# stops on that warning.
cut_in_quoted_text(long_record, scratch_csv)
plain_read <- read_with_warnings(scratch_csv)
ok("a 12-row table cut inside a quoted text of its last row: plain read.csv() finds all 12 rows and only warns",
   plain_read$rows == 12 && any(grepl("EOF within quoted string", plain_read$warnings, fixed = TRUE)))
failure <- tryCatch({
  write_complete_file(cut_in_quoted_text, long_record, complete_csv)
  "no error"
}, error = function(e) conditionMessage(e))
ok("... write_complete_file() stops on that warning, the old file kept, no temporary file",
   grepl("EOF within quoted string", failure, fixed = TRUE) &&
     identical(readLines(complete_csv), old_csv_lines) && length(temporary_files_left()) == 0)
unlink(scratch_csv)

# 6. On/off switches. YAML reads a quoted "true" as the text "true", and step
#    03 reads the switches with isTRUE() / !isFALSE(): before the fix a
#    quoted "true" for evaluation.nested quietly gave a non-nested run, and a
#    quoted "false" for prior_correction left it on. load_tabflux_config()
#    must now give TRUE/FALSE whatever the quoting, and stop on anything
#    else, naming the key. Each case writes a small config file into R's
#    temporary folder and loads it.
config_dir <- file.path(tempdir(), "config_checks")
unlink(config_dir, recursive = TRUE)
dir.create(config_dir)
# Write `yaml_lines` as a config file and load it; returns the loaded config.
load_config_text <- function(yaml_lines) {
  config_file <- file.path(config_dir, "config.yaml")
  writeLines(yaml_lines, config_file)
  load_tabflux_config(config_file)
}
# The message of the error load_config_text() stops with, or "no error".
config_error <- function(yaml_lines) {
  tryCatch({
    load_config_text(yaml_lines)
    "no error"
  }, error = function(e) conditionMessage(e))
}

quoted_switches <- load_config_text(c(
  "preprocessing:",
  "  selecting: \"true\"",
  "  fast_tuning: \"TRUE\"",
  "  learner_fallback: \" True \"",
  "  filtering: \"false\"",
  "evaluation:",
  "  nested: \"true\"",
  "  prior_correction: \"false\""
))
ok("quoted \"true\" (any case, spaces around) is read as TRUE for selecting, fast_tuning, learner_fallback, nested",
   isTRUE(quoted_switches$preprocessing$selecting) &&
     isTRUE(quoted_switches$preprocessing$fast_tuning) &&
     isTRUE(quoted_switches$preprocessing$learner_fallback) &&
     isTRUE(quoted_switches$evaluation$nested))
ok("quoted \"false\" is read as FALSE for prior_correction (it stayed on before)",
   isFALSE(quoted_switches$evaluation$prior_correction))
ok("quoted \"false\" for filtering becomes FALSE, so step 03's check accepts it",
   isFALSE(quoted_switches$preprocessing$filtering))

bare_switches <- load_config_text(c(
  "preprocessing:",
  "  selecting: false",
  "  filtering: \"varcor\"",
  "evaluation:",
  "  nested: false",
  "  prior_correction: true"
))
ok("bare true/false are kept as they are; a filtering mode name stays text",
   isFALSE(bare_switches$preprocessing$selecting) &&
     isFALSE(bare_switches$evaluation$nested) &&
     isTRUE(bare_switches$evaluation$prior_correction) &&
     identical(bare_switches$preprocessing$filtering, "varcor"))

ok("a switch that is not true/false stops, naming the key and the value",
   identical(config_error(c("evaluation:", "  nested: \"maybe\"")),
             "evaluation.nested must be true or false (got 'maybe')."))
ok("a number (1) for a switch stops too, instead of quietly meaning off",
   grepl("^preprocessing.selecting must be true or false", config_error(c("preprocessing:", "  selecting: 1"))))
ok("a list of two quoted values stops with the key named (not R's own '&&' error)",
   grepl("^evaluation.prior_correction must be true or false \\(got 'true, false'\\)",
         config_error(c("evaluation:", "  prior_correction: [\"true\", \"false\"]"))))

# The four shipped configs load with every switch already TRUE/FALSE (so
# their results do not change) and pass the dataset.id / version check of
# section 7.
shipped_configs <- c("config.yaml", "config_metaflux_demo.yaml",
                     "config_cfmd_demo.yaml", "config_cfmd_category.yaml")
for (shipped_file in shipped_configs) {
  shipped <- suppressMessages(load_tabflux_config(shipped_file))
  switches_logical <- is.logical(shipped$preprocessing$selecting) &&
    is.logical(shipped$preprocessing$fast_tuning) &&
    is.logical(shipped$preprocessing$learner_fallback) &&
    is.logical(shipped$evaluation$nested) &&
    is.logical(shipped$evaluation$prior_correction)
  ok(paste0(shipped_file, " loads, with every on/off switch TRUE or FALSE"), switches_logical)
}

# 7. dataset.id and dataset.version name the run folder and the report.
#    Before the fix an unquoted 1.10 was read as 1.1 and quietly reused the
#    1.1 run folder, and a "/" made an extra folder level that broke the
#    report after all steps. Both must now stop when the config is loaded.
ok("quoted labels with letters, digits, '.', '_' and '-' pass",
   identical(load_config_text(c("dataset:", "  id: \"my_study-2\"", "  version: \"1.10\""))$dataset$version,
             "1.10"))
ok("labels left out keep the defaults and pass",
   identical(load_config_text(c("dataset:", "  target: \"health\""))$dataset$id, "TabFlux"))
unquoted_version <- config_error(c("dataset:", "  version: 1.10"))
ok("an unquoted 1.10 (read as the number 1.1) stops and says to quote it",
   grepl("^dataset.version was read as 1.1, not as text", unquoted_version) &&
     grepl("Put the label in quotes.", unquoted_version, fixed = TRUE))
ok("... and names the label an earlier run with this setting used (\"1.1\")",
   grepl("To continue an earlier run made with this setting, write version: \"1.1\".", unquoted_version, fixed = TRUE))
ok("an unquoted whole number for dataset.id stops too",
   grepl("^dataset.id was read as 2024, not as text", config_error(c("dataset:", "  id: 2024"))))
ok("a slash in dataset.version stops, naming the key and the allowed characters",
   grepl("^dataset.version '2026/12' may contain only letters, digits",
         config_error(c("dataset:", "  version: \"2026/12\""))))
ok("a space in dataset.id stops",
   grepl("^dataset.id 'my study' may contain only", config_error(c("dataset:", "  id: \"my study\""))))

# 8. read_whole_number_setting(): the counts step 03 reads (num_threads,
#    num_jobs, the four SHAP counts, input.cfmd.min_samples_per_dataset).
#    Before the fix 0, -1 or a word passed step 03 and stopped the run in
#    step 11, 13 or 19 with an error that named no setting.
# The message of the error read_whole_number_setting() stops with, or "no error".
count_error <- function(...) {
  tryCatch({
    read_whole_number_setting(...)
    "no error"
  }, error = function(e) conditionMessage(e))
}
ok("a whole number, also written as text, is returned as an integer",
   identical(read_whole_number_setting(4, "execution.num_threads"), 4L) &&
     identical(read_whole_number_setting("4", "execution.num_threads"), 4L))
ok("0 with minimum 0 is allowed (input.cfmd.min_samples_per_dataset)",
   identical(read_whole_number_setting(0, "input.cfmd.min_samples_per_dataset", minimum = 0), 0L))
ok("0 stops, naming the key and the value, with the hint appended",
   identical(count_error(0, "execution.num_threads", hint = " For all the cores this run may use, write auto."),
             "execution.num_threads must be a whole number of 1 or more (got '0'). For all the cores this run may use, write auto."))
ok("-1 stops", grepl("^execution.num_jobs must be a whole number of 1 or more \\(got '-1'\\)",
                     count_error(-1, "execution.num_jobs")))
ok("a word stops with the word as written (not NA), and no coercion warning",
   identical(tryCatch(count_error("all", "importance.shap_max_rows"), warning = function(w) "warning"),
             "importance.shap_max_rows must be a whole number of 1 or more (got 'all')."))
ok("infinity (YAML .inf) stops: there is no 'no limit' count",
   grepl("(got 'Inf')", count_error(Inf, "importance.tabpfn_shap_max_rows"), fixed = TRUE))

# 9. methods.pick as load_tabflux_config() hands it to step 02
#    (tabflux_normalize_pick_method()). A learner named twice used to be
#    trained twice, and its rows were repeated in every fold table (wrong
#    number of folds and fold spread); `pick: ranger, glmnet` without brackets
#    used to reach step 02 as one unknown name. Each case is read from a real
#    YAML file, as a user would write it.
pick_from_yaml <- function(pick_line) {
  config_file <- tempfile(fileext = ".yaml")
  writeLines(c("methods:", paste0("  pick: ", pick_line)), config_file)
  pick_notes <- character()
  pick <- withCallingHandlers(
    load_tabflux_config(config_file)$methods$pick,
    message = function(m) {
      pick_notes <<- c(pick_notes, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  unlink(config_file)
  list(pick = pick, notes = pick_notes)
}
comma_line <- pick_from_yaml("ranger, glmnet")
ok("pick: ranger, glmnet (no brackets) gives two learners",
   identical(comma_line$pick, c("ranger", "glmnet")))
repeated <- pick_from_yaml("[glmnet, kknn, glmnet]")
ok("a learner listed twice is kept once, in the order first written, with a note naming it",
   identical(repeated$pick, c("glmnet", "kknn")) &&
     any(grepl("methods.pick lists glmnet more than once", repeated$notes, fixed = TRUE)))
ok("an empty list stays empty (step 02 then stops with its own message)",
   identical(pick_from_yaml("[]")$pick, character()))
ok("the usual bracket list is unchanged and prints no note",
   identical(pick_from_yaml("[tabpfn, ranger]")$pick, c("tabpfn", "ranger")) &&
     length(pick_from_yaml("[tabpfn, ranger]")$notes) == 0)
ok("a stray comma and blank entries are dropped",
   identical(tabflux_normalize_pick_method(list("ranger,", NULL, "glmnet", NA)), c("ranger", "glmnet")))

# 10. TabPFN model version (tabflux_normalize_tabpfn_model_version()). The
#     tabpfn package accepts only names with a lowercase 'v' ("v3.5"); an
#     unquoted 3.5 in YAML is the number 3.5 and used to pass TabFlux's checks
#     and then fail the Python import with an error naming neither the setting
#     nor the fix.
yaml_number <- yaml::yaml.load("model_version: 3.5")$model_version
ok("YAML reads an unquoted 3.5 as a number (the case being fixed)", is.numeric(yaml_number))
version_messages <- character()
fixed_version <- withCallingHandlers(
  tabflux_normalize_tabpfn_model_version(tabflux_first_non_empty(yaml_number)),
  message = function(m) {
    version_messages <<- c(version_messages, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
ok("3.5 becomes v3.5, with a message naming both places the value can come from",
   identical(fixed_version, "v3.5") &&
     any(grepl("runtime.tabpfn.model_version or TABPFN_MODEL_VERSION", version_messages, fixed = TRUE)))
ok("V3.5 and ' v2.5 ' are lowercased and trimmed; 3 becomes v3",
   identical(suppressMessages(tabflux_normalize_tabpfn_model_version("V3.5")), "v3.5") &&
     identical(suppressMessages(tabflux_normalize_tabpfn_model_version(" v2.5 ")), "v2.5") &&
     identical(suppressMessages(tabflux_normalize_tabpfn_model_version("3")), "v3"))
quiet_check <- tryCatch({
  kept <- tabflux_normalize_tabpfn_model_version("v3.5-fast")
  if (identical(kept, "v3.5-fast")) "kept, no message" else "changed"
}, message = function(m) "message")
ok("a correct name (v3.5-fast) is kept as it is, without a message",
   identical(quiet_check, "kept, no message"))

# 11. Which setting chose TabPFN's Python (tabflux_choose_tabpfn_python()).
#     Step 02 used to name the environment in the report and give one piece of
#     advice whatever the route; now it names the route that won. The order
#     is config, then TABPFN_PYTHON, then the environment's own Python, and a
#     value of only spaces counts as empty.
from_config <- tabflux_choose_tabpfn_python("/opt/py/bin/python", "/opt/venv/bin/python", "/conda/envs/tab")
from_variable <- tabflux_choose_tabpfn_python("  ", "/opt/venv/bin/python", "/conda/envs/tab")
from_env_name <- tabflux_choose_tabpfn_python(NULL, "", "/conda/envs/tab")
ok("runtime.tabpfn.python wins over TABPFN_PYTHON and is named as the source",
   identical(from_config, list(python = "/opt/py/bin/python", python_source = "runtime.tabpfn.python")))
ok("a blank config value lets TABPFN_PYTHON decide (the container's route)",
   identical(from_variable, list(python = "/opt/venv/bin/python", python_source = "TABPFN_PYTHON")))
ok("with neither set, the environment's bin/python is used and env_name is the source",
   identical(from_env_name, list(python = file.path("/conda/envs/tab", "bin", "python"),
                                 python_source = "env_name")))

# 12. Finding the Conda installation (tabflux_detect_conda_root()). reticulate
#     prefers micromamba over conda, and two folders above
#     ~/.local/bin/micromamba is ~/.local, which holds no environments: asked
#     first, it hid a TabPFN environment that exists in the real Conda
#     installation. Now the active conda (CONDA_EXE), then the conda on the
#     PATH, then reticulate; a root counts only with an envs/ folder, and one
#     holding the TabPFN environment wins. Fake installations are built in R's
#     temporary folder; RETICULATE_CONDA makes reticulate answer with the fake
#     micromamba, as it does on such a machine.
fake_conda_area <- file.path(tempdir(), "fake_conda")
unlink(fake_conda_area, recursive = TRUE)
# Make <root>/bin/<program> as a small executable file; with_envs adds the
# envs/ folder, env_name an environment inside it. Returns the root.
make_fake_install <- function(root_name, program, with_envs = TRUE, env_name = "") {
  root <- file.path(fake_conda_area, root_name)
  dir.create(file.path(root, "bin"), recursive = TRUE)
  program_path <- file.path(root, "bin", program)
  writeLines("#!/bin/sh", program_path)
  Sys.chmod(program_path, "755")
  if (with_envs) dir.create(file.path(root, "envs"))
  if (nzchar(env_name)) dir.create(file.path(root, "envs", env_name))
  normalizePath(root)
}
# reticulate must be installed: without it the search never asks reticulate,
# and the checks below would pass without reproducing the micromamba case.
ok("reticulate is installed (needed to reproduce the micromamba case)",
   requireNamespace("reticulate", quietly = TRUE))
micromamba_root <- make_fake_install("local", "micromamba", with_envs = FALSE)
miniconda_root <- make_fake_install("miniconda3", "conda", env_name = "tabflux-tabpfn35-gpu")
other_conda_root <- make_fake_install("otherconda", "conda")
# Keep the real settings, to put them back after this section.
saved_variables <- Sys.getenv(c("CONDA_EXE", "PATH", "RETICULATE_CONDA"), unset = NA)
Sys.setenv(RETICULATE_CONDA = file.path(micromamba_root, "bin", "micromamba"),
           PATH = "/usr/bin:/bin")

Sys.setenv(CONDA_EXE = file.path(miniconda_root, "bin", "conda"))
ok("the active conda (CONDA_EXE) is found; reticulate's micromamba without envs/ is skipped",
   identical(tabflux_detect_conda_root("tabflux-tabpfn35-gpu"), miniconda_root))

Sys.setenv(CONDA_EXE = "", PATH = paste(file.path(miniconda_root, "bin"), "/usr/bin:/bin", sep = ":"))
ok("with CONDA_EXE empty, the conda on the PATH is used",
   identical(tabflux_detect_conda_root("tabflux-tabpfn35-gpu"), miniconda_root))

Sys.setenv(CONDA_EXE = file.path(other_conda_root, "bin", "conda"))
ok("the installation that holds the TabPFN environment wins over one that does not",
   identical(tabflux_detect_conda_root("tabflux-tabpfn35-gpu"), miniconda_root))
ok("without an environment name, the first installation with envs/ is taken",
   identical(tabflux_detect_conda_root(""), other_conda_root))

Sys.setenv(CONDA_EXE = "", PATH = "/usr/bin:/bin")
ok("only a micromamba folder without envs/: no root (\"\")",
   identical(tabflux_detect_conda_root("tabflux-tabpfn35-gpu"), ""))

# The order itself: here reticulate's micromamba also has an envs/ folder
# (without the TabPFN environment), and no environment name is given, so the
# first root in the search order is taken. The active conda must come first;
# asking reticulate first would give the micromamba root.
micromamba_envs_root <- make_fake_install("local_with_envs", "micromamba")
Sys.setenv(RETICULATE_CONDA = file.path(micromamba_envs_root, "bin", "micromamba"),
           CONDA_EXE = file.path(miniconda_root, "bin", "conda"))
ok("the active conda (CONDA_EXE) is asked before reticulate's micromamba",
   identical(tabflux_detect_conda_root(""), miniconda_root))

# Put the real settings back (unset those that were not set).
for (variable in names(saved_variables)) {
  if (is.na(saved_variables[[variable]])) {
    Sys.unsetenv(variable)
  } else {
    do.call(Sys.setenv, as.list(saved_variables[variable]))
  }
}
unlink(fake_conda_area, recursive = TRUE)

# 13. A path starting with ~ means the home folder. Step 03's
#     resolve_input_path() (input files, cFMD cache, output.dir) used to glue
#     the project folder in front of "~/runs", so a run wrote into a folder
#     literally named ~ inside the project. The function and step 02's
#     is_absolute_path() are taken from the step files themselves, so the
#     check follows the code that runs.
# Find the top-level `name <- function(...)` in a step file and define it
# here (in the global environment, where the steps define it too).
define_from_step <- function(step_file, function_name) {
  step_code <- parse(step_file, keep.source = FALSE)
  for (step_expression in step_code) {
    is_assignment <- is.call(step_expression) && identical(step_expression[[1]], as.name("<-"))
    if (is_assignment && identical(step_expression[[2]], as.name(function_name))) {
      eval(step_expression, envir = globalenv())
      return(invisible(TRUE))
    }
  }
  stop(function_name, " not found in ", step_file)
}
define_from_step(file.path("scripts", "steps", "02_methods_and_libraries.R"), "is_absolute_path")
define_from_step(file.path("scripts", "steps", "03_set_parameters.R"), "resolve_input_path")
WORKDIR <- "/project"
ok("~/runs becomes <home folder>/runs, not <project>/~/runs",
   identical(resolve_input_path("~/runs"), file.path(path.expand("~"), "runs")))
ok("relative, full and empty paths are resolved as before",
   identical(resolve_input_path("input/meta.tsv"), file.path("/project", "input/meta.tsv")) &&
     identical(resolve_input_path("/work/out"), "/work/out") &&
     identical(resolve_input_path(""), ""))
rm(WORKDIR)

# 14. tabflux_merge_config(): the shape of the user's value against its
#     default. A section (methods, importance, input.cfmd, ...) written as a
#     single value or a plain list used to replace the whole section, and the
#     next line that read it stopped with R's bare "$ operator is invalid for
#     atomic vectors". A plain list default (input.cfmd.datasets,
#     importance.levels) with a blank entry used to be merged key by key,
#     found no keys and silently kept its default ("every dataset", "every
#     level"). yaml::yaml.load() turns small YAML texts into the shapes a real
#     config file gives.
defaults <- tabflux_default_config()
# The error message of a merge, or "no error".
merge_error <- function(yaml_text) {
  tryCatch({
    tabflux_merge_config(defaults, yaml::yaml.load(yaml_text))
    "no error"
  }, error = function(e) conditionMessage(e))
}
methods_as_list <- merge_error("methods: [ranger, glmnet]")
ok("a section written as a list (methods: [ranger, glmnet]) stops, naming the key, its layout and the value",
   startsWith(methods_as_list, "'methods' in the config must be a block of settings") &&
     grepl("methods:\n    pick: ...", methods_as_list, fixed = TRUE) &&
     grepl("It holds 'ranger, glmnet' instead.", methods_as_list, fixed = TRUE))
importance_as_value <- merge_error("importance: none")
ok("a section written as one value (importance: none) stops, naming importance",
   startsWith(importance_as_value, "'importance' in the config must be a block of settings") &&
     grepl("It holds 'none' instead.", importance_as_value, fixed = TRUE))
ok("a section inside a section (input.cfmd: CheeseA) is named by its full dotted path",
   startsWith(merge_error("input:\n  cfmd: CheeseA"), "'input.cfmd' in the config must be a block"))
ok("methods given as a list of '- pick: ranger' entries stops too",
   startsWith(merge_error("methods:\n  - pick: ranger"), "'methods' in the config must be a block"))

# A plain list with a blank entry ("- " alone, or "- # a comment") replaces
# the default whole; unlist(), as step 03 and the wrapper apply it, drops the
# blank entry and keeps the others.
blank_entry_config <- tabflux_merge_config(defaults, yaml::yaml.load(paste(
  "input:", "  cfmd:", "    datasets:", "      - CheeseA", "      - # LeechJ_2020",
  "importance:", "  levels: [genus, ~]", sep = "\n")))
ok("a cFMD datasets list with a blank entry keeps its other entries",
   identical(unlist(blank_entry_config$input$cfmd$datasets), "CheeseA"))
ok("an importance.levels list with a blank entry keeps its other entries",
   identical(unlist(blank_entry_config$importance$levels), "genus"))

# What worked before still works: a partial section keeps the other defaults,
# an empty block or a blank key keeps the whole section, and the flow form
# {method: none} is a block.
partial_config <- tabflux_merge_config(defaults, yaml::yaml.load(paste(
  "execution: {seed: 7}", "importance: {method: none}", "evaluation: {}", "preprocessing:",
  sep = "\n")))
ok("a partial section keeps its other defaults; {} and a blank key keep the section; {method: none} is a block",
   identical(partial_config$execution$seed, 7L) &&
     identical(partial_config$execution$term_min, defaults$execution$term_min) &&
     identical(partial_config$importance$method, "none") &&
     identical(partial_config$evaluation, defaults$evaluation) &&
     identical(partial_config$preprocessing, defaults$preprocessing))

# 15. Unknown key names. tabflux_merge_config() copies a key the defaults do
#     not have into the config, where no step reads it: a misspelt key
#     (tax_levels, normalisation) or a key in the wrong section
#     (preprocessing.nested) used to leave the setting the user meant at its
#     default without a word. load_tabflux_config() now warns, naming each such
#     key and the key it most likely stands for; the run goes on.
#     load_config_warnings() loads a config written from `yaml_lines` and
#     returns the warnings raised (notes about outdated keys are hidden).
load_config_warnings <- function(yaml_lines) {
  config_file <- tempfile(fileext = ".yaml")
  writeLines(yaml_lines, config_file)
  warnings_raised <- character()
  withCallingHandlers(
    suppressMessages(load_tabflux_config(config_file)),
    warning = function(w) {
      warnings_raised <<- c(warnings_raised, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  warnings_raised
}
misspelt <- load_config_warnings(c(
  "dataset:", "  tax_levels: [family, genus]",
  "preprocessing:", "  normalisation: tss_clr", "  nested: false"))
ok("misspelt and misplaced keys: one warning that names each with the key meant",
   length(misspelt) == 1 &&
     startsWith(misspelt, "Config keys not recognised and ignored (the settings they were meant for keep their defaults): ") &&
     grepl("dataset.tax_levels (did you mean dataset.tax_level?)", misspelt, fixed = TRUE) &&
     grepl("preprocessing.normalisation (did you mean preprocessing.normalization?)", misspelt, fixed = TRUE) &&
     grepl("preprocessing.nested (did you mean evaluation.nested?)", misspelt, fixed = TRUE))
# (The file also has a dataset: block, as a full config does.)
dotted <- load_config_warnings(c("dataset:", "  id: toy", "dataset.tax_level: genus",
                                 "my_own_note: kept for later"))
ok("a key written in dotted form at the top is told to become a block; an unrelated key gets no hint",
   length(dotted) == 1 &&
     grepl("dataset.tax_level (write it as a block: 'dataset:' on one line, then 'tax_level:' indented below it)",
           dotted, fixed = TRUE) &&
     grepl(", my_own_note. Check the spelling", dotted, fixed = TRUE))
# A three-part key in dotted form at the top must name all three blocks:
# naming only cfmd: and datasets: would leave a stray cfmd: block at the top,
# and the cFMD selection would still keep its default.
dotted_three_parts <- load_config_warnings(c("input.cfmd.datasets: [CheeseA]"))
ok("a three-part dotted key is told to go under input:, then cfmd:, then datasets:",
   length(dotted_three_parts) == 1 &&
     grepl("input.cfmd.datasets (write it as a block: 'input:' on one line, then 'cfmd:' indented below it, then 'datasets:' indented below that)",
           dotted_three_parts, fixed = TRUE))
# A near-miss inside a section points at the key of that section, not at a
# section with the same name: "dataset" under input.cfmd is one letter from
# input.cfmd.datasets and must not be sent to the top-level dataset block.
cfmd_dataset <- load_config_warnings(c("input:", "  cfmd:", "    dataset: [CheeseA]"))
ok("a near-miss in a section gets the key of that section (input.cfmd.dataset -> input.cfmd.datasets)",
   length(cfmd_dataset) == 1 &&
     grepl("input.cfmd.dataset (did you mean input.cfmd.datasets?)", cfmd_dataset, fixed = TRUE))
# A lone dotted key at the top with no block for its section: the loading may
# still stop further on (older-settings code reads that section), but the
# warning with its "write it as a block" hint must be raised first, so the
# user sees what to change. The error, if any, is caught and not checked.
lone_dotted_file <- tempfile(fileext = ".yaml")
writeLines("execution.seed: 7", lone_dotted_file)
lone_dotted_warnings <- character()
tryCatch(
  withCallingHandlers(
    suppressMessages(load_tabflux_config(lone_dotted_file)),
    warning = function(w) {
      lone_dotted_warnings <<- c(lone_dotted_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  ),
  error = function(e) NULL
)
ok("a lone dotted key at the top (execution.seed: 7, no execution: block) still gets the block hint",
   any(grepl("execution.seed (write it as a block: 'execution:' on one line, then 'seed:' indented below it)",
             lone_dotted_warnings, fixed = TRUE)))
# Known keys whose values are lists are not walked into, and the outdated keys
# that load_tabflux_config() still translates are not unknown.
list_values_and_outdated <- load_config_warnings(c(
  "dataset:", "  tax_level: [family, genus]", "  lodo: study",
  "importance:", "  levels: [genus]",
  "input:", "  cfmd:", "    datasets: [CheeseA, LeechJ_2020]",
  "execution:", "  kfold: 5", "  repeats: 2",
  "split:", "  train_ratio: 0.8",
  "smote:", "  imbalance_threshold: 2"))
ok("list values and the outdated keys translated by the loader raise no unknown-key warning",
   length(list_values_and_outdated) == 0)
# The shipped configs use only known keys, so they load without a warning.
shipped_configs <- c("config.yaml", "config_metaflux_demo.yaml", "config_cfmd_demo.yaml",
                     "config_cfmd_category.yaml")
shipped_warnings <- character()
for (shipped_config in shipped_configs) {
  shipped_warnings <- c(shipped_warnings, load_config_warnings(readLines(shipped_config, warn = FALSE)))
}
ok("the four shipped configs load without a warning", length(shipped_warnings) == 0)

# 16. Step 04 (scripts/steps/04_report_title.R), the report's title block. It
#     runs here with sys.source() in a new environment that holds what steps
#     02 and 03 would have made: tabflux_config (only its output section),
#     target, tax_level (and tax_levels, the list it comes from), ds, ver, and
#     the two level functions of step 03, taken from the step file itself
#     (canonical_tax_level_value() and format_tax_level_label()).
#     Protects three things: the level in the title is its display name (the
#     wrapper writes "" for ASV and "sgb" for SGB, once printed as "-level"
#     and "sgb-level"); a backslash in the title or author stops the run here
#     (it used to break the report render after all 19 steps, or silently drop
#     words); and the author is printed in the list form that Quarto shows on
#     the page.
step03_file <- file.path("scripts", "steps", "03_set_parameters.R")
step04_file <- file.path("scripts", "steps", "04_report_title.R")
# Evaluate only the two function definitions of step 03 (each a top-level
# "name <- function(...)" expression), not the rest of the step.
level_functions <- new.env()
for (step03_expression in parse(step03_file, keep.source = FALSE)) {
  is_assignment <- is.call(step03_expression) && identical(step03_expression[[1]], as.name("<-"))
  if (is_assignment && is.name(step03_expression[[2]])) {
    assigned_name <- as.character(step03_expression[[2]])
    if (assigned_name %in% c("canonical_tax_level_value", "format_tax_level_label")) {
      eval(step03_expression, envir = level_functions)
    }
  }
}
# run_step04(): the lines step 04 prints, or the error that stopped it.
run_step04 <- function(tax_level = "genus", report_title = "", report_author = "") {
  step_env <- new.env(parent = level_functions)
  step_env$tabflux_config <- list(output = list(report_title = report_title,
                                                report_author = report_author))
  step_env$target <- "health"
  step_env$tax_level <- tax_level
  step_env$tax_levels <- tax_level
  step_env$ds <- "toy_dataset"
  step_env$ver <- "v1"
  tryCatch(capture.output(sys.source(step04_file, envir = step_env)),
           error = function(e) e)
}
ok("step 04: the default title names the level by its display name (ASV for \"\" and asv, SGB, genus)",
   identical(run_step04("")[2], 'title: "Predicting health from ASV-level profiles"') &&
     identical(run_step04("asv")[2], 'title: "Predicting health from ASV-level profiles"') &&
     identical(run_step04("sgb")[2], 'title: "Predicting health from SGB-level profiles"') &&
     identical(run_step04("genus")[2], 'title: "Predicting health from genus-level profiles"'))
custom_title <- run_step04("", report_title = 'Root rot "field" trial')
ok("step 04: a custom title is kept (quotes escaped) and its subtitle names the level by its display name",
   identical(custom_title[2], 'title: "Root rot \\"field\\" trial"') &&
     grepl("Taxonomic level: ASV", custom_title[3], fixed = TRUE))
backslash_in_title <- run_step04(report_title = "Root rot \\d test")
backslash_in_author <- run_step04(report_author = "Lab A\\B")
ok("step 04: a backslash in output.report_title or output.report_author stops the step, naming both settings",
   inherits(backslash_in_title, "error") && inherits(backslash_in_author, "error") &&
     startsWith(conditionMessage(backslash_in_title),
                "output.report_title and output.report_author cannot contain a backslash"))
with_author <- run_step04(report_author = "A. Tester")
without_author <- run_step04()
# The author lines sit between the subtitle (line 3) and the closing "---".
ok("step 04: an author is printed as author: and as an authors: list (shown on the page); none when unset",
   identical(with_author[4:7], c('author: "A. Tester"', "authors:", '  - name: "A. Tester"', "---")) &&
     length(without_author) == 4 && !any(grepl("author", without_author, fixed = TRUE)))

# 17. The run folder's input record (input_record.csv, step 03). A rerun into
#     an existing run folder that holds saved tunings or fold predictions must
#     stop before anything is overwritten when the training files or the
#     settings that shape the data changed since; otherwise steps 05-12 would
#     rewrite the folder's files next to the old models, and only step 13 or
#     14 would stop, leaving a folder that mixes two runs. Protected here:
#     files are compared by content (not by path), a folder without saved
#     results is never stopped, a folder made before the record existed is
#     left alone, and the stop names every difference and what to change.
record_root <- file.path(tempdir(), "input_record_test")
unlink(record_root, recursive = TRUE)
dir.create(record_root)
meta_file <- file.path(record_root, "meta.csv")
writeLines(c("sample,health", "s1,yes", "s2,no"), meta_file)
counts_file <- file.path(record_root, "counts.csv")
writeLines(c("feature_id,s1,s2", "t1,5,0"), counts_file)
# make_record(): this run's record, as step 03 builds it, with the two files
# and two settings; asv_path is not set ("") and must be left out.
make_record <- function(normalization = "tss_log", meta_path = meta_file) {
  input_record_table(
    input_files = c("input.counts_path" = counts_file, "input.asv_path" = "",
                    "input.meta_path" = meta_path),
    settings = list("preprocessing.normalization" = normalization,
                    "preprocessing.feat_to_keep" = 1)
  )
}
record_first <- make_record()
ok("input_record_table(): one row per file set and per setting, files as md5 checksums",
   identical(record_first$key, c("input.counts_path", "input.meta_path",
                                 "preprocessing.normalization", "preprocessing.feat_to_keep")) &&
     all(grepl("^md5 [0-9a-f]{32}$", record_first$value[1:2])) &&
     identical(record_first$value[3:4], c("tss_log", "1")))
# The same content under another path (a copy, or the container's /work)
# gives the same record.
meta_copy <- file.path(record_root, "copy_of_meta.csv")
invisible(file.copy(meta_file, meta_copy))
ok("a file is recorded by its content: the same file under another path gives the same record",
   identical(make_record(meta_path = meta_copy), record_first))

# check_result(): the stop message of check_input_record(), or its return
# value.
check_result <- function(run_dir, record_now) {
  tryCatch(check_input_record(run_dir, record_now), error = function(e) conditionMessage(e))
}
run_dir <- file.path(record_root, "2026-01-01_demo_v1_target_health_tax_genus_saved_learners")
ok("no run folder yet: write the record (TRUE)", isTRUE(check_result(run_dir, record_first)))
dir.create(run_dir)
write_input_record(run_dir, record_first)
# A folder without saved results (a first run that stopped early): any
# change passes, and the record is written again.
ok("a folder without saved tunings or fold predictions is never stopped (TRUE)",
   isTRUE(check_result(run_dir, make_record(normalization = "tss_clr"))))
ok("run_folder_has_saved_results(): FALSE before any tuning or fold folder",
   !run_folder_has_saved_results(run_dir))
# Saved results: a tuning file (its content does not matter here).
saveRDS("a tuning", file.path(run_dir, "glmnet_tuned_instance.rds"))
ok("run_folder_has_saved_results(): TRUE with a saved tuning", run_folder_has_saved_results(run_dir))
ok("saved results and the same record: no stop, the record is written again (TRUE)",
   isTRUE(check_result(run_dir, record_first)))
# Another normalisation and an edited metadata file (same name, other
# content): the run stops, names both differences, and says what to do.
writeLines(c("sample,health", "s1,no", "s2,yes"), meta_file)
changed <- check_result(run_dir, make_record(normalization = "tss_clr"))
ok("saved results and other settings or file content: the run stops naming each difference",
   is.character(changed) &&
     grepl("The run folder 2026-01-01_demo_v1_target_health_tax_genus_saved_learners holds tunings or fold predictions made from other input files or other settings", changed, fixed = TRUE) &&
     grepl("input.meta_path: other file content (md5 saved ", changed, fixed = TRUE) &&
     grepl("preprocessing.normalization: saved tss_log, now tss_clr", changed, fixed = TRUE) &&
     !grepl("input.counts_path", changed, fixed = TRUE) &&
     grepl("Nothing in the folder was changed.", changed, fixed = TRUE))
ok("... and gives the shared advice: a quoted dataset.version, or the files to delete",
   grepl(new_run_folder_advice(), changed, fixed = TRUE) &&
     grepl("change dataset.version (in quotes, e.g. \"2\")", changed, fixed = TRUE) &&
     grepl("<method>_tuned_instance.rds and <method>_tuned_learner.rds files of every method", changed, fixed = TRUE))
# A file set now but not when the record was saved counts as a difference.
asv_file <- file.path(record_root, "asv.csv")
writeLines("feature_id,s1", asv_file)
record_with_asv <- input_record_table(
  input_files = c("input.asv_path" = asv_file), settings = list())
ok("a file set now and not before is a difference, shown as (not set)",
   grepl("input.asv_path: other file content (md5 saved (not set), now ",
         check_result(run_dir, rbind(make_record(), record_with_asv)), fixed = TRUE))
# Fold folders count as saved results too.
unlink(file.path(run_dir, "glmnet_tuned_instance.rds"))
dir.create(file.path(run_dir, "outer_fold_01"))
ok("an outer_fold_NN/ folder counts as saved results",
   run_folder_has_saved_results(run_dir) &&
     is.character(check_result(run_dir, make_record(normalization = "tss_clr"))))
# Saved results but no record (made before TabFlux kept it): nothing to
# compare with, no stop, and no record is written (FALSE).
unlink(file.path(run_dir, "input_record.csv"))
ok("saved results without a record: no stop, and the record is not written (FALSE)",
   identical(check_result(run_dir, make_record(normalization = "tss_clr")), FALSE))
unlink(record_root, recursive = TRUE)

# 18. stop_check_if_missing(): missing R packages in a check. TABFLUX_CHECK=1
#     marks a check (the wrapper sets it). "stats" comes with R; the other two
#     names belong to no package.
missing_message <- function(packages) {
  tryCatch({
    stop_check_if_missing(packages)
    ""
  }, error = function(e) conditionMessage(e))
}
check_before <- Sys.getenv("TABFLUX_CHECK", unset = NA)
Sys.unsetenv("TABFLUX_CHECK")
ok("in a run, a missing R package does not stop step 02 here (it installs it next)",
   missing_message(c("stats", "noSuchPackageA")) == "")
Sys.setenv(TABFLUX_CHECK = "1")
ok("in a check, installed packages pass", missing_message("stats") == "")
in_check <- missing_message(c("stats", "noSuchPackageA", "noSuchPackageB"))
ok("in a check, the missing packages, and only those, are named, with the command that installs them",
   grepl("R package(s) not installed: noSuchPackageA, noSuchPackageB.", in_check, fixed = TRUE) &&
     grepl("Rscript conda/install_r_packages.R", in_check, fixed = TRUE))
if (is.na(check_before)) Sys.unsetenv("TABFLUX_CHECK") else Sys.setenv(TABFLUX_CHECK = check_before)
# Step 02 must call it before each place where it could install something
# (yaml, on its first lines, is always there in a check: the wrapper needs it
# to read the config).
step02_lines <- readLines(file.path("scripts", "steps", "02_methods_and_libraries.R"))
step02_code <- sub("^\\s*#.*$", "", step02_lines)   # comment lines left out
check_calls <- grep("stop_check_if_missing(", step02_code, fixed = TRUE)
install_calls <- grep("install.packages\\(|install_github\\(|pacman::p_load", step02_code)
install_calls <- install_calls[!grepl('"yaml"', step02_code[install_calls], fixed = TRUE)]
full_list_call <- grep("as.list(pkgs)", step02_code, fixed = TRUE)
ok("step 02 tests for missing packages before its first install, and again before the full list",
   length(check_calls) == 2 && check_calls[1] < min(install_calls) &&
     length(full_list_call) == 1 && check_calls[2] == full_list_call - 1)

# Reached only when every check above has passed.
cat("\nAll config-helper tests passed.\n")
