# Tests for report_note(), report_warning() and write_complete_file() in
# R/tabflux_config_helpers.R - plain script, no test framework, no network.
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
#
# Run from the repository root (needs R with the readr package, as in the
# TabFlux image; CI runs it inside the image it has just built):
#   Rscript tests/test_config_helpers.R
# Each check prints "PASS: <what it checks>", and a clean run ends with "All
# config-helper tests passed.". The first check that fails stops the script
# with "Error in ok(...) : cond is not TRUE" (exit status 1). No check is
# skipped. Files are written only inside R's temporary folder.

# The three functions under test.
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

# Reached only when every check above has passed.
cat("\nAll config-helper tests passed.\n")
