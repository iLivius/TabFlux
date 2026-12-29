# =============================================================================
# Tests for the step runner (R/tabflux_runner_helpers.R and
# scripts/tabflux_run_level.R)
# =============================================================================
# Why: the report shows only what the step runner saved. The runner runs each
#   step file as knitr (the package Quarto runs R code with) runs a chunk (a
#   block of R code in a Quarto document), records what the step printed and
#   drew, and saves it in <run folder>/report_parts/<step>/. The report
#   template writes it back in the markup Quarto writes for a chunk. These
#   tests check each rule of that chain, mostly on toy steps in temporary
#   folders, so that a change to the runner that would alter the report, lose
#   output, or leave a run folder the report cannot read fails here. The nine
#   sections check:
#   1. run_step(): text and figures in order, cut where knitr cuts them;
#      messages and warnings in the log only; an error fails the step;
#   2. report_note() / report_warning() reach the report only with the
#      settings R has inside `quarto render` (prepare_render_like_session());
#   3. run_step() leaves the R session as it found it;
#   4. save_step_output(): figure size, output.rds, output.txt, a clear stop
#      when the step's folder cannot be created, and no file cut short or
#      temporary file left when a save is stopped;
#   5. show_step_output(): Quarto's exact markup, byte for byte;
#   6. on the real files: the step list (tabflux_steps), scripts/steps/ and
#      the report template agree, the figure size matches the template's
#      front matter (its YAML header), and no step file calls a local_*()
#      function or defer();
#   7. same_folder();
#   8. scripts/tabflux_run_level.R as a separate R process on toy projects
#      (also: no arguments taken, a folder path with a space, a check that
#      ends after step 10, the name of the running step left for the
#      wrapper); last, prepare_render_like_session() alone in a fresh R
#      process;
#   9. the report template's setup chunk: its stops for helpers not found,
#      a run folder that does not exist, and one with no report_parts/.
#   tests/test_runner_fidelity.R checks the whole chain against a real Quarto
#   render.
# Run from the repository root, in the tabflux-r environment (any R with
#   evaluate, knitr and yaml; ggplot2 is optional):
#     Rscript tests/test_runner_helpers.R
#   or in the image, on the copy of the code built into it (its working folder
#   /work); to test your checkout instead, add -v "$PWD:/work" after --rm:
#     docker run --rm ghcr.io/ilivius/tabflux:1.7.0 \
#       Rscript tests/test_runner_helpers.R
# Result: one "PASS: <check>" line per check, then "All runner-helper tests
#   passed.". "SKIP: ..." marks a check this machine cannot run (no ggplot2,
#   or no symbolic links, i.e. folder shortcuts); the other checks still run.
#   The first failing check stops the script ("Error in ok(...) : cond is
#   not TRUE", exit status 1). Every file the tests write goes to R's
#   temporary folder.
# =============================================================================

# The code under test, loaded into the global environment. The config helpers
# come first: they hold report_note() and report_warning(), which toy steps
# call, and write_complete_file(), which save_step_output() saves with.
source(file.path("R", "tabflux_config_helpers.R"))
source(file.path("R", "tabflux_runner_helpers.R"))
# ok(): one check. Prints "PASS: <label>" when `cond` is TRUE, otherwise stops
# the script with an error.
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

# ── Small helpers for the tests ───────────────────────────────────────────────

# Write `lines` as a toy step file <name>.R in a new temporary folder and
# return its path. run_step() reports the file name without .R as the step
# name, so `name` sets the step's folder in report_parts/ too.
write_step <- function(lines, name = "toy_step") {
  step_file <- file.path(tempfile("steps_"), paste0(name, ".R"))
  dir.create(dirname(step_file))
  writeLines(lines, step_file)
  step_file
}

# run_step() with its console echo hidden; returns run_step()'s result.
# run_step() also writes each piece of a step's output to the console
# (stderr), so a real run can be followed live. Here that echo goes to a
# throw-away file (sink(type = "message") redirects stderr), so this script
# prints only its PASS lines.
run_step_quietly <- function(step_file, analysis_dir) {
  echo_file <- file(tempfile(), open = "wt")
  sink(echo_file, type = "message")
  on.exit({
    sink(type = "message")
    close(echo_file)
  })
  run_step(step_file, analysis_dir)
}

# Exactly what some code prints, as one string, byte for byte. Used to compare
# show_step_output()'s markup with the expected text (sections 4 and 5).
# capture.output() is not used: it would hide whether the last line ends with
# a newline, which the markup checks need to see.
printed_by <- function(code) {
  out_file <- tempfile()
  sink(out_file)
  # R runs the code given as `code` only here, at force(code), after sink()
  # has started (R evaluates an argument when the function first uses it, not
  # when the function is called), so what that code prints lands in the file.
  tryCatch(force(code), finally = sink())
  # Nothing printed: an empty string.
  if (file.size(out_file) == 0) {
    return("")
  }
  readChar(out_file, file.size(out_file), useBytes = TRUE)
}

# Width and height in pixels of a PNG file, read from its header: bytes 17-20
# hold the width and bytes 21-24 the height, each a 4-byte number written most
# significant byte first. Checks the figure size in section 4 without a PNG
# package.
png_size <- function(png_file) {
  header <- readBin(png_file, "raw", n = 24)
  bytes_to_number <- function(bytes) sum(as.integer(bytes) * 256^(3:0))
  c(bytes_to_number(header[17:20]), bytes_to_number(header[21:24]))
}

# Shortcuts into a run_step() result: item_texts() gives the text of each text
# item, item_types() the type ("text" or "figure") of each item, in order.
item_texts <- function(result) {
  text_items <- Filter(function(item) item$type == "text", result$items)
  vapply(text_items, function(item) item$text, character(1))
}
item_types <- function(result) {
  vapply(result$items, function(item) item$type, character(1))
}

# The markup Quarto writes for one text box: `text` between two `fence` lines
# of backticks, inside the ":::" lines Quarto puts around printed output.
# Typed out here by hand, not built with text_box_markup() (the function that
# makes the boxes show_step_output() prints): built with it, the expected text
# would carry any mistake of that function, and the checks could not see it.
expected_box <- function(text, fence = "```") {
  paste0("::: {.cell-output .cell-output-stdout}\n\n", fence, "\n", text, fence, "\n\n\n:::\n\n")
}

# A stand-in for analysis/, the folder run_step() runs each step in (sections
# 1 to 5). The figure checks of section 1 need ggplot2; without it, one SKIP
# line replaces them.
analysis_dir <- normalizePath(tempfile("analysis_"), mustWork = FALSE)
dir.create(analysis_dir)
has_ggplot2 <- requireNamespace("ggplot2", quietly = TRUE)

# ── 1. run_step(): items in order, split as knitr splits them ─────────────────
# A toy step that prints text, with a message and a warning between printed
# lines, and (with ggplot2) draws two figures. Printed text and figures must
# come back as report items in the order they came, cut where evaluate (the
# package knitr records output with) cuts them; messages and warnings must go
# to the step's log only, never into the report.
toy_lines <- c(
  'cat("one\\n")',
  'cat("two\\n")',
  '{',
  '  cat("before the message\\n")',
  '  message("a message")',
  '  cat("after the message\\n")',
  '}',
  '{',
  '  cat("before the warning\\n")',
  '  warning("a warning")',
  '  cat("after the warning\\n")',
  '}'
)
if (has_ggplot2) {
  # Two different plots, so that the checks do not depend on how evaluate
  # handles a plot shown twice: it keeps one figure for plot(1:3) drawn twice,
  # but two for the same ggplot shown twice. The first is a bare ggplot
  # object, which evaluate prints; the second is printed with print().
  toy_lines <- c(toy_lines,
    'bare_plot <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) + ggplot2::geom_point()',
    'bare_plot',
    'printed_plot <- ggplot2::ggplot(data.frame(x = 1:3, y = 3:1), ggplot2::aes(x, y)) + ggplot2::geom_line()',
    'print(printed_plot)',
    'cat("after the figures\\n")')
}
result <- run_step_quietly(write_step(toy_lines, "01_toy"), analysis_dir)
ok("the step name is the file name without .R", identical(result$step, "01_toy"))
ok("a step without errors has ok = TRUE and no error", isTRUE(result$ok) && is.null(result$error))
ok("two cat() calls in two expressions give two text items",
   identical(item_texts(result)[1:2], c("one\n", "two\n")))
ok("a message between two cat() calls splits the text into two items",
   identical(item_texts(result)[3:4], c("before the message\n", "after the message\n")))
ok("a warning between two cat() calls splits the text likewise",
   identical(item_texts(result)[5:6], c("before the warning\n", "after the warning\n")))
ok("messages and warnings are not report items",
   !any(grepl("a message|a warning", item_texts(result))))
ok("the message and the warning are in the log",
   "Message: a message\n" %in% result$log && "Warning: a warning\n" %in% result$log)
if (has_ggplot2) {
  ok("a bare ggplot and print() of a ggplot each give a figure, in order",
     identical(item_types(result)[7:9], c("figure", "figure", "text")) &&
       inherits(result$items[[7]]$plot, "recordedplot"))
  ok("figures are numbered in the log",
     identical(grep("^\\[figure", result$log, value = TRUE), c("[figure 01]\n", "[figure 02]\n")))
} else {
  cat("SKIP: ggplot2 figure checks (ggplot2 not installed)\n")
}
ok("started and finished are clock times",
   inherits(result$started, "POSIXct") && result$finished >= result$started)

# An error: the step stops there. Its text before the error is kept, the
# line after it never runs, and the log ends with "Error: <message>".
failing <- run_step_quietly(write_step(c('cat("start\\n")', 'stop("boom")', 'cat("never\\n")')), analysis_dir)
ok("an error gives ok = FALSE with its message", identical(failing$ok, FALSE) && identical(failing$error, "boom"))
ok("the output before the error is kept, nothing after it",
   identical(item_texts(failing), "start\n") && identical(failing$log, c("start\n", "Error: boom\n")))

# A warning and an error whose message is several strings instead of one, as
# mlr3misc's warningf() and stopf() (used by the mlr3 packages) make them when
# a value pasted into the message is a vector. condition_text() joins the
# strings; without it, such a warning would stop the whole run, and such an
# error would lose its message and the text printed before it.
multi_warning_step <- write_step(c(
  'cat("before\\n")',
  'warning(structure(class = c("warning", "condition"), list(message = c("line one", "line two"), call = NULL)))',
  'cat("after\\n")'))
multi_warning <- run_step_quietly(multi_warning_step, analysis_dir)
ok("a warning whose message has several strings: the step goes on, the strings are logged as one entry",
   isTRUE(multi_warning$ok) &&
     identical(item_texts(multi_warning), c("before\n", "after\n")) &&
     identical(multi_warning$log, c("before\n", "Warning: line one\nline two\n", "after\n")))
multi_error_step <- write_step(c(
  'cat("before\\n")',
  'stop(structure(class = c("error", "condition"), list(message = c("bad value a", "bad value b"), call = NULL)))'))
multi_error <- run_step_quietly(multi_error_step, analysis_dir)
ok("an error whose message has several strings: ok = FALSE, the message as one string, the text before it kept",
   identical(multi_error$ok, FALSE) &&
     identical(multi_error$error, "bad value a\nbad value b") &&
     identical(item_texts(multi_error), "before\n"))

# A step file R cannot parse, and a step file that does not exist: each must
# give a failed step (ok = FALSE, with a message), not stop the runner.
unparsable <- run_step_quietly(write_step('cat("unclosed"'), analysis_dir)
ok("a parse error gives ok = FALSE, not a crash", identical(unparsable$ok, FALSE) && nzchar(unparsable$error))
missing_file <- run_step_quietly(file.path(analysis_dir, "no_such_step.R"), analysis_dir)
ok("a missing step file gives ok = FALSE, not a crash",
   identical(missing_file$ok, FALSE) && startsWith(missing_file$error, "step file not found"))

# ── 2. report_note() prints into the report under render-like settings ────────
# report_note() and report_warning() (R/tabflux_config_helpers.R) carry
# TabFlux's own notes and warnings. The report shows only what a step prints
# and draws, so they must print when the option knitr.in.progress is TRUE,
# which prepare_render_like_session() sets for a run as `quarto render` does.
# A toy step calls both, once without and once with those settings.
note_step <- write_step(c('report_note("Created new directory: ", "out/run")',
                          'report_warning("a class is missing from a fold")'))
# Without the settings: report_note() raises a message, which reaches the log
# only.
plain <- run_step_quietly(note_step, analysis_dir)
ok("without the render-like session, report_note() is only a message (never in the report)",
   length(item_texts(plain)) == 0 && "Message: Created new directory: out/run\n" %in% plain$log)
# The current values of the five options prepare_render_like_session() sets,
# read one by one (NULL for an option that is not set), to check that they
# can all be put back afterwards.
render_options_now <- function() {
  lapply(c("knitr.in.progress", "useFancyQuotes", "device", "htmltools.preserve.raw",
           "cli.width"), getOption)
}
# With the settings: both functions print, so their text becomes report
# items, unchanged. The old option values that prepare_render_like_session()
# returns are then put back with options().
render_options_before <- render_options_now()
previous_options <- prepare_render_like_session()
render_like <- run_step_quietly(note_step, analysis_dir)
options(previous_options)
ok("under the render-like session, report_note() and report_warning() give text items, with no edit to them",
   identical(item_texts(render_like),
             c("Created new directory: out/run\n", "Warning: a class is missing from a fold\n")))
ok("prepare_render_like_session() returned the old values of its five options, and they are back",
   identical(render_options_now(), render_options_before))

# ── 3. run_step() leaves the R session as it found it ─────────────────────────
# The steps share one R process, so run_step() must hand it back as it found
# it: the caller's working folder again (the step runs in analysis_dir, and a
# setwd() inside the step lasts only until the step ends), the caller's
# graphics devices (only the recording device is closed), and no random
# numbers drawn, global objects added or options changed by run_step()
# itself; the step's own objects stay. One exception is evaluate's own: its
# first call in an R session sets the option rlang_trace_top_env, as during a
# render; sections 1 and 2 have made that call already.
# The test works in a folder of its own (not analysis_dir) and opens a graphics
# device of its own first, so that the folder and device checks can fail: a
# run_step() that never moved into analysis_dir, or that closed every device
# instead of only its recording device, would pass them otherwise.
callers_folder <- normalizePath(tempfile("caller_"), mustWork = FALSE)
dir.create(callers_folder)
old_folder <- setwd(callers_folder)
grDevices::pdf(NULL)   # the test's own device: a PDF device that writes no file
callers_device <- grDevices::dev.cur()
# What is there before the step: devices, global objects, options. With
# .Random.seed (R's record of where the random numbers stand) removed, a
# runner that drew a random number would make it appear.
devices_before <- grDevices::dev.list()
globals_before <- ls(globalenv(), all.names = TRUE)
options_before <- options()
if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
  rm(".Random.seed", envir = globalenv())
}
# The step moves to tempdir(), a third folder, and draws on the recording
# device.
wandering_step <- write_step(c('folder_seen_by_step <- getwd()',
                               'setwd(tempdir())',
                               'cat("moved away\\n")',
                               'plot(1:3)'))
wandering <- run_step_quietly(wandering_step, analysis_dir)
ok("the step ran in analysis_dir, although the caller worked in another folder",
   identical(normalizePath(folder_seen_by_step), normalizePath(analysis_dir)))
ok("after the step, the working folder is the caller's again, although the step moved away",
   identical(normalizePath(getwd()), callers_folder))
ok("only the recording device is closed afterwards: the caller's device is still open and current",
   identical(grDevices::dev.list(), devices_before) &&
     identical(grDevices::dev.cur(), callers_device))
ok("no random numbers: an absent .Random.seed stays absent",
   !exists(".Random.seed", envir = globalenv(), inherits = FALSE))
# The same step again, after a seed is set: the random-number state must be
# where it was.
set.seed(20261203)
seed_before <- get(".Random.seed", envir = globalenv())
wandering_again <- run_step_quietly(wandering_step, analysis_dir)
ok("no random numbers: a set seed keeps its value",
   identical(get(".Random.seed", envir = globalenv()), seed_before))
# New global objects, leaving out the ones this test made itself (set.seed()
# above made .Random.seed). Only the step's own object may remain.
made_by_this_test <- c("globals_before", "options_before", "wandering_step", "wandering",
                       "seed_before", "wandering_again", ".Random.seed", "made_by_this_test")
new_globals <- setdiff(ls(globalenv(), all.names = TRUE), c(globals_before, made_by_this_test))
ok("no new global objects except the step's own", identical(new_globals, "folder_seen_by_step"))
ok("no option changed", identical(options(), options_before))
# Close the test's own device and go back to the repository root: sections 6
# and 8 read scripts/, R/ and analysis/ by relative paths.
invisible(grDevices::dev.off(callers_device))   # invisible(): no "null device" line in the output
setwd(old_folder)

# ── 4. save_step_output(): figures, output.rds, output.txt ────────────────────
# save_step_output() fills <run folder>/report_parts/<step>/ with the step's
# PNG figures, output.rds (what the report shows) and output.txt (the log,
# for people to read). report_parts/ is all the report reads from a run.

# The temporary files write_complete_file() left in `folder`: it writes
# output.rds and output.txt as "<file>.partial-<process id>-<random part>"
# and renames them once complete. None may be left after a save, however it
# ends.
temporary_files_in <- function(folder) {
  list.files(folder, pattern = "[.]partial-", all.files = TRUE)
}
# A stand-in run folder, and a toy step that prints, draws one plot and
# prints again. A fig_09.png from an "earlier run" of the step sits in its
# folder: the save must remove it.
run_dir <- tempfile("run_")
dir.create(run_dir)
figure_step <- write_step(c('cat("text before\\n")', 'plot(1:10)', 'cat("text after\\n")'), "04_figure_step")
figure_result <- run_step_quietly(figure_step, analysis_dir)
stale_folder <- file.path(run_dir, "report_parts", "04_figure_step")
dir.create(stale_folder, recursive = TRUE)
writeLines("left by an earlier run", file.path(stale_folder, "fig_09.png"))
save_step_output(figure_result, run_dir)
step_folder <- file.path(run_dir, "report_parts", "04_figure_step")
ok("fig_01.png is 3000 x 2100 pixels (10 x 7 inches at 300 dpi)",
   identical(png_size(file.path(step_folder, "fig_01.png")), c(3000, 2100)))
ok("files of an earlier run of the step are removed", !file.exists(file.path(step_folder, "fig_09.png")))
saved <- readRDS(file.path(step_folder, "output.rds"))
ok("output.rds holds step, ok, error, items, started, finished",
   identical(names(saved), c("step", "ok", "error", "items", "started", "finished")))
ok("output.rds names each figure by its file name only",
   identical(saved$items[[2]], list(type = "figure", file = "fig_01.png")))
ok("output.rds keeps the text items as they were printed",
   identical(saved$items[[1]], list(type = "text", text = "text before\n")))
ok("output.txt is the readable log",
   identical(readLines(file.path(step_folder, "output.txt")), c("text before", "[figure 01]", "text after")))
ok("a save leaves no temporary file in the step's folder", length(temporary_files_in(step_folder)) == 0)

# The way run_level() saves: it draws a step's figures into PNG files right
# after the step, into a temporary folder (the run folder may not exist yet),
# and save_step_output() moves them in later. The moved file must be the same,
# byte for byte, as one saved directly, and no temporary copy may remain.
temp_folder <- tempfile("replayed_")
replayed <- replay_step_figures(figure_result, temp_folder)
other_run_dir <- tempfile("run_")
dir.create(other_run_dir)
save_step_output(replayed, other_run_dir)
moved_file <- file.path(other_run_dir, "report_parts", "04_figure_step", "fig_01.png")
direct_file <- file.path(step_folder, "fig_01.png")
ok("a figure replayed into a temporary folder and moved in is the same file",
   identical(readBin(moved_file, "raw", file.size(moved_file)),
             readBin(direct_file, "raw", file.size(direct_file))))
ok("the temporary copy is removed after the move", !file.exists(file.path(temp_folder, "fig_01.png")))

# A figure file that cannot be copied into the run folder (here: it does not
# exist; in a real run, e.g. a full disk). save_step_output() must stop rather
# than save an output.rds that names a picture which is not there.
lost_figure <- list(step = "04_lost_figure", ok = TRUE, error = NULL,
                    items = list(list(type = "figure",
                                      file = file.path(tempfile("gone_"), "fig_01.png"))),
                    log = "[figure 01]\n", started = Sys.time(), finished = Sys.time())
copy_error <- tryCatch({
  save_step_output(lost_figure, run_dir)
  "no error"
}, error = function(e) conditionMessage(e))
ok("save_step_output() stops when a figure cannot be copied, before saving output.rds",
   startsWith(copy_error, "could not copy the figure") &&
     !file.exists(file.path(run_dir, "report_parts", "04_lost_figure", "output.rds")))

# A step's folder that cannot be created. In a real run: a run folder, or its
# report_parts/, left by an earlier run as root (a docker run without
# --user). Without a check, dir.create() only returned FALSE and the save
# stopped with R's bare "cannot open the connection", naming no folder.
# Tests run as any user, root included, and root may write anywhere, so the
# failure is made another way: report_parts is a plain file here, and no
# folder can be created inside a file. save_step_output() must stop with a
# message that names the run folder and the troubleshooting entry.
blocked_run_dir <- tempfile("run_")
dir.create(blocked_run_dir)
writeLines("not a folder", file.path(blocked_run_dir, "report_parts"))
blocked_error <- tryCatch({
  save_step_output(figure_result, blocked_run_dir)
  "no error"
}, error = function(e) conditionMessage(e))
ok("save_step_output() stops with a message naming the run folder when the step's folder cannot be created",
   startsWith(blocked_error, paste0("Cannot write to the run folder '", blocked_run_dir, "'")) &&
     grepl("Container outputs are owned by root", blocked_error, fixed = TRUE))

# A save stopped halfway: the user stops the run (Ctrl+C, the Stop button of
# RStudio or Positron) while save_step_output() writes output.rds or
# output.txt. Both are written under a temporary name and renamed once
# complete (write_complete_file()), so the stop must leave no file cut short
# under the final name, and no temporary file. The stop is simulated as in
# tests/test_config_helpers.R: a stand-in writer writes the first half of the
# file, then signals an "interrupt" condition, as R does when the user stops
# it. The stand-in replaces saveRDS() (or cat()) for one save only: defined in
# the global environment, where this test sourced the runner helpers, it is
# the one save_step_output() finds, and it is removed right after. If the two
# files were written straight under their final names, the half-written file
# would stay and these checks would fail; a cut output.rds would then stop
# show_step_output(), and with it the report's render, with R's bare "error
# reading from connection".

# Signal the condition R raises when the user stops a run.
signal_interrupt <- function() {
  signalCondition(structure(class = c("interrupt", "condition"), list(message = "", call = NULL)))
}
# A toy step that prints 50 lines: the output the two stopped saves below
# try to write.
cut_step <- write_step(sprintf('cat("printed line %d\\n")', 1:50), "04_cut_write")
cut_result <- run_step_quietly(cut_step, analysis_dir)

# output.rds: the stand-in for saveRDS() writes the first half of the object's
# bytes (serialize() turns an R object into the bytes saveRDS() would write,
# uncompressed), then signals the stop.
cut_rds_dir <- tempfile("run_")
dir.create(cut_rds_dir)
saveRDS <- function(object, file, ...) {
  object_bytes <- serialize(object, NULL)
  writeBin(object_bytes[seq_len(length(object_bytes) %/% 2)], file)
  signal_interrupt()
}
cut_rds <- tryCatch({
  save_step_output(cut_result, cut_rds_dir)
  "not stopped"
}, interrupt = function(i) "stopped")
rm(saveRDS)
cut_rds_folder <- file.path(cut_rds_dir, "report_parts", "04_cut_write")
ok("a write of output.rds stopped halfway leaves no output.rds and no temporary file",
   identical(cut_rds, "stopped") &&
     !file.exists(file.path(cut_rds_folder, "output.rds")) &&
     length(temporary_files_in(cut_rds_folder)) == 0)
ok("... and the report then shows the step as not run yet, instead of stopping on a cut file",
   identical(printed_by(show_step_output(cut_rds_dir, "04_cut_write")),
             "::: {.cell}\n\n*This step has not been run yet.*\n\n:::\n"))

# output.txt: the stand-in for cat() writes the first half of the log when it
# writes into output.txt (or its temporary file) and passes every other call
# on to R's own cat(). output.rds, saved before output.txt, must be complete.
cut_txt_dir <- tempfile("run_")
dir.create(cut_txt_dir)
cat <- function(..., file = "", sep = " ", fill = FALSE, labels = NULL, append = FALSE) {
  if (is.character(file) && startsWith(basename(file), "output.txt")) {
    log_text <- paste(c(...), collapse = "")
    base::cat(substr(log_text, 1, nchar(log_text) %/% 2), file = file)
    signal_interrupt()
  }
  base::cat(..., file = file, sep = sep, fill = fill, labels = labels, append = append)
}
cut_txt <- tryCatch({
  save_step_output(cut_result, cut_txt_dir)
  "not stopped"
}, interrupt = function(i) "stopped")
rm(cat)
cut_txt_folder <- file.path(cut_txt_dir, "report_parts", "04_cut_write")
ok("a write of output.txt stopped halfway leaves no output.txt and no temporary file; output.rds is complete",
   identical(cut_txt, "stopped") &&
     !file.exists(file.path(cut_txt_folder, "output.txt")) &&
     length(temporary_files_in(cut_txt_folder)) == 0 &&
     identical(readRDS(file.path(cut_txt_folder, "output.rds"))$items, cut_result$items))

# ── 5. show_step_output(): Quarto's markup ────────────────────────────────────
# show_step_output() is what the report template calls for each step. Each
# case calls it for one step name in run_dir (section 4's stand-in run
# folder) and compares what it prints, byte for byte, with the markup Quarto
# writes for a chunk ("::: {.cell}" ... ":::" around the output).

# Text boxes: knitr's end-of-text rule (two or more final newlines become one,
# a missing one is added) and a fence one backtick longer than any run of
# three or more backticks in the text, so the text cannot close its box.
text_cases_step <- write_step(c(
  'cat("a ``` b\\n")',            # a run of three backticks: fence of four
  'cat("x ```` y\\n")',           # a run of four: fence of five
  'print(list(a = 1))',          # its text ends in a blank line
  'cat("no newline")'            # no newline at the end
), "05_text_cases")
save_step_output(run_step_quietly(text_cases_step, analysis_dir), run_dir)
ok("each text item in a box; fences longer than any backtick run; 2+ final newlines become one; a missing newline is added",
   identical(printed_by(show_step_output(run_dir, "05_text_cases")),
             paste0("::: {.cell}\n",
                    expected_box("a ``` b\n", "````"),
                    expected_box("x ```` y\n", "`````"),
                    expected_box("$a\n[1] 1\n"),
                    expected_box("no newline\n"),
                    ":::\n")))

# A step that printed and drew nothing: Quarto writes nothing for such a chunk.
save_step_output(run_step_quietly(write_step("x <- 1", "05_silent"), analysis_dir), run_dir)
ok("a step that printed and drew nothing shows nothing at all",
   identical(printed_by(show_step_output(run_dir, "05_silent")), ""))

# A figure (04_figure_step, saved in section 4): written into the HTML as a
# data URI (the PNG as text, so the report stays one file), shown 1500 pixels
# wide, between the text printed before and after it.
figure_markup <- printed_by(show_step_output(run_dir, "04_figure_step"))
expected_figure <- paste0("::: {.cell-output-display}\n![](",
                          knitr::image_uri(file.path(step_folder, "fig_01.png")),
                          "){width=1500}\n:::\n\n")
ok("a figure is embedded as a data URI, 1500 pixels wide, between the text boxes",
   identical(figure_markup,
             paste0("::: {.cell}\n", expected_box("text before\n"), expected_figure,
                    expected_box("text after\n"), ":::\n")))

# A step with no output.rds (a run that stopped before it).
ok("a step without saved output shows the 'not run yet' line",
   identical(printed_by(show_step_output(run_dir, "99_not_run")),
             "::: {.cell}\n\n*This step has not been run yet.*\n\n:::\n"))

# The title step prints a YAML block that Quarto must read as part of the
# document header, so the report shows it with raw = TRUE: as printed, with
# no box and no frame.
title_step <- write_step('cat("---\\ntitle: \\"T\\"\\nsubtitle: \\"S\\"\\n---\\n")', "04_report_title")
save_step_output(run_step_quietly(title_step, analysis_dir), run_dir)
ok("raw = TRUE prints the text unchanged, with no box",
   identical(printed_by(show_step_output(run_dir, "04_report_title", raw = TRUE)),
             "---\ntitle: \"T\"\nsubtitle: \"S\"\n---\n"))

# A failed step: what it printed, then "*This step stopped with an error:*"
# and the error message in a box (a box shows the message as it is, where
# markdown would read characters such as * or _ as formatting).
broken_step <- write_step(c('cat("partial\\n")', 'stop("it broke")'), "05_broken")
save_step_output(run_step_quietly(broken_step, analysis_dir), run_dir)
ok("a failed step shows its items, then the error line and the message in a box",
   identical(printed_by(show_step_output(run_dir, "05_broken")),
             paste0("::: {.cell}\n", expected_box("partial\n"),
                    "*This step stopped with an error:*\n\n", expected_box("it broke\n"), ":::\n")))

# ── 6. tabflux_steps, scripts/steps/, the report and the figure size agree ────
# These checks read the real files. tabflux_steps, the list run_level() runs,
# must match the step files in scripts/steps/ and the show_step_output() calls
# of the report template: a step missing from one of them would never run, or
# never show in the report.
step_files <- sub("[.]R$", "", list.files(file.path("scripts", "steps"), pattern = "[.]R$"))
ok("every listed step has its file in scripts/steps/",
   all(file.exists(file.path("scripts", "steps", paste0(tabflux_steps, ".R")))))
ok("every file in scripts/steps/ is listed", identical(sort(step_files), sort(tabflux_steps)))
ok("step names are NN_name, numbered 01 to 19 in run order",
   all(grepl("^[0-9]{2}_[a-z0-9_]+$", tabflux_steps)) &&
     identical(substr(tabflux_steps, 1, 2), sprintf("%02d", 1:19)))
# A check (the wrapper's --check) must stop before the first model is fitted,
# in step 11, and run every step before it: they need each other's objects.
ok("a check runs the steps before feature selection, all of them and in run order",
   identical(tabflux_check_steps, tabflux_steps[seq_len(match("11_feature_selection", tabflux_steps) - 1)]))

# The step files call no local_*() function (withr, rlang) and no defer():
# under the runner they stop with an error or undo themselves at once (see
# "Rules for the step code" at the top of R/tabflux_runner_helpers.R). R's own
# parser lists the functions each file calls (tokens of type
# SYMBOL_FUNCTION_CALL), so comments and text in quotes are never mistaken for
# calls.
functions_called <- character(0)
for (step in tabflux_steps) {
  parsed_step <- parse(file.path("scripts", "steps", paste0(step, ".R")), keep.source = TRUE)
  tokens <- utils::getParseData(parsed_step)
  functions_called <- c(functions_called, tokens$text[tokens$token == "SYMBOL_FUNCTION_CALL"])
}
forbidden_calls <- functions_called[grepl("^local_", functions_called) | functions_called == "defer"]
# Name the calls found before the check stops the script.
if (length(forbidden_calls) > 0) cat("Found in the step files:", unique(forbidden_calls), "\n")
ok("no step file calls a local_*() function or defer()", length(forbidden_calls) == 0)

qmd_lines <- readLines(file.path("analysis", "tabflux.qmd"), warn = FALSE)
# The step names in the report's show_step_output(run_dir, "<step>") calls, top
# to bottom: the first pattern finds each call up to the closing quote of the
# step name, the second keeps only the name.
show_calls <- regmatches(qmd_lines, regexpr('show_step_output\\(run_dir, "[^"]+"', qmd_lines))
shown_steps <- sub('^.*"([^"]+)"$', "\\1", show_calls)
ok("the report calls show_step_output() for exactly these steps, in this order",
   identical(shown_steps, tabflux_steps))
# raw = TRUE (no box, see section 5) only for the title step's YAML block.
ok("only the title chunk uses raw = TRUE",
   identical(grep("raw = TRUE", qmd_lines, value = TRUE),
             'show_step_output(run_dir, "04_report_title", raw = TRUE)'))

# tabflux_figure_size (the size run_step() and replay_step_figures() draw at)
# must match the report template's front matter, the YAML between its first
# two "---" lines. Quarto doubles fig-dpi for HTML figures (its "retina"
# factor 2), so fig-dpi 150 there means 300 dpi in the figure files.
front_matter_end <- which(qmd_lines == "---")[2]
front_matter <- yaml::yaml.load(paste(qmd_lines[2:(front_matter_end - 1)], collapse = "\n"))
html_format <- front_matter$format$html
ok("figure size = the report's fig-width, fig-height and fig-dpi x 2 (Quarto's retina factor)",
   tabflux_figure_size$width == html_format$`fig-width` &&
     tabflux_figure_size$height == html_format$`fig-height` &&
     tabflux_figure_size$dpi == 2 * html_format$`fig-dpi`)

# ── 7. same_folder() ──────────────────────────────────────────────────────────
# run_level() uses same_folder() to compare the run folder step 03 made with
# the one the wrapper expects (TABFLUX_RUN_DIR). One folder written two ways
# must pass; two different folders must fail. Where this machine cannot make
# a symbolic link (a shortcut to a folder), that check prints SKIP.
folders <- tempfile("same_")
dir.create(file.path(folders, "a"), recursive = TRUE)
dir.create(file.path(folders, "b"))
folder_a <- file.path(folders, "a")
ok("same_folder(): a trailing slash passes", same_folder(folder_a, paste0(folder_a, "/")))
ok("same_folder(): 'a/../a' passes", same_folder(folder_a, file.path(folders, "a", "..", "a")))
link_to_a <- file.path(folders, "link_to_a")
if (isTRUE(file.symlink(folder_a, link_to_a))) {
  ok("same_folder(): a symbolic link to the folder passes", same_folder(folder_a, link_to_a))
} else {
  cat("SKIP: same_folder() symbolic link check (cannot make links here)\n")
}
ok("same_folder(): two different folders fail", !same_folder(folder_a, file.path(folders, "b")))

# ── 8. The entry point on a toy project, in a separate R process ──────────────
# The entry point is scripts/tabflux_run_level.R (the step runner), the script
# the wrapper starts once per taxonomic level. Here it runs as its own Rscript
# process, as in a real run, on toy projects. The checks cover where it saves,
# what a failure leaves behind, and which copy of TabFlux it runs. The last
# check runs prepare_render_like_session() alone in a fresh R process.

# Build a throw-away project in R's temporary folder and return its root: the
# entry point, the two helper files it loads (R/tabflux_runner_helpers.R and
# R/tabflux_config_helpers.R), copied from this repository, and one dummy file
# per step name. Each dummy prints "this is <step>" and stops when the
# variable TOY_FAIL_STEP names it. In addition, step 02 draws a figure; step
# 03 makes the run folder ../out/run_1 (seen from analysis/) and names it in
# save_dir, like the real step 03; step 19 writes the global objects it can
# see into globals_seen_by_step_19.txt in the run folder. The step named by
# `flaky_figure_step` also draws a figure that works while the step runs but
# fails when it is drawn a second time, i.e. when the runner writes it to its
# PNG file (grid calls drawDetails() for each drawing of a grid object; the
# drawDetails() method that step defines counts the drawings in an option).
make_toy_project <- function(flaky_figure_step = "") {
  root <- normalizePath(tempfile("toy_project_"), mustWork = FALSE)
  for (folder in c("analysis", "R", file.path("scripts", "steps"), "out")) {
    dir.create(file.path(root, folder), recursive = TRUE)
  }
  file.copy(file.path("R", c("tabflux_runner_helpers.R", "tabflux_config_helpers.R")),
            file.path(root, "R"))
  file.copy(file.path("scripts", "tabflux_run_level.R"), file.path(root, "scripts"))
  for (step in tabflux_steps) {
    code <- c(sprintf('cat("this is %s\\n")', step),
              sprintf('if (identical(Sys.getenv("TOY_FAIL_STEP"), "%s")) stop("dummy failure in %s")', step, step))
    if (step == "02_methods_and_libraries") {
      code <- c(code, "plot(1:3)")
    }
    if (step == "03_set_parameters") {
      code <- c(code, 'save_dir <- file.path("..", "out", "run_1")', "dir.create(save_dir, showWarnings = FALSE)")
    }
    if (step == "19_feature_importance") {
      code <- c(code, 'writeLines(ls(globalenv(), all.names = TRUE), file.path(save_dir, "globals_seen_by_step_19.txt"))')
    }
    if (step == flaky_figure_step) {
      code <- c(code,
                'drawDetails.flaky_grob <- function(x, recording) {',
                '  drawings <- getOption("toy_flaky_drawings", 0) + 1',
                '  options(toy_flaky_drawings = drawings)',
                '  if (drawings > 1) stop("this figure cannot be drawn a second time")',
                '  grid::grid.rect()',
                '}',
                'grid::grid.newpage()',
                'grid::grid.draw(grid::grob(cl = "flaky_grob"))',
                'cat("after the figure\\n")')
    }
    writeLines(code, file.path(root, "scripts", "steps", paste0(step, ".R")))
  }
  root
}

# Start the entry point from the toy project's analysis/ folder, as the wrapper
# does, with these environment variables set for that run only: run_dir ->
# TABFLUX_RUN_DIR (the run folder the wrapper expects), fail_step ->
# TOY_FAIL_STEP, workdir -> TABFLUX_WORKDIR, check -> TABFLUX_CHECK ("1" = a
# check); "" leaves a variable empty.
# By default it is started by its relative path, with no arguments; a test
# can start it from another folder (start_folder), by another path (script,
# e.g. its full path), or with arguments after the script (script_args).
# Returns list(status = its exit status, console = every line it printed).
run_entry_point <- function(root, run_dir = "", fail_step = "", workdir = "",
                            start_folder = file.path(root, "analysis"),
                            script = file.path("..", "scripts", "tabflux_run_level.R"),
                            script_args = character(), check = "") {
  # TABFLUX_WORKDIR is empty unless a test names a folder (workdir), so that a
  # project named by the environment this test runs in plays no part. The new
  # R process reads a user .Renviron when it starts (the toy analysis/ folder
  # has none, so ~/.Renviron), and a TABFLUX_WORKDIR line there would replace
  # the empty value set here: the check below of a copy without
  # R/tabflux_config_helpers.R would then run the named copy's real steps.
  # R_ENVIRON_USER names the only user .Renviron R then reads: here an empty
  # file. Variables this R session already has (e.g. R_LIBS_USER from
  # ~/.Renviron) still reach the new process, as it inherits them.
  empty_renviron <- tempfile("Renviron_")
  file.create(empty_renviron)
  variables <- c(TABFLUX_WORKDIR = workdir, TABFLUX_RUN_DIR = run_dir, TOY_FAIL_STEP = fail_step,
                 TABFLUX_CHECK = check, R_ENVIRON_USER = empty_renviron)
  previous_values <- Sys.getenv(names(variables), unset = NA)
  do.call(Sys.setenv, as.list(variables))
  previous_folder <- setwd(start_folder)
  on.exit({
    # Put the folder and the variables back as they were before this run, and
    # delete the empty .Renviron.
    setwd(previous_folder)
    unlink(empty_renviron)
    for (name in names(previous_values)) {
      old_value <- previous_values[[name]]
      if (is.na(old_value)) {
        Sys.unsetenv(name)   # it was not set before
      } else {
        do.call(Sys.setenv, as.list(previous_values[name]))
      }
    }
  })
  # system2() warns when the exit status is not 0; the status is returned and
  # checked by each test instead.
  # shQuote() keeps a script path with a space in it as one argument.
  console <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                      c(shQuote(script), script_args),
                                      stdout = TRUE, stderr = TRUE))
  # system2() attaches the exit status to its output only when it is not 0.
  status <- attr(console, "status")
  if (is.null(status)) {
    status <- 0
  }
  list(status = status, console = console)
}

# A full run. TABFLUX_RUN_DIR names the folder step 03 makes, as the wrapper
# does, and that folder already holds a report_parts/ folder from an "earlier
# run", which the entry point must remove. Steps 01 and 02 run before step 03
# has named the run folder; their outputs must be saved once it has.
toy_root <- make_toy_project()
toy_run_dir <- file.path(toy_root, "out", "run_1")
dir.create(file.path(toy_run_dir, "report_parts", "99_from_an_earlier_run"), recursive = TRUE)
full_run <- run_entry_point(toy_root, run_dir = toy_run_dir)
if (full_run$status != 0) {
  cat(full_run$console, sep = "\n")   # show what went wrong before the test stops
}
parts <- file.path(toy_run_dir, "report_parts")
ok("entry point: a full run exits with status 0 and names the run folder",
   full_run$status == 0 && any(grepl("Run folder: ", full_run$console, fixed = TRUE)))
ok("entry point: steps 01 and 02 ran before step 03 named the run folder and were saved once it did",
   identical(readRDS(file.path(parts, "01_project_setup", "output.rds"))$items,
             list(list(type = "text", text = "this is 01_project_setup\n"))) &&
     file.exists(file.path(parts, "02_methods_and_libraries", "fig_01.png")))
ok("entry point: every step has its output folder",
   all(dir.exists(file.path(parts, tabflux_steps))))
ok("entry point: report_parts/ of an earlier run in the same folder is removed",
   !dir.exists(file.path(parts, "99_from_an_earlier_run")))
ok("entry point: the steps see no runner objects in the global environment, only their own",
   identical(readLines(file.path(toy_run_dir, "globals_seen_by_step_19.txt")), "save_dir"))

# TABFLUX_WORKDIR naming another copy of TabFlux, as a line left in a .Renviron
# file can do (R reads that file at start-up, and its value replaces the
# wrapper's). The entry point must still run the steps of its own copy: the
# run folder appears in its own toy project, not in the other one.
own_root <- make_toy_project()
other_root <- make_toy_project()
own_copy_run <- run_entry_point(own_root, workdir = other_root)
ok("entry point: the steps come from the entry point's own copy, whatever TABFLUX_WORKDIR names",
   own_copy_run$status == 0 &&
     dir.exists(file.path(own_root, "out", "run_1", "report_parts")) &&
     !dir.exists(file.path(other_root, "out", "run_1")))

# A copy without R/tabflux_config_helpers.R. The entry point loads that file
# (the runner saves each step's output with its write_complete_file()), so it
# must not take such a copy for the TabFlux folder: it prints "Could not find
# the TabFlux folder", as for any incomplete copy, instead of stopping on R's
# "cannot open file" error, and runs no step.
no_config_root <- make_toy_project()
unlink(file.path(no_config_root, "R", "tabflux_config_helpers.R"))
no_config_run <- run_entry_point(no_config_root)
ok("entry point: a folder without R/tabflux_config_helpers.R is not taken for the project, and no step runs",
   no_config_run$status == 1 &&
     any(grepl("Could not find the TabFlux folder", no_config_run$console, fixed = TRUE)) &&
     !dir.exists(file.path(no_config_root, "out", "run_1")))

# TABFLUX_RUN_DIR names a different folder from the one step 03 makes
# (../out/run_1). The entry point must stop, print both paths, and save
# nothing into run_1, the folder the wrapper did not expect, so the report
# and the wrapper (which reads metrics/performance_metrics_long.csv from the
# folder it named) never read the wrong folder.
mismatch_root <- make_toy_project()
elsewhere <- file.path(mismatch_root, "out", "somewhere_else")
dir.create(elsewhere)
mismatch <- run_entry_point(mismatch_root, run_dir = elsewhere)
ok("entry point: a different TABFLUX_RUN_DIR stops the run, printing both folders",
   mismatch$status == 1 &&
     any(grepl(file.path("..", "out", "run_1"), mismatch$console, fixed = TRUE)) &&
     any(grepl(elsewhere, mismatch$console, fixed = TRUE)))
ok("entry point: nothing is saved into the unexpected folder",
   !dir.exists(file.path(mismatch_root, "out", "run_1", "report_parts")))

# Step 05 fails, after step 03 has made the run folder: exit status 1, the
# console names the step, and its output.txt holds its text and the error.
late_root <- make_toy_project()
late_failure <- run_entry_point(late_root, fail_step = "05_import_data")
late_parts <- file.path(late_root, "out", "run_1", "report_parts")
ok("entry point: a failing step exits with status 1 and says which step failed",
   late_failure$status == 1 &&
     any(grepl("Step 05_import_data failed: dummy failure in 05_import_data", late_failure$console, fixed = TRUE)))
ok("entry point: the failed step's output.txt holds its output and the error",
   identical(readLines(file.path(late_parts, "05_import_data", "output.txt")),
             c("this is 05_import_data", "Error: dummy failure in 05_import_data")))
# The toy project's run folder did not exist before its step 03 made it, so the
# outputs of steps 01 and 02 were held in memory until then.
ok("entry point: the steps before it are saved (01 and 02 held until the run folder existed), none after it",
   all(dir.exists(file.path(late_parts, tabflux_steps[1:5]))) &&
     !any(dir.exists(file.path(late_parts, tabflux_steps[6:19]))))

# A step whose figure cannot be written to its PNG file: the step fails, the
# console names it, and its text and the error are saved like those of any
# failed step.
flaky_root <- make_toy_project(flaky_figure_step = "05_import_data")
flaky_run <- run_entry_point(flaky_root)
flaky_message <- "could not write the figures of this step: this figure cannot be drawn a second time"
flaky_parts <- file.path(flaky_root, "out", "run_1", "report_parts", "05_import_data")
ok("entry point: a figure that cannot be written fails its step, and the console names the step",
   flaky_run$status == 1 &&
     any(grepl(paste0("Step 05_import_data failed: ", flaky_message), flaky_run$console, fixed = TRUE)))
ok("entry point: that step's text and the error are saved; the figure is left out",
   identical(readLines(file.path(flaky_parts, "output.txt")),
             c("this is 05_import_data", "[figure 01]", "after the figure", paste0("Error: ", flaky_message))) &&
     identical(readRDS(file.path(flaky_parts, "output.rds"))$items,
               list(list(type = "text", text = "this is 05_import_data\n"),
                    list(type = "text", text = "after the figure\n"))))

# A step failing before the run folder exists. TABFLUX_RUN_DIR names the folder
# step 03 would have made, as the wrapper does, so a runner that wrote into
# that folder before step 03 had run would be caught.
early_root <- make_toy_project()
early_run_dir <- file.path(early_root, "out", "run_1")
early_failure <- run_entry_point(early_root, run_dir = early_run_dir,
                                 fail_step = "02_methods_and_libraries")
ok("entry point: a failure before the run folder exists exits with status 1 and writes nothing, not even into TABFLUX_RUN_DIR",
   early_failure$status == 1 &&
     any(grepl("Step 02_methods_and_libraries failed", early_failure$console, fixed = TRUE)) &&
     !dir.exists(early_run_dir) &&
     length(list.files(file.path(early_root, "out"), recursive = TRUE, include.dirs = TRUE)) == 0)

# A config file given as an argument, the way the wrapper takes it. The step
# runner reads its config only from TABFLUX_CONFIG, so it used to ignore the
# argument without a word and run config.yaml. It must stop before any step
# runs and name the two commands that do take a config.
argument_root <- make_toy_project()
argument_run <- run_entry_point(argument_root, script_args = "my_config.yaml")
ok("entry point: a config given as an argument stops the run before any step, naming the wrapper and TABFLUX_CONFIG",
   argument_run$status == 1 &&
     any(grepl("takes no arguments (given: my_config.yaml)", argument_run$console, fixed = TRUE)) &&
     any(grepl("Rscript scripts/run_multi_tax_levels.R my_config.yaml", argument_run$console, fixed = TRUE)) &&
     any(grepl("TABFLUX_CONFIG=my_config.yaml Rscript scripts/tabflux_run_level.R", argument_run$console, fixed = TRUE)) &&
     !any(grepl("this is 01_project_setup", argument_run$console, fixed = TRUE)) &&
     !dir.exists(file.path(argument_root, "out", "run_1")))

# A TabFlux folder with a space in its path ("My Projects/TabFlux"). Rscript
# hands R the script's path with each space written as ~+~, so the entry
# point used to miss its own folder: started by its full path from another
# folder it stopped with "Could not find the TabFlux folder", and with a
# TABFLUX_WORKDIR naming another copy it ran that copy's steps without a
# word. Both runs below must use the copy in "My Projects".
spaced_root <- file.path(tempfile("spaced_"), "My Projects", "TabFlux")
dir.create(dirname(spaced_root), recursive = TRUE)
invisible(file.rename(make_toy_project(), spaced_root))
spaced_script <- file.path(spaced_root, "scripts", "tabflux_run_level.R")
from_elsewhere <- run_entry_point(spaced_root, start_folder = tempdir(), script = spaced_script)
ok("entry point: in a folder with a space, started by its full path from another folder, it finds its own copy",
   from_elsewhere$status == 0 && dir.exists(file.path(spaced_root, "out", "run_1", "report_parts")))
unlink(file.path(spaced_root, "out", "run_1"), recursive = TRUE)
spaced_other_root <- make_toy_project()
spaced_with_workdir <- run_entry_point(spaced_root, workdir = spaced_other_root, script = spaced_script)
ok("entry point: in a folder with a space, a TABFLUX_WORKDIR naming another copy does not take over",
   spaced_with_workdir$status == 0 &&
     dir.exists(file.path(spaced_root, "out", "run_1", "report_parts")) &&
     !dir.exists(file.path(spaced_other_root, "out", "run_1")))

# What the wrapper relies on for the outcome file: before each step the
# runner writes the step's name into the lock folder next to the run folder,
# if the wrapper has made one. After a failure in step 02 (no run folder yet)
# the file must name step 02. The runs above had no lock folder: none may have
# been made for them.
noted_root <- make_toy_project()
noted_run_dir <- file.path(noted_root, "out", "run_1")
dir.create(paste0(noted_run_dir, ".lock"))
noted_run <- run_entry_point(noted_root, run_dir = noted_run_dir, fail_step = "02_methods_and_libraries")
ok("entry point: the step under way is named in <run folder>.lock/running_step.txt",
   noted_run$status == 1 &&
     identical(readLines(file.path(paste0(noted_run_dir, ".lock"), "running_step.txt")), "02_methods_and_libraries"))
ok("entry point: without the wrapper's lock folder, none is made",
   !dir.exists(paste0(toy_run_dir, ".lock")) && !dir.exists(paste0(early_run_dir, ".lock")))

# A check (TABFLUX_CHECK=1): steps 01 to 10 and nothing after them.
check_root <- make_toy_project()
check_run <- run_entry_point(check_root, check = "1")
ok("entry point: a check ends with status 0 after step 10",
   check_run$status == 0 && any(grepl("All 10 steps finished", check_run$console, fixed = TRUE)) &&
     setequal(list.files(file.path(check_root, "out", "run_1", "report_parts")), tabflux_steps[1:10]))

# prepare_render_like_session() in a fresh R process (in this one, earlier
# sections have already loaded knitr, and section 3 set a seed): it must draw
# no random numbers, load knitr and set knitr.in.progress. The child script
# prints the three answers on one line. The helper file's path is written
# with forward slashes (winslash = "/"): on Windows R would otherwise give
# backslashes, which the child script reads as escape characters ("\U"),
# so it could not run.
session_check <- tempfile(fileext = ".R")
runner_helpers_path <- normalizePath(file.path("R", "tabflux_runner_helpers.R"), winslash = "/")
writeLines(c(sprintf('source("%s")', runner_helpers_path),
             "prepare_render_like_session()",
             'cat(exists(".Random.seed", envir = globalenv()), isNamespaceLoaded("knitr"), getOption("knitr.in.progress"))'),
           session_check)
session_answer <- system2(file.path(R.home("bin"), "Rscript"), session_check, stdout = TRUE)
ok("prepare_render_like_session(): no .Random.seed, knitr loaded, knitr.in.progress TRUE",
   identical(session_answer, "FALSE TRUE TRUE"))

# ── 9. The report template's setup chunk: where it stops, and why ────────────
# The hidden "reader setup" chunk of analysis/tabflux.qmd loads the runner
# helpers and finds the run folder named in TABFLUX_RUN_DIR. Its stops must
# name the real cause:
#   - helpers not found (a copy of the template kept elsewhere, TABFLUX_WORKDIR
#     unset or naming another folder): it used to stop with R's bare "cannot
#     open the connection"; now the message says where it looked and names
#     TABFLUX_WORKDIR with its value;
#   - a run folder that does not exist, and an existing folder with no
#     report_parts/ (steps run by hand): one message used to cover both and
#     ask for a full path the user had already given; now each has its own,
#     both starting "No report_parts/ folder in".
# The chunk's code is taken from the template and run with Rscript in a
# separate R process, from a chosen working folder (Quarto starts R in the
# template's folder), so each stop ends only that process.
qmd_lines <- readLines(file.path("analysis", "tabflux.qmd"), warn = FALSE)
setup_start <- grep("^```\\{r reader setup", qmd_lines)
chunk_ends <- which(qmd_lines == "```")
setup_end <- min(chunk_ends[chunk_ends > setup_start])
setup_chunk_file <- tempfile("reader_setup_", fileext = ".R")
writeLines(qmd_lines[(setup_start + 1):(setup_end - 1)], setup_chunk_file)

# Run the setup chunk from `start_folder` with these two variables set for
# that process only ("" = empty, which the chunk treats as not set).
# Returns list(status = exit status, console = every line it printed).
run_setup_chunk <- function(start_folder, run_dir = "", workdir = "") {
  variables <- c(paste0("TABFLUX_RUN_DIR=", shQuote(run_dir)),
                 paste0("TABFLUX_WORKDIR=", shQuote(workdir)))
  previous_folder <- setwd(start_folder)
  on.exit(setwd(previous_folder))
  console <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(setup_chunk_file),
                                      env = variables, stdout = TRUE, stderr = TRUE))
  status <- attr(console, "status")
  if (is.null(status)) {
    status <- 0
  }
  list(status = status, console = paste(console, collapse = " "))
}

# A toy project (R/ one folder above analysis/) with a finished run folder, a
# run folder with no report_parts/ (as steps run by hand leave it), and a
# folder that holds no helpers, for a template copy kept elsewhere.
setup_root <- make_toy_project()
finished_run <- file.path(setup_root, "out", "finished_run")
dir.create(file.path(finished_run, "report_parts"), recursive = TRUE)
by_hand_run <- file.path(setup_root, "out", "by_hand_run")
dir.create(by_hand_run)
elsewhere_folder <- file.path(tempfile("template_copy_"), "custom")
dir.create(elsewhere_folder, recursive = TRUE)
setup_analysis <- file.path(setup_root, "analysis")

finished <- run_setup_chunk(setup_analysis, run_dir = finished_run)
ok("report setup: a run folder with report_parts/ passes", finished$status == 0)
missing_folder <- run_setup_chunk(setup_analysis, run_dir = file.path(setup_root, "out", "typo_run"))
ok("report setup: a folder that does not exist is named as such",
   missing_folder$status == 1 &&
     grepl("No report_parts/ folder in", missing_folder$console, fixed = TRUE) &&
     grepl("the folder does not exist", missing_folder$console, fixed = TRUE))
by_hand <- run_setup_chunk(setup_analysis, run_dir = by_hand_run)
ok("report setup: an existing folder with no report_parts/ names steps run by hand and the wrapper",
   by_hand$status == 1 &&
     grepl("No report_parts/ folder in", by_hand$console, fixed = TRUE) &&
     grepl("Steps run by hand save none", by_hand$console, fixed = TRUE) &&
     !grepl("does not exist", by_hand$console, fixed = TRUE))
no_helpers <- run_setup_chunk(elsewhere_folder, run_dir = finished_run)
ok("report setup: a template kept elsewhere with TABFLUX_WORKDIR unset names TABFLUX_WORKDIR",
   no_helpers$status == 1 &&
     grepl("Cannot find R/tabflux_runner_helpers.R", no_helpers$console, fixed = TRUE) &&
     grepl("TABFLUX_WORKDIR (not set)", no_helpers$console, fixed = TRUE))
wrong_workdir <- run_setup_chunk(elsewhere_folder, run_dir = finished_run, workdir = elsewhere_folder)
ok("report setup: a TABFLUX_WORKDIR naming a folder without the helpers is shown with its value",
   wrong_workdir$status == 1 &&
     grepl(paste0("TABFLUX_WORKDIR (", elsewhere_folder, ")"), wrong_workdir$console, fixed = TRUE))
right_workdir <- run_setup_chunk(elsewhere_folder, run_dir = finished_run, workdir = setup_root)
ok("report setup: a template kept elsewhere works with TABFLUX_WORKDIR set to the TabFlux folder",
   right_workdir$status == 0)

# Reached only when no check has stopped the script.
cat("\nAll runner-helper tests passed.\n")
