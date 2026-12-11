# Tests for R/tabflux_runner_helpers.R and scripts/tabflux_run_level.R - plain
# script, no framework. Run from the repository root:
#   Rscript tests/test_runner_helpers.R
#
# The runner runs the step files of scripts/steps/ the way knitr ran the
# notebook's chunks, and the report shows their saved output in the markup
# Quarto writes for a chunk. These tests check, on toy steps in temporary
# folders:
#   1. run_step(): text and figures come back in order, split as knitr splits
#      them; messages and warnings reach the log but not the report; an error
#      ends the step with ok = FALSE; a warning or an error whose message has
#      several strings is logged as one string;
#   2. report_note() prints into the report under the render-like session;
#   3. run_step() leaves the session as it found it (working folder, graphics
#      devices, random numbers, global objects, options);
#   4. save_step_output() writes 3000 x 2100 pixel figures, output.rds and
#      output.txt, and stops when a figure cannot be copied into the run
#      folder; a write of output.rds or output.txt stopped halfway leaves no
#      file cut short and no temporary file (the report then shows the step
#      as not run yet);
#   5. show_step_output() writes Quarto's exact markup, including knitr's
#      end-of-text rule and fence lengths;
#   6. tabflux_steps, scripts/steps/ and the report's chunks agree, the figure
#      size matches the report's front matter, and no step file calls a
#      local_*() function or defer();
#   7. same_folder();
#   8. the entry point, run as a separate R process on a toy project, holds the
#      outputs until the run folder exists, runs the steps of its own copy
#      whatever TABFLUX_WORKDIR names, refuses a different run folder, saves a
#      failed step's output, fails and saves a step whose figure cannot be
#      written, writes nothing for a failure before the run folder exists (not
#      even into the folder the wrapper named), leaves no runner objects for
#      the steps to see, and does not take a folder without
#      R/tabflux_config_helpers.R (which it loads) for the project.
# Whether the whole chain gives the same HTML as Quarto rendering the same code
# is checked by tests/test_runner_fidelity.R.
source(file.path("R", "tabflux_config_helpers.R"))   # report_note() / report_warning(), write_complete_file()
source(file.path("R", "tabflux_runner_helpers.R"))
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

# ── Small helpers for the tests ───────────────────────────────────────────────

# Write the given lines as a toy step file and return its path. The file name
# (without .R) is the step name the runner reports.
write_step <- function(lines, name = "toy_step") {
  step_file <- file.path(tempfile("steps_"), paste0(name, ".R"))
  dir.create(dirname(step_file))
  writeLines(lines, step_file)
  step_file
}

# run_step() also writes every step's output to the console (stderr). The
# tests send that echo to a file instead, so this script's own output shows
# only the PASS lines. sink(type = "message") is R's way to redirect stderr.
run_step_quietly <- function(step_file, analysis_dir) {
  echo_file <- file(tempfile(), open = "wt")
  sink(echo_file, type = "message")
  on.exit({
    sink(type = "message")
    close(echo_file)
  })
  run_step(step_file, analysis_dir)
}

# Exactly what some code prints, as one string (capture.output() would drop
# the information whether the last line ends with a newline).
printed_by <- function(code) {
  out_file <- tempfile()
  sink(out_file)
  # R runs the code given as `code` only here, at force(code), after sink()
  # has started (R evaluates an argument when the function first uses it, not
  # when the function is called), so what that code prints lands in the file.
  tryCatch(force(code), finally = sink())
  if (file.size(out_file) == 0) {
    return("")
  }
  readChar(out_file, file.size(out_file), useBytes = TRUE)
}

# Width and height in pixels of a PNG file, read from its header: bytes 17-20
# hold the width and bytes 21-24 the height, each a 4-byte number written most
# significant byte first.
png_size <- function(png_file) {
  header <- readBin(png_file, "raw", n = 24)
  bytes_to_number <- function(bytes) sum(as.integer(bytes) * 256^(3:0))
  c(bytes_to_number(header[17:20]), bytes_to_number(header[21:24]))
}

# The text and the type of each report item of a run_step() result.
item_texts <- function(result) {
  text_items <- Filter(function(item) item$type == "text", result$items)
  vapply(text_items, function(item) item$text, character(1))
}
item_types <- function(result) {
  vapply(result$items, function(item) item$type, character(1))
}

# The markup Quarto writes for one text box (see text_box_markup()), written
# out here independently so the tests pin the exact bytes.
expected_box <- function(text, fence = "```") {
  paste0("::: {.cell-output .cell-output-stdout}\n\n", fence, "\n", text, fence, "\n\n\n:::\n\n")
}

analysis_dir <- normalizePath(tempfile("analysis_"), mustWork = FALSE)
dir.create(analysis_dir)
has_ggplot2 <- requireNamespace("ggplot2", quietly = TRUE)

# ── 1. run_step(): items in order, split as knitr splits them ─────────────────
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
  # Two different plots: evaluate (like knitr) records a plot printed twice in
  # a row only once.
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

failing <- run_step_quietly(write_step(c('cat("start\\n")', 'stop("boom")', 'cat("never\\n")')), analysis_dir)
ok("an error gives ok = FALSE with its message", identical(failing$ok, FALSE) && identical(failing$error, "boom"))
ok("the output before the error is kept, nothing after it",
   identical(item_texts(failing), "start\n") && identical(failing$log, c("start\n", "Error: boom\n")))

# A warning or an error whose message is several strings instead of one, as
# mlr3misc's warningf() and stopf() make them when a value pasted into the
# message is a vector. Without condition_text(), such a warning stopped the
# whole run, and such an error lost its message and the text printed before it.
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

unparsable <- run_step_quietly(write_step('cat("unclosed"'), analysis_dir)
ok("a parse error gives ok = FALSE, not a crash", identical(unparsable$ok, FALSE) && nzchar(unparsable$error))
missing_file <- run_step_quietly(file.path(analysis_dir, "no_such_step.R"), analysis_dir)
ok("a missing step file gives ok = FALSE, not a crash",
   identical(missing_file$ok, FALSE) && startsWith(missing_file$error, "step file not found"))

# ── 2. report_note() prints into the report under the render-like session ─────
note_step <- write_step(c('report_note("Created new directory: ", "out/run")',
                          'report_warning("a class is missing from a fold")'))
plain <- run_step_quietly(note_step, analysis_dir)
ok("without the render-like session, report_note() is only a message (never in the report)",
   length(item_texts(plain)) == 0 && "Message: Created new directory: out/run\n" %in% plain$log)
# The five options prepare_render_like_session() sets, read one by one (NULL
# for an option that is not set), to check that they can all be put back.
render_options_now <- function() {
  lapply(c("knitr.in.progress", "useFancyQuotes", "device", "htmltools.preserve.raw",
           "cli.width"), getOption)
}
render_options_before <- render_options_now()
previous_options <- prepare_render_like_session()
render_like <- run_step_quietly(note_step, analysis_dir)
options(previous_options)
ok("under the render-like session, report_note() and report_warning() give text items, with no edit to them",
   identical(item_texts(render_like),
             c("Created new directory: out/run\n", "Warning: a class is missing from a fold\n")))
ok("prepare_render_like_session() returned the old values of its five options, and they are back",
   identical(render_options_now(), render_options_before))

# ── 3. run_step() leaves the session as it found it ───────────────────────────
# The first evaluate() call of a session sets the option rlang_trace_top_env,
# as during a render; the steps above have made that call already.
# The test works in a folder of its own (not analysis_dir) and opens a graphics
# device of its own first, so that the folder and device checks can fail: a
# run_step() that never moved into analysis_dir, or that closed every device
# instead of only its recording device, would pass them otherwise.
callers_folder <- normalizePath(tempfile("caller_"), mustWork = FALSE)
dir.create(callers_folder)
old_folder <- setwd(callers_folder)
grDevices::pdf(NULL)   # the test's own device: a PDF device that writes no file
callers_device <- grDevices::dev.cur()
devices_before <- grDevices::dev.list()
globals_before <- ls(globalenv(), all.names = TRUE)
options_before <- options()
if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
  rm(".Random.seed", envir = globalenv())
}
# The step moves to tempdir(), a third folder, and draws on the recording device.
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
set.seed(20261203)
seed_before <- get(".Random.seed", envir = globalenv())
wandering_again <- run_step_quietly(wandering_step, analysis_dir)
ok("no random numbers: a set seed keeps its value",
   identical(get(".Random.seed", envir = globalenv()), seed_before))
# New globals, leaving out the ones this test made itself (set.seed() above
# made .Random.seed).
made_by_this_test <- c("globals_before", "options_before", "wandering_step", "wandering",
                       "seed_before", "wandering_again", ".Random.seed", "made_by_this_test")
new_globals <- setdiff(ls(globalenv(), all.names = TRUE), c(globals_before, made_by_this_test))
ok("no new global objects except the step's own", identical(new_globals, "folder_seen_by_step"))
ok("no option changed", identical(options(), options_before))
invisible(grDevices::dev.off(callers_device))   # invisible(): no "null device" line in the output
setwd(old_folder)

# ── 4. save_step_output(): figures, output.rds, output.txt ────────────────────
# The temporary files write_complete_file() writes before it renames them
# ("<file>.partial-<process id>-<random part>") still in a step's folder;
# none may be left after a save, however it ends.
temporary_files_in <- function(folder) {
  list.files(folder, pattern = "[.]partial-", all.files = TRUE)
}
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

# The way run_level() saves: figures replayed right after the step into a
# temporary folder, moved into the run folder later. Same file, byte for byte.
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

# A write stopped halfway: the user stops the run (Ctrl+C, the Stop button of
# RStudio or Positron) while save_step_output() writes output.rds or
# output.txt. Both are written under a temporary name and renamed once
# complete (write_complete_file()), so the stop must leave no file cut short
# under the final name, and no temporary file. The stop is simulated as in
# tests/test_config_helpers.R: a stand-in writer writes the first half of the
# file, then signals an "interrupt" condition, as R does when the user stops
# it. The stand-in replaces saveRDS() (or cat()) for one call only: defined in
# the global environment, where this test sourced the runner helpers, it is
# the one save_step_output() finds, and it is removed right after. When the
# two files are written straight under their final names (as before), the
# half-written file stays there and these tests fail: a cut output.rds then
# stops show_step_output(), and so the report's render, with R's bare "error
# reading from connection".
signal_interrupt <- function() {
  signalCondition(structure(class = c("interrupt", "condition"), list(message = "", call = NULL)))
}
cut_step <- write_step(sprintf('cat("printed line %d\\n")', 1:50), "04_cut_write")
cut_result <- run_step_quietly(cut_step, analysis_dir)

# output.rds: the stand-in for saveRDS() writes half of the serialized object.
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
# on to R's own cat().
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

save_step_output(run_step_quietly(write_step("x <- 1", "05_silent"), analysis_dir), run_dir)
ok("a step that printed and drew nothing shows nothing at all",
   identical(printed_by(show_step_output(run_dir, "05_silent")), ""))

figure_markup <- printed_by(show_step_output(run_dir, "04_figure_step"))
expected_figure <- paste0("::: {.cell-output-display}\n![](",
                          knitr::image_uri(file.path(step_folder, "fig_01.png")),
                          "){width=1500}\n:::\n\n")
ok("a figure is embedded as a data URI, 1500 pixels wide, between the text boxes",
   identical(figure_markup,
             paste0("::: {.cell}\n", expected_box("text before\n"), expected_figure,
                    expected_box("text after\n"), ":::\n")))

ok("a step without saved output shows the 'not run yet' line",
   identical(printed_by(show_step_output(run_dir, "99_not_run")),
             "::: {.cell}\n\n*This step has not been run yet.*\n\n:::\n"))

title_step <- write_step('cat("---\\ntitle: \\"T\\"\\nsubtitle: \\"S\\"\\n---\\n")', "04_report_title")
save_step_output(run_step_quietly(title_step, analysis_dir), run_dir)
ok("raw = TRUE prints the text unchanged, with no box",
   identical(printed_by(show_step_output(run_dir, "04_report_title", raw = TRUE)),
             "---\ntitle: \"T\"\nsubtitle: \"S\"\n---\n"))

broken_step <- write_step(c('cat("partial\\n")', 'stop("it broke")'), "05_broken")
save_step_output(run_step_quietly(broken_step, analysis_dir), run_dir)
ok("a failed step shows its items, then the error line and the message in a box",
   identical(printed_by(show_step_output(run_dir, "05_broken")),
             paste0("::: {.cell}\n", expected_box("partial\n"),
                    "*This step stopped with an error:*\n\n", expected_box("it broke\n"), ":::\n")))

# ── 6. tabflux_steps, scripts/steps/, the report and the figure size agree ────
step_files <- sub("[.]R$", "", list.files(file.path("scripts", "steps"), pattern = "[.]R$"))
ok("every listed step has its file in scripts/steps/",
   all(file.exists(file.path("scripts", "steps", paste0(tabflux_steps, ".R")))))
ok("every file in scripts/steps/ is listed", identical(sort(step_files), sort(tabflux_steps)))
ok("step names are NN_name, numbered 01 to 19 in run order",
   all(grepl("^[0-9]{2}_[a-z0-9_]+$", tabflux_steps)) &&
     identical(substr(tabflux_steps, 1, 2), sprintf("%02d", 1:19)))

# The step files call no local_*() function (withr, rlang) and no defer():
# under the runner they stop with an error or undo themselves at once (see
# "Rules for the step code" in R/tabflux_runner_helpers.R). R's own parser
# lists the functions each file calls (tokens of type SYMBOL_FUNCTION_CALL), so
# comments and text in quotes are never mistaken for calls.
functions_called <- character(0)
for (step in tabflux_steps) {
  parsed_step <- parse(file.path("scripts", "steps", paste0(step, ".R")), keep.source = TRUE)
  tokens <- utils::getParseData(parsed_step)
  functions_called <- c(functions_called, tokens$text[tokens$token == "SYMBOL_FUNCTION_CALL"])
}
forbidden_calls <- functions_called[grepl("^local_", functions_called) | functions_called == "defer"]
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
ok("only the title chunk uses raw = TRUE",
   identical(grep("raw = TRUE", qmd_lines, value = TRUE),
             'show_step_output(run_dir, "04_report_title", raw = TRUE)'))

front_matter_end <- which(qmd_lines == "---")[2]
front_matter <- yaml::yaml.load(paste(qmd_lines[2:(front_matter_end - 1)], collapse = "\n"))
html_format <- front_matter$format$html
ok("figure size = the report's fig-width, fig-height and fig-dpi x 2 (Quarto's retina factor)",
   tabflux_figure_size$width == html_format$`fig-width` &&
     tabflux_figure_size$height == html_format$`fig-height` &&
     tabflux_figure_size$dpi == 2 * html_format$`fig-dpi`)

# ── 7. same_folder() ──────────────────────────────────────────────────────────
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
# A throw-away project with the entry point, the two helper files it loads
# (the runner helpers and R/tabflux_config_helpers.R) and one dummy file per
# step name. Each dummy prints its name and stops when the variable
# TOY_FAIL_STEP names it; step 02 draws a figure; step 03 makes the run folder
# ../out/run_1 (from analysis/) and names it in save_dir, like the real step 03;
# step 19 writes down the global objects it can see. The step named by
# flaky_figure_step also draws a figure that works while the step runs but
# fails when it is drawn a second time, i.e. when the runner writes it to its
# PNG file. (grid calls drawDetails() for each drawing of a grid object; the
# one defined here counts the drawings in an option.)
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
# does, with the given environment variables set for that run only. Returns
# its exit status and everything it printed.
run_entry_point <- function(root, run_dir = "", fail_step = "", workdir = "") {
  # TABFLUX_WORKDIR is empty unless a test names a folder (workdir), so that a
  # project named by the environment this test runs in plays no part.
  variables <- c(TABFLUX_WORKDIR = workdir, TABFLUX_RUN_DIR = run_dir, TOY_FAIL_STEP = fail_step)
  previous_values <- Sys.getenv(names(variables), unset = NA)
  do.call(Sys.setenv, as.list(variables))
  previous_folder <- setwd(file.path(root, "analysis"))
  on.exit({
    # Put the folder and the variables back as they were before this run.
    setwd(previous_folder)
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
  console <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                      file.path("..", "scripts", "tabflux_run_level.R"),
                                      stdout = TRUE, stderr = TRUE))
  # system2() attaches the exit status to its output only when it is not 0.
  status <- attr(console, "status")
  if (is.null(status)) {
    status <- 0
  }
  list(status = status, console = console)
}

# A full run, with the run folder the wrapper expects and a stale report_parts/
# folder from an "earlier run" in it.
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
# file can do (R reads that file at start-up and it replaces the wrapper's
# value). The entry point must still run the steps of its own copy: the run
# folder appears in its own project, not in the other one.
own_root <- make_toy_project()
other_root <- make_toy_project()
own_copy_run <- run_entry_point(own_root, workdir = other_root)
ok("entry point: the steps come from the entry point's own copy, whatever TABFLUX_WORKDIR names",
   own_copy_run$status == 0 &&
     dir.exists(file.path(own_root, "out", "run_1", "report_parts")) &&
     !dir.exists(file.path(other_root, "out", "run_1")))

# A copy without R/tabflux_config_helpers.R. The entry point loads that file
# (the runner saves each step's output with its write_complete_file()), so
# such a folder is not taken for the project: the entry point says it cannot
# find the TabFlux folder, as for any incomplete copy, instead of stopping on
# R's "cannot open file" error, and runs no step.
no_config_root <- make_toy_project()
unlink(file.path(no_config_root, "R", "tabflux_config_helpers.R"))
no_config_run <- run_entry_point(no_config_root)
ok("entry point: a folder without R/tabflux_config_helpers.R is not taken for the project, and no step runs",
   no_config_run$status == 1 &&
     any(grepl("Could not find the TabFlux folder", no_config_run$console, fixed = TRUE)) &&
     !dir.exists(file.path(no_config_root, "out", "run_1")))

# A run folder that is not the one the wrapper expects.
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

# A step failing after the run folder exists.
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

# The render-like session draws no random numbers and loads knitr, in a fresh
# R process (in this one, earlier tests have loaded packages already).
session_check <- tempfile(fileext = ".R")
writeLines(c(sprintf('source("%s")', normalizePath(file.path("R", "tabflux_runner_helpers.R"))),
             "prepare_render_like_session()",
             'cat(exists(".Random.seed", envir = globalenv()), isNamespaceLoaded("knitr"), getOption("knitr.in.progress"))'),
           session_check)
session_answer <- system2(file.path(R.home("bin"), "Rscript"), session_check, stdout = TRUE)
ok("prepare_render_like_session(): no .Random.seed, knitr loaded, knitr.in.progress TRUE",
   identical(session_answer, "FALSE TRUE TRUE"))

cat("\nAll runner-helper tests passed.\n")
