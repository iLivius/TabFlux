# =============================================================================
# Step runner: run the step files, keep what they print and draw, and show it
# in the report
# =============================================================================
#
# What this file is for
# ---------------------
# The analysis is 19 plain R scripts, scripts/steps/01_project_setup.R to
# scripts/steps/19_feature_importance.R. scripts/tabflux_run_level.R runs them
# one after another, in ONE R process per taxonomic level, through run_level()
# below. The report template (analysis/tabflux.qmd) computes nothing: Quarto
# renders it afterwards, and each of its chunks after a hidden setup chunk
# shows what one step printed and drew, through show_step_output() below.
#
# Why it works this way
# ---------------------
# The report's text boxes come from cat() and print() calls spread through the
# computing code, and its figures from print() calls on ggplot objects. In
# TabFlux 1.6.0 and earlier, that code sat in the chunks of the notebook, and
# knitr (the package Quarto uses to run R chunks) recorded each chunk's output
# while it ran. Making every cat() and print() write to a file instead would
# mean rewriting hundreds of lines of working code, and the report would
# change. Instead, this file records each step's output the way knitr records a
# chunk's (with the same package, evaluate; the few settings that differ are
# listed in run_step() and do not change what the report shows), saves it in
# the run folder, and writes it back into the report in the markup Quarto
# writes for a chunk. Each step's output then looks in the report as a chunk's
# output did, and the computing code stays as it was, apart from a few messages
# and comments and the lines changed by later fixes and changes (steps 02, 03,
# 09, 10, 13 to 15 and 17 to 19; each step header says which).
#
# The pieces, in the order a run uses them
# ----------------------------------------
#   tabflux_steps                  which steps run, and in which order
#   tabflux_figure_size            size of every report figure
#   prepare_render_like_session()  make this R session behave like a render
#   run_step()                     run one step file, record its output
#   save_step_output()             write that output into the run folder
#   same_folder()                  are two paths the same folder?
#   run_level()                    run all steps of one taxonomic level
#                                  (called by scripts/tabflux_run_level.R)
#   show_step_output()             the report side: print one step's saved
#                                  output as Quarto markup (called by every
#                                  chunk of analysis/tabflux.qmd but the
#                                  hidden setup chunk)
# Smaller helpers sit next to the function that uses them.
#
# Words used below
# ----------------
#   graphics device    where R draws: a window, a PNG file, a PDF file.
#   recording device   a PNG device opened for one step only, to catch the
#                      plots the step draws.
#   display list       the list of drawing instructions a device keeps; R can
#                      replay it later on another device ("recorded plot").
#   evaluate           the R package knitr uses to run code. It returns, in
#                      order, the printed text, plots, messages, warnings and
#                      errors of the code.
#   data URI           a picture written into the HTML file itself, as text
#                      ("data:image/png;base64,..."), so the report is one file.
#
# Tied to package versions
# ------------------------
# The details copied from knitr and Quarto (marked "as knitr does") match
# knitr 1.52, evaluate 1.0.5, reticulate 1.47 and Quarto 1.8.27, the versions
# in the 1.6.0 Docker image, which the 1.7.0 image keeps.
# tests/test_runner_fidelity.R checks them in every image CI builds: it
# renders the same toy code once as notebook chunks with Quarto and once
# through the runner and show_step_output(), and requires the two HTML files
# to be byte-identical, figures included. If a new image makes that test
# fail, the runner must be brought in line with the new versions.
# tests/test_runner_helpers.R checks the rules themselves.
#
# Rules for the step code
# -----------------------
# For everything the steps do today, the runner gives what the render gave.
# Two things a notebook chunk could do behave differently here, so the step
# files avoid them:
#   - Leaving a data.table after a `:=` line, a kable() table or an
#     htmlwidget visible at a step's top level (a line that is just the
#     object, or a call whose result is not assigned). knitr printed such a
#     value with knit_print(), which those packages adapt; the runner prints
#     it with print() (see run_step()), so the report would change. Assign the
#     value, or wrap the line in invisible().
#   - Calling a local_*() function (from withr or rlang) or withr::defer().
#     At a chunk's top level, knitr kept their effect until the end of the
#     document. At a step's top level, withr's stop with an error and rlang's
#     undo themselves at once (see prepare_render_like_session()). Use
#     withr::with_*() blocks instead. tests/test_runner_helpers.R checks that
#     no step file calls them.
#
# Packages: base R, grDevices, evaluate and knitr (both listed in
# conda/install_r_packages.R; they also come with rmarkdown, which Quarto needs
# anyway). One function from another TabFlux file: write_complete_file() from
# R/tabflux_config_helpers.R, which save_step_output() uses to write each
# step's output.rds and output.txt; scripts/tabflux_run_level.R loads that
# file next to this one (and the tests that call save_step_output() source it
# first).


# ── Which steps run ───────────────────────────────────────────────────────────

# The 19 step files of scripts/steps/, in run order, without ".R". This is the
# one place that says which steps run and in which order: run_level() runs
# them, and tests/test_runner_helpers.R checks that scripts/steps/ and the
# chunks of the report template match this list.
tabflux_steps <- c(
  "01_project_setup",
  "02_methods_and_libraries",
  "03_set_parameters",
  "04_report_title",
  "05_import_data",
  "06_preprocess_data",
  "07_inspect_data",
  "08_normalize_abundances",
  "09_define_task",
  "10_prepare_modeling_inputs",
  "11_feature_selection",
  "12_inspect_selected_taxa",
  "13_train_models",
  "14_benchmark",
  "15_prediction",
  "16_performance_comparison",
  "17_save_metrics",
  "18_external_test",
  "19_feature_importance"
)

# Size of every report figure: width and height in inches, resolution in dots
# per inch. It is what Quarto used for the notebook's figures: the report
# template's front matter says fig-width 10, fig-height 7 and fig-dpi 150, and
# Quarto doubles the resolution for HTML (its "retina" factor 2), so the figure
# files are 10 x 7 inches at 300 dpi = 3000 x 2100 pixels, and the HTML shows
# them at 10 inches x 300 dpi / 2 = 1500 pixels wide. Used by run_step()
# (recording device), replay_step_figures() (figure files) and
# show_step_output() (the width in the HTML).
tabflux_figure_size <- list(width = 10, height = 7, dpi = 300)


# ── The R session ─────────────────────────────────────────────────────────────

# Make this R session behave like the R session Quarto starts for a render.
#
# Why: the step code was written for, and tested under, `quarto render`, and
# some of what it prints depends on being inside a render:
#   - report_note() and report_warning() (R/tabflux_config_helpers.R) print
#     into the report only when the option knitr.in.progress is TRUE; otherwise
#     they raise ordinary messages and warnings, which the report never shows.
#   - cli and similar packages print plain text, without colour codes or
#     animated progress bars, when knitr.in.progress is TRUE.
#   - reticulate sends Python's print() output into R's printed output, where
#     it can be recorded, when Python starts while knitr is loaded and
#     knitr.in.progress is TRUE. Step 02 prints TabPFN's versions this way.
# One side effect concerns step code: while knitr.in.progress is TRUE, withr's
# local_*() and defer(), called at the top level of a step, look for knitr's
# own functions among the functions running at that moment, to tie their
# clean-up to the end of the document. The runner has no such function, so
# they stop with the error "'envir' must be an environment". The step files
# therefore never call them (see "Rules for the step code" at the top).
#
# Input: nothing. run_level() calls it once, before step 01.
# What it does: sets the four options a render has and a plain Rscript lacks,
# plus a fifth, cli.width, that stands in for the terminal a render never has
# (see its comment below), and loads (without attaching, so nothing new
# appears on the search path) the packages a render has loaded before its
# first chunk. Both lists were measured
# in the 1.6.0 image: a .qmd whose first chunk saved options(),
# loadedNamespaces(), getwd(), dev.cur() and exists(".Random.seed"), compared
# with the same saved by Rscript. Differences left out on purpose:
#   - tikzMetricsDictionary: knitr's bookkeeping for tikz figures, never used;
#   - rlang_trace_top_env and try.outFile: evaluate sets them itself while a
#     step runs, exactly as while a chunk runs;
#   - callr.condition_handler_cli_message: cli sets it when it loads, so loading
#     cli below brings it;
#   - Quarto's QUARTO_* and DENO_* environment variables and its two objects in
#     the global environment (.main, .QuartoInlineRender): no TabFlux code
#     reads them.
# It draws no random numbers: a render has no .Random.seed before its first
# chunk either.
# Output: the previous values of these five options, invisibly, so a test can
# put them back with options(old).
prepare_render_like_session <- function() {
  previous_options <- options(
    # Tells report_note()/report_warning(), cli and reticulate that output is
    # being recorded for a report (knitr::knit() sets it for a whole render).
    knitr.in.progress = TRUE,
    # sQuote(), dQuote() and R's own messages use plain ' and " instead of
    # typographic quotes (knitr::knit() sets this too).
    useFancyQuotes = FALSE,
    # A plot drawn while no device is open goes to a PDF device that writes no
    # file, as during a render, instead of creating Rplots.pdf.
    device = function(width = 7, height = 7, ...) {
      grDevices::pdf(NULL, width = width, height = height, ...)
    },
    # Set by Quarto for every render: htmltools keeps raw HTML intact when an
    # object is printed. No step prints HTML; kept so the session matches.
    htmltools.preserve.raw = TRUE,
    # Width of cli's rule lines and wrapped text, e.g. the "── Graph with <n>
    # PipeOps: ──" line step 10 prints. cli makes them as wide as the terminal
    # when R's output goes to one. Quarto never gives R a terminal, so in a
    # render they followed R's width option (80 unless changed). The runner
    # does get the terminal when the wrapper is started in one, so the width
    # is fixed here. A cli.width set before (in ~/.Rprofile, say, which a
    # render reads too) is kept.
    cli.width = getOption("cli.width", getOption("width"))
  )

  render_packages <- c("cli", "digest", "evaluate", "fastmap", "htmltools",
                       "htmlwidgets", "jsonlite", "knitr", "otel", "rlang",
                       "rmarkdown", "tools", "xfun", "yaml")
  for (package in render_packages) {
    # Loads the package if it is installed; quietly returns FALSE if it is not
    # (the session then differs from a render in that one package only).
    requireNamespace(package, quietly = TRUE)
  }

  invisible(previous_options)
}


# ── Running one step ──────────────────────────────────────────────────────────

# Run one step file the way knitr 1.52 runs one chunk of the notebook, and
# record what it printed and drew.
#
# Input:  step_file    - path of one file in scripts/steps/ (from run_level(),
#                        or a toy step in the tests);
#         analysis_dir - the analysis/ folder, where the notebook lived. knitr
#                        runs every chunk in the document's folder, so a step
#                        finds its relative paths where the chunk found them.
# What it does, as knitr does for a chunk with echo = FALSE, message = FALSE,
# warning = FALSE (the options of every computing chunk of the notebook but
# "report title", which left out message = FALSE and warning = FALSE; its code,
# step 04, raises no message or warning, so the difference never shows):
#   1. moves into analysis_dir, and back to the previous folder when the step
#      ends. A setwd() inside a step therefore lasts until the end of that step
#      only, as it lasted until the end of the chunk (step 01's setwd(WORKDIR)
#      expects exactly that);
#   2. opens the recording device: a PNG device of the report's figure size
#      with the display list switched on, opened exactly as knitr opens it for
#      a chunk. Only this device is closed at the end;
#   3. runs the step's lines with evaluate::evaluate() in the global
#      environment, so the objects a step makes are there for the next step,
#      as a chunk's objects were there for the next chunk. What the step
#      prints and draws, and its messages, warnings and errors, are also
#      written to the console (stderr), so a run can be followed in the
#      terminal or the docker log. Messages, warnings and errors show at once.
#      Printed text (cat(), print(), report_note()) shows when evaluate
#      collects it: at the end of the top-level expression that printed it,
#      or earlier, at the next message, warning or new figure. A step whose
#      work sits in one long top-level call or block (step 13's
#      train_methods(), step 19's big if-block) therefore shows its printed
#      lines late, in bursts;
#   4. sorts what evaluate collected, in order: printed text and recorded plots
#      become the report items; messages and warnings go only to the log
#      (knitr dropped them for these chunks); an error ends the step.
# Differences from knitr, on purpose:
#   - knitr was told to drop messages and warnings (keep_message and
#     keep_warning FALSE) and to fail the whole render at an error
#     (stop_on_error = 2). Here they are kept for the log, and an error ends
#     only this step (stop_on_error = 1), so that the run can save it. evaluate
#     cuts the printed text into the same pieces either way (checked).
#   - A value left visible at a step's top level (a line that is just an
#     object's name, or a call whose result is not assigned) is printed with
#     print() or show(), evaluate's default. knitr called knit_print(). Both
#     print the same text for ordinary objects, which is all the steps show
#     today, but not for objects whose package adapts knit_print(): after a
#     data.table `:=` line knitr shows nothing while print() shows the table,
#     and kable() tables and htmlwidgets differ too. The step files therefore
#     never leave such a value visible (see "Rules for the step code" at the
#     top of this file).
#   - knitr's fig.keep = "high" filter is not applied. It drops a plot when the
#     next plot only adds lines or points to it (base graphics drawn onto an
#     existing plot by a separate line of code). The steps draw only whole
#     ggplot2/patchwork figures, so the filter would never drop anything. If a
#     step ever does that, copy knitr's merge_low_plot() rule here.
# It draws no random numbers, makes no global objects and changes no options
# (the step code itself may). The one exception is evaluate's own: the first
# time it runs, it sets the option rlang_trace_top_env (where rlang's error
# traces stop), exactly as it does during a render.
# Output: a list with
#   step              - the file name without ".R";
#   ok                - TRUE when the step ran to its end;
#   error             - the error message, or NULL;
#   items             - in order: list(type = "text", text = ...) and
#                       list(type = "figure", plot = <recorded plot>);
#   log               - the readable transcript, one entry per piece: the
#                       text, "[figure NN]", "Message: ...", "Warning: ...",
#                       "Error: ...";
#   started, finished - clock times.
# Used by run_level(); the result goes on to replay_step_figures() and
# save_step_output().
run_step <- function(step_file, analysis_dir) {
  step <- sub("[.]R$", "", basename(step_file))
  started <- Sys.time()
  # The full path, taken before moving into analysis_dir: a path given relative
  # to the current folder would otherwise be looked for in analysis_dir.
  step_file <- normalizePath(step_file, winslash = "/", mustWork = FALSE)

  # 1. Work in analysis/. on.exit() runs its code when run_step() ends, also
  #    when it ends with an error, so the previous folder always comes back.
  previous_folder <- setwd(analysis_dir)
  on.exit(setwd(previous_folder), add = TRUE)

  # 2. The recording device, opened as knitr's chunk_device() opens it for the
  #    png device: a file in the temporary folder, never looked at (the figures
  #    get their own files later, from the recorded plots).
  recording_file <- tempfile("tabflux_recording_")
  grDevices::png(filename = recording_file,
                 width = tabflux_figure_size$width,
                 height = tabflux_figure_size$height,
                 units = "in",
                 res = tabflux_figure_size$dpi)
  grDevices::dev.control(displaylist = "enable")
  recording_device <- grDevices::dev.cur()
  on.exit({
    # Close our device only, and only if the step has not closed it already.
    if (recording_device %in% grDevices::dev.list()) {
      grDevices::dev.off(recording_device)
    }
    unlink(recording_file)
  }, add = TRUE)

  # 3. Run the step. The output handler tells evaluate what to do with each
  #    piece as it arrives: here, write it to the console too. evaluate keeps
  #    its own ordered copy of every piece whatever the handler does.
  #    figures_seen numbers the figures in the console; `<<-` updates the
  #    counter that belongs to run_step(), not a copy inside the handler.
  figures_seen <- 0
  echo_to_console <- function(piece) {
    cat(step_log_entry(piece, figures_seen), file = stderr(), sep = "")
  }
  console_handler <- evaluate::new_output_handler(
    text = echo_to_console,
    graphics = function(plot) {
      figures_seen <<- figures_seen + 1
      echo_to_console(plot)
    },
    message = echo_to_console,
    warning = echo_to_console,
    error = echo_to_console
  )
  # An error in the step code itself is caught by evaluate and arrives as a
  # piece (the step stops there). tryCatch() only catches what evaluate cannot
  # handle (a missing file, a fault in evaluate), so that becomes a failed
  # step too instead of a crash of the whole run.
  evaluation <- tryCatch({
    if (!file.exists(step_file)) {
      stop("step file not found: ", step_file, call. = FALSE)
    }
    step_lines <- readLines(step_file, encoding = "UTF-8", warn = FALSE)
    evaluate::evaluate(step_lines,
                       envir = globalenv(),
                       new_device = FALSE,
                       keep_warning = TRUE,
                       keep_message = TRUE,
                       stop_on_error = 1L,
                       output_handler = console_handler)
  }, error = function(e) e)
  finished <- Sys.time()

  if (inherits(evaluation, "error")) {
    error_entry <- step_log_entry(evaluation)
    cat(error_entry, file = stderr())
    return(list(step = step, ok = FALSE, error = condition_text(evaluation),
                items = list(), log = error_entry,
                started = started, finished = finished))
  }

  # 4. Sort the pieces. Text and plots are report items, in the order they
  #    came; every piece except the echoed source code goes into the log.
  items <- list()
  log_entries <- character(0)
  error_message <- NULL
  figure_count <- 0
  for (piece in evaluation) {
    if (inherits(piece, "recordedplot")) {
      figure_count <- figure_count + 1
      items[[length(items) + 1]] <- list(type = "figure", plot = piece)
    } else if (is.character(piece)) {
      items[[length(items) + 1]] <- list(type = "text", text = piece)
    } else if (inherits(piece, "error")) {
      error_message <- condition_text(piece)
    }
    log_entries <- c(log_entries, step_log_entry(piece, figure_count))
  }

  list(step = step,
       ok = is.null(error_message),
       error = error_message,
       items = items,
       log = log_entries,
       started = started,
       finished = finished)
}

# One line (or block) of a step's log, for one piece evaluate collected.
# Input:  piece         - printed text, a recorded plot, a message, a warning,
#                         an error, or echoed source code (from run_step());
#         figure_number - the number of the figure, for recorded plots.
# Output: the text to write, always ending in a newline so that the next entry
#         starts on its own line; NULL for source code, which is not logged.
# Used by run_step() for both the console and the log saved as output.txt.
step_log_entry <- function(piece, figure_number = 0) {
  entry <- NULL
  if (inherits(piece, "recordedplot")) {
    entry <- sprintf("[figure %02d]", figure_number)
  } else if (is.character(piece)) {
    entry <- paste(piece, collapse = "")
  } else if (inherits(piece, "message")) {
    entry <- paste0("Message: ", condition_text(piece))
  } else if (inherits(piece, "warning")) {
    entry <- paste0("Warning: ", condition_text(piece))
  } else if (inherits(piece, "error")) {
    entry <- paste0("Error: ", condition_text(piece))
  }
  if (is.null(entry)) {
    return(NULL)
  }
  if (!endsWith(entry, "\n")) {
    entry <- paste0(entry, "\n")
  }
  entry
}

# The text of a message, warning or error, as one string.
# Input:  condition - a message, warning or error that evaluate collected (or
#                     that tryCatch() caught in run_step()).
# Why it is needed: conditionMessage() usually returns one string, but it can
# return several. mlr3misc's warningf() and stopf(), used by the mlr3
# packages, make such warnings and errors when a value pasted into the message
# is a vector. Left as several strings, the newline check in step_log_entry()
# fails: such a warning or message would then stop the step, or even the whole
# run, where the notebook simply went on, and such an error would be replaced
# by the check's own error message. Joined into one string, the message is
# logged and saved like any other.
# Output: one string, the pieces joined by newlines. Used by step_log_entry()
# and run_step().
condition_text <- function(condition) {
  paste(conditionMessage(condition), collapse = "\n")
}


# ── Saving one step's output ──────────────────────────────────────────────────

# Turn the recorded plots of one step into PNG files, the way knitr writes the
# figures of a chunk.
#
# Input:  result        - what run_step() returned;
#         figure_folder - where to write fig_01.png, fig_02.png, ...: the step's
#                         folder in the run folder, or a temporary folder while
#                         the run folder does not exist yet.
# What it does: for each figure item that still holds a recorded plot, opens a
# PNG device exactly as knitr's plot2dev() does (same size and resolution as
# the recording device), replays the plot onto it with print() (printing a
# recorded plot replays its display list), closes that device, and puts the
# file's path in place of the plot. run_level() calls it right after each step,
# because knitr writes a chunk's figures right after the chunk: a later step
# cannot change how an earlier figure is drawn. Items that are already files
# are left alone, so calling it twice is harmless.
# Output: the result, with figure items list(type = "figure", file = <path>).
replay_step_figures <- function(result, figure_folder) {
  figure_number <- 0
  for (i in seq_along(result$items)) {
    item <- result$items[[i]]
    if (item$type != "figure") {
      next
    }
    figure_number <- figure_number + 1
    if (is.null(item$plot)) {
      next   # replayed earlier
    }
    # Made only when there is a figure to write (no-op if it exists already).
    dir.create(figure_folder, recursive = TRUE, showWarnings = FALSE)
    figure_file <- file.path(figure_folder, sprintf("fig_%02d.png", figure_number))
    grDevices::png(figure_file,
                   width = tabflux_figure_size$width,
                   height = tabflux_figure_size$height,
                   units = "in",
                   res = tabflux_figure_size$dpi)
    replay_device <- grDevices::dev.cur()
    # finally = closes the device even if the replay fails. The error itself
    # goes on to the caller: run_level() then counts the step as failed.
    tryCatch(print(item$plot), finally = grDevices::dev.off(replay_device))
    result$items[[i]] <- list(type = "figure", file = figure_file)
  }
  result
}

# Write one step's output into the run folder, where the report reads it.
#
# Input:  result  - what run_step() returned, with its figures still recorded
#                   plots or already replayed by replay_step_figures();
#         run_dir - the run folder (save_dir, made by step 03).
# What it does: empties and fills run_dir/report_parts/<step>/ with
#   fig_01.png, fig_02.png, ... - the figures, 3000 x 2100 pixels;
#   output.rds - list(step, ok, error, items, started, finished), where items
#                hold the text and, for each figure, its file name;
#   output.txt - the readable log: text, "[figure NN]", "Message: ...",
#                "Warning: ...", "Error: ...".
# The folder is emptied first, so files of an earlier run of the same step
# (a resumed run folder) never mix with this run's.
# output.rds and output.txt come last, each written under a temporary name in
# the step's folder and renamed once complete (write_complete_file(), in
# R/tabflux_config_helpers.R, which scripts/tabflux_run_level.R loads next to
# this file). A run stopped while they are written (Ctrl+C, the Stop button,
# a stopped job) then leaves no file cut short: the step has a complete
# output.rds or none, and the report shows a step without one as not run yet.
# Before, the two files were written straight under their final names: a cut
# output.rds stopped the report's render with R's bare "error reading from
# connection", and a cut output.txt showed only part of the log.
# Output: the step's folder, invisibly. Used by run_level() after each step;
# show_step_output() reads the files back when the report is rendered.
save_step_output <- function(result, run_dir) {
  step_folder <- file.path(run_dir, "report_parts", result$step)
  unlink(step_folder, recursive = TRUE)
  dir.create(step_folder, recursive = TRUE, showWarnings = FALSE)

  # Figures still held as recorded plots are replayed straight into the step's
  # folder; those replayed earlier into a temporary folder are copied in.
  result <- replay_step_figures(result, step_folder)
  saved_items <- list()
  for (item in result$items) {
    if (item$type == "figure") {
      figure_name <- basename(item$file)
      target_file <- file.path(step_folder, figure_name)
      if (!identical(item$file, target_file)) {
        # Copy, then delete: a plain rename fails when the temporary folder
        # and the run folder are on different disks (e.g. a Docker volume).
        # The temporary file is the only copy, so it is deleted only when the
        # copy worked (file.copy() returns FALSE, without an error, when it
        # fails, e.g. on a full disk).
        copied <- file.copy(item$file, target_file, overwrite = TRUE)
        if (!copied) {
          stop("could not copy the figure ", item$file, " to ", target_file,
               call. = FALSE)
        }
        unlink(item$file)
      }
      # Only the file name is saved, so the run folder can be moved or copied
      # and the report still finds its pictures.
      item <- list(type = "figure", file = figure_name)
    }
    saved_items[[length(saved_items) + 1]] <- item
  }

  saved <- list(step = result$step,
                ok = result$ok,
                error = result$error,
                items = saved_items,
                started = result$started,
                finished = result$finished)
  # Same content as a plain saveRDS() and cat() would write; only the way the
  # files reach their final names differs (see above). output.rds is read
  # back before the rename, so a file cut short by a full disk stops the run
  # with a message naming it; output.txt is not read back (only people read
  # it), but it is renamed only once its writing has ended.
  write_complete_file(saveRDS, saved, file.path(step_folder, "output.rds"))
  write_complete_file(write_step_log, result$log, file.path(step_folder, "output.txt"))
  invisible(step_folder)
}

# Write a step's log into a text file: its entries one after another, as they
# are (each already ends with a newline, see step_log_entry()).
# Input:  log  - the log run_step() collected (result$log), a character vector;
#         file - the file to write: write_complete_file()'s temporary file.
# Why a function of its own: write_complete_file() calls the writer as
# writer(object, file); cat() takes the file only as a named argument
# (cat(log, file = file)), so it cannot be handed over as it is.
# Output: nothing. Used by save_step_output(), through write_complete_file().
write_step_log <- function(log, file) {
  cat(log, file = file, sep = "")
}

# TRUE when two paths lead to the same folder, however they are written: a
# trailing slash, "a/../a", "./out" or a symbolic link (a shortcut to a folder)
# all pass; two really different folders do not.
# Input:  two paths of existing folders (normalizePath() stops if one is
#         missing, so check first when that can happen).
# Output: TRUE or FALSE. Used by run_level() to compare the run folder step 03
#         made with the one the wrapper expects (TABFLUX_RUN_DIR).
same_folder <- function(a, b) {
  identical(normalizePath(a, winslash = "/", mustWork = TRUE),
            normalizePath(b, winslash = "/", mustWork = TRUE))
}


# ── Running a whole taxonomic level ───────────────────────────────────────────

# Run every step of one taxonomic level, in order, in this R process, and save
# each step's output in the run folder.
#
# Input:  project_root - the TabFlux folder (holds analysis/, scripts/, R/);
#                        found by scripts/tabflux_run_level.R;
#         steps        - which steps to run; all of tabflux_steps unless a test
#                        asks for fewer.
# Environment variable read: TABFLUX_RUN_DIR (optional) - the run folder the
# wrapper (scripts/run_multi_tax_levels.R) expects for this level. The step
# code reads its own variables (TABFLUX_CONFIG, TABFLUX_WORKDIR,
# TABFLUX_NOTEBOOK_PATH).
# What it does:
#   1. works in analysis/ for the whole run, like the R process Quarto starts
#      there, and makes the session look like a render
#      (prepare_render_like_session());
#   2. runs each step with run_step(), writes its figures to PNG files right
#      away (replay_step_figures()), and prints a start and an end line with
#      the time the step took. A figure that cannot be written (e.g. a plot
#      that fails when it is drawn a second time) fails the step, as it would
#      have stopped the render (step_with_failed_figures());
#   3. keeps the outputs in memory until the run folder exists: step 03 makes it
#      and names it in the global object save_dir. Nothing may be written there
#      before, so that a fresh run's "Created new directory" note stays true.
#      Once it exists:
#        - if TABFLUX_RUN_DIR is set, stops unless it is the same folder,
#          printing both paths;
#        - removes report_parts/ left by an earlier run in the same folder
#          (e.g. a resumed run), so the folder shows this run only;
#        - saves the outputs held so far, and every later step's output right
#          after the step (save_step_output());
#   4. at a failed step: saves its output if the run folder exists, prints
#      "Step <step> failed: <message>" and returns FALSE. A failure before the
#      run folder exists writes nothing, for the reason given in 3.
#   5. at the end prints "Run folder: <path>".
# It leaves no objects of its own in the global environment; the steps' own
# objects are there, as the notebook's were.
# Output: TRUE when every step ran, FALSE when one failed (it stops with an
# error when the run folder is not the expected one). Used by
# scripts/tabflux_run_level.R, which turns FALSE or an error into exit status 1.
run_level <- function(project_root, steps = tabflux_steps) {
  for (package in c("evaluate", "knitr")) {
    if (!requireNamespace(package, quietly = TRUE)) {
      stop("The step runner needs the R package '", package, "'. ",
           "Install it with install.packages(\"", package, "\").", call. = FALSE)
    }
  }

  analysis_dir <- file.path(project_root, "analysis")
  steps_dir <- file.path(project_root, "scripts", "steps")
  expected_run_dir <- Sys.getenv("TABFLUX_RUN_DIR", unset = "")

  # 1. analysis/ and a render-like session.
  previous_folder <- setwd(analysis_dir)
  on.exit(setwd(previous_folder), add = TRUE)
  prepare_render_like_session()

  run_started <- Sys.time()
  run_dir <- NULL          # the run folder, once step 03 has made it
  held_results <- list()   # outputs waiting for the run folder

  for (step in steps) {
    # 2. Run the step and write its figures to files right away.
    log_line("== Step ", step, " started")
    step_file <- file.path(steps_dir, paste0(step, ".R"))
    result <- run_step(step_file, analysis_dir)
    # An error while the figures are written counts as a failure of this
    # step: the console then names the step, and its text is saved like the
    # output of any failed step (4. below), instead of the whole run stopping
    # with an error that names no step.
    figure_folder <- tempfile(paste0("tabflux_", step, "_"))
    result <- tryCatch(
      replay_step_figures(result, figure_folder),
      error = function(e) step_with_failed_figures(result, e)
    )
    end_word <- if (result$ok) " finished (" else " failed ("
    step_time <- format_elapsed(result$started, result$finished)
    log_line("== Step ", step, end_word, step_time, ")")
    held_results[[length(held_results) + 1]] <- result

    # 3. Has the run folder appeared with this step?
    if (is.null(run_dir)) {
      run_dir <- run_folder_made_by_steps()
      if (!is.null(run_dir)) {
        check_run_folder(run_dir, expected_run_dir)
        unlink(file.path(run_dir, "report_parts"), recursive = TRUE)
      }
    }
    if (!is.null(run_dir)) {
      for (held in held_results) {
        save_step_output(held, run_dir)
      }
      held_results <- list()
    }

    # 4. A failed step ends the run.
    if (!result$ok) {
      log_line("Step ", step, " failed: ", result$error)
      if (!is.null(run_dir)) {
        failed_step_log <- file.path(run_dir, "report_parts", step, "output.txt")
        log_line("Its output is in ", failed_step_log)
        log_line("Run folder: ", run_dir)
      }
      return(FALSE)
    }
  }

  # 5. Done.
  if (is.null(run_dir)) {
    log_line("No step made a run folder (no save_dir), so nothing was saved.")
  } else {
    log_line("Run folder: ", run_dir)
  }
  run_time <- format_elapsed(run_started, Sys.time())
  log_line("All ", length(steps), " steps finished (", run_time, ")")
  TRUE
}

# A step whose figures could not be written to PNG files, turned into a failed
# step.
# Input:  result - what run_step() returned for the step (its figures still
#                  recorded plots);
#         error  - the error replay_step_figures() stopped with.
# What it does: marks the step as failed, with the message "could not write the
# figures of this step: <error>" (a step that had already failed keeps its own
# error message, the first cause); keeps only the text items, because the
# figures are what failed; adds the message to the log as "Error: ...".
# Output: the changed result. Used by run_level(), which then saves it (when
# the run folder exists) and ends the run as for any failed step.
step_with_failed_figures <- function(result, error) {
  message_text <- paste0("could not write the figures of this step: ",
                         condition_text(error))
  text_items <- list()
  for (item in result$items) {
    if (item$type == "text") {
      text_items[[length(text_items) + 1]] <- item
    }
  }
  if (is.null(result$error)) {
    result$error <- message_text
  }
  result$ok <- FALSE
  result$items <- text_items
  result$log <- c(result$log, paste0("Error: ", message_text, "\n"))
  result
}

# The run folder, once the steps have made it; NULL before.
# Input: nothing; looks in the global environment for save_dir, the run folder
#        step 03 builds (one path) and then creates on disk.
# Output: save_dir when it is one path to an existing folder, else NULL.
# Used by run_level() after each step until it returns a folder.
run_folder_made_by_steps <- function() {
  if (!exists("save_dir", envir = globalenv(), inherits = FALSE)) {
    return(NULL)
  }
  save_dir <- get("save_dir", envir = globalenv())
  is_one_path <- is.character(save_dir) && length(save_dir) == 1 && !is.na(save_dir)
  if (!is_one_path || !dir.exists(save_dir)) {
    return(NULL)
  }
  save_dir
}

# Stop the run when step 03 made a different run folder from the one the
# wrapper expects, so that the report and the metrics check never read the
# wrong folder.
# Input:  run_dir          - save_dir, made by step 03;
#         expected_run_dir - the value of TABFLUX_RUN_DIR, "" when unset (then
#                            there is nothing to compare and nothing happens).
# Output: nothing; stops with both paths when they differ. Used by run_level().
check_run_folder <- function(run_dir, expected_run_dir) {
  if (!nzchar(expected_run_dir)) {
    return(invisible(NULL))
  }
  same <- dir.exists(expected_run_dir) && same_folder(run_dir, expected_run_dir)
  if (!same) {
    stop("Step 03 made a different run folder from the one the wrapper expects.\n",
         "  made by step 03 (save_dir): ", run_dir, "\n",
         "  expected (TABFLUX_RUN_DIR): ", expected_run_dir, call. = FALSE)
  }
  invisible(NULL)
}

# Write one line to the console log (stderr), where the steps' output is
# echoed too. Input: pieces of text, pasted with no separator. Used by
# run_level().
log_line <- function(...) {
  cat(..., "\n", sep = "", file = stderr())
}

# The time between two clock times, as "42.0 s" or "12.5 min".
# Input: two times from Sys.time(). Output: one string. Used by run_level().
format_elapsed <- function(from, to) {
  seconds <- as.numeric(difftime(to, from, units = "secs"))
  if (seconds < 120) {
    return(sprintf("%.1f s", seconds))
  }
  sprintf("%.1f min", seconds / 60)
}


# ── The report side ───────────────────────────────────────────────────────────

# Print one step's saved output as the markdown Quarto writes for a chunk, so
# that the report shows it exactly as when the notebook computed it.
#
# Input:  run_dir - the run folder (TABFLUX_RUN_DIR, read by the hidden
#                   "reader setup" chunk of the report template);
#         step    - the step's name, e.g. "05_import_data";
#         raw     - TRUE for the title chunk only, the one chunk that was
#                   output: asis in the notebook. Its text is a YAML block
#                   that Quarto must read as part of the document header, so
#                   it is printed exactly as the step printed it, with no box
#                   around it.
# What it prints (the chunk in the report template is itself output: asis, so
# Quarto passes it on as markdown), following Quarto's knitr hooks
# (share/rmd/hooks.R) for a chunk with echo = FALSE:
#   - "::: {.cell}" first and ":::" last: the frame Quarto puts around every
#     chunk's output (":::" lines open and close a block, a pandoc "div");
#   - each text item in a box (text_box_markup()), each figure as a picture
#     (figure_box_markup()), in the order the step made them;
#   - nothing at all for a step that printed and drew nothing, as Quarto
#     writes nothing for such a chunk;
#   - "*This step has not been run yet.*" when the step has no saved output
#     (a run that stopped earlier);
#   - after the items of a failed step, "*This step stopped with an error:*"
#     and the error message in a box (a box shows any character as it is,
#     where markdown would read * _ ` < in the message as formatting).
# Output: nothing (prints). Used by every chunk of analysis/tabflux.qmd but the
# hidden "reader setup" chunk.
show_step_output <- function(run_dir, step, raw = FALSE) {
  step_folder <- file.path(run_dir, "report_parts", step)
  output_file <- file.path(step_folder, "output.rds")
  if (!file.exists(output_file)) {
    cat("::: {.cell}\n\n*This step has not been run yet.*\n\n:::\n")
    return(invisible(NULL))
  }

  saved <- readRDS(output_file)
  if (length(saved$items) == 0 && isTRUE(saved$ok)) {
    return(invisible(NULL))
  }

  # Width of a figure in the HTML: its width in inches times the report's
  # fig-dpi (150, half the file's resolution because of Quarto's retina
  # factor 2), i.e. 1500.
  display_width <- tabflux_figure_size$width * tabflux_figure_size$dpi / 2

  pieces <- character(0)
  for (item in saved$items) {
    if (item$type == "text") {
      if (raw) {
        piece <- item$text
      } else {
        piece <- text_box_markup(item$text)
      }
    } else {
      figure_file <- file.path(step_folder, item$file)
      piece <- figure_box_markup(figure_file, display_width, raw)
    }
    pieces <- c(pieces, piece)
  }
  if (!isTRUE(saved$ok)) {
    error_box <- text_box_markup(saved$error)
    pieces <- c(pieces, "*This step stopped with an error:*\n\n", error_box)
  }
  if (!raw) {
    pieces <- c("::: {.cell}\n", pieces, ":::\n")
  }
  cat(pieces, sep = "")
  invisible(NULL)
}

# The markdown Quarto writes for one piece of printed text of a chunk: a box
# (an "output div") holding the text between two fence lines of backticks, so
# that it shows in a monospaced font exactly as printed.
# Input:  text - one text item saved by save_step_output().
# What it does, as knitr and Quarto do, in this order:
#   1. knitr's end-of-text rule (from knitr's comment_out(), applied before
#      Quarto sees the text): a run of two or more newlines at the end of the
#      text becomes one, and a newline is added when there is none. So a
#      printed list, whose text ends in a blank line, shows no empty last line;
#   2. the fence is three backticks, or one more than the longest run of three
#      or more backticks inside the text, so that the text cannot close the
#      box early (xfun's make_fence(), which knitr uses);
#   3. the frame: a ":::" line with Quarto's classes, a blank line, the fenced
#      text, two blank lines, ":::".
# Output: one string. Used by show_step_output().
text_box_markup <- function(text) {
  text <- gsub("[\n]{2,}$", "\n", text)
  if (!endsWith(text, "\n")) {
    text <- paste0(text, "\n")
  }

  fence <- "```"
  while (grepl(fence, text, fixed = TRUE)) {
    fence <- paste0(fence, "`")
  }

  paste0("::: {.cell-output .cell-output-stdout}\n\n",
         fence, "\n",
         text,
         fence, "\n\n\n:::\n\n")
}

# The markdown Quarto writes for one figure of a chunk.
# Input:  figure_file   - a PNG written by replay_step_figures();
#         display_width - its width in the HTML, in pixels (from
#                         show_step_output());
#         raw           - TRUE to copy what Quarto writes for a figure of a
#                         chunk that was output: asis in the notebook: the
#                         picture alone, without its box and with no newline
#                         after it.
# What it does: embeds the picture as a data URI with knitr::image_uri() (the
# HTML then carries the picture, as Quarto's embed-resources does for a
# chunk's figure, byte for byte) and puts it in Quarto's figure box.
# Output: one string. Used by show_step_output().
figure_box_markup <- function(figure_file, display_width, raw = FALSE) {
  picture_uri <- knitr::image_uri(figure_file)
  picture <- paste0("![](", picture_uri, "){width=", display_width, "}")
  if (raw) {
    return(picture)
  }
  paste0("::: {.cell-output-display}\n", picture, "\n:::\n\n")
}
