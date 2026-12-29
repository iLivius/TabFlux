# =============================================================================
# Step runner helpers: run the step files, record what they print and draw,
# and lay it out in the report (R/tabflux_runner_helpers.R)
# =============================================================================
# Why: the report's text boxes and figures come from the cat() and print()
#   calls in the step code (scripts/steps/). Quarto runs a chunk (a block of
#   R code in a Quarto document) with the package knitr, which records the
#   chunk's output with the package evaluate. These functions do the same for
#   each step file and save the output in the run folder; when Quarto renders
#   the report template, they write it back in the markup Quarto writes for a
#   chunk. The report looks exactly as if Quarto had run the step code, and
#   the step code needs no extra lines to save what it prints and draws.
#   run_step() lists where the runner differs from knitr, on purpose.
# Used by: scripts/tabflux_run_level.R (the step runner) loads this file and
#   R/tabflux_config_helpers.R into a private environment and calls
#   run_level(), once per taxonomic level; analysis/tabflux.qmd (the report
#   template) sources it in its hidden "reader setup" chunk and calls
#   show_step_output() in every other chunk.
# Main functions, as a run uses them: run_level() runs every step of one
#   taxonomic level (tabflux_steps) with a render's settings
#   (prepare_render_like_session()). Per step, run_step() records the
#   printed text and plots in order, replay_step_figures() draws the plots
#   into PNG files (tabflux_figure_size), and save_step_output() writes them,
#   with output.rds and output.txt, to <run folder>/report_parts/<step>/.
#   At render time, show_step_output() turns that folder into Quarto markup.
# Terms: graphics device - where R draws (a window, a PNG or PDF file);
#   recorded plot - the drawing instructions a device keeps (its "display
#   list"), which R can replay later on another device.
# Package versions: the details copied from knitr and Quarto match knitr 1.52,
#   evaluate 1.0.5, reticulate 1.47 and Quarto 1.8.27, the versions in the
#   TabFlux image. tests/test_runner_fidelity.R, which CI runs in every image
#   it builds, renders toy code once as ordinary chunks of a Quarto document
#   and once through these functions, and requires byte-identical HTML,
#   figures included. If a new image fails it, bring this file in line with
#   the new versions. tests/test_runner_helpers.R checks each detail alone.
# Rules for the step code (two things that behave differently here than in a
#   Quarto chunk):
#   - Do not leave a data.table after a `:=` line, a kable() table or an
#     htmlwidget visible at a step's top level: assign it, or wrap the line
#     in invisible() (see run_step(); no test checks this rule).
#   - Do not call a local_*() function (withr, rlang) or withr::defer() in a
#     step file (tests/test_runner_helpers.R checks): at its top level they
#     fail (see prepare_render_like_session()). Use withr::with_*() instead.
# Needs: evaluate and knitr (conda/install_r_packages.R installs them) and, for
#   save_step_output(), write_complete_file() from R/tabflux_config_helpers.R,
#   loaded first (as the step runner and the tests do).
# =============================================================================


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

# The steps a check runs (the wrapper's option --check, TABFLUX_CHECK=1): 01
# to 10, all that comes before the first model is fitted (step 11, feature
# selection). They read the config and the input and prepare the data, which
# is where a wrong path, column name or setting shows. Read by
# scripts/tabflux_run_level.R.
tabflux_check_steps <- tabflux_steps[1:10]

# Size of every report figure: width and height in inches, resolution in dots
# per inch. It is the size Quarto gives a chunk's figures in this report: the
# report template's front matter says fig-width 10, fig-height 7 and fig-dpi
# 150, and Quarto doubles the resolution for HTML (its "retina" factor 2). So
# the figure files are 10 x 7 inches at 300 dpi = 3000 x 2100 pixels, shown
# 1500 pixels wide (10 inches x 300 dpi / 2). To change the size, change it
# here and in the front matter together (tests/test_runner_helpers.R checks
# that they agree). Used by run_step() (recording device),
# replay_step_figures() (figure files) and show_step_output() (HTML width).
tabflux_figure_size <- list(width = 10, height = 7, dpi = 300)


# ── The R session ─────────────────────────────────────────────────────────────

# Give this R session the settings R has inside `quarto render` (a "render"),
# because some of what the step code prints depends on them:
#   - report_note() and report_warning() (R/tabflux_config_helpers.R) print
#     into the report only when the option knitr.in.progress is TRUE;
#     otherwise they raise messages and warnings, which the report never shows;
#   - cli and similar packages print plain text, without colour codes, when
#     knitr.in.progress is TRUE;
#   - lgr (mlr3's logger), loaded while knitr.in.progress is TRUE, writes its
#     log lines to stderr: they reach the console, not the report;
#   - reticulate sends Python's print() output into R's printed output, where
#     it can be recorded, when Python starts while knitr is loaded and
#     knitr.in.progress is TRUE. Step 02 prints TabPFN's versions this way.
# Side effect on step code: with knitr.in.progress TRUE, withr's local_*() and
# withr::defer(), called at a step's top level, look for knitr's own functions
# among the running ones, to tie their clean-up to the end of the document.
# There are none, so they stop with the error "'envir' must be an
# environment". rlang's local_*() undo themselves at once until withr is
# loaded, then fail the same way. Hence the second rule in the file header.
# What it does: sets four of the options whose values differ between a render
# and a plain Rscript, plus cli.width (see its comment below), and loads,
# without attaching (nothing new on the search path), the packages a render
# has loaded before its first chunk. Both lists come from comparing options()
# and loadedNamespaces() in a render's first chunk with a plain Rscript, in
# the TabFlux image. Left out on purpose:
#   - tikzMetricsDictionary: knitr's bookkeeping for tikz figures, never used;
#   - rlang_trace_top_env, try.outFile: evaluate sets them itself while a step
#     runs, as it does while a chunk runs;
#   - callr.condition_handler_cli_message: cli sets it when it loads, so
#     loading cli below brings it;
#   - Quarto's QUARTO_* and DENO_* environment variables and its two objects in
#     the global environment (.main, .QuartoInlineRender): no TabFlux code
#     reads them.
# It draws no random numbers: a render has no .Random.seed before its first
# chunk either.
# Input: nothing. run_level() calls it once, before step 01.
# Output: the previous values of the five options, invisibly, so a test can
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
    # object is printed. No step prints HTML; set so the R session matches.
    htmltools.preserve.raw = TRUE,
    # Width of cli's rule lines and wrapped text, e.g. the "── Graph with <n>
    # PipeOps: ──" line of the pipeline step 10 prints. In a render R has no
    # terminal, so cli follows R's width option (80 unless changed). The
    # runner has one when the wrapper is started in a terminal, so the width
    # is fixed here. A cli.width set before (e.g. in ~/.Rprofile, which a
    # render reads too) is kept.
    cli.width = getOption("cli.width", getOption("width"))
  )

  # The packages a render has loaded before its first chunk (see above).
  render_packages <- c("cli", "digest", "evaluate", "fastmap", "htmltools",
                       "htmlwidgets", "jsonlite", "knitr", "otel", "rlang",
                       "rmarkdown", "tools", "xfun", "yaml")
  for (package in render_packages) {
    # Loads the package if it is installed; quietly returns FALSE if it is not
    # (the R session then differs from a render in that one package only).
    requireNamespace(package, quietly = TRUE)
  }

  invisible(previous_options)
}


# ── Running one step ──────────────────────────────────────────────────────────

# Run one step file the way knitr runs a chunk with echo = FALSE,
# message = FALSE, warning = FALSE, and record what it printed and drew.
# These are the options of every step's chunk in the report template except
# "report title", which keeps messages and warnings; step 04 raises none, so
# the difference never shows.
#
# Input:  step_file    - one file of scripts/steps/ (from run_level(), or a toy
#                        step in the tests);
#         analysis_dir - the analysis/ folder: knitr runs a chunk in its
#                        document's folder, so a step finds its relative
#                        paths where a chunk of the report template would.
# Differences from knitr, on purpose:
#   - knitr drops messages and warnings (keep_message and keep_warning FALSE)
#     and fails the whole render at an error (stop_on_error = 2). Here they
#     are kept for the log, and an error ends only this step
#     (stop_on_error = 1), so that the run can save it. evaluate cuts the
#     printed text into the same pieces either way.
#   - A value left visible at a step's top level (a line that is just an
#     object's name, or a call whose result is not assigned) is printed with
#     print() or show(), evaluate's default, where knitr calls knit_print().
#     Both print the same text for ordinary objects, but not after a
#     data.table `:=` line (knitr shows nothing, print() shows the table), nor
#     for kable() tables and htmlwidgets: hence the first rule for the step
#     code in the file header.
#   - knitr's fig.keep = "high" filter is not applied. It drops a plot when
#     the next plot only adds lines or points to it (base graphics drawn onto
#     an existing plot). The steps draw only whole ggplot2/patchwork figures,
#     so it would drop nothing; if a step ever draws onto an existing plot,
#     copy knitr's merge_low_plot() rule here.
# It draws no random numbers, makes no global objects and changes no options
# (the step code itself may), except evaluate's own: its first call sets the
# option rlang_trace_top_env (where rlang's error traces stop), as it does
# during a render.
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
  # The step's name (the file name without ".R") and start time, for the log
  # and output.rds.
  step <- sub("[.]R$", "", basename(step_file))
  started <- Sys.time()
  # The full path, taken before moving into analysis_dir: a path given relative
  # to the current folder would otherwise be looked for in analysis_dir.
  step_file <- normalizePath(step_file, winslash = "/", mustWork = FALSE)

  # 1. Work in analysis/. on.exit() runs its code when run_step() ends, also
  #    when it ends with an error, so the previous folder always comes back.
  #    A setwd() inside a step (step 01's setwd(WORKDIR)) therefore lasts
  #    until the end of that step only, as in a knitr chunk.
  previous_folder <- setwd(analysis_dir)
  on.exit(setwd(previous_folder), add = TRUE)

  # 2. The recording device: a PNG device of the report's figure size with
  #    the display list switched on, so that every plot the step draws is
  #    recorded; opened as knitr's chunk_device() opens a png device for a
  #    chunk. Its file in the temporary folder is never looked at (the
  #    figures get their own files later, from the recorded plots).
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

  # 3. Run the step's lines in the global environment, so the objects a step
  #    makes are there for the next step. The output handler also writes each
  #    piece to the console (stderr) as it arrives, so that a run can be
  #    followed in the terminal or the docker log; evaluate keeps its own
  #    ordered copy of every piece whatever the handler does. Messages,
  #    warnings and errors show at once; printed text shows when evaluate
  #    collects it, at the end of the top-level expression that printed it or
  #    at the next message, warning or figure. A step whose work sits in one
  #    long top-level call (step 13's train_methods(), step 19's big
  #    if-block) therefore shows its printed lines late, in bursts.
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
  # step too instead of a crash of the whole run. new_device = FALSE draws on
  # the recording device; for keep_* and stop_on_error see "Differences from
  # knitr" above.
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

  # evaluate could not run the step at all: a failed step whose log holds only
  # the error.
  if (inherits(evaluation, "error")) {
    error_entry <- step_log_entry(evaluation)
    cat(error_entry, file = stderr())
    return(list(step = step, ok = FALSE, error = condition_text(evaluation),
                items = list(), log = error_entry,
                started = started, finished = finished))
  }

  # 4. Sort the pieces. Text and plots are report items, in the order they
  #    came; every piece except the echoed source code goes into the log; an
  #    error piece (the step stopped there) becomes the step's error.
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
# Why: conditionMessage() usually returns one string but can return several:
# mlr3misc's warningf() and stopf(), used by the mlr3 packages, do so when a
# value pasted into the message is a vector. Several strings would break the
# newline check in step_log_entry(): such a warning or message would stop the
# step, or even the whole run, and such an error would be replaced by the
# check's own error message.
# Output: one string, the pieces joined by newlines. Used by step_log_entry(),
# run_step() and step_with_failed_figures().
condition_text <- function(condition) {
  paste(conditionMessage(condition), collapse = "\n")
}


# ── Saving one step's output ──────────────────────────────────────────────────

# Turn the recorded plots of one step into PNG files, as knitr writes the
# figures of a chunk.
#
# Input:  result        - what run_step() returned;
#         figure_folder - where to write fig_01.png, fig_02.png, ...: a
#                         temporary folder when run_level() calls it right
#                         after the step, or the step's folder in the run
#                         folder when save_step_output() calls it.
# What it does: for each figure item that still holds a recorded plot, opens a
# PNG device as knitr's plot2dev() does (the size and resolution of the
# recording device), replays the plot onto it with print() (printing a
# recorded plot replays its drawing instructions), closes that device, and
# puts the file's path in place of the plot. run_level() calls it right after
# each step, as knitr writes a chunk's figures right after the chunk, so a
# later step cannot change how an earlier figure is drawn. Items that are
# already files are left alone, so calling it twice is harmless.
# Output: the result, with figure items list(type = "figure", file = <path>).
# Used by run_level() and save_step_output().
replay_step_figures <- function(result, figure_folder) {
  # Figures are numbered in the order the step drew them, counting those
  # already replayed, so a second call gives the same file names.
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
    # Made only when there is a figure to write (nothing happens if the folder
    # exists already).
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
# What it does: empties run_dir/report_parts/<step>/, so that files of an
# earlier run of the same step (a rerun into the same run folder) never mix
# with this run's, and fills it with
#   fig_01.png, fig_02.png, ... - the figures, 3000 x 2100 pixels;
#   output.rds - list(step, ok, error, items, started, finished), where items
#                hold the text and, for each figure, its file name;
#   output.txt - the readable log: text, "[figure NN]", "Message: ...",
#                "Warning: ...", "Error: ...".
# output.rds and output.txt come last, each written under a temporary name in
# the step's folder and renamed once complete (write_complete_file(), in
# R/tabflux_config_helpers.R). A run stopped while they are written (Ctrl+C,
# the Stop button, a stopped job) then leaves no file cut short: the step has
# a complete output.rds or none, and the report shows a step without one as
# not run yet.
# Output: the step's folder, invisibly. Used by run_level() after each step;
# show_step_output() reads the files back when the report is rendered.
save_step_output <- function(result, run_dir) {
  # Start from an empty report_parts/<step>/ (see above).
  step_folder <- file.path(run_dir, "report_parts", result$step)
  unlink(step_folder, recursive = TRUE)
  dir.create(step_folder, recursive = TRUE, showWarnings = FALSE)
  # dir.create() does not stop when it fails (e.g. inside a run folder or a
  # report_parts/ folder left by a run as root): it only returns FALSE, and
  # the saves below would then stop with R's bare "cannot open the
  # connection", which names no folder. A leftover report_parts/<step>/ can
  # also exist but belong to another user, so write access is tested too
  # (file.access() mode 2: 0 = writable). Stop here with a message that says
  # what to fix.
  if (!dir.exists(step_folder) || file.access(step_folder, 2) != 0) {
    stop("Cannot write to the run folder '", run_dir, "': could not create or write to ",
         step_folder, ". It most likely belongs to another user, usually root (a docker run ",
         "without --user); see 'Container outputs are owned by root' in the troubleshooting page.",
         call. = FALSE)
  }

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
  # The same content a plain saveRDS() and cat() would write, written through
  # write_complete_file() (see above). output.rds is also read back before
  # the rename, so a file cut short by a full disk stops the run with a
  # message naming it; output.txt (read only by people) is not read back.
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
# Output: TRUE or FALSE. Used by check_run_folder(), which run_level() calls,
#         to compare the run folder step 03 made with the one the wrapper
#         expects (TABFLUX_RUN_DIR).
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
# Reads TABFLUX_RUN_DIR (optional): the run folder the wrapper
# (scripts/run_multi_tax_levels.R) expects for this level. The name of each
# step goes into the wrapper's lock folder next to it before the step starts
# (note_running_step()). The step code reads its own environment variables
# (TABFLUX_CONFIG, TABFLUX_WORKDIR, TABFLUX_NOTEBOOK_PATH).
# Console (stderr): a start and an end line per step, with the time it took;
# at a failed step "Step <step> failed: <message>" and, once the run folder
# exists, where its output was saved; at the end "Run folder: <path>" and the
# total time.
# Output: TRUE when every step ran, FALSE when one failed; it stops with an
# error when step 03 made a different run folder from TABFLUX_RUN_DIR.
# scripts/tabflux_run_level.R turns FALSE or an error into exit status 1.
# The objects the steps make stay in the global environment, each step's for
# the next; run_level() leaves none of its own there.
run_level <- function(project_root, steps = tabflux_steps) {
  # The two packages the runner itself needs: without them no step can be
  # recorded.
  for (package in c("evaluate", "knitr")) {
    if (!requireNamespace(package, quietly = TRUE)) {
      stop("The step runner needs the R package '", package, "'. ",
           "Install it with install.packages(\"", package, "\").", call. = FALSE)
    }
  }

  # Where the report template and the steps are, and the run folder the
  # wrapper expects ("" when the step runner is started without the wrapper).
  analysis_dir <- file.path(project_root, "analysis")
  steps_dir <- file.path(project_root, "scripts", "steps")
  expected_run_dir <- Sys.getenv("TABFLUX_RUN_DIR", unset = "")

  # 1. Work in analysis/ for the whole run, as the R process Quarto starts
  #    there does, with a render's settings (prepare_render_like_session()).
  previous_folder <- setwd(analysis_dir)
  on.exit(setwd(previous_folder), add = TRUE)
  prepare_render_like_session()

  run_started <- Sys.time()
  run_dir <- NULL          # the run folder, once step 03 has made it
  held_results <- list()   # outputs waiting for the run folder

  for (step in steps) {
    # 2. Run the step, then write its figures to PNG files at once, into a
    #    temporary folder (the run folder may not exist yet), as knitr writes
    #    a chunk's figures right after the chunk.
    log_line("== Step ", step, " started")
    note_running_step(step, expected_run_dir)
    step_file <- file.path(steps_dir, paste0(step, ".R"))
    result <- run_step(step_file, analysis_dir)
    # A figure that cannot be written (e.g. a plot that fails when it is drawn
    # a second time) fails this step, as it would have stopped a render: the
    # console then names the step, and its text is saved like the output of
    # any failed step (4. below), instead of the whole run stopping with an
    # error that names no step.
    figure_folder <- tempfile(paste0("tabflux_", step, "_"))
    result <- tryCatch(
      replay_step_figures(result, figure_folder),
      error = function(e) step_with_failed_figures(result, e)
    )
    end_word <- if (result$ok) " finished (" else " failed ("
    step_time <- format_elapsed(result$started, result$finished)
    log_line("== Step ", step, end_word, step_time, ")")
    held_results[[length(held_results) + 1]] <- result

    # 3. Outputs wait in memory until step 03 has made the run folder (the
    #    global save_dir): nothing may be written there before, so that a
    #    fresh run's "Created new directory" note stays true. Once it exists:
    #    stop unless it is the folder the wrapper expects (check_run_folder());
    #    remove the report_parts/ an earlier run left in it (a rerun), so the
    #    folder shows this run only; then save the held outputs, and from then
    #    on each step's output right after the step.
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

    # 4. A failed step ends the run. Its output was saved above if the run
    #    folder exists; a failure before it exists writes nothing (see 3.).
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

# Write the name of the step about to run where the wrapper finds it if the
# step runner ends early, even when it is killed and can report nothing
# itself: <run folder>.lock/running_step.txt, in the lock folder the wrapper
# made for this level. The wrapper names the failed step from it in the
# outcome file (find_failed_step(), R/tabflux_wrapper_helpers.R).
# Input:  step             - the step's name, e.g. "13_train_models";
#         expected_run_dir - the value of TABFLUX_RUN_DIR, "" when unset.
# Output: nothing. Without that lock folder (the step runner started without
#   the wrapper) nothing is written, and a name that cannot be written (e.g. a
#   full disk) does not stop the run: only the outcome file would miss it.
#   Used by run_level().
note_running_step <- function(step, expected_run_dir) {
  lock_folder <- paste0(expected_run_dir, ".lock")
  if (nzchar(expected_run_dir) && dir.exists(lock_folder)) {
    try(suppressWarnings(writeLines(step, file.path(lock_folder, "running_step.txt"))),
        silent = TRUE)
  }
  invisible(NULL)
}

# Turn a step whose figures could not be written to PNG files into a failed
# step, so that run_level() saves it and ends the run as for any failed step.
# Input:  result - what run_step() returned for the step (its figures still
#                  recorded plots);
#         error  - the error replay_step_figures() stopped with.
# What it does: sets ok to FALSE with the message "could not write the figures
# of this step: <error>" (a step that had already failed keeps its own error
# message, the first cause); keeps only the text items, because the figures
# are what failed; adds the message to the log as "Error: ...".
# Output: the changed result. Used by run_level().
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
# wrapper expects: the wrapper renders the report and reads the metrics from
# the folder it expects, so they must never come from another one.
# Input:  run_dir          - save_dir, made by step 03;
#         expected_run_dir - the value of TABFLUX_RUN_DIR, "" when unset (then
#                            there is nothing to compare and nothing happens).
# Output: nothing; stops with both paths when they differ, or when the
#         expected folder does not exist. Used by run_level().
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

# Print one step's saved output as the markdown Quarto writes for a chunk's
# output, so that the report looks as if Quarto had run the step code itself.
#
# Input:  run_dir - the run folder (TABFLUX_RUN_DIR, read by the hidden
#                   "reader setup" chunk of the report template);
#         step    - the step's name, e.g. "05_import_data";
#         raw     - TRUE for the title step (04_report_title) only. Its text
#                   is a YAML block (title, subtitle, author) that Quarto must
#                   read as part of the document header, so it is printed
#                   exactly as the step printed it, with no box around it.
# What it prints (each step's chunk in the report template is output: asis,
# so Quarto passes this on as markdown), following Quarto's knitr hooks
# (share/rmd/hooks.R in Quarto's installation) for a chunk with echo = FALSE:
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
  # No saved output: the run stopped before this step.
  if (!file.exists(output_file)) {
    cat("::: {.cell}\n\n*This step has not been run yet.*\n\n:::\n")
    return(invisible(NULL))
  }

  saved <- readRDS(output_file)
  # A step that ran to its end and printed and drew nothing: no output at all.
  if (length(saved$items) == 0 && isTRUE(saved$ok)) {
    return(invisible(NULL))
  }

  # Width of a figure in the HTML: its width in inches times the report's
  # fig-dpi (150, half the file's resolution because of Quarto's retina
  # factor 2), i.e. 1500.
  display_width <- tabflux_figure_size$width * tabflux_figure_size$dpi / 2

  # One piece of markup per item, in the order the step made them.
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
  # A failed step: its error message after what it printed before the error.
  if (!isTRUE(saved$ok)) {
    error_box <- text_box_markup(saved$error)
    pieces <- c(pieces, "*This step stopped with an error:*\n\n", error_box)
  }
  # The frame around the chunk's output; not for the title block, which must
  # reach the document header as it is.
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
  # 1. knitr's end-of-text rule.
  text <- gsub("[\n]{2,}$", "\n", text)
  if (!endsWith(text, "\n")) {
    text <- paste0(text, "\n")
  }

  # 2. A fence longer than any run of backticks in the text.
  fence <- "```"
  while (grepl(fence, text, fixed = TRUE)) {
    fence <- paste0(fence, "`")
  }

  # 3. The frame around the fenced text.
  paste0("::: {.cell-output .cell-output-stdout}\n\n",
         fence, "\n",
         text,
         fence, "\n\n\n:::\n\n")
}

# The markdown Quarto writes for one figure of a chunk.
# Input:  figure_file   - a PNG written by replay_step_figures();
#         display_width - its width in the HTML, in pixels (from
#                         show_step_output());
#         raw           - TRUE for the title step only: the picture alone,
#                         without its box and with no newline after it, as
#                         Quarto writes a figure of an output: asis chunk.
# What it does: embeds the picture as a data URI (the picture written into the
# HTML itself as text, "data:image/png;base64,...", so the report is one
# file) with knitr::image_uri(), byte for byte as Quarto's embed-resources
# does for a chunk's figure, and, unless raw, puts it in Quarto's figure box.
# Output: one string. Used by show_step_output().
figure_box_markup <- function(figure_file, display_width, raw = FALSE) {
  picture_uri <- knitr::image_uri(figure_file)
  picture <- paste0("![](", picture_uri, "){width=", display_width, "}")
  if (raw) {
    return(picture)
  }
  paste0("::: {.cell-output-display}\n", picture, "\n:::\n\n")
}
