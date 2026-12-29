# Runner fidelity test: a report rendered from the step runner's saved output
# must be the same HTML file, byte for byte, as the one Quarto makes when it
# runs the same code itself. Plain script, no framework.
#
# Why: a report is made in two halves. scripts/tabflux_run_level.R runs the 19
# step files in one R process and saves what each one printed and drew in the
# run folder (run_level(), R/tabflux_runner_helpers.R); then Quarto renders
# the report template (analysis/tabflux.qmd), whose chunks compute nothing:
# after a hidden setup chunk, each lays out one step's saved output with
# show_step_output(). The reference is a plain render that runs the same code
# as notebook chunks, which is how TabFlux 1.6.0 and earlier made every report
# ("the old way" in the PASS lines; the runner plus the report template are
# "the new way"). To match it, the runner reproduces what happens in a render:
# how printed text is cut into boxes, how figures are drawn, sized and
# embedded, which options R has, how Python's print() output is caught. Those
# details belong to knitr, evaluate (the package knitr runs code with),
# reticulate, cli and Quarto, and a new image can bring new versions of any of
# them. tests/test_runner_helpers.R checks the runner's rules one by one; this
# test checks the end result.
#
# What it does (sections 1 to 4 below):
#   1. Builds a toy TabFlux in a temporary folder: the runner, 19 toy step
#      files, and two documents made from the real report template: the
#      template itself and a notebook version with the toy code in its chunks.
#   2. The old way: Quarto renders the notebook version.
#   3. The new way: the runner runs the toy step files, started as the
#      wrapper (scripts/run_multi_tax_levels.R) starts it, and Quarto renders
#      the report from the saved output.
#   4. Compares: the toy's output is in the report, neither HTML holds the toy
#      project's folder or an R temporary folder, and figures and HTML are the
#      same both ways, byte for byte.
#
# Run from the repository root (two Quarto renders and one runner run):
#   Rscript tests/test_runner_fidelity.R
# or in a published image (nothing to install):
#   docker run --rm -v "$PWD:/work" ghcr.io/ilivius/tabflux:1.7.0 Rscript tests/test_runner_fidelity.R
# CI (the checks GitHub runs on pull requests, on version tags and on pushes to
# main that change more than the documentation; .github/workflows/ci.yml)
# builds the image and runs every tests/test_*.R in it; a version's image is
# published only after they pass on the same commit.
# Output: a PASS line per check, then the run time. SKIP (exit status 0) when
# Quarto or the TabPFN Python named in TABPFN_PYTHON is missing (the image
# has both); in CI that is an error. A failed check stops the script with
# "FAILED: <check>"; a failed render or runner also prints the end of its
# log, a differing figure is named, and differing HTML prints its first
# differing lines. After an image update this means the runner no longer
# copies the new knitr, evaluate, reticulate, cli or Quarto exactly: fix
# R/tabflux_runner_helpers.R, not this test, before trusting reports made
# with that image. After an edit to analysis/tabflux.qmd it means the
# template asks for something the runner does not do (e.g. a chunk option
# that changes the figure size).

# tabflux_steps, the 19 step names in run order, from the runner's helpers.
source(file.path("R", "tabflux_runner_helpers.R"))
# Print "PASS: <label>", or stop with the one line "FAILED: <label>". The
# other test files stop through stopifnot(), whose message is R's own ("cond
# is not TRUE", or the condition itself); a plain label is easier to find in
# a CI log when the conditions are as long as here.
ok <- function(label, cond) {
  if (!isTRUE(cond)) {
    stop("FAILED: ", label, call. = FALSE)
  }
  cat("PASS:", label, "\n")
}
started <- Sys.time()   # for the run time printed on the last line


# ── What the test needs ───────────────────────────────────────────────────────

# Quarto for the two renders, and the TabPFN Python (named in TABPFN_PYTHON,
# which the Dockerfile sets) for the toy's Python prints. Without them the
# test is skipped, as other tests skip what their machine cannot run. In CI a
# missing tool is an error instead: .github/workflows/ci.yml sets
# TABFLUX_CI=1, and CI only looks at whether each test passed, so a skip there
# would switch this check off without anyone noticing.
quarto_bin <- unname(Sys.which("quarto"))
tabpfn_python <- Sys.getenv("TABPFN_PYTHON", unset = "")
if (!nzchar(quarto_bin) || !file.exists(tabpfn_python)) {
  if (identical(Sys.getenv("TABFLUX_CI"), "1")) {
    stop("Runner fidelity test: the Quarto CLI or the TabPFN Python named in ",
         "TABPFN_PYTHON is missing, and in CI (TABFLUX_CI=1) this test must run.")
  }
  cat("SKIP: runner fidelity test (needs the Quarto CLI and the TabPFN Python",
      "named in TABPFN_PYTHON, as in the TabFlux image)\n")
  quit(save = "no", status = 0)
}


# ── The toy code, one piece per step ──────────────────────────────────────────

# Each piece becomes both a toy step file and the body of that step's chunk in
# the notebook version, so the two ways run exactly the same code. Together
# the pieces cover every kind of output the real report has: printed text and
# tables (some laid out by R's width option and the cli package), notes, the
# title block, figures, text and figures mixed, messages and warnings (which
# the report hides), awkward text, and Python's print() output. The comment
# above each piece says what it covers. Two pieces also do a job the runner
# and the report rely on, as the real steps do: step 03 defines save_dir (the
# run folder; the runner keeps every step's output in memory until it
# exists), and step 04 prints the YAML block that sets the report's title.
# Each piece is an R "raw string", r"---( ... )---": everything between the
# brackets is taken as it is, quotes and backslashes included, so a piece
# reads as it would in a step file.
toy_code <- list(
  # Nothing printed. Changes the working folder, as the real step 01 does; the
  # change must end with the step (step 02 prints which folder it is in).
  "01_project_setup" = r"---(
toy_root <- normalizePath("..")
setwd(toy_root)
)---",

  # Sources the helpers later steps use (report_note(), report_warning()),
  # loads ggplot2 silently, prints three cat() lines, each its own
  # expression. Then TabPFN's set-up, cut down from the real step 02 and, as
  # there, inside one if-block: a message, use_python() (which ties reticulate
  # to the TabPFN Python), py_config() (which starts Python), the import
  # check, then four lines printed from Python: the versions of Python,
  # numpy, tabpfn and the TabPFN model, without paths, as the real step 02
  # prints them.
  "02_methods_and_libraries" = r"---(
source(file.path("..", "R", "tabflux_config_helpers.R"))
suppressPackageStartupMessages(library(ggplot2))
cat("first cat, its own expression\n")
cat("second cat, its own expression\n")
cat("working folder is back in:", basename(getwd()), "\n")
TABPFN_PYTHON <- Sys.getenv("TABPFN_PYTHON")
needs_tabpfn <- TRUE
if (needs_tabpfn) {
  message("TabPFN: a message before the binding, as in step 02")
  if (reticulate::py_available(initialize = FALSE)) {
    stop("reticulate is already initialized")
  }
  reticulate::use_python(TABPFN_PYTHON, required = TRUE)
  py_cfg <- reticulate::py_config()
  import_error <- tryCatch({
    reticulate::py_run_string("import ssl, tabpfn, torch, sklearn")
    NULL
  }, error = function(e) {
    e
  })
  if (inherits(import_error, "error")) {
    stop("import check failed: ", conditionMessage(import_error))
  }
  reticulate::py_run_string("
import platform
import numpy
import tabpfn
from tabpfn.settings import settings
print('Python:', platform.python_version())
print('numpy:', numpy.__version__)
print('tabpfn package:', tabpfn.__version__)
print('model version:', settings.tabpfn.model_version)
")
}
)---",

  # Makes the run folder (save_dir) and names it by its name only, as the
  # real step 03 does; then a note and a warning line through the config
  # helpers, and a named vector printed by leaving it alone on a line (R's
  # "autoprint"). Also sets the random seed that the jittered points of step
  # 10 and the numbers of step 12 use.
  "03_set_parameters" = r"---(
save_dir <- normalizePath(file.path("..", "out", "run_toy"), mustWork = FALSE)
dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
report_note("Created new directory: ", basename(save_dir))
set.seed(42)
report_note("A note from report_note(): ", 3, " things happened.")
report_warning("A warning from report_warning().")
scores <- c(alpha = 0.91, beta = 0.5, gamma = 12)
scores
)---",

  # The title block: a YAML block printed as it is (the chunk has
  # `output: asis`, and its call in the report has raw = TRUE), with quotes
  # and a non-ASCII character in it. The author comes twice, as the real
  # step 04 prints it: "author:" for the HTML metadata, and the "authors:"
  # list, the only form Quarto shows on the page from a chunk's output.
  # Keep these author lines the same as the real step's: test_config_helpers.R
  # (section 8) checks that the real step 04 prints exactly these lines.
  "04_report_title" = r"---(
yaml_quote <- function(x) paste0('"', gsub('"', '\\"', x, fixed = TRUE), '"')
report_title <- "Predicting \"health\" from genus-level profiles"
report_subtitle <- sprintf("%s · run %s", "toy_dataset", "v1")
cat("---\n",
    "title: ", yaml_quote(report_title), "\n",
    "subtitle: ", yaml_quote(report_subtitle), "\n",
    "author: ", yaml_quote("A. Tester"), "\n",
    "authors:\n  - name: ", yaml_quote("A. Tester"), "\n",
    "---\n", sep = "")
)---",

  # print() of a list and of a data frame.
  "05_import_data" = r"---(
print(list(a = 1, b = "x"))
print(data.frame(sample = c("s1", "s2", "s3"), reads = c(1200L, 35L, 98000L), group = c("A", "B", "A")))
)---",

  # Runs of backticks in the text: the fence (the line of backticks that opens
  # and closes a text box) must be longer than any run of backticks inside
  # it, as knitr makes it.
  "06_preprocess_data" = r"---(
cat("a run of three backticks: ``` inside the text\n")
cat("a run of four: ```` and of three: ```\n")
cat("```\nstarts with a fence line\n```\n")
)---",

  # A message and a warning in the middle of printed text, within one
  # expression: the report hides both (the chunks say message = FALSE and
  # warning = FALSE), and the text around them must be cut as knitr cuts it.
  "07_inspect_data" = r"---(
{
  cat("before the message\n")
  message("a message in the middle")
  cat("after the message\n")
}
{
  cat("before the warning\n")
  warning("a warning in the middle")
  cat("after the warning\n")
}
)---",

  # A ggplot shown by leaving it alone on a line.
  "08_normalize_abundances" = r"---(
toy_df <- data.frame(x = 1:10, y = (1:10)^2, g = rep(c("a", "b"), 5))
p_bare <- ggplot(toy_df, aes(x, y, colour = g)) + geom_point(size = 3) + labs(title = "A bare ggplot")
p_bare
)---",

  # print() of a ggplot, text between two figures, and a base R plot (no real
  # step draws one).
  "09_define_task" = r"---(
p_print <- ggplot(toy_df, aes(g, y)) + geom_boxplot() + labs(title = "print() of a ggplot")
print(p_print)
cat("text between two figures\n")
plot(toy_df$x, toy_df$y, main = "A base plot", pch = 19)
)---",

  # Two figures printed inside one loop, so within one expression; the
  # jittered points use random numbers.
  "10_prepare_modeling_inputs" = r"---(
for (i in 1:2) {
  p_loop <- ggplot(toy_df, aes(x, y + i)) + geom_jitter(width = 0.3) + labs(title = paste("Loop figure", i))
  print(p_loop)
}
)---",

  # Two ggplots combined into one figure by patchwork (a TabFlux dependency,
  # attached by the real step 02).
  "11_feature_selection" = r"---(
combined <- patchwork::wrap_plots(p_bare, p_print, ncol = 2)
print(combined)
)---",

  # Text printed by a loop, then random numbers: the same both ways only if
  # every earlier step drew the same random numbers both ways.
  "12_inspect_selected_taxa" = r"---(
for (level in c("genus", "family", "order")) {
  cat("level:", level, "\n")
}
print(round(runif(3), 6))
)---",

  # Nothing visible: an invisible() value and an assignment.
  "13_train_models" = r"---(
invisible(5)
hidden_value <- 7
)---",

  # Code that starts with comment lines; then Python prints, Python having
  # been started in step 02: one on its own, one in the middle of R's printed
  # text within one expression.
  "14_benchmark" = r"---(
# This chunk starts with comment lines.
# A second comment line.
cat("after two comment lines\n")
reticulate::py_run_string("print('from python')")
{
  cat("R before\n")
  reticulate::py_run_string("print('python in the middle')")
  cat("R after\n")
}
)---",

  # Text without a final newline, with leading newlines, a trailing space,
  # several newlines in a row and leading spaces (which Markdown would read as
  # a code block if the text box did not protect them).
  "15_prediction" = r"---(
cat("no newline at the end")
cat("\nleading newline and trailing space ")
cat("ends in three newlines\n\n\n")
cat("two blank lines then an indented line\n\n\n    indented by four\n")
cat("\n\n\n    starts with blank lines and an indent\n")
)---",

  # Non-ASCII letters, and text that looks like HTML.
  "16_performance_comparison" = r"---(
cat("Non-ASCII: Shannon – µ ± σ · café × 2\n")
cat("HTML-like: <b>bold?</b> & \"quotes\" 'single'\n")
)---",

  # print() of a summary and of a matrix, and str(). Then the kinds of object
  # the real steps print whose layout depends on R's width option and on the
  # cli package (rule lines, symbols, colours): an mlr3pipelines graph (a cli
  # rule over a data.table, as in step 10), a paradox search space and a
  # data.table with a list column (as in steps 11, 13 and 14), and a tibble
  # too wide for the line, so some of its columns move to its footer (as in
  # steps 14 and 17). Names and numbers are made up.
  "17_save_metrics" = r"---(
print(summary(c(1.5, 2, 10, 33.3)))
print(matrix(1:6, nrow = 2))
str(list(n = 3L, label = "x", values = c(0.1, 0.2)))
toy_graph <- mlr3pipelines::concat_graphs(mlr3pipelines::po("removeconstants"),
                                          mlr3pipelines::po("scale"))
print(toy_graph)
toy_space <- paradox::ps(num.trees = paradox::p_int(100, 1000), mtry.ratio = paradox::p_dbl(0.1, 1))
print(toy_space)
toy_table <- data.table::data.table(features = list(sprintf("taxon_%02d", 1:12)), score = 0.5)
print(toy_table)
toy_tibble <- tibble::tibble(level = "genus", split = "train_benchmark", target = "class",
                             n_samples = 100L, n_features = 20L,
                             method = c("learner_a", "learner_b"),
                             accuracy = c(0.5, 0.6), `balanced accuracy` = c(0.5, 0.6),
                             logloss = c(0.7, 0.6), auc = c(0.5, 0.6), `pr auc` = c(0.5, 0.6))
print(toy_tibble)
)---",

  # Only a message and a warning (both hidden), then a figure whose drawing
  # itself warns (ggplot2 drops the rows with missing values).
  "18_external_test" = r"---(
message("only a message here")
warning("only a warning here")
na_df <- data.frame(x = c(1, 2, NA, 4), y = c(1, NA, 3, 4))
ggplot(na_df, aes(x, y)) + geom_point() + labs(title = "Points with missing values")
)---",

  # A figure for the report, then a figure written to its own file by
  # ggsave(), which must not appear in the report.
  "19_feature_importance" = r"---(
cat("before a figure saved on its own device\n")
print(p_bare)
ggsave(tempfile(fileext = ".png"), p_print, width = 4, height = 3, dpi = 72)
cat("after ggsave\n")
)---"
)
# A step added to or renamed in tabflux_steps needs its own piece above.
ok("one piece of toy code per step, in run order", identical(names(toy_code), tabflux_steps))


# ── 1. The toy project and its two documents, made from the real report ──────

# Both documents are made from the real report template rather than from a
# separate toy document, so the test also covers the template's front matter
# (the YAML header at its top), chunk options and setup chunk: a change there
# that the runner cannot follow fails here.
#   report/tabflux.qmd    the report template, with trailing spaces dropped
#                         and a fixed date (both explained below);
#   analysis/tabflux.qmd  the notebook version: no setup chunk, and each
#                         step's toy code in place of its show_step_output()
#                         call. It sits in analysis/, where the runner also
#                         runs the steps, so the toy code finds the same
#                         relative paths both ways.

# lines[from:to], or nothing when from is past to. (R's from:to counts
# backwards when from > to, which would copy lines twice.)
lines_from_to <- function(lines, from, to) {
  if (from > to) {
    return(character())
  }
  lines[from:to]
}

# Where one step's chunk sits in a document: the line numbers of its opening
# line ("```{r ..."), of the step's show_step_output() call and of its
# closing line ("```"). Stops when the template does not call
# show_step_output() exactly once for the step.
find_step_chunk <- function(lines, step) {
  call_line <- grep(paste0('show_step_output(run_dir, "', step, '"'), lines, fixed = TRUE)
  if (length(call_line) != 1) {
    stop("FAILED: analysis/tabflux.qmd should call show_step_output() once for step ",
         step, ", but has ", length(call_line), " such calls", call. = FALSE)
  }
  chunk_openings <- grep("^```\\{r", lines)
  chunk_closings <- which(lines == "```")
  list(open = max(chunk_openings[chunk_openings < call_line]),
       call = call_line,
       close = min(chunk_closings[chunk_closings > call_line]))
}

# Trailing spaces are dropped from every line. Quarto ignores them, but the
# exact line comparisons below (chunk ends, `output: asis`, the setup chunk)
# would not, and would fail with a misleading HTML difference. Both documents
# get the trimmed lines, so this hides nothing the runner does.
report_lines <- readLines(file.path("analysis", "tabflux.qmd"), warn = FALSE)
report_lines <- trimws(report_lines, which = "right")

# The front matter (the lines between the first two "---" lines) says
# `date: today`, which Quarto fills in at render time. The two renders run
# seconds apart, but seconds that straddle midnight would give the two reports
# different dates; a fixed date removes that chance. Quarto writes the date
# itself, the same way whichever way the chunks were filled, so this hides
# nothing the runner does.
front_matter_end <- which(report_lines == "---")[2]
date_line <- grep("^date:", report_lines[seq_len(front_matter_end)])
report_lines[date_line] <- "date: 2026-01-01"

# The hidden setup chunk finds the helpers and the run folder for the report;
# the notebook version has no use for it. It ends at the first "```" line
# after its opening line.
setup_start <- which(report_lines == "```{r reader setup, include = FALSE}")
ok("the report has its hidden setup chunk", length(setup_start) == 1)
closing_lines <- which(report_lines == "```")
setup_end <- min(closing_lines[closing_lines > setup_start])
notebook_source <- report_lines[-(setup_start:setup_end)]

# The toy project's folders, in a temporary folder that R deletes when this
# script ends: R/ and scripts/ for the copied runner files, scripts/steps/
# for the toy step files, analysis/ for the notebook version, report/ for the
# report template.
toy_project <- tempfile("runner_fidelity_")
for (folder in c("R", file.path("scripts", "steps"), "analysis", "report")) {
  dir.create(file.path(toy_project, folder), recursive = TRUE)
}
toy_project <- normalizePath(toy_project)

# Build the notebook version chunk by chunk, and write each toy step file.
# Every line outside the steps' chunks (front matter, headings, prose) is
# copied as it is. Each step's chunk keeps its opening line and its option
# lines, and gets the toy code in place of its comment and show_step_output()
# call. One option line goes: the report's chunks have `#| output: asis`
# because show_step_output() writes Quarto markup that must reach the page
# untouched, while the toy code prints plain text for knitr to lay out. The
# title chunk keeps it (its call has raw = TRUE): its code prints a YAML
# block that must reach the page as it is. The notebook version's chunks
# then have the same options as those of the TabFlux 1.6.0 notebook.
notebook_lines <- character()
next_line <- 1   # first line of notebook_source not yet copied
for (step in tabflux_steps) {
  chunk <- find_step_chunk(notebook_source, step)
  chunk_header <- notebook_source[chunk$open]
  option_lines <- grep("^#\\|", lines_from_to(notebook_source, chunk$open + 1, chunk$call - 1),
                       value = TRUE)
  is_title_chunk <- grepl("raw = TRUE", notebook_source[chunk$call], fixed = TRUE)
  if (!is_title_chunk) {
    option_lines <- option_lines[option_lines != "#| output: asis"]
  }

  # The piece of toy code as lines, without the line breaks right after
  # r"---( and right before )---".
  piece <- toy_code[[step]]
  piece <- sub("^\n+", "", piece)
  piece <- sub("\n+$", "", piece)
  code_lines <- strsplit(piece, "\n", fixed = TRUE)[[1]]

  # The lines between the previous chunk and this one (headings, prose), then
  # the rebuilt chunk.
  prose_before <- lines_from_to(notebook_source, next_line, chunk$open - 1)
  notebook_lines <- c(notebook_lines, prose_before,
                      chunk_header, option_lines, code_lines, "```")
  next_line <- chunk$close + 1

  # The toy step file: a line naming this test, then the toy code between a
  # start and an end marker line, like those that frame the code of a real
  # step file. The start line names the chunk's label ("setting wd" in
  # ```{r setting wd, echo = FALSE, ...}). The runner does not look for these
  # lines: it runs the whole file, and to R all three are comments.
  chunk_label <- sub("^```\\{r ([^,}]+).*$", "\\1", chunk_header)
  writeLines(c("# Toy step written by tests/test_runner_fidelity.R.",
               paste0('# ---- Step code (moved from the notebook chunk "', chunk_label, '") ----'),
               code_lines,
               "# ---- End of step code ----"),
             file.path(toy_project, "scripts", "steps", paste0(step, ".R")))
}
# The lines after the last step's chunk.
prose_after <- lines_from_to(notebook_source, next_line, length(notebook_source))
notebook_lines <- c(notebook_lines, prose_after)
writeLines(notebook_lines, file.path(toy_project, "analysis", "tabflux.qmd"))
writeLines(report_lines, file.path(toy_project, "report", "tabflux.qmd"))

# Copy the runner (R/tabflux_runner_helpers.R), its entry point (the script
# that starts it, scripts/tabflux_run_level.R) and R/tabflux_config_helpers.R
# (which the entry point loads for the runner, and toy step 02 sources for
# report_note() and report_warning()), so the toy project is a small TabFlux
# of its own: the entry point takes the folder above its own scripts/ as the
# project root (if both R/ files are there too) and runs the toy step files
# in <toy project>/scripts/steps/; the report's setup chunk loads the runner
# from the folder above report/. file.copy() returns TRUE for each file it
# copied.
copied <- c(file.copy(file.path("R", c("tabflux_runner_helpers.R", "tabflux_config_helpers.R")),
                      file.path(toy_project, "R")),
            file.copy(file.path("scripts", "tabflux_run_level.R"),
                      file.path(toy_project, "scripts")))
ok("the runner, its entry point and the config helpers are copied into the toy project",
   all(copied))


# ── Small helpers for the renders and the runner ─────────────────────────────

# Run a program from inside a folder, with everything it prints (output and
# messages) going to a log file, and return its exit status (0 = success).
# env adds environment variables for this program only, as "NAME=value".
# Used for the two Quarto renders and the runner.
run_in_folder <- function(folder, program, arguments, log_file, env = character()) {
  previous_folder <- setwd(folder)
  on.exit(setwd(previous_folder))
  system2(program, arguments, stdout = log_file, stderr = log_file, env = env)
}

# Print the last lines of a log, to show why a render or the runner failed.
show_log_end <- function(log_file, n = 40) {
  cat("--- last lines of", basename(log_file), "---\n")
  cat(tail(readLines(log_file, warn = FALSE), n), sep = "\n")
}


# ── 2. The old way: Quarto runs the toy code as notebook chunks ───────────────

# Quarto runs the toy code chunk by chunk through knitr, in analysis/, and
# writes analysis/tabflux.html.
notebook_log <- file.path(toy_project, "notebook_render.log")
notebook_html <- file.path(toy_project, "analysis", "tabflux.html")
status <- run_in_folder(file.path(toy_project, "analysis"), quarto_bin,
                        c("render", "tabflux.qmd"), notebook_log)
notebook_ok <- status == 0 && file.exists(notebook_html)
if (!notebook_ok) {
  show_log_end(notebook_log)
}
ok("Quarto rendered the notebook version (the old way)", notebook_ok)

# Toy step 03 made the run folder during that render; remove it, so the runner
# starts as on a fresh run.
unlink(file.path(toy_project, "out"), recursive = TRUE)


# ── 3. The new way: the runner runs the step files, Quarto lays out the output ─

# TABFLUX_RUN_DIR names the run folder toy step 03 makes, as the wrapper names
# it for each taxonomic level: the runner checks that the steps made this very
# folder, and the report's setup chunk reads the saved output from it.
run_dir <- file.path(toy_project, "out", "run_toy")
run_dir_variable <- paste0("TABFLUX_RUN_DIR=", shQuote(run_dir))

# The runner is started from analysis/, as the wrapper starts it, and on a
# terminal 150 columns wide. The wrapper hands its own console to the runner,
# so a run started from a terminal gives the runner that terminal, and
# packages such as cli then size their output to it; a render never has one,
# and the report must not depend on it. The terminal here is a
# pseudo-terminal (one the system simulates), made by the program script
# from util-linux, which the TabFlux image has: script -q (quiet) -e (end
# with the runner's exit status) -c "<command>" runs the command on it, and
# /dev/null is the file where script would otherwise save a copy of all it
# shows. TERM names a colour terminal, as most are. On a machine without
# util-linux's script (macOS has a different one), the runner is started
# without a terminal and this case is not checked.
runner_log <- file.path(toy_project, "runner.log")
rscript <- file.path(R.home("bin"), "Rscript")
entry_point <- shQuote(file.path(toy_project, "scripts", "tabflux_run_level.R"))
on_terminal <- Sys.info()[["sysname"]] == "Linux" && nzchar(Sys.which("script"))
if (on_terminal) {
  terminal_command <- paste("stty cols 150 rows 40; TERM=xterm-256color",
                            shQuote(rscript), entry_point)
  status <- run_in_folder(file.path(toy_project, "analysis"), "script",
                          c("-qec", shQuote(terminal_command), "/dev/null"),
                          runner_log, env = run_dir_variable)
} else {
  cat("NOTE: util-linux's script is not available, so the runner runs without",
      "a terminal and the terminal case is not checked here\n")
  status <- run_in_folder(file.path(toy_project, "analysis"), rscript, entry_point,
                          runner_log, env = run_dir_variable)
}
# The runner passed when it exited with status 0, saved report_parts/<step>/
# for each of the 19 steps, and saved no other folder in report_parts/.
saved_steps <- list.dirs(file.path(run_dir, "report_parts"), full.names = FALSE, recursive = FALSE)
runner_ok <- status == 0 && setequal(saved_steps, tabflux_steps)
if (!runner_ok) {
  show_log_end(runner_log)
}
ok(paste0("scripts/tabflux_run_level.R ran the 19 toy steps",
          if (on_terminal) " on a 150-column terminal" else "",
          " and saved each one's output"),
   runner_ok)

# Quarto renders the report template, which lays out the saved output of the
# run folder named in TABFLUX_RUN_DIR, as after a real run.
report_log <- file.path(toy_project, "report_render.log")
report_html <- file.path(toy_project, "report", "tabflux.html")
status <- run_in_folder(file.path(toy_project, "report"), quarto_bin,
                        c("render", "tabflux.qmd"), report_log, env = run_dir_variable)
report_ok <- status == 0 && file.exists(report_html)
if (!report_ok) {
  show_log_end(report_log)
}
ok("Quarto rendered the report from the saved output (the new way)", report_ok)


# ── 4. Compare the two results ────────────────────────────────────────────────

# A whole file as raw bytes, for the byte-for-byte comparisons below.
read_bytes <- function(path) readBin(path, "raw", file.size(path))
notebook_bytes <- read_bytes(notebook_html)
report_bytes <- read_bytes(report_html)
# The same two files as text, for the searches below.
notebook_text <- rawToChar(notebook_bytes)
report_text <- rawToChar(report_bytes)

# The toy's output must be in the report. Two reports that had both lost it
# (for example if Python's print() output stopped reaching the page in a new
# image) would otherwise pass by being equal.
toy_markers <- c(
  "second cat, its own expression",   # printed text (step 02)
  "tabpfn package:",                  # Python print in TabPFN's set-up (step 02)
  "Created new directory: run_toy",   # the run folder, by its name (step 03)
  "things happened",                  # a note from report_note() (step 03)
  "<title>Predicting",                # the YAML block (step 04) read as the page title
  'quarto-title-meta-heading">Author<', # its author shown on the page, not only in the metadata
  "after the warning",                # text after a hidden warning (step 07)
  "python in the middle"              # Python print amid R's printed text (step 14)
)
marker_found <- logical(length(toy_markers))
for (i in seq_along(toy_markers)) {
  marker_found[i] <- grepl(toy_markers[i], report_text, fixed = TRUE)
}
if (!all(marker_found)) {
  cat("Not in the report:", paste0("\n  ", toy_markers[!marker_found]), "\n")
}
ok("the toy's printed text, note, title, author and Python prints are in the report", all(marker_found))

# No full path in either report: neither the toy project's folder nor any R
# temporary folder (named Rtmp... on Linux and macOS; the toy project sits in
# the one of this R process, and the runner and the two renders make their
# own). A report is meant to be shared, and a path of the machine it ran on
# means nothing to its reader. The toy steps name the run folder by its name
# and print the Python versions without paths, as the real steps 02 and 03
# do, so a path found here was added by the runner, the report template or
# Quarto.
temporary_folders <- file.path(dirname(tempdir()), "Rtmp")
path_in_notebook_html <- grepl(toy_project, notebook_text, fixed = TRUE) ||
  grepl(temporary_folders, notebook_text, fixed = TRUE)
path_in_report_html <- grepl(toy_project, report_text, fixed = TRUE) ||
  grepl(temporary_folders, report_text, fixed = TRUE)
ok("neither report holds the toy project's folder or an R temporary folder",
   !path_in_notebook_html && !path_in_report_html)

# The figures. The notebook render embeds each figure in its HTML as a data
# URI: the PNG file written into the HTML as text, "data:image/png;base64,...".
# Each is turned back into the PNG file's bytes and set against the figure
# files the runner saved (report_parts/<step>/fig_NN.png; sorted by path, so
# in step order). The toy draws 8: one in step 08, two in 09, two in 10, one
# each in 11, 18 and 19 (the file ggsave() writes in step 19 is not a report
# figure).
expected_figures <- 8
# Every "data:image/png;base64,..." text in the notebook HTML, top to bottom.
png_uri_pattern <- "data:image/png;base64,[A-Za-z0-9+/=]+"
png_uris <- regmatches(notebook_text, gregexpr(png_uri_pattern, notebook_text))[[1]]
# Without the "data:image/png;base64," prefix, each is the PNG file as text;
# base64_dec() turns that text back into the file's bytes.
png_texts <- sub("data:image/png;base64,", "", png_uris, fixed = TRUE)
notebook_figures <- list()
for (i in seq_along(png_texts)) {
  notebook_figures[[i]] <- jsonlite::base64_dec(png_texts[i])
}
runner_figure_files <- sort(list.files(file.path(run_dir, "report_parts"),
                                       pattern = "^fig_[0-9]+[.]png$",
                                       recursive = TRUE, full.names = TRUE))
cat("Figures: notebook render", length(notebook_figures), "| runner files",
    length(runner_figure_files), "| expected", expected_figures, "\n")
ok("the notebook render and the runner both have the 8 toy figures",
   length(notebook_figures) == expected_figures && length(runner_figure_files) == expected_figures)

# Compare each embedded figure with the runner's file in the same position,
# byte for byte, and name any that differs.
figure_same <- logical(expected_figures)
for (i in seq_len(expected_figures)) {
  figure_same[i] <- identical(notebook_figures[[i]], read_bytes(runner_figure_files[i]))
  if (!figure_same[i]) {
    cat("Figure differs:", sub(".*report_parts/", "", runner_figure_files[i]), "\n")
  }
}
ok("every figure is the same PNG file, byte for byte, both ways", all(figure_same))

# The whole HTML files. When they differ, print where: a few lines before and
# after the first difference, from each file, with the pictures shortened to
# "<...>" and each line cut at 300 characters so the log stays readable.
show_first_difference <- function(old_text, new_text) {
  shorten <- function(text) {
    gsub(png_uri_pattern, "data:image/png;base64,<...>", text)
  }
  old_lines <- strsplit(shorten(old_text), "\n", fixed = TRUE)[[1]]
  new_lines <- strsplit(shorten(new_text), "\n", fixed = TRUE)[[1]]
  common <- min(length(old_lines), length(new_lines))
  first <- which(old_lines[seq_len(common)] != new_lines[seq_len(common)])[1]
  if (is.na(first)) {
    first <- common + 1   # one file is the other plus more lines at the end
  }
  from <- max(1, first - 5)
  cat("The two HTML files first differ at line", first, "\n")
  cat("--- notebook render (old way):\n")
  cat(substr(lines_from_to(old_lines, from, min(length(old_lines), first + 8)), 1, 300), sep = "\n")
  cat("--- report render (new way):\n")
  cat(substr(lines_from_to(new_lines, from, min(length(new_lines), first + 8)), 1, 300), sep = "\n")
}

# The final check: the two HTML files, byte for byte.
html_same <- identical(notebook_bytes, report_bytes)
if (!html_same) {
  show_first_difference(notebook_text, report_text)
}
ok(sprintf("the two HTML files are identical, byte for byte (%d bytes)", length(report_bytes)),
   html_same)

cat(sprintf("\nAll runner fidelity checks passed (%.0f seconds).\n",
            as.numeric(difftime(Sys.time(), started, units = "secs"))))
