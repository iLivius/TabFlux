# =============================================================================
# Tests for the cross-level summaries and the multi-level wrapper
# (R/tabflux_summary_helpers.R, scripts/run_multi_tax_levels.R)
# =============================================================================
# Why: scripts/run_multi_tax_levels.R runs TabFlux once per taxonomic level
#   and stacks the results. Users compare levels with its wide table and
#   per-group figure, and find each level's full outputs through the run
#   manifest (multi_tax_run_manifest.csv: each level's run folder, metrics
#   file and report); step 14 draws each run's own per-group figure with the
#   same label and chance-line helpers. A wrong cell, chance line or path
#   would not stop a run; it would only give a wrong reading. Sections (plain
#   script, no test framework):
#   1. pivot_lodo_metrics_wide(): the wide held-out group x rank table;
#   2. plot_lodo_metrics_by_level(): the wrapper's per-group figure;
#   3. shorten_heldout_label(): readable labels for multi-group folds;
#   4. lodo_chance_level(): the figures' chance line, 1 / number of classes;
#   5. save_report_figure() (R/tabflux_figure_helpers.R): PNG + SVG copies;
#   6. the wrapper itself, run on a throw-away project with dummy steps
#      (eighteen cases, listed in its section), including its lock on each
#      run folder, the clean-up of the cross-level folder before a rerun
#      writes into it, the outcome file and the option --check;
#   7. fold_design_sentence(): the figures' subtitle names only what ran;
#   8. one group held out in several folds: one label and one row per fold;
#   9. levels that drew different folds: rows join only the same groups
#      (match_folds_across_levels()).
#   Sections 1-4 and 7-9 test R/tabflux_summary_helpers.R.
# Run from the repository root:
#   Rscript tests/test_summary_helpers.R
# or in the image, on this repository: -v makes it appear at /work, the
# image's working folder, in place of the image's own copy of the code
# (without -v, the test runs on the code built into the image):
#   docker run --rm -v "$PWD:/work" ghcr.io/ilivius/tabflux:1.7.0 \
#     Rscript tests/test_summary_helpers.R
# Result: one "PASS: <check>" line per check, then "All summary-helper tests
#   passed." A failed check stops the script with an R error (exit status 1);
#   it is the check after the last PASS line.
# Needs: ggplot2; svglite for the SVG check (left out without it). Section 6
#   also needs the Quarto CLI and the packages yaml, evaluate and knitr (all
#   in the image); without one it prints "SKIP: wrapper test ..." and still
#   ends with "All summary-helper tests passed." (exit status 0), so look for
#   a SKIP line. In CI (TABFLUX_CI=1) a missing one is an error instead.
#   Its cases 10-11 test write permissions and are skipped (SKIP line) when
#   the test runs as root, the image's default user: add --user to test them.
#   Its case 15 needs the command setsid (part of Linux).
# Its files go to temporary folders, never into the repository.
# =============================================================================

# report_note(), which save_report_figure() (section 5) calls when it can
# write neither the PNG nor the SVG.
source(file.path("R", "tabflux_config_helpers.R"))
# The functions of sections 1-4 and 7-9.
source(file.path("R", "tabflux_summary_helpers.R"))
# ok(): one check. Prints "PASS: <label>" when `cond` is TRUE, otherwise stops
# the script with an error.
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

# ── 1. pivot_lodo_metrics_wide(): the wide group x rank table ────────────────
# The wrapper stacks every level's metrics/lodo_metrics.csv (step 14: scores
# per held-out group) into one long table, and pivot_lodo_metrics_wide()
# turns it into lodo_metrics_all_tax_levels_wide.csv: one block per method x
# metric, held-out groups down the rows, ranks across the columns, a "mean"
# row last.
# Toy long table with the columns the helpers need: 2 ranks x 2 methods x
# 3 sites, random but fixed scores (set.seed(1)), rows shuffled, and one row
# removed (TabPFN, family, siteC: both its scores). The pivot must match rows
# by group name, so those two cells are NA, not another site's score.
long <- expand.grid(tax_level = c("genus", "family"), method = c("TabPFN", "Random Forest"),
                    heldout_dataset = c("siteA", "siteB", "siteC"), stringsAsFactors = FALSE)
long$n_test <- c(siteA = 10L, siteB = 20L, siteC = 30L)[long$heldout_dataset]
set.seed(1)
long$`balanced accuracy` <- round(runif(nrow(long), 0.4, 1), 4)
long$auc <- round(runif(nrow(long), 0.4, 1), 4)
long <- long[sample(nrow(long)), ]              # row order must not matter
long <- long[!(long$tax_level == "family" & long$heldout_dataset == "siteC" & long$method == "TabPFN"), ]  # one hole

wide <- pivot_lodo_metrics_wide(long, level_order = c("family", "genus"))
ok("one block per method x metric, sites + mean row each",
   nrow(wide) == 2 * 2 * (3 + 1))
ok("rank columns follow level_order, after the four id columns",
   identical(names(wide), c("method", "metric", "heldout_dataset", "n_test", "family", "genus")))
tab_row <- wide[wide$method == "TabPFN" & wide$metric == "auc" & wide$heldout_dataset == "siteB", ]
ok("a cell holds the right site x rank x method value",
   tab_row$genus == long$auc[long$method == "TabPFN" & long$tax_level == "genus" & long$heldout_dataset == "siteB"])
mean_row <- wide[wide$method == "TabPFN" & wide$metric == "auc" & wide$heldout_dataset == "mean", ]
ok("mean row = average over sites", isTRUE(all.equal(
  mean_row$genus, round(mean(long$auc[long$method == "TabPFN" & long$tax_level == "genus"]), 4))))
ok("a site missing at one rank gives NA, and the mean skips it",
   is.na(wide$family[wide$method == "TabPFN" & wide$metric == "auc" & wide$heldout_dataset == "siteC"]) &&
     !is.na(mean_row$family))
ok("n_test carried per site", all(wide$n_test[wide$heldout_dataset == "siteC"] == 30L))
ok("a metric absent from the table is skipped",
   nrow(pivot_lodo_metrics_wide(long, c("family", "genus"), metrics = c("auc", "pr auc"))) == 2 * (3 + 1))

# ── 2. plot_lodo_metrics_by_level(): the per-group figure ────────────────────
# Balanced accuracy per held-out group, one panel per rank. The subtitle says
# whether the scores are nested estimates (feature selection and tuning
# repeated inside every fold) or internal ones (both saw every group), so the
# saved figure cannot be misread on its own.
if (requireNamespace("ggplot2", quietly = TRUE)) {
  p_nested <- plot_lodo_metrics_by_level(long, c("family", "genus"), nested = TRUE)
  p_plain <- plot_lodo_metrics_by_level(long, c("family", "genus"), nested = FALSE)
  ok("figure is a ggplot with the nested subtitle", inherits(p_nested, "ggplot") && grepl("Nested", p_nested$labels$subtitle))
  ok("non-nested subtitle says so", grepl("Internal estimates", p_plain$labels$subtitle))
}

# ── 3. shorten_heldout_label(): readable labels for multi-group folds ────────
# Under LODO (leave-one-dataset-out) a fold holds out one group, and its name
# is a fine axis label. Under grouped cross-validation a fold holds out
# several, and its label lists them all, joined by ";" (on the cFMD category
# run, up to 12 dataset names and 180 characters), which pushes the figure
# off the canvas. So in the per-group figures (step 14, the wrapper) and the
# wide table, a label with more than one group or over 40 characters becomes
# "fold <i> (<k> groups)"; the long CSV files keep the full list.
long_lab <- paste(sprintf("Dataset_%02d_2020", 1:12), collapse = ";")
out <- shorten_heldout_label(c("siteA", long_lab), iteration = c(1, 2))
stopifnot(out[1] == "siteA", out[2] == "fold 2 (12 groups)")
cat("PASS: short labels pass through, concatenated ones become 'fold i (k groups)'\n")
stopifnot(identical(shorten_heldout_label(c("A", "B"), 1:2), c("A", "B")))
cat("PASS: a pure LODO table is left untouched\n")
stopifnot(shorten_heldout_label(strrep("x", 60), 3) == "fold 3 (1 groups)")
cat("PASS: one very long group name is shortened too\n")

# ── 4. lodo_chance_level(): 0.5 is only right for a binary target ────────────
# Balanced accuracy averages the per-class recalls, so random guessing scores
# 1 / number of classes. For the dotted chance line of the per-group figures
# (step 14, the wrapper), the function counts the classes named in the
# class_counts column ("a=10; b=5", one entry per fold).
stopifnot(lodo_chance_level(data.frame(class_counts = c("a=10; b=5", "a=8; b=7"))) == 0.5)
cat("PASS: two classes give chance 0.5\n")
seven <- paste(sprintf("c%d=%d", 1:7, 10:16), collapse = "; ")
stopifnot(abs(lodo_chance_level(data.frame(class_counts = rep(seven, 3))) - 1/7) < 1e-9)
cat("PASS: seven classes give chance 1/7, not 0.5\n")
# A fold whose test part missed a class still lists it with a zero count, so
# the class set stays complete across folds.
mixed <- data.frame(class_counts = c("a=10; b=0; c=3", "a=2; b=6; c=0"))
stopifnot(abs(lodo_chance_level(mixed) - 1/3) < 1e-9)
cat("PASS: classes absent from a fold still count towards the chance level\n")
stopifnot(lodo_chance_level(data.frame(x = 1)) == 0.5)
cat("PASS: a table without class_counts falls back to 0.5\n")

# ── 5. save_report_figure(): the presentation-quality copies ─────────────────
# save_report_figure() writes a second copy of a report figure into
# <run folder>/figures/, named after its `name` argument made file-safe
# ("my figure/name" -> my_figure_name): PNG (by default 10 x 6.5 inches,
# 300 dpi) and, when svglite is installed, SVG (for a figure that has to be
# scaled or edited). A toy plot is saved into a temporary folder that stands
# in for the run folder.
source(file.path("R", "tabflux_figure_helpers.R"))
fig_dir <- file.path(tempdir(), "figtest"); dir.create(fig_dir, showWarnings = FALSE)
pl <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) + ggplot2::geom_point()
out <- save_report_figure(pl, "my figure/name", fig_dir)
stopifnot(length(out) >= 1, all(file.exists(out)))
cat("PASS: save_report_figure writes its files\n")
stopifnot(dir.exists(file.path(fig_dir, "figures")))
cat("PASS: they land in a figures/ subfolder of the run\n")
stopifnot(all(grepl("my_figure_name", basename(out))))
cat("PASS: an unsafe file name is made safe\n")
if (requireNamespace("svglite", quietly = TRUE)) {
  stopifnot(any(grepl("\\.png$", out)), any(grepl("\\.svg$", out)))
  cat("PASS: both a raster and a vector copy are written\n")
}
stopifnot(identical(save_report_figure(NULL, "nothing", fig_dir), character(0)))
cat("PASS: a missing plot is a no-op, not an error\n")

# ── 6. The multi-level wrapper: output.dir, then the steps, then the report ──
# For each taxonomic level, scripts/run_multi_tax_levels.R writes a one-level
# temporary config, runs the 19 step files (scripts/tabflux_run_level.R, the
# computing) and, only when every step ran, renders the report with Quarto.
# No real analysis is needed to check this: the test builds throw-away
# projects whose step files are dummies, and runs the real wrapper and step
# runner on them. Cases:
#   1. a missing output.dir (relative, then absolute) is created; a report
#      template whose render fails gives "Child render failed";
#   2. a failing step gives "Child run failed", and no report;
#   3. an odd config file name gives a short, valid temporary config name;
#   4. a whole run writes a run manifest whose paths start from its folder;
#   5. a step runner killed from outside gives a message about memory;
#   6. a project folder with a space in its path runs and renders;
#   7. "" and "ASV" in one level list run the ASV level once;
#   8. the report is rendered from a private copy of the template;
#   9. a requested rank that names no feature stops before any level runs;
#  10. (not as root) unwritable leftovers of an earlier run stop the run
#      before any level runs;
#  11. (not as root) an old report owned by another user is replaced;
#  12. a run folder locked by another run stops a second run before step 01;
#      no run leaves its lock behind;
#  13. a run that shares the cross-level folder and report name with an
#      earlier one says so before it starts, and leaves none of the earlier
#      run's per-group tables;
#  14. every run adds one row to the outcome file, naming the part that
#      failed; a start stopped before the first level adds none;
#  15. a run stopped with Ctrl+C is recorded as stopped, not as failed;
#  16. --check runs steps 01 to 10 of every level and leaves nothing behind;
#  17. --check over an earlier run's results changes none of them;
#  18. --check stops on a failing step, and on another run's lock.
# Where a run did not produce what the next check looks for, the wrapper's
# console output is printed first, so its own message shows above the error.
# Needs the Quarto CLI and the packages yaml, evaluate and knitr (the step
# runner needs the last two); the end of this block handles a missing one.
wrapper_script <- file.path("scripts", "run_multi_tax_levels.R")
if (nzchar(Sys.which("quarto")) && file.exists(wrapper_script) &&
    requireNamespace("yaml", quietly = TRUE) &&
    requireNamespace("evaluate", quietly = TRUE) &&
    requireNamespace("knitr", quietly = TRUE)) {

  # tabflux_steps: the 19 step names in run order. The step runner runs
  # exactly these, so the throw-away project needs one dummy file per name.
  source(file.path("R", "tabflux_runner_helpers.R"))

  # Build a throw-away project in R's temporary folder and run the real
  # wrapper from its root, as a user would. output_dir_value = the config's
  # output.dir; fail_step = the dummy step that stops ("" = none; case 2);
  # fail_how = how it stops: "error" (an R error) or "kill" (the step runner
  # kills its own process with signal 9, as the system's out-of-memory killer
  # would; case 5); report_template = "broken.qmd" (render fails),
  # "report.qmd" (renders) or a template given in analysis_files;
  # config_name = the config's file name (case 3); write_metrics = dummy
  # step 17 writes the metrics tables (case 4); tax_level = the config's
  # dataset.tax_level; root_subfolder = a folder name inside the temporary
  # folder for the project root, e.g. one with a space (case 6);
  # analysis_files, input_files = extra files for analysis/ and input/, as a
  # list of file name = lines; input_settings = the config's input section;
  # write_lodo = dummy step 17 also writes the per-group table
  # lodo_metrics.csv, as step 14 does with dataset.group set (case 13);
  # target = dataset.target (case 13); root = the project of an earlier call,
  # to run again in it (cases 12 and 13; NULL = build a new one);
  # step_code = more lines at the end of dummy steps, as a list of step name =
  # lines (cases 14 to 17); wrapper_args = arguments after the template, e.g.
  # "--check" (cases 16 to 18); own_group = start the wrapper with setsid,
  # which keeps a Ctrl+C sent inside the run away from this test (case 15).
  # Returns the project root, the wrapper's exit status (NULL means 0,
  # success) and everything it printed.
  run_wrapper_with_output_dir <- function(output_dir_value, fail_step = "",
                                          fail_how = "error",
                                          report_template = "broken.qmd",
                                          config_name = "config.yaml",
                                          write_metrics = FALSE,
                                          tax_level = "",
                                          root_subfolder = "",
                                          analysis_files = list(),
                                          input_files = list(),
                                          input_settings = list(),
                                          write_lodo = FALSE,
                                          target = "",
                                          root = NULL,
                                          step_code = list(),
                                          wrapper_args = character(),
                                          own_group = FALSE) {
    # For the wrapper, a project root holds config.yaml (written below), R/,
    # input/ and analysis/. Copied in: the helpers the wrapper and the step
    # runner source, the wrapper and the step runner. A root handed in has
    # them already; its steps, templates and config are written again below.
    if (is.null(root)) {
      root <- tempfile("wrapper_root_")
      if (nzchar(root_subfolder)) {
        root <- file.path(root, root_subfolder)
      }
      for (d in c("R", "input", "analysis", file.path("scripts", "steps"))) {
        dir.create(file.path(root, d), recursive = TRUE)
      }
      file.copy(file.path("R", c("tabflux_config_helpers.R", "tabflux_summary_helpers.R",
                                 "tabflux_runner_helpers.R", "tabflux_data_helpers.R",
                                 "tabflux_wrapper_helpers.R")),
                file.path(root, "R"))
      file.copy(c(wrapper_script, file.path("scripts", "tabflux_run_level.R")),
                file.path(root, "scripts"))
    }
    # The dummy steps. Each prints its name. The step runner runs them as it
    # runs the real ones: in turn, in the global environment of one R process.
    # - 02 also prints the file name of its config (TABFLUX_CONFIG), as the
    #   real step 02 does ("Config source: <file name>");
    # - 03 creates the run folder the wrapper expects (TABFLUX_RUN_DIR) and
    #   calls it save_dir, as the real step 03 does; the step runner then
    #   saves every step's output there (report_parts/<step>/);
    # - the step named by fail_step stops with an error.
    for (step in tabflux_steps) {
      code <- sprintf('cat("this is %s\\n")', step)
      if (step == "02_methods_and_libraries") {
        code <- c(code,
                  'cat("Config source: ", basename(Sys.getenv("TABFLUX_CONFIG")), "\\n", sep = "")')
      }
      if (step == "03_set_parameters") {
        code <- c(code,
                  'save_dir <- Sys.getenv("TABFLUX_RUN_DIR")',
                  'dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)')
      }
      # write_metrics (case 4): dummy step 17 writes, into the metrics/ folder
      # of save_dir (still set from dummy step 03), two of the tables the
      # wrapper reads: performance_metrics_long.csv (real step 17; the wrapper
      # stops without it) and fold_metrics.csv (real step 14), which
      # read_level_metrics() finds through the run manifest's paths.
      if (step == "17_save_metrics" && write_metrics) {
        code <- c(code,
                  'dir.create(file.path(save_dir, "metrics"), showWarnings = FALSE)',
                  'write.csv(data.frame(tax_level = "ASV", tax_level_key = "asv", metric = "balanced accuracy", value = 0.5), file.path(save_dir, "metrics", "performance_metrics_long.csv"), row.names = FALSE)',
                  'write.csv(data.frame(method = "ranger", iteration = 1:2, value = c(0.4, 0.6)), file.path(save_dir, "metrics", "fold_metrics.csv"), row.names = FALSE)')
      }
      # write_lodo (case 13): the per-group table too, with the columns the
      # wrapper's wide table and figure read.
      if (step == "17_save_metrics" && write_lodo) {
        code <- c(code,
                  'write.csv(data.frame(method = "ranger", heldout_dataset = c("s1", "s2"), iteration = 1:2, n_test = c(5L, 5L), class_counts = "a=3; b=2", "balanced accuracy" = c(0.5, 0.6), auc = c(0.5, 0.6), check.names = FALSE), file.path(save_dir, "metrics", "lodo_metrics.csv"), row.names = FALSE)')
      }
      if (step == fail_step && fail_how == "error") {
        code <- c(code, sprintf('stop("dummy failure in %s")', step))
      }
      if (step == fail_step && fail_how == "kill") {
        code <- c(code, 'tools::pskill(Sys.getpid(), tools::SIGKILL)')
      }
      code <- c(code, step_code[[step]])
      writeLines(code, file.path(root, "scripts", "steps", paste0(step, ".R")))
    }
    # Two report templates. broken.qmd: front matter Quarto rejects (unclosed
    # "["), so its render fails at once (cases 1 and 3). report.qmd: a valid
    # one-line report that renders to HTML (cases 2 and 4).
    writeLines(c("---", "title: [unclosed", "---"), file.path(root, "analysis", "broken.qmd"))
    writeLines(c("---", "title: toy report", "---", "", "Nothing to show."),
               file.path(root, "analysis", "report.qmd"))
    for (file_name in names(analysis_files)) {
      writeLines(analysis_files[[file_name]], file.path(root, "analysis", file_name))
    }
    for (file_name in names(input_files)) {
      writeLines(input_files[[file_name]], file.path(root, "input", file_name))
    }
    # The toy config. methods.pick = ranger instead of the default tabpfn, so
    # the wrapper skips its TabPFN environment lookup; a fixed run_date gives
    # folder names known in advance (combined_name, run_folder_name below).
    config_values <- list(methods = list(pick = list("ranger")),
                          dataset = list(id = "wraptest", version = "v1", tax_level = tax_level,
                                         target = target),
                          output = list(dir = output_dir_value, run_date = "2026-01-01"))
    if (length(input_settings)) {
      config_values$input <- input_settings
    }
    yaml::write_yaml(config_values, file.path(root, "config.yaml"))
    # The wrapper finds the project folder by its config.yaml, so a config
    # under another name is written next to it, with the same content.
    if (config_name != "config.yaml") {
      yaml::write_yaml(config_values, file.path(root, config_name))
    }
    # Start the wrapper from the project root; on.exit() returns to the
    # previous working folder when this function ends.
    old_wd <- setwd(root)
    on.exit(setwd(old_wd))
    # system2() hands its arguments to the shell, so the config name is
    # quoted (shQuote()): a name with spaces or "&" stays one argument. The
    # wrapper's own path is relative to the project root, so a space in the
    # root's path (case 6) does not reach this command line.
    # stdout/stderr = TRUE capture everything the wrapper prints. On a
    # non-zero exit R warns (silenced here) and sets the "status" attribute
    # read below.
    program <- file.path(R.home("bin"), "Rscript")
    program_args <- c(file.path("scripts", "run_multi_tax_levels.R"), shQuote(config_name),
                      file.path("analysis", report_template), wrapper_args)
    if (own_group) {
      program_args <- c("--wait", program, program_args)
      program <- "setsid"
    }
    console <- suppressWarnings(system2(program, program_args, stdout = TRUE, stderr = TRUE))
    list(root = root, status = attr(console, "status"), console = console)
  }

  # What the wrapper should create in output.dir for the toy config: the
  # folder of the stacked tables (<run_date>_<id>_<version>_multi_tax_results)
  # and the run folder of its one level (no dataset.target, hence
  # "unspecified"; tax_level "" means the ASV level).
  combined_name <- "2026-01-01_wraptest_v1_multi_tax_results"
  run_folder_name <- "2026-01-01_wraptest_v1_target_unspecified_tax_asv_saved_learners"

  # Case 1, relative output.dir: "results/new", two nested folders that do
  # not exist yet. The wrapper takes it from the project root, as step 03
  # does, and creates it. Every dummy step runs and saves its output
  # (report_parts/<step>/output.rds) in the expected run folder; then the
  # broken template fails, so the wrapper stops with "Child render failed".
  rel <- run_wrapper_with_output_dir("results/new")
  rel_dir <- file.path(rel$root, "results", "new")
  if (!dir.exists(rel_dir)) cat(rel$console, sep = "\n")
  ok("wrapper creates a missing relative output.dir under the project root", dir.exists(rel_dir))
  ok("the combined-results folder is created inside it",
     dir.exists(file.path(rel_dir, combined_name)))
  ok("the broken notebook then stops the run (the test render really failed)",
     !is.null(rel$status) && rel$status != 0 && any(grepl("Child render failed", rel$console)))
  rel_parts <- file.path(rel_dir, run_folder_name, "report_parts")
  ok("the step runner saved every step's output in the run folder the wrapper expects",
     all(file.exists(file.path(rel_parts, tabflux_steps, "output.rds"))))
  # Dummy step 02's saved output names the level's temporary config: the
  # config's name (config) and the level (asv), config_asv.yaml, with no
  # random part (each copy sits in a temporary folder of its own).
  rel_step02 <- readLines(file.path(rel_parts, "02_methods_and_libraries", "output.txt"))
  rel_config_line <- grep("^Config source: ", rel_step02, value = TRUE)
  ok("the level's temporary config is named after the wrapper's config and the level (config_asv.yaml)",
     length(rel_config_line) == 1 &&
       identical(rel_config_line, "Config source: config_asv.yaml"))

  # Case 1, absolute output.dir outside the project: used as written and
  # created when missing.
  abs_dir <- file.path(tempfile("abs_out_"), "deeper")
  abs_run <- run_wrapper_with_output_dir(abs_dir)
  if (!dir.exists(abs_dir)) cat(abs_run$console, sep = "\n")
  ok("wrapper creates a missing absolute output.dir",
     dir.exists(abs_dir) && dir.exists(file.path(abs_dir, combined_name)))

  # Case 2: dummy step 05 fails. The wrapper must stop with "Child run
  # failed" and render nothing: the valid template is passed, so an HTML file
  # would appear if it rendered anyway. The run folder exists from step 03
  # on, so the step runner saves the failed step's output, error included,
  # in report_parts/05_import_data/output.txt, and its message points there.
  failed <- run_wrapper_with_output_dir("results", fail_step = "05_import_data",
                                        report_template = "report.qmd")
  if (!any(grepl("Child run failed", failed$console))) cat(failed$console, sep = "\n")
  ok("a failing step stops the run with 'Child run failed', not 'Child render failed'",
     !is.null(failed$status) && failed$status != 0 &&
       any(grepl("Child run failed", failed$console)) &&
       !any(grepl("Child render failed", failed$console)))
  ok("no render was attempted after the failed step (no HTML file anywhere in the project)",
     length(list.files(failed$root, pattern = "[.]html$", recursive = TRUE)) == 0)
  failed_log <- file.path(failed$root, "results", run_folder_name, "report_parts",
                          "05_import_data", "output.txt")
  ok("the failed step's output.txt, where the step runner's message points, holds its error",
     file.exists(failed_log) &&
       any(grepl("dummy failure in 05_import_data", readLines(failed_log), fixed = TRUE)))

  # Case 3: a config named "my config (v2) & co " + 100 x's + ".yaml", 125
  # characters. The wrapper turns each space, "(", ")" and "&" into "_" and
  # keeps the first 50 characters of the name without ".yaml":
  # "my_config__v2____co_" (20 characters) and 30 x's, then "_asv.yaml".
  # Without the cut, a long enough config name would give a temporary name
  # over the 255-character limit of a file name, and the wrapper would stop.
  # The name is read from dummy step 02's saved output.
  odd_config_name <- paste0("my config (v2) & co ", strrep("x", 100), ".yaml")
  odd <- run_wrapper_with_output_dir("results", config_name = odd_config_name)
  odd_step02_log <- file.path(odd$root, "results", run_folder_name, "report_parts",
                              "02_methods_and_libraries", "output.txt")
  odd_config_line <- character(0)
  if (file.exists(odd_step02_log)) {
    odd_config_line <- grep("^Config source: ", readLines(odd_step02_log), value = TRUE)
  }
  if (length(odd_config_line) != 1) cat(odd$console, sep = "\n")
  expected_odd_name <- paste0("^Config source: my_config__v2____co_", strrep("x", 30),
                              "_asv[.]yaml$")
  ok("a config name with spaces, brackets, '&' and over 50 characters gives a short, valid temporary name",
     length(odd_config_line) == 1 && grepl(expected_odd_name, odd_config_line))

  # Case 4: a whole run (dummy metrics written, valid template rendered),
  # then its run manifest, multi_tax_run_manifest.csv. The manifest's paths
  # start from its own folder: the run folder and the report sit next to
  # that folder, in output.dir, so they read ../<run folder>/... and
  # ../<report>.html. Full paths would show where output.dir sat on the
  # machine and lead nowhere once the results are moved or read outside the
  # container.
  # Dummy step 03 also prints the line the wrapper wrote into the lock folder
  # of this run, for the check in case 12: the folder is gone after the run.
  print_lock_line <- 'cat(readLines(file.path(paste0(save_dir, ".lock"), "info.txt")), sep = "\\n")'
  whole <- run_wrapper_with_output_dir("results", report_template = "report.qmd",
                                       write_metrics = TRUE,
                                       step_code = list("03_set_parameters" = print_lock_line))
  whole_combined <- file.path(whole$root, "results", combined_name)
  manifest_file <- file.path(whole_combined, "multi_tax_run_manifest.csv")
  if (!file.exists(manifest_file)) cat(whole$console, sep = "\n")
  ok("a whole run ends with status 0 and writes the run manifest",
     is.null(whole$status) && file.exists(manifest_file))
  # One row, for the one level, with its three paths.
  manifest <- utils::read.csv(manifest_file, stringsAsFactors = FALSE)
  manifest_paths <- c(manifest$metrics_path, manifest$save_dir, manifest$output_file)
  ok("the manifest names the metrics file, run folder and report from its own folder (../<run folder>/...)",
     identical(manifest$save_dir, file.path("..", run_folder_name)) &&
       identical(manifest$metrics_path,
                 file.path("..", run_folder_name, "metrics", "performance_metrics_long.csv")) &&
       identical(manifest$output_file, file.path("..", "report_v1_asv.html")))   # <template>_<version>_<level>.html
  ok("no manifest path is a full path or holds the project's folder",
     !any(startsWith(manifest_paths, "/")) &&
       !any(grepl(basename(whole$root), manifest_paths, fixed = TRUE)))
  ok("each manifest path, read from the manifest's folder, leads to the file or folder",
     all(file.exists(file.path(whole_combined, manifest_paths))))
  # read_level_metrics() reads each level's fold_metrics.csv through the
  # manifest's run-folder path; the stacked table must hold dummy step 17's
  # two values.
  whole_folds <- file.path(whole_combined, "fold_metrics_all_tax_levels.csv")
  ok("the wrapper stacked fold_metrics.csv through the manifest's paths",
     file.exists(whole_folds) &&
       identical(utils::read.csv(whole_folds)$value, c(0.4, 0.6)))

  # Case 5: dummy step 05 kills the step runner's own R process with signal
  # 9 (SIGKILL), as the system's out-of-memory killer does. The step runner
  # can print nothing then, so the wrapper's usual "its last lines above say
  # why" would point to nothing. The message must say what status 137 means
  # and name the settings that set the number of worker processes.
  killed <- run_wrapper_with_output_dir("results", fail_step = "05_import_data",
                                        fail_how = "kill")
  if (!any(grepl("killed from outside", killed$console))) cat(killed$console, sep = "\n")
  ok("a killed step runner gives 'Child run failed' with status 137",
     !is.null(killed$status) && killed$status != 0 &&
       any(grepl("stopped with status 137.", killed$console, fixed = TRUE)))
  ok("the message says the runner was killed and names execution.num_jobs and num_threads",
     any(grepl("killed from outside", killed$console)) &&
       any(grepl("execution.num_jobs", killed$console, fixed = TRUE)) &&
       any(grepl("execution.num_threads", killed$console, fixed = TRUE)) &&
       !any(grepl("Its last lines above say why", killed$console, fixed = TRUE)))

  # Case 6: the project root sits in a folder named "proj dir". system2()
  # passes its arguments to the shell as one line of text, so an unquoted
  # path to the step runner was cut at the space, and the run stopped with
  # "cannot open file" before step 01. The report template's path is quoted
  # for the same reason: the run must go through to a rendered report.
  spaced <- run_wrapper_with_output_dir("results", report_template = "report.qmd",
                                        write_metrics = TRUE, root_subfolder = "proj dir")
  spaced_report <- file.path(spaced$root, "results", "report_v1_asv.html")
  if (!file.exists(spaced_report)) cat(spaced$console, sep = "\n")
  ok("a project folder with a space in its path: every step runs and the report is rendered",
     grepl(" ", spaced$root, fixed = TRUE) && is.null(spaced$status) &&
       file.exists(spaced_report))

  # Case 7: dataset.tax_level lists "" and "ASV", two spellings of the same
  # level (same run folder, same report). The ASV level must run once: one
  # level in the console line, one manifest row and dummy step 17's two
  # fold rows once in the stacked fold table, not twice.
  repeated <- run_wrapper_with_output_dir("results", report_template = "report.qmd",
                                          write_metrics = TRUE, tax_level = list("", "ASV"))
  repeated_combined <- file.path(repeated$root, "results", combined_name)
  repeated_manifest_file <- file.path(repeated_combined, "multi_tax_run_manifest.csv")
  if (!file.exists(repeated_manifest_file)) cat(repeated$console, sep = "\n")
  ok("'' and 'ASV' in one list: one level announced and run",
     any(repeated$console == "Taxonomic levels: ASV") &&
       !any(grepl("(2/2)", repeated$console, fixed = TRUE)))
  ok("'' and 'ASV' in one list: one manifest row, fold rows not doubled",
     file.exists(repeated_manifest_file) &&
       nrow(utils::read.csv(repeated_manifest_file)) == 1 &&
       nrow(utils::read.csv(file.path(repeated_combined, "fold_metrics_all_tax_levels.csv"))) == 2)

  # Case 8: Quarto's knitr engine (used when a template has R code) writes
  # <template name>.rmarkdown next to the template, then deletes it. Two
  # renders of the same template in one analysis/ folder therefore deleted
  # each other's file, and one stopped with "cannot open file". The wrapper
  # now renders a private copy with a random name. Stand-in for a second
  # render: a knit.rmarkdown file put next to the template knit.qmd before
  # the run. Rendering knit.qmd itself would overwrite and delete it; a
  # render of a copy must leave it alone. The copy must be gone afterwards,
  # and the report keeps the template's name (knit_v1_asv.html).
  knit_template <- c("---", "title: toy report with R code", "---", "",
                     "```{r}", "1 + 1", "```")
  copied <- run_wrapper_with_output_dir("results", report_template = "knit.qmd",
                                        write_metrics = TRUE,
                                        analysis_files = list("knit.qmd" = knit_template,
                                                              "knit.rmarkdown" = "another render's file"))
  copied_analysis <- file.path(copied$root, "analysis")
  copied_report <- file.path(copied$root, "results", "knit_v1_asv.html")
  if (!file.exists(copied_report)) cat(copied$console, sep = "\n")
  ok("a template with R code renders to <template>_<version>_<level>.html",
     is.null(copied$status) && file.exists(copied_report))
  ok("the render left the files named after the template alone (it rendered a copy)",
     file.exists(file.path(copied_analysis, "knit.rmarkdown")) &&
       identical(readLines(file.path(copied_analysis, "knit.rmarkdown")), "another render's file"))
  ok("the template copy is deleted after the render",
     length(list.files(copied_analysis, pattern = "_render_")) == 0)

  # Case 9: dataset.tax_level [genus, species] on a single table whose
  # taxonomy strings stop at genus (s__ empty), as with many 16S classifiers.
  # Before, the whole genus level ran and the species level then stopped in
  # its step 05. The wrapper must count the named features per rank before
  # any level runs, print the counts and stop, naming species.
  rank_table <- c("id\tsample1\tsample2\ttaxonomy",
                  "f1\t5\t0\td__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__",
                  "f2\t1\t2\td__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__;s__")
  ranks <- run_wrapper_with_output_dir("results", tax_level = list("genus", "species"),
                                       input_files = list("asv.tsv" = rank_table),
                                       input_settings = list(asv_path = "input/asv.tsv"))
  if (!any(grepl("no feature is named at 'species'", ranks$console))) cat(ranks$console, sep = "\n")
  ok("an empty rank in the level list: counts printed, stop naming the rank",
     !is.null(ranks$status) && ranks$status != 0 &&
       any(grepl("Features named per level: genus 1 of 2, species 0 of 2", ranks$console, fixed = TRUE)) &&
       any(grepl("no feature is named at 'species'", ranks$console, fixed = TRUE)))
  ok("an empty rank in the level list: no level ran",
     !any(grepl("Running full pipeline", ranks$console, fixed = TRUE)))

  # Cases 10 and 11 need files this R process cannot write, made with
  # Sys.chmod(). Root (the default user in the image) can write any file, so
  # they run only for another user, e.g. docker run --user, or a local
  # install.
  running_as_root <- identical(Sys.info()[["effective_user"]], "root")
  if (running_as_root) {
    cat("SKIP: wrapper cases 10-11 (write permissions; root can write any file)\n")
  } else {
    # Case 10: a run on the same day as an earlier one that wrote as another
    # user (usually root, a docker run without --user) finds that run's
    # cross-level folder, which it cannot write into. Before, every level
    # ran and the wrapper then stopped at the stacked tables with R's bare
    # "cannot open the connection". The check must stop before any level
    # runs, naming the folder. Stand-in: the folder made read-only.
    locked_out <- tempfile("locked_out_")
    locked_combined <- file.path(locked_out, combined_name)
    dir.create(locked_combined, recursive = TRUE)
    Sys.chmod(locked_combined, mode = "555")
    locked <- run_wrapper_with_output_dir(locked_out)
    Sys.chmod(locked_combined, mode = "755")
    if (!any(grepl("your user cannot change", locked$console))) cat(locked$console, sep = "\n")
    ok("an unwritable folder left by an earlier run stops the run before any level, naming it",
       !is.null(locked$status) && locked$status != 0 &&
         any(grepl("your user cannot change", locked$console, fixed = TRUE)) &&
         any(grepl(combined_name, locked$console, fixed = TRUE)) &&
         !any(grepl("Running full pipeline", locked$console, fixed = TRUE)))

    # Case 11: an old report of the same name, owned by another user, sits in
    # output.dir. The wrapper renders in analysis/ and moves the HTML; when
    # output.dir is on another file system (the container: code in the
    # image, results on a mounted folder), it copies instead, and the copy
    # could not write over the old report: the old report stayed, the run
    # ended with status 0 and the new report was lost. Stand-in: output.dir
    # in /dev/shm (a separate file system on Linux) and a read-only old
    # report. Runs only where a file cannot be renamed from R's temporary
    # folder into /dev/shm, i.e. where they really are two file systems.
    shm_probe <- tempfile("probe_")
    writeLines("probe", shm_probe)
    shm_target <- tempfile("probe_", tmpdir = "/dev/shm")
    cross_device <- dir.exists("/dev/shm") && !suppressWarnings(file.rename(shm_probe, shm_target))
    unlink(c(shm_probe, shm_target))
    if (!cross_device) {
      cat("SKIP: wrapper case 11 (needs /dev/shm on another file system than R's temporary folder)\n")
    } else {
      shm_out <- tempfile("wrapper_out_", tmpdir = "/dev/shm")
      dir.create(shm_out)
      old_report <- file.path(shm_out, "report_v1_asv.html")
      writeLines("old report", old_report)
      Sys.chmod(old_report, mode = "444")
      replaced <- run_wrapper_with_output_dir(shm_out, report_template = "report.qmd",
                                              write_metrics = TRUE)
      new_report_text <- readLines(old_report, warn = FALSE)
      if (!is.null(replaced$status)) cat(replaced$console, sep = "\n")
      ok("an old read-only report in output.dir is replaced by the new one (status 0)",
         is.null(replaced$status) && !identical(new_report_text, "old report") &&
           any(grepl("Nothing to show", new_report_text, fixed = TRUE)))
      unlink(shm_out, recursive = TRUE)
    }
  }

  # Case 12: one run at a time per run folder. Each run claims its run
  # folders with a lock folder, "<run folder>.lock", before step 01, and
  # removes it when it ends, also after a failed step or render. A second
  # run that finds the lock (another run is using the folder, or one was
  # ended by docker stop and left it) must stop before step 01, name the
  # folder and the other run, and leave that lock alone.
  ok("no lock folder is left after a whole run, a failed step or a failed render",
     length(list.files(file.path(whole$root, "results"), pattern = "[.]lock$")) == 0 &&
       length(list.files(file.path(failed$root, "results"), pattern = "[.]lock$")) == 0 &&
       length(list.files(rel_dir, pattern = "[.]lock$")) == 0)
  # The line in a lock says whose it is: config, start time, process and
  # machine (the whole run of case 4 printed its own).
  lock_line <- grep("^config config[.]yaml, started ", whole$console, value = TRUE)
  ok("the lock folder of a run names its config, start time, process and machine",
     length(lock_line) == 1 &&
       grepl("started [0-9-]+ [0-9:]+, process [0-9]+, host ", lock_line) &&
       endsWith(lock_line, paste0(", host ", Sys.info()[["nodename"]])))
  held_lock <- file.path(whole$root, "results", paste0(run_folder_name, ".lock"))
  dir.create(held_lock)
  writeLines("config other.yaml, started 2026-01-01 10:00:00, process 4242", file.path(held_lock, "info.txt"))
  locked <- run_wrapper_with_output_dir("results", report_template = "report.qmd",
                                        write_metrics = TRUE, root = whole$root)
  if (is.null(locked$status)) cat(locked$console, sep = "\n")
  locked_text <- paste(locked$console, collapse = " ")
  ok("a run folder locked by another run stops the second run before step 01, naming the folder and the other run",
     !is.null(locked$status) && locked$status != 0 &&
       grepl(paste0("Another TabFlux run is using the run folder '", run_folder_name, "'"), locked_text, fixed = TRUE) &&
       grepl("config other.yaml", locked_text, fixed = TRUE) &&
       !any(grepl("Running full pipeline", locked$console, fixed = TRUE)))
  ok("... says what to do: wait, another dataset.version, or delete the lock after docker stop",
     grepl("Wait for it to finish", locked_text, fixed = TRUE) &&
       grepl("dataset.version", locked_text, fixed = TRUE) &&
       grepl("docker stop", locked_text, fixed = TRUE) &&
       grepl(paste0(run_folder_name, ".lock"), locked_text, fixed = TRUE))
  ok("... and leaves the other run's lock in place",
     dir.exists(held_lock) && file.exists(file.path(held_lock, "info.txt")))

  # Case 13: two runs on the same day with the same dataset.id and
  # dataset.version but another dataset.target share the cross-level folder
  # and the report name. Run A (target health) writes the per-group (LODO)
  # tables; run B (target pathogen) writes none. Before B's child run, the
  # wrapper must say that the earlier report and cross-level tables will be
  # replaced; after it, none of A's per-group files may stay next to B's
  # tables. A first run into a new output.dir gives neither note.
  shared <- run_wrapper_with_output_dir("results", report_template = "report.qmd",
                                        write_metrics = TRUE, write_lodo = TRUE, target = "health")
  shared_combined <- file.path(shared$root, "results", combined_name)
  lodo_files <- c("lodo_metrics_all_tax_levels.csv", "lodo_metrics_all_tax_levels_wide.csv",
                  "lodo_metrics_all_tax_levels.png")
  if (!is.null(shared$status)) cat(shared$console, sep = "\n")
  ok("run A, grouped: the cross-level folder gets the per-group tables, and no note on earlier files",
     is.null(shared$status) && all(file.exists(file.path(shared_combined, lodo_files))) &&
       !any(grepl("^Note: ", shared$console)))
  second <- run_wrapper_with_output_dir("results", report_template = "report.qmd",
                                        write_metrics = TRUE, write_lodo = FALSE, target = "pathogen",
                                        root = shared$root)
  if (!is.null(second$status)) cat(second$console, sep = "\n")
  first_step_line <- min(grep("this is 01_project_setup", second$console, fixed = TRUE))
  report_note_line <- grep("Note: report_v1_asv.html already exists in output.dir", second$console, fixed = TRUE)
  tables_note_line <- grep(paste0("Note: ", combined_name, " already holds the cross-level tables of an earlier run"),
                           second$console, fixed = TRUE)
  ok("run B: notes that the earlier report and cross-level tables will be replaced, before its first step",
     is.null(second$status) && length(report_note_line) == 1 && length(tables_note_line) == 1 &&
       report_note_line < first_step_line && tables_note_line < first_step_line)
  ok("... the report note does not tell an ordinary rerun to change dataset.version",
     !grepl("dataset.version", second$console[report_note_line], fixed = TRUE))
  # The rebuild command in the note names the template this run renders
  # (report.qmd here), not the shipped analysis/tabflux.qmd.
  ok("... the report note's rebuild command names the template in use",
     grepl("quarto render analysis/report.qmd)", second$console[report_note_line], fixed = TRUE))
  second_manifest <- utils::read.csv(file.path(shared_combined, "multi_tax_run_manifest.csv"), stringsAsFactors = FALSE)
  ok("run B, ungrouped: none of run A's per-group files stay next to its own tables",
     !any(file.exists(file.path(shared_combined, c(lodo_files, "lodo_metrics_all_tax_levels.svg")))) &&
       grepl("target_pathogen", second_manifest$save_dir, fixed = TRUE) &&
       file.exists(file.path(shared_combined, "fold_metrics_all_tax_levels.csv")))

  # Case 14: the outcome file, <output.dir>/logs/run_outcome.tsv. Its rows are
  # what a person or a script reads to learn whether a run finished, so each
  # way to end must give the right row. Most rows come from the runs above.
  read_outcomes <- function(run, output_dir_value = "results") {
    outcome_file <- file.path(run$root, output_dir_value, "logs", "run_outcome.tsv")
    if (!file.exists(outcome_file)) cat(run$console, sep = "\n")
    utils::read.delim(outcome_file, stringsAsFactors = FALSE)
  }
  # One row as "outcome | failed job | log", without the time.
  row_text <- function(rows) paste(rows$outcome, rows$failed_jobs, rows$job_logs, sep = " | ")
  # Where the toy project's failed step 05 leaves its log, seen from the
  # project folder, in which the wrapper was started.
  step05_log <- file.path("results", run_folder_name, "report_parts", "05_import_data", "output.txt")

  ok("outcome file: a whole run adds 'success', and the start stopped by a lock (case 12) adds no row",
     identical(row_text(read_outcomes(whole)), "success | - | -"))
  ok("outcome file: a second run into the same output.dir adds a second row",
     identical(row_text(read_outcomes(second)), rep("success | - | -", 2)))
  ok("outcome file: a failed step is named with its level and its log, relative to the start folder",
     identical(row_text(read_outcomes(failed)),
               paste("failure | 05_import_data (level=asv) |", step05_log)) &&
       file.exists(file.path(failed$root, step05_log)))
  ok("outcome file: a killed step runner still names the step; it left no log",
     identical(row_text(read_outcomes(killed)), "failure | 05_import_data (level=asv) | -"))
  ok("outcome file: a report that cannot be rendered is named 'report'",
     identical(row_text(read_outcomes(rel, "results/new")), "failure | report (level=asv) | -"))
  ok("outcome file: a stop before the first level (case 9) makes no outcome file",
     !file.exists(file.path(ranks$root, "results", "logs")))

  # A step that fails before step 03 has made the run folder has no log.
  early <- run_wrapper_with_output_dir("results", fail_step = "02_methods_and_libraries")
  ok("outcome file: a step that fails before the run folder exists is named, without a log",
     identical(row_text(read_outcomes(early)), "failure | 02_methods_and_libraries (level=asv) | -"))
  # The same project again without the step runner script: no step starts.
  unlink(file.path(early$root, "scripts", "tabflux_run_level.R"))
  no_runner <- run_wrapper_with_output_dir("results", root = early$root)
  ok("outcome file: a step runner that cannot start is named 'step_runner'",
     identical(row_text(read_outcomes(no_runner))[2], "failure | step_runner (level=asv) | -"))
  # Every level and report is done, then the stacking stops: dummy step 17
  # leaves an empty fold_metrics.csv, which R cannot read as a table.
  bad_table_code <- 'file.create(file.path(save_dir, "metrics", "fold_metrics.csv"))'
  bad_table <- run_wrapper_with_output_dir("results", report_template = "report.qmd", write_metrics = TRUE,
                                           step_code = list("17_save_metrics" = bad_table_code))
  ok("outcome file: a failure after the last level is named 'cross_level_tables'",
     !is.null(bad_table$status) && bad_table$status != 0 &&
       identical(row_text(read_outcomes(bad_table)), "failure | cross_level_tables | -"))

  # Case 15: Ctrl+C. A terminal sends it to every program of the run at once.
  # Stand-in: half a second after it started, a dummy step (then the report)
  # sends the same signal to all programs started together with it
  # ("kill -INT 0"). What the step runner does then depends on the step:
  #   - in plain R code it ends at once and saves nothing of the step;
  #   - during the tuning (steps 13 and 14) mlr3 turns Ctrl+C into an error,
  #     so the step counts as failed there and its log is saved.
  # The wrapper must know in both cases that it was a stop, not a failure.
  if (!nzchar(Sys.which("setsid"))) {
    cat("SKIP: wrapper case 15 (Ctrl+C; needs the command setsid)\n")
  } else {
    ctrl_c_code <- 'system("(sleep 0.5; kill -INT 0) &"); Sys.sleep(20)'
    stopped_step <- run_wrapper_with_output_dir("results", report_template = "report.qmd", own_group = TRUE,
                                                step_code = list("05_import_data" = ctrl_c_code))
    ok("Ctrl+C in a step: the run ends with 'Run stopped', not 'Child run failed', and keeps no lock",
       !is.null(stopped_step$status) && stopped_step$status != 0 &&
         any(grepl("Run stopped by Ctrl+C or kill at 05_import_data (level=asv)", stopped_step$console, fixed = TRUE)) &&
         !any(grepl("Child run failed", stopped_step$console, fixed = TRUE)) &&
         length(list.files(file.path(stopped_step$root, "results"), pattern = "[.]lock$")) == 0)
    ok("outcome file: Ctrl+C in a step gives 'stopped' and the step cut short",
       identical(row_text(read_outcomes(stopped_step)), "stopped | 05_import_data (level=asv) | -"))
    as_error_code <- paste0("tryCatch({", ctrl_c_code, "}, interrupt = function(i) stop(\"interrupted\"))")
    stopped_tuning <- run_wrapper_with_output_dir("results", report_template = "report.qmd", own_group = TRUE,
                                                  step_code = list("05_import_data" = as_error_code))
    ok("outcome file: ... also when the step turns Ctrl+C into an error, then with the step's log",
       identical(row_text(read_outcomes(stopped_tuning)), paste("stopped | 05_import_data (level=asv) |", step05_log)) &&
         !any(grepl("Child run failed", stopped_tuning$console, fixed = TRUE)))
    stopping_template <- c("---", "title: toy report", "---", "", "```{r}", ctrl_c_code, "```")
    stopped_report <- run_wrapper_with_output_dir("results", report_template = "stopping.qmd", own_group = TRUE,
                                                  analysis_files = list("stopping.qmd" = stopping_template))
    ok("outcome file: Ctrl+C while the report is rendered gives 'stopped' too",
       any(grepl("Run stopped by Ctrl+C or kill at report (level=asv)", stopped_report$console, fixed = TRUE)) &&
         identical(row_text(read_outcomes(stopped_report)), "stopped | report (level=asv) | -"))
    # Quarto then leaves its temporary <copy name>.rmarkdown behind.
    ok("... and nothing of the cut-off render stays next to the template",
       length(list.files(file.path(stopped_report$root, "analysis"), pattern = "_render_")) == 0)
  }

  # Case 16: --check with two levels, in a project without earlier results.
  # output.dir (results/new) does not exist, and must not exist afterwards.
  # Dummy step 03 also prints whether the config it was given names the
  # folder that holds its run folder: the real step 03 makes the run folder
  # there, so this must be the temporary folder, never the real output.dir.
  output_dir_code <- paste0('cat("config names this folder:", ',
                            'yaml::read_yaml(Sys.getenv("TABFLUX_CONFIG"))$output$dir == dirname(save_dir), "\n")')
  checked <- run_wrapper_with_output_dir("results/new", report_template = "report.qmd",
                                         tax_level = list("family", "genus"), wrapper_args = "--check",
                                         step_code = list("03_set_parameters" = output_dir_code))
  if (!is.null(checked$status)) cat(checked$console, sep = "\n")
  steps_run <- sub("^this is ", "", grep("^this is ", checked$console, value = TRUE))
  ok("--check: steps 01 to 10 of both levels run, no later step; exit status 0 and 'Check passed'",
     is.null(checked$status) && identical(steps_run, rep(tabflux_steps[1:10], 2)) &&
       grepl("^Check passed", checked$console[length(checked$console)]))
  ok("--check: the steps work in a temporary folder, gone afterwards; output.dir is not made",
     sum(checked$console == "config names this folder: TRUE ") == 2 &&
       !dir.exists(file.path(checked$root, "results")))
  check_run_folders <- sub("^Run folder: ", "", grep("^Run folder: ", checked$console, value = TRUE))
  ok("--check: no report, and nothing left in analysis/ or in the temporary folder",
     length(check_run_folders) == 2 && !any(file.exists(check_run_folders)) &&
       setequal(list.files(file.path(checked$root, "analysis")), c("broken.qmd", "report.qmd")))

  # Case 17: --check in the project of case 13, whose output.dir holds two
  # finished runs. A saved model is added to the run folder of target
  # "health": the check must show it to the steps (as an empty file in the
  # temporary folder) and leave every file in output.dir as it is, the
  # outcome file included.
  shared_results <- file.path(shared$root, "results")
  health_run_folder <- "2026-01-01_wraptest_v1_target_health_tax_asv_saved_learners"
  writeLines("a saved model", file.path(shared_results, health_run_folder, "ranger_tuned_learner.rds"))
  # Every file with its checksum and the time it was last changed.
  folder_state <- function(folder) {
    files <- list.files(folder, recursive = TRUE, full.names = TRUE)
    list(files = files, md5 = tools::md5sum(files), changed = file.mtime(files), folders = list.dirs(folder))
  }
  state_before <- folder_state(shared_results)
  list_code <- 'cat("earlier results seen:", list.files(save_dir, pattern = "rds$"), "\\n")'
  rechecked <- run_wrapper_with_output_dir("results", report_template = "report.qmd", target = "health",
                                           root = shared$root, wrapper_args = "--check",
                                           step_code = list("05_import_data" = list_code))
  if (!is.null(rechecked$status)) cat(rechecked$console, sep = "\n")
  ok("--check over an earlier run: the steps see its saved results",
     is.null(rechecked$status) && any(grepl("^earlier results seen: ranger_tuned_learner.rds", rechecked$console)))
  ok("--check over an earlier run: every file in output.dir keeps its content and time, and no row is added",
     identical(folder_state(shared_results), state_before))
  ok("--check says that a run would replace the earlier report and cross-level tables",
     any(grepl("Note: report_v1_asv.html already exists in output.dir", rechecked$console, fixed = TRUE)) &&
       any(grepl("already holds the cross-level tables of an earlier run", rechecked$console, fixed = TRUE)))

  # Case 18: a check that finds a problem. A failing step gives exit status
  # 1 and "Check failed", and again nothing in output.dir. A run folder that
  # another run holds (the lock of case 12) stops a check as it stops a run.
  check_failed <- run_wrapper_with_output_dir("results", fail_step = "05_import_data", wrapper_args = "--check")
  ok("--check: a failing step gives exit status 1 and 'Check failed', with its error above; no output.dir",
     identical(as.integer(check_failed$status), 1L) &&
       any(grepl("Check failed for taxonomic level 'ASV'", check_failed$console, fixed = TRUE)) &&
       any(grepl("Step 05_import_data failed: dummy failure in 05_import_data", check_failed$console, fixed = TRUE)) &&
       !dir.exists(file.path(check_failed$root, "results")))
  check_locked <- run_wrapper_with_output_dir("results", root = whole$root, wrapper_args = "--check")
  ok("--check: a run folder in use by another run stops the check before step 01; the lock stays",
     identical(as.integer(check_locked$status), 1L) && dir.exists(held_lock) &&
       any(grepl("Another TabFlux run is using the run folder", check_locked$console, fixed = TRUE)) &&
       !any(grepl("this is 01_project_setup", check_locked$console, fixed = TRUE)))
} else {
  # A tool is missing: the wrapper test is skipped. In CI a skip would switch
  # it off unnoticed (CI only looks at whether each test passed, and the
  # image has every tool), so there, where .github/workflows/ci.yml sets
  # TABFLUX_CI=1, it is an error, as in tests/test_runner_fidelity.R.
  if (identical(Sys.getenv("TABFLUX_CI"), "1")) {
    stop("Wrapper test: the Quarto CLI, scripts/run_multi_tax_levels.R or one ",
         "of the packages yaml, evaluate and knitr is missing, and in CI ",
         "(TABFLUX_CI=1) this test must run.")
  }
  cat("SKIP: wrapper test (needs the Quarto CLI, scripts/, yaml, evaluate and knitr)\n")
}

# ── 7. fold_design_sentence(): the subtitle names only what ran ──────────────
# Both per-group figures (step 14's and the wrapper's) say in their subtitle
# whether the scores are nested or internal estimates. That sentence must not
# claim a feature selection that never ran (preprocessing.selecting false),
# and the internal estimates used the training groups only (an internal test
# set is set aside first).
ok("nested, selection on: selection and tuning repeated in every fold",
   fold_design_sentence(TRUE, TRUE, "groups") ==
     "Nested: feature selection and tuning repeated inside every fold.")
ok("nested, selection off: only the tuning is named",
   fold_design_sentence(TRUE, FALSE, "groups") == "Nested: tuning repeated inside every fold.")
ok("not nested, selection off: tuning used all training groups",
   fold_design_sentence(FALSE, FALSE, "'field' groups") ==
     "Internal estimates: tuning used all training 'field' groups.")
ok("not nested, selection on: feature selection named",
   fold_design_sentence(FALSE, TRUE, "groups") ==
     "Internal estimates: feature selection and tuning used all training groups.")
# The wrapper's figure takes the setting through its selecting argument
# (default TRUE, the config default).
if (requireNamespace("ggplot2", quietly = TRUE)) {
  p_no_selection <- plot_lodo_metrics_by_level(long, c("family", "genus"), nested = TRUE, selecting = FALSE)
  ok("wrapper figure without feature selection does not name it",
     grepl("Nested: tuning", p_no_selection$labels$subtitle, fixed = TRUE) &&
       !grepl("feature selection", p_no_selection$labels$subtitle, fixed = TRUE))
  ok("wrapper figure by default names feature selection",
     grepl("feature selection", p_nested$labels$subtitle, fixed = TRUE))
}

# ── 8. one group held out in several folds (repeated designs) ───────────────
# Under grouped repeated_cv or subsampling with few groups, a fold can hold
# out one group alone, and the same group again in a later repeat. Its bare
# name would then label several folds: the wide table kept only the first
# (so its "mean" row differed from the benchmark), the wrapper's figure drew
# the bars on top of each other, and step 14's figure stacked them. Claims,
# on 3 groups x 2 repeats (folds 1-3, then 4-6), at two levels with the same
# folds:
#   1. shorten_heldout_label() gives each such fold its own label,
#      "<group> (fold <i>)", counting repeats within one level only, and
#      leaves a group held out once (LODO) as its bare name;
#   2. the wide table has one row per fold, and its "mean" row is the mean
#      over all six folds;
#   3. the wrapper's figure has one bar per fold and method at each level.
repeat_scores <- c(0.45, 0.65, 0.85, 0.95, 0.55, 0.75)
repeat_long <- data.frame(
  tax_level = rep(c("genus", "family"), each = 6),
  method = "Random Forest",
  heldout_dataset = rep(c("G1", "G2", "G3"), 4),
  iteration = rep(1:6, 2),
  n_test = 8L,
  `balanced accuracy` = c(repeat_scores, repeat_scores - 0.1),
  stringsAsFactors = FALSE, check.names = FALSE
)
repeat_labels <- shorten_heldout_label(repeat_long$heldout_dataset, repeat_long$iteration,
                                       by = repeat_long$tax_level)
stopifnot(identical(repeat_labels[1:6], c("G1 (fold 1)", "G2 (fold 2)", "G3 (fold 3)",
                                          "G1 (fold 4)", "G2 (fold 5)", "G3 (fold 6)")))
cat("PASS: a group held out alone in two folds gets the fold number in its label\n")
# LODO at two levels whose folds come in a different order: each group is
# held out once per level, so the labels stay bare names.
lodo_two_levels <- shorten_heldout_label(c("G1", "G2", "G3", "G2", "G3", "G1"), c(1:3, 1:3),
                                         by = rep(c("genus", "family"), each = 3))
stopifnot(identical(lodo_two_levels, c("G1", "G2", "G3", "G2", "G3", "G1")))
cat("PASS: under LODO the labels stay bare group names, also when the levels order the folds differently\n")
repeat_wide <- pivot_lodo_metrics_wide(repeat_long, level_order = c("family", "genus"),
                                       metrics = "balanced accuracy")
repeat_mean <- repeat_wide$genus[repeat_wide$heldout_dataset == "mean"]
stopifnot(nrow(repeat_wide) == 6 + 1,
          isTRUE(all.equal(repeat_mean, round(mean(repeat_scores), 4))),
          repeat_wide$genus[repeat_wide$heldout_dataset == "G1 (fold 4)"] == 0.95,
          isTRUE(all.equal(repeat_wide$family[repeat_wide$heldout_dataset == "G1 (fold 4)"], 0.85)))
cat("PASS: the wide table keeps one row per fold, and its mean is the mean over all folds\n")
if (requireNamespace("ggplot2", quietly = TRUE)) {
  repeat_plot <- plot_lodo_metrics_by_level(repeat_long, c("family", "genus"), nested = TRUE, outer = "repeated_cv")
  bars <- ggplot2::ggplot_build(repeat_plot)$data[[1]]
  bars_per_position <- table(paste(bars$PANEL, bars$x))
  stopifnot(nrow(bars) == 12L, all(bars_per_position == 1L))
  cat("PASS: the wrapper's figure draws one bar per fold and method, none on top of another\n")
}

# ── 9. levels that held out different groups in "the same" fold ──────────────
# Each level draws its own outer folds, so a level that dropped a sample
# (no reads at that level, step 06) can hold out other groups in fold 1 than
# the other levels, and under LODO the groups come in another fold order.
# Rows matched by the short label "fold 1 (3 groups)" would then compare
# different held-out groups. Claims:
#   1. grouped cv: folds join the levels only where they held out the same
#      groups; two different folds that share a short label get the levels
#      that ran them in brackets, and n_test comes from the matching fold;
#   2. LODO with another fold order at one level: every group still joins
#      across the levels, by name.
cv_long <- data.frame(
  tax_level = rep(c("genus", "species"), each = 3),
  method = "GLM",
  heldout_dataset = c("s1;s2;s3", "s4;s5;s6", "s7;s8;s9",    # genus
                      "s1;s2;s3", "s4;s5;s7", "s6;s8;s9"),   # species: other folds 2 and 3
  iteration = rep(1:3, 2),
  n_test = c(20L, 20L, 20L, 20L, 19L, 20L),
  `balanced accuracy` = c(0.71, 0.72, 0.73, 0.81, 0.82, 0.83),
  stringsAsFactors = FALSE, check.names = FALSE
)
cv_wide <- pivot_lodo_metrics_wide(cv_long, level_order = c("genus", "species"),
                                   metrics = "balanced accuracy")
cv_rows <- cv_wide[cv_wide$heldout_dataset != "mean", ]
fold_one <- cv_rows[cv_rows$heldout_dataset == "fold 1 (3 groups)", ]
fold_two_species <- cv_rows[cv_rows$heldout_dataset == "fold 2 (3 groups) [species]", ]
stopifnot(nrow(cv_rows) == 5L,
          nrow(fold_one) == 1L, fold_one$genus == 0.71, fold_one$species == 0.81,
          nrow(fold_two_species) == 1L, is.na(fold_two_species$genus), fold_two_species$species == 0.82,
          fold_two_species$n_test == 19L,
          "fold 2 (3 groups) [genus]" %in% cv_rows$heldout_dataset)
cat("PASS: grouped cv: folds join the levels only where they held out the same groups\n")
lodo_long <- data.frame(
  tax_level = rep(c("genus", "species"), each = 3),
  method = "GLM",
  heldout_dataset = c("G1", "G2", "G3", "G3", "G1", "G2"),
  iteration = rep(1:3, 2),
  n_test = 8L,
  `balanced accuracy` = c(0.71, 0.72, 0.73, 0.83, 0.81, 0.82),
  stringsAsFactors = FALSE, check.names = FALSE
)
lodo_wide <- pivot_lodo_metrics_wide(lodo_long, level_order = c("genus", "species"),
                                     metrics = "balanced accuracy")
lodo_g1 <- lodo_wide[lodo_wide$heldout_dataset == "G1", ]
stopifnot(identical(lodo_wide$heldout_dataset, c("G1", "G2", "G3", "mean")),
          lodo_g1$genus == 0.71, lodo_g1$species == 0.81)
cat("PASS: LODO: every group joins the levels by name, whatever the fold order\n")

# Reached only when no check above stopped the script.
cat("\nAll summary-helper tests passed.\n")
