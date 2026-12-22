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
#   6. the wrapper itself, run on a throw-away project with dummy steps.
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
# Its files go to temporary folders, never into the repository.
# =============================================================================

# report_note(), which save_report_figure() (section 5) calls when it can
# write neither the PNG nor the SVG.
source(file.path("R", "tabflux_config_helpers.R"))
# The functions of sections 1-4.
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
# runner on them. Four cases:
#   1. a missing output.dir (relative, then absolute) is created; a report
#      template whose render fails gives "Child render failed";
#   2. a failing step gives "Child run failed", and no report;
#   3. an odd config file name gives a short, valid temporary config name;
#   4. a whole run writes a run manifest whose paths start from its folder.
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
  # output.dir; fail_step = the dummy step that stops with an error ("" =
  # none; case 2); report_template = "broken.qmd" (render fails) or
  # "report.qmd" (renders); config_name = the config's file name (case 3);
  # write_metrics = dummy step 17 writes the metrics tables (case 4).
  # Returns the project root, the wrapper's exit status (NULL means 0,
  # success) and everything it printed.
  run_wrapper_with_output_dir <- function(output_dir_value, fail_step = "",
                                          report_template = "broken.qmd",
                                          config_name = "config.yaml",
                                          write_metrics = FALSE) {
    # For the wrapper, a project root holds config.yaml (written below), R/,
    # input/ and analysis/. Copied in: the helpers the wrapper and the step
    # runner source, the wrapper and the step runner.
    root <- tempfile("wrapper_root_")
    for (d in c("R", "input", "analysis", file.path("scripts", "steps"))) {
      dir.create(file.path(root, d), recursive = TRUE)
    }
    file.copy(file.path("R", c("tabflux_config_helpers.R", "tabflux_summary_helpers.R",
                               "tabflux_runner_helpers.R")),
              file.path(root, "R"))
    file.copy(c(wrapper_script, file.path("scripts", "tabflux_run_level.R")),
              file.path(root, "scripts"))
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
      if (step == fail_step) {
        code <- c(code, sprintf('stop("dummy failure in %s")', step))
      }
      writeLines(code, file.path(root, "scripts", "steps", paste0(step, ".R")))
    }
    # Two report templates. broken.qmd: front matter Quarto rejects (unclosed
    # "["), so its render fails at once (cases 1 and 3). report.qmd: a valid
    # one-line report that renders to HTML (cases 2 and 4).
    writeLines(c("---", "title: [unclosed", "---"), file.path(root, "analysis", "broken.qmd"))
    writeLines(c("---", "title: toy report", "---", "", "Nothing to show."),
               file.path(root, "analysis", "report.qmd"))
    # The toy config. methods.pick = ranger instead of the default tabpfn, so
    # the wrapper skips its TabPFN environment lookup; a fixed run_date gives
    # folder names known in advance (combined_name, run_folder_name below).
    config_values <- list(methods = list(pick = list("ranger")),
                          dataset = list(id = "wraptest", version = "v1", tax_level = ""),
                          output = list(dir = output_dir_value, run_date = "2026-01-01"))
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
    # quoted (shQuote()): a name with spaces or "&" stays one argument.
    # stdout/stderr = TRUE capture everything the wrapper prints. On a
    # non-zero exit R warns (silenced here) and sets the "status" attribute
    # read below.
    console <- suppressWarnings(system2(
      file.path(R.home("bin"), "Rscript"),
      c(file.path("scripts", "run_multi_tax_levels.R"), shQuote(config_name), file.path("analysis", report_template)),
      stdout = TRUE, stderr = TRUE
    ))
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
  whole <- run_wrapper_with_output_dir("results", report_template = "report.qmd",
                                       write_metrics = TRUE)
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

# Reached only when no check above stopped the script.
cat("\nAll summary-helper tests passed.\n")
