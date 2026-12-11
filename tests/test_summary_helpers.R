# Tests for R/tabflux_summary_helpers.R and for the multi-level wrapper that
# uses them (scripts/run_multi_tax_levels.R) — plain script, no framework.
# Run from the repository root:  Rscript tests/test_summary_helpers.R
# Checks that the wide site-by-rank table has the expected shape, that the
# mean row is the plain average over sites, that a site missing at one rank
# gives NA rather than a shifted value, that the figure's subtitle follows the
# nested flag, and that the wrapper creates a missing output.dir, runs the step
# files before the report, says which of the two failed, names each level's
# temporary config after its own config file and the level, and writes a run
# manifest whose paths start from its own folder.
source(file.path("R", "tabflux_config_helpers.R"))   # report_note() / report_warning(), used by the helpers below
source(file.path("R", "tabflux_summary_helpers.R"))
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

# Toy long table: 2 ranks x 2 methods x 3 sites, as read_level_metrics() gives it.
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

if (requireNamespace("ggplot2", quietly = TRUE)) {
  p_nested <- plot_lodo_metrics_by_level(long, c("family", "genus"), nested = TRUE)
  p_plain <- plot_lodo_metrics_by_level(long, c("family", "genus"), nested = FALSE)
  ok("figure is a ggplot with the nested subtitle", inherits(p_nested, "ggplot") && grepl("Nested", p_nested$labels$subtitle))
  ok("non-nested subtitle says so", grepl("Internal estimates", p_plain$labels$subtitle))
}
# ── shorten_heldout_label(): grouped CV produces unusable axis labels ────────
# Under LODO a fold holds one group and its name is fine. Under grouped CV the
# label is every group in the fold joined by ";" - on the cFMD category run, 12
# dataset names and 197 characters, which pushes the whole plot off the canvas.
long_lab <- paste(sprintf("Dataset_%02d_2020", 1:12), collapse = ";")
out <- shorten_heldout_label(c("siteA", long_lab), iteration = c(1, 2))
stopifnot(out[1] == "siteA", out[2] == "fold 2 (12 groups)")
cat("PASS: short labels pass through, concatenated ones become 'fold i (k groups)'\n")
stopifnot(identical(shorten_heldout_label(c("A", "B"), 1:2), c("A", "B")))
cat("PASS: a pure LODO table is left untouched\n")
stopifnot(shorten_heldout_label(strrep("x", 60), 3) == "fold 3 (1 groups)")
cat("PASS: one very long group name is shortened too\n")

# ── lodo_chance_level(): 0.5 is only right for a binary target ───────────────
stopifnot(lodo_chance_level(data.frame(class_counts = c("a=10; b=5", "a=8; b=7"))) == 0.5)
cat("PASS: two classes give chance 0.5\n")
seven <- paste(sprintf("c%d=%d", 1:7, 10:16), collapse = "; ")
stopifnot(abs(lodo_chance_level(data.frame(class_counts = rep(seven, 3))) - 1/7) < 1e-9)
cat("PASS: seven classes give chance 1/7, not 0.5\n")
# A fold whose test part missed a class still lists it with a zero count, so the
# class set stays complete across folds.
mixed <- data.frame(class_counts = c("a=10; b=0; c=3", "a=2; b=6; c=0"))
stopifnot(abs(lodo_chance_level(mixed) - 1/3) < 1e-9)
cat("PASS: classes absent from a fold still count towards the chance level\n")
stopifnot(lodo_chance_level(data.frame(x = 1)) == 0.5)
cat("PASS: a table without class_counts falls back to 0.5\n")

# ── save_report_figure(): the presentation-quality copies ───────────────────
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

# ── the multi-level wrapper: output.dir, then the steps, then the report ────
# scripts/run_multi_tax_levels.R resolves output.dir the way the steps do (a
# relative path is taken from the project root) and creates the folder when it
# is missing, instead of stopping. Then, for each taxonomic level, it runs the
# step files (scripts/tabflux_run_level.R, the computing) and, only when every
# step ran, renders the report with Quarto. No real analysis is needed to check
# this. The test builds a throw-away project: config.yaml, the R/ helpers the
# wrapper and the step runner load, an empty input/, the step runner itself,
# one dummy file per step name in scripts/steps/, and two report templates:
#   broken.qmd - front matter Quarto rejects in about a second, so the render
#                fails at once (case 1);
#   report.qmd - a valid one-line report, which Quarto turns into an HTML file
#                in about a second. Passed when a step fails (case 2): no HTML
#                file may appear then, because no render may be attempted.
# Case 1: every dummy step runs and the broken template fails ->
#   "Child render failed". The output folders exist (relative and absolute
#   output.dir), and every step's output was saved in the run folder the
#   wrapper expects.
# Case 2: dummy step 05 stops with an error -> "Child run failed", no report,
#   and the step's output.txt in the run folder holds the error.
# Case 3: the config file has a name with spaces and other characters, longer
#   than 50 characters. Each level's temporary copy of the config is named
#   after the config file and the level, and dummy step 02 prints that name
#   as the real step 02 does ("Config source: <file name>"); it must be a
#   short, valid file name. Case 1 checks the plain name (config.yaml).
# Case 4: a whole run: every dummy step runs, dummy step 17 writes two metric
#   tables as the real step 17 does, and the valid template is rendered. The
#   run manifest (multi_tax_run_manifest.csv) must name the level's metrics
#   file, run folder and report by their paths from the manifest's own
#   folder (../<run folder>/...), not by full paths, and those paths must
#   lead to the files; the wrapper's own stacking of fold_metrics.csv reads
#   them too.
# Needs the Quarto CLI and the yaml, evaluate and knitr packages (the step
# runner needs the last two), all in the container; skipped without them,
# except in CI, where a missing one is an error (see the end of this block).
wrapper_script <- file.path("scripts", "run_multi_tax_levels.R")
if (nzchar(Sys.which("quarto")) && file.exists(wrapper_script) &&
    requireNamespace("yaml", quietly = TRUE) &&
    requireNamespace("evaluate", quietly = TRUE) &&
    requireNamespace("knitr", quietly = TRUE)) {

  # For tabflux_steps, the 19 step names in run order: the step runner runs
  # exactly these, so the throw-away project needs one file per name.
  source(file.path("R", "tabflux_runner_helpers.R"))

  # Build the throw-away project with the given output.dir value, run the
  # wrapper from its root with the given report template, and return the root
  # plus the wrapper's exit status and console output. fail_step names the
  # dummy step that stops with an error ("" = none). config_name is the file
  # name of the config given to the wrapper (case 3).
  run_wrapper_with_output_dir <- function(output_dir_value, fail_step = "",
                                          report_template = "broken.qmd",
                                          config_name = "config.yaml",
                                          write_metrics = FALSE) {
    root <- tempfile("wrapper_root_")
    for (d in c("R", "input", "analysis", file.path("scripts", "steps"))) {
      dir.create(file.path(root, d), recursive = TRUE)
    }
    file.copy(file.path("R", c("tabflux_config_helpers.R", "tabflux_summary_helpers.R",
                               "tabflux_runner_helpers.R")),
              file.path(root, "R"))
    file.copy(c(wrapper_script, file.path("scripts", "tabflux_run_level.R")),
              file.path(root, "scripts"))
    # The dummy steps. Each prints its name. Dummy step 02 also prints the
    # file name of the config it was given (TABFLUX_CONFIG), as the real step
    # 02 does. Dummy step 03 creates the run folder the wrapper names in
    # TABFLUX_RUN_DIR and calls it save_dir, as the real step 03 does; the
    # step runner saves every step's output there. The step named by
    # fail_step then stops with an error.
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
      # write_metrics (case 4): dummy step 17 writes the two tables of
      # metrics/ the wrapper reads, as the real step 17 does: the long table
      # it stacks (it stops without it) and fold_metrics.csv, which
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
    writeLines(c("---", "title: [unclosed", "---"), file.path(root, "analysis", "broken.qmd"))
    writeLines(c("---", "title: toy report", "---", "", "Nothing to show."),
               file.path(root, "analysis", "report.qmd"))
    # ranger only, so the wrapper skips its TabPFN environment lookup.
    config_values <- list(methods = list(pick = list("ranger")),
                          dataset = list(id = "wraptest", version = "v1", tax_level = ""),
                          output = list(dir = output_dir_value, run_date = "2026-01-01"))
    yaml::write_yaml(config_values, file.path(root, "config.yaml"))
    # The wrapper finds the project folder by its config.yaml, so a config
    # under another name is written next to it, with the same content.
    if (config_name != "config.yaml") {
      yaml::write_yaml(config_values, file.path(root, config_name))
    }
    old_wd <- setwd(root)
    on.exit(setwd(old_wd))
    # system2() hands its arguments to the shell, so the config name is
    # quoted (shQuote()): a name with spaces or "&" stays one argument.
    console <- suppressWarnings(system2(
      file.path(R.home("bin"), "Rscript"),
      c(file.path("scripts", "run_multi_tax_levels.R"), shQuote(config_name), file.path("analysis", report_template)),
      stdout = TRUE, stderr = TRUE
    ))
    list(root = root, status = attr(console, "status"), console = console)
  }

  combined_name <- "2026-01-01_wraptest_v1_multi_tax_results"
  # The run folder the wrapper expects for the toy config's one level: no
  # dataset.target, hence "unspecified"; tax_level "" means the ASV level.
  run_folder_name <- "2026-01-01_wraptest_v1_target_unspecified_tax_asv_saved_learners"

  # Case 1, relative output.dir, two levels that do not exist yet.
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
  # What dummy step 02 printed: the name of the temporary config the wrapper
  # wrote for the level, made of the config's name (config) and the level
  # (asv), with no random part (the copy sits in a temporary folder of its
  # own).
  rel_step02 <- readLines(file.path(rel_parts, "02_methods_and_libraries", "output.txt"))
  rel_config_line <- grep("^Config source: ", rel_step02, value = TRUE)
  ok("the level's temporary config is named after the wrapper's config and the level (config_asv.yaml)",
     length(rel_config_line) == 1 &&
       identical(rel_config_line, "Config source: config_asv.yaml"))

  # Case 1, absolute output.dir, outside the project.
  abs_dir <- file.path(tempfile("abs_out_"), "deeper")
  abs_run <- run_wrapper_with_output_dir(abs_dir)
  if (!dir.exists(abs_dir)) cat(abs_run$console, sep = "\n")
  ok("wrapper creates a missing absolute output.dir",
     dir.exists(abs_dir) && dir.exists(file.path(abs_dir, combined_name)))

  # Case 2: step 05 fails. The valid template is passed, so an HTML file would
  # appear if the wrapper went on to render the report anyway.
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

  # Case 3: a config named "my config (v2) & co xxx...x.yaml", 125 characters.
  # Each space, "(", ")" and "&" becomes "_", and only the first 50 characters
  # are kept: "my_config__v2____co_" (20 characters) and 30 x's. Without the
  # cut, a long enough config name would give a temporary name over the
  # 255-character limit of a file name, and the wrapper would stop.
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

  # Case 4: a whole run, then the run manifest. Its paths start from the
  # manifest's folder: the run folder and the report sit next to that folder,
  # in output.dir. Before, they were full paths (in the container
  # /work/out/...), which showed where output.dir sat and led nowhere once it
  # was moved or read outside the container.
  whole <- run_wrapper_with_output_dir("results", report_template = "report.qmd",
                                       write_metrics = TRUE)
  whole_combined <- file.path(whole$root, "results", combined_name)
  manifest_file <- file.path(whole_combined, "multi_tax_run_manifest.csv")
  if (!file.exists(manifest_file)) cat(whole$console, sep = "\n")
  ok("a whole run ends with status 0 and writes the run manifest",
     is.null(whole$status) && file.exists(manifest_file))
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
  whole_folds <- file.path(whole_combined, "fold_metrics_all_tax_levels.csv")
  ok("the wrapper stacked fold_metrics.csv through the manifest's paths",
     file.exists(whole_folds) &&
       identical(utils::read.csv(whole_folds)$value, c(0.4, 0.6)))
} else {
  # In CI a skip would switch this test off without anyone noticing: CI only
  # looks at whether each test passed, and the image has everything the test
  # needs. .github/workflows/ci.yml sets TABFLUX_CI=1, so there a missing tool
  # is an error instead, as in tests/test_runner_fidelity.R.
  if (identical(Sys.getenv("TABFLUX_CI"), "1")) {
    stop("Wrapper test: the Quarto CLI, scripts/run_multi_tax_levels.R or one ",
         "of the packages yaml, evaluate and knitr is missing, and in CI ",
         "(TABFLUX_CI=1) this test must run.")
  }
  cat("SKIP: wrapper test (needs the Quarto CLI, scripts/, yaml, evaluate and knitr)\n")
}

cat("\nAll summary-helper tests passed.\n")
