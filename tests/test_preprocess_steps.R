# =============================================================================
# Tests for steps 06 (Preprocess Data) and 08 (Normalize Abundances)
# =============================================================================
# What it protects and why: step 06 decides which samples, classes and taxa
#   the models see, and checks the positive class; step 08 reports how the
#   values were scaled. Their mistakes either change the data without a word
#   (a class that vanishes in a quick run, taxa counted that no analysed
#   sample has) or stop a run late, or with a message that does not say what
#   to change. These checks run the real step files with sys.source(), in a
#   new environment that holds what the earlier steps would have made (a toy
#   tab_raw or tab) and the settings of step 03. The sections:
#   1. the class filter: a note names the classes it drops; the stop for
#      fewer than two classes names them too, and comes before the PTA check;
#   2. samples_to_keep keeps at least min_samples_per_class of each class,
#      and at 1 draws the same samples, in the same order, as a plain
#      slice_sample() per class;
#   3. taxa with no reads in the kept samples are dropped, with a note;
#   4. feat_to_keep < 1 that leaves a sample without reads stops in step 06,
#      naming the sample and the setting;
#   5. dataset.positive_class must name one of two classes; on more classes
#      it is ignored with a note, and no "Positive class:" line is printed;
#   6. step 08: the guard names sample IDs, and the printout says only what
#      the method and the input do (pseudocount, relative_to, cFMD
#      percentages).
# Run from the repository root, with the R packages of the TabFlux image:
#   Rscript tests/test_preprocess_steps.R
# or in the image:
#   docker run --rm -v "$PWD:/work" ghcr.io/ilivius/tabflux:1.7.0 \
#     Rscript tests/test_preprocess_steps.R
# Result: one "PASS: <check>" line per check, then "All preprocess-step tests
#   passed." The first failed check stops the script with the error of
#   stopifnot() (exit status 1); the last PASS line shows how far it got.
#   Step 08 writes its two files to R's temporary folder.
# =============================================================================

# The packages step 06 uses (step 02 attaches them in a run): dplyr for the
# class filter, magrittr for %<>%, mlr3 for msr().
suppressMessages({library(dplyr); library(magrittr); library(mlr3)})
# report_note() (config helpers); find_empty_samples() and
# normalize_abundance() (data helpers), used by step 08.
source(file.path("R", "tabflux_config_helpers.R"))
source(file.path("R", "tabflux_data_helpers.R"))
# Under the step runner, notes are printed as text into the step's output;
# the same here, so capture.output() below collects them with the rest.
options(knitr.in.progress = TRUE)

ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

step06_file <- file.path("scripts", "steps", "06_preprocess_data.R")
step08_file <- file.path("scripts", "steps", "08_normalize_abundances.R")

# run_step(): run one step file in a new environment holding `objects`.
# Returns list(result = the environment after the step, or the error that
# stopped it; printed = everything the step printed, as one text).
run_step <- function(step_file, objects) {
  step_env <- new.env(parent = globalenv())
  for (name in names(objects)) assign(name, objects[[name]], envir = step_env)
  printed <- character(0)
  result <- tryCatch({
    printed <- capture.output(sys.source(step_file, envir = step_env))
    step_env
  }, error = function(e) e)
  list(result = result, printed = paste(printed, collapse = "\n"))
}

# make_tab_raw(): a toy tab_raw as step 05 makes it: one row per sample
# (IDs S001, S002, ... as row names), n_taxa taxa columns of raw counts, all
# above 0, and the outcome column "target" as a factor (step 05 gives the
# class column that name; target = "health" below stays the metadata name,
# which step 06's messages quote). class_sizes names the classes and their
# numbers of samples, e.g. c(A = 20, B = 20).
make_tab_raw <- function(class_sizes, n_taxa = 6) {
  class_labels <- rep(names(class_sizes), times = class_sizes)
  n_samples <- length(class_labels)
  counts <- matrix(10 + (seq_len(n_samples * n_taxa) %% 7), nrow = n_samples, ncol = n_taxa)
  colnames(counts) <- sprintf("taxon%02d", seq_len(n_taxa))
  tab_raw <- as.data.frame(counts)
  rownames(tab_raw) <- sprintf("S%03d", seq_len(n_samples))
  tab_raw$target <- factor(class_labels)
  tab_raw
}

# step06_objects(): what step 06 takes in from steps 02 to 05, with the
# defaults of config.yaml; `...` replaces any of them.
step06_objects <- function(tab_raw, ...) {
  objects <- list(tab_raw = tab_raw, grouping_active = FALSE, pta_active = FALSE,
                  feature_level = "genus", target = "health", pta = "",
                  positive_class = "", min_samples_per_class = 5L,
                  samples_to_keep = 1, feat_to_keep = 1)
  changes <- list(...)
  for (name in names(changes)) objects[[name]] <- changes[[name]]
  objects
}

# run_step06(): set the seed (step 03 does in a run), then run step 06.
run_step06 <- function(tab_raw, ...) {
  set.seed(11)
  run_step(step06_file, step06_objects(tab_raw, ...))
}

# 1. The class filter (preprocessing.min_samples_per_class). It drops small
#    classes; the report must name them and their sizes, or a slip in a
#    label (a case variant such as 'healthy') loses its samples unseen.
#    (Step 05 already trims spaces at either end of each label; the toy
#    label 'Healthy ' below only checks that the quotes show a label
#    exactly as step 06 receives it.) A class whose
#    samples were all dropped earlier for having zero reads is not this
#    filter's doing and must not be listed. When fewer than two classes are
#    left, the stop must say "No class left" or name the one left, list the
#    dropped classes, and come before the PTA check, which would otherwise
#    stop first with a message about PTA groups.
toy_small_classes <- make_tab_raw(c(A = 20, B = 20, C = 3, "Healthy " = 2, Z = 2))
toy_small_classes[toy_small_classes$target == "Z", sprintf("taxon%02d", 1:6)] <- 0
filtered <- run_step06(toy_small_classes)
ok("class filter: a note names the dropped classes and their sizes, in quotes",
   is.environment(filtered$result) &&
   grepl("Dropping 2 class(es) with fewer than 5 samples (preprocessing.min_samples_per_class): 'C' (3), 'Healthy ' (2).",
         filtered$printed, fixed = TRUE))
ok("class filter: a class emptied by the zero-read drop is not listed",
   !grepl("'Z'", filtered$printed, fixed = TRUE) &&
   identical(levels(filtered$result$tab$target), c("A", "B")))
none_left <- run_step06(make_tab_raw(c(A = 8, B = 8)), min_samples_per_class = 10L)
ok("class filter: no class left -> 'No class left', the dropped classes, no empty 'Surviving:'",
   inherits(none_left$result, "error") &&
   startsWith(conditionMessage(none_left$result), "No class left in the target column 'health'") &&
   grepl("Dropped (fewer than 10 samples): 'A' (8), 'B' (8)", conditionMessage(none_left$result), fixed = TRUE) &&
   !grepl("Surviving", conditionMessage(none_left$result), fixed = TRUE))
toy_with_pta <- make_tab_raw(c(A = 8, B = 8))
toy_with_pta$pta <- factor(rep(c("site1", "site2"), 8))
none_left_pta <- run_step06(toy_with_pta, min_samples_per_class = 10L, pta_active = TRUE, pta = "site")
ok("class filter: with a PTA column the class stop still comes first",
   inherits(none_left_pta$result, "error") &&
   startsWith(conditionMessage(none_left_pta$result), "No class left"))
one_left <- run_step06(make_tab_raw(c(Healthy = 72, Diseased = 6)), min_samples_per_class = 10L)
ok("class filter: one class left -> 'Surviving' and 'Dropped' lines",
   inherits(one_left$result, "error") &&
   grepl("Only 1 class left", conditionMessage(one_left$result), fixed = TRUE) &&
   grepl("Surviving: Healthy = 72", conditionMessage(one_left$result), fixed = TRUE) &&
   grepl("'Diseased' (6)", conditionMessage(one_left$result), fixed = TRUE))

# 2. preprocessing.samples_to_keep, the fraction of each class kept for quick
#    test runs. Rounded down, a fraction could leave a class below the
#    minimum the class filter has just applied, or remove it; so every class
#    keeps at least min_samples_per_class samples. At 1 (every shipped
#    config) the step must draw exactly as TabFlux 1.7.0 did, a plain
#    slice_sample() per class then the final shuffle, so the folds and
#    results of the shipped runs do not change.
kept_03 <- run_step06(make_tab_raw(c(A = 40, B = 40, C = 6)), samples_to_keep = 0.3)
ok("samples_to_keep 0.3: classes of 40, 40 and 6 keep 12, 12 and 5 (the minimum)",
   identical(as.integer(table(kept_03$result$tab$target)), c(12L, 12L, 5L)))
kept_01 <- run_step06(make_tab_raw(c(A = 40, B = 9)), samples_to_keep = 0.1)
ok("samples_to_keep 0.1: a class of 9 is kept with 5 samples, not removed",
   identical(as.integer(table(kept_01$result$tab$target)), c(5L, 5L)))
toy_order <- make_tab_raw(c(A = 12, B = 9))
kept_all <- run_step06(toy_order)
set.seed(11)
draw_before <- toy_order
draw_before$Sample <- rownames(draw_before)
rownames(draw_before) <- NULL
draw_before <- draw_before %>%
  group_by(target) %>%
  slice_sample(prop = 1) %>%
  ungroup() %>%
  as.data.frame() %>%
  dplyr::sample_frac(size = 1)
ok("samples_to_keep 1: every sample kept, in the order the plain draw gives",
   identical(kept_all$result$tab$Sample, draw_before$Sample))

# 3. Taxa with no reads in the kept samples. taxon07 has reads only in the
#    samples of class C, which the class filter drops; the column would
#    still be counted as a feature in this step and in steps 08, 09 and 11.
#    It must be dropped with a note, and the feature cap line count without
#    it. A table with no such taxon (as the amplicon demo) gets no note.
toy_absent <- make_tab_raw(c(A = 20, B = 20, C = 3), n_taxa = 7)
toy_absent$taxon07 <- ifelse(toy_absent$target == "C", 50, 0)
absent <- run_step06(toy_absent)
ok("taxa without reads in the kept samples: dropped, with a note",
   grepl("Dropping 1 taxa with no reads in the 40 samples kept", absent$printed, fixed = TRUE) &&
   !"taxon07" %in% names(absent$result$tab) &&
   grepl("kept 6 of 6 features", absent$printed, fixed = TRUE))
ok("taxa without reads: no note when every taxon has reads",
   !grepl("taxa with no reads", filtered$printed, fixed = TRUE))

# 4. preprocessing.feat_to_keep < 1 keeps the most abundant taxa. Sample
#    S001 has all its reads in taxon08, the rarest taxon over the table, so
#    a cap of 2 taxa leaves it empty. Step 06 must stop here, naming the
#    sample and the setting; before, the run reached step 08 and stopped
#    there with row positions and advice that could not help.
toy_cap <- make_tab_raw(c(A = 20, B = 20), n_taxa = 8)
toy_cap$taxon08 <- 0
toy_cap["S001", sprintf("taxon%02d", 1:7)] <- 0
toy_cap["S001", "taxon08"] <- 30
capped <- run_step06(toy_cap, feat_to_keep = 0.25)
ok("feat_to_keep leaving a sample without reads: step 06 stops and names it",
   inherits(capped$result, "error") &&
   startsWith(conditionMessage(capped$result),
              "1 sample(s) have no reads in the 2 taxa kept by preprocessing.feat_to_keep = 0.25: S001.") &&
   grepl("Raise feat_to_keep", conditionMessage(capped$result), fixed = TRUE))
ok("feat_to_keep 1 on the same table runs",
   is.environment(run_step06(toy_cap, feat_to_keep = 1)$result))

# 5. dataset.positive_class. On a two-class target it must be one of the
#    classes as written in the metadata, or the run would go through all the
#    tuning and outer folds and only then fail in step 14. YAML reads an
#    unquoted yes as TRUE, so "TRUE" on a no / yes target is the classic case;
#    another letter case is the other. On more than two classes no metric
#    uses it: a set value is ignored with a note listing the classes, and no
#    "Positive class:" line is printed.
yes_no <- make_tab_raw(c(no = 24, yes = 24))
unquoted_yes <- run_step06(yes_no, positive_class = "TRUE")
ok("positive class 'TRUE' on no / yes: stops in step 06, naming the setting and the classes",
   inherits(unquoted_yes$result, "error") &&
   startsWith(conditionMessage(unquoted_yes$result),
              "dataset.positive_class is 'TRUE', but the classes of 'health' after filtering are: no, yes.") &&
   grepl("in quotes", conditionMessage(unquoted_yes$result), fixed = TRUE))
healthy_diseased <- make_tab_raw(c(Diseased = 20, Healthy = 30))
ok("positive class in another letter case stops",
   inherits(run_step06(healthy_diseased, positive_class = "diseased")$result, "error"))
named_class <- run_step06(healthy_diseased, positive_class = "Healthy")
ok("positive class written as in the metadata is used and printed",
   identical(named_class$result$positive_class, "Healthy") &&
   grepl("Positive class: Healthy", named_class$printed, fixed = TRUE))
ok("empty positive class: the smaller class is taken, as before",
   identical(run_step06(healthy_diseased)$result$positive_class, "Diseased"))
three_classes <- make_tab_raw(c(dairy = 20, meat = 20, fruits = 20))
multi_set <- run_step06(three_classes, positive_class = "dairy")
ok("multi-class with a positive class: a note says it is ignored and lists the classes",
   is.environment(multi_set$result) &&
   grepl("dataset.positive_class ('dairy') is ignored: the target has 3 classes (dairy, fruits, meat)",
         multi_set$printed, fixed = TRUE) &&
   !grepl("Positive class:", multi_set$printed, fixed = TRUE))
multi_empty <- run_step06(three_classes)
ok("multi-class without a positive class: no note and no empty 'Positive class:' line",
   !grepl("positive_class", multi_empty$printed, fixed = TRUE) &&
   !grepl("Positive class:", multi_empty$printed, fixed = TRUE))

# 6. Step 08. Its guard stops a run in which a sample without reads reached
#    the normalization (steps run out of order); the message must give the
#    sample IDs, which are lost once the runner's R session ends, not row
#    positions. Its printout must say only what the method and the input do:
#    the pseudocount only for the log methods; for "none" that pseudocount
#    and relative_to do not change the model values (and no line claiming a
#    division by all reads); for cFMD input that the totals are percentages,
#    without the per-group table of 100s. The amplicon demo's case (tss_log,
#    level, files) must print the same lines as before.
# step08_objects(): what step 08 takes in, for a toy tab as step 06 leaves
# it (row names 1..n, Sample, target, group, raw counts); `...` replaces
# any of them.
step08_objects <- function(...) {
  tab <- data.frame(Sample = c("S1", "S2", "S3", "S4"),
                    target = factor(c("A", "A", "B", "B")),
                    group = factor(c("g1", "g2", "g1", "g2")),
                    taxon01 = c(10, 200, 30, 40), taxon02 = c(5, 100, 0, 60))
  objects <- list(tab = tab, sample_total_reads = c(S1 = 30, S2 = 600, S3 = 60, S4 = 200),
                  grouping_active = TRUE, pta_active = FALSE, feature_level = "genus",
                  normalization = "tss_log", pseudocount = 1e-6, relative_to = "level",
                  group_col = "study", tax_level_key = "genus", input_source = "files",
                  save_dir = tempdir())
  changes <- list(...)
  for (name in names(changes)) objects[[name]] <- changes[[name]]
  objects
}
empty_tab <- step08_objects()$tab
empty_tab[3, c("taxon01", "taxon02")] <- 0
guard <- run_step(step08_file, step08_objects(tab = empty_tab))
ok("step 08 guard: names the sample ID, not the row position",
   inherits(guard$result, "error") &&
   grepl("normalization step: S3. Were the steps run out of order?", conditionMessage(guard$result), fixed = TRUE))
demo_case <- run_step(step08_file, step08_objects())
ok("step 08 printout, tss_log at level (the amplicon demo): lines as before",
   grepl("\nNormalization: tss_log (pseudocount 1e-06)\nReads per sample at the 'genus' level (the totals the relative abundances use): min 15 |",
         paste0("\n", demo_case$printed), fixed = TRUE) &&
   grepl("Median reads at the 'genus' level per 'study' group:", demo_case$printed, fixed = TRUE))
none_all <- run_step(step08_file, step08_objects(normalization = "none", relative_to = "all_reads"))
ok("step 08 printout, none + all_reads: says the settings do not change the values",
   grepl("Normalization: none (the model sees the input values unchanged; preprocessing.pseudocount and relative_to do not change them",
         none_all$printed, fixed = TRUE) &&
   !grepl("pseudocount 1e-06", none_all$printed, fixed = TRUE) &&
   !grepl("ALL reads", none_all$printed, fixed = TRUE) &&
   !grepl("the totals the relative abundances use", none_all$printed, fixed = TRUE))
tss_all <- run_step(step08_file, step08_objects(normalization = "tss", relative_to = "all_reads"))
ok("step 08 printout, tss + all_reads: no pseudocount, the ALL-reads line, no contradicting label",
   grepl("Normalization: tss (no log taken, preprocessing.pseudocount is not used)", tss_all$printed, fixed = TRUE) &&
   grepl("Relative abundances divide by ALL reads", tss_all$printed, fixed = TRUE) &&
   !grepl("the totals the relative abundances use", tss_all$printed, fixed = TRUE))
cfmd_case <- run_step(step08_file, step08_objects(input_source = "cfmd"))
ok("step 08 printout, cFMD: totals called percentages, no per-group table",
   grepl("Total per sample (cFMD profiles are percentages, not reads) at the 'genus' level", cfmd_case$printed, fixed = TRUE) &&
   !grepl("Reads per sample", cfmd_case$printed, fixed = TRUE) &&
   !grepl("Median reads", cfmd_case$printed, fixed = TRUE))

# Reached only when every check above has passed.
cat("\nAll preprocess-step tests passed.\n")
