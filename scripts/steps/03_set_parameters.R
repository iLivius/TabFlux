# =============================================================================
# Step 03 of 19: Set Parameters
# =============================================================================
# Report section "Set Parameters". This code was the chunk "settings" of the
# former notebook analysis/tabflux.qmd; it is copied below unchanged, apart from
# two messages, reworded so they no longer speak of the notebook or of rendering;
# the comments on learner_fallback, which now describe the majority-class
# stand-in of every learner and its records; the line that turns
# execution.num_threads "auto" into a number, with the comment above it: "auto"
# now counts the cores this R process may use (parallelly::availableCores()),
# no longer every core of the machine (parallel::detectCores()), and permutation
# importance, like SHAP, starts no more worker processes than that; the comment
# on num_jobs "auto", which now says that with dataset.group set it counts the
# groups, and no longer points to step 13's TabPFN setting, which is gone; and
# the two notes on the run folder ("Created new directory:", "Using existing
# directory:"), with a comment above them: they name the folder by its name, no
# longer by its full path. Added: a note, with a comment above it, when
# importance.method is "perm" and mlp or tabpfn is among the learners: step 19
# explains such a best model with SHAP instead.
#
# What it is for
#   Turns the config into plain R variables for the later steps: which samples and
#   taxa are kept, how abundances are corrected for sequencing depth, how learners
#   are tuned, how performance is estimated (e.g. one study or site left out at a
#   time, to measure transfer to unseen groups) and where results go. Settings with
#   fixed choices are checked here, so a typo stops the run now, not hours into
#   tuning. It also sets the random seed and creates the run folder, named after
#   date, dataset, version, target and taxonomic level: runs that differ in one of
#   these do not overwrite each other, and a rerun under the same name reuses the
#   results saved there.
#
# Takes in
#   - tabflux_config (made by step 02 Methods and Libraries): the whole config
#   - WORKDIR (step 01 Project Setup) and is_absolute_path() (step 02): relative
#     paths in the config count from the project folder
#   - from step 02: report_note() (prints a note into the report),
#     cfmd_prepare_inputs() (R/tabflux_cfmd_helpers.R), the loaded packages,
#     and methods (the learners of methods.pick), only for the note on
#     importance.method "perm"
#   - files: none for your own data (step 05 reads them). With input.source = "cfmd":
#     a cFMD release from GitHub, downloaded to input.cfmd.cache_dir or reused from it
#     (if set, the environment variable GITHUB_TOKEN is sent with the request for
#     the release's file list; without it GitHub allows few such requests per hour).
#   - for execution.num_threads "auto": the limits on the cores this R process may
#     use, read by parallelly::availableCores(): a container's CPU limit (docker
#     run --cpus), a job scheduler's allocation (variables such as
#     SLURM_CPUS_PER_TASK, also for PBS, SGE and LSF), the CPUs the process is
#     pinned to, and the R option mc.cores.
#
# What it does (in code order; each block reads one part of the config)
#   1. execution: log level of mlr3 and bbotk (its tuning engine); the seed, then
#      set.seed(seed); num_threads ("auto" = the cores this R process may use,
#      see Takes in); num_jobs (parallel workers per tuning; "auto" is resolved
#      in step 09); the size limit for data sent to worker processes; progress
#      bars.
#   2. Helpers: taxonomic-level spellings (raw, lowercase key, label, file-safe
#      "slug"), the run-folder name, `%||%` ("x, or y when x is NULL or has no
#      elements"; an empty text "" counts as a value) and sanitize_feature_names()
#      (taxon names -> valid, unique column names).
#   3. term_min (time cap, SVM tuning only) and tuning_selection (how the final
#      setting is picked); preprocessing: class-size floor, share of samples and of
#      taxa kept, SMOTE (synthetic samples for small classes), feature filter,
#      wrapper feature selection (refits on ever smaller taxon sets), cheaper
#      tuning, learner fallback, normalisation (none, tss, tss_log, tss_clr) with
#      its pseudocount and relative_to, calibration; importance (shap, perm, none;
#      with perm and mlp or tabpfn among the learners, a note that step 19
#      explains them with SHAP should one be the best model).
#   4. dataset: id, version, target column, grouping column (study, site ...),
#      protected attribute for fairness metrics (must differ from the grouping
#      column), one taxonomic level (several: stop, use the wrapper), positive class.
#   5. input: training and external-test paths; input.source = "cfmd" builds the
#      three training files from a cFMD release; relative paths made full; stops if
#      no or both input layouts are set or the test set is incomplete. output.dir
#      (empty = project folder): created, and must be writable.
#   6. evaluation: internal test share; outer folds (the splits the reported
#      performance comes from: subsampling, cv, repeated_cv, loo, or lodo = one
#      group out at a time, needs dataset.group) with number and repeats; nested
#      (selection and tuning redone in every fold); prior correction; inner
#      (tuning) folds. Then plot, SMOTE and SHAP settings.
#   7. Run folder save_dir = <output folder>/<run_date>_<dataset.id>_<version>_
#      target_<target>_tax_<level>_saved_learners (empty run_date = today), created
#      if missing, with its metrics/ subfolder.
#
# Produces (plain R variables that later steps read by name)
#   - seed -> steps 09, 11, 13, 14, 15, 18, 19 base their own seeds on it
#   - num_threads -> steps 09, 11, 13, 14, 19; num_jobs -> steps 09, 13
#   - min_samples_per_class, samples_to_keep, feat_to_keep -> step 06 Preprocess
#     Data; smote, filtering, selecting, the SMOTE thresholds -> step 10 Prepare
#     Modeling Inputs (selecting also 11, 12, 14; smote also 14); normalization,
#     pseudocount, relative_to -> steps 08 Normalize Abundances and 18 External
#     Test Set (normalization also 12)
#   - term_min, tuning_selection, fast_tuning, learner_fallback -> steps 13 Train
#     models and 14 Benchmark (step 09 may turn fast_tuning off; learner_fallback
#     also 15 and 19); calibration -> 14; importance_method and SHAP settings -> 19
#   - eval_* -> step 09 Define Task (test split, outer and inner folds); some also
#     later: prior correction (10, 11, 13-15, 18), nested and outer (14), inner
#     folds (13, 14)
#   - target, group_col, pta, positive_class, the tax_level spellings -> step 05
#     Import Data onward (step 06 fills an empty positive_class with the rarer
#     class of a two-class target); format_tax_level_label(),
#     sanitize_feature_names(), the input paths, input_source and three_file_input
#     -> step 05; the external-test paths, external_test_configured and `%||%`
#     -> step 18
#   - ds, ver, tax_levels (and target) -> step 04 Report title; viz_* -> steps 07
#     and 12
#   - session settings, not variables: the mlr3/bbotk log levels, the size limit
#     for data sent to worker processes (option future.globals.maxSize) and the
#     progress-bar handler -> every later step (messages and limits, not results)
#   - save_dir, metrics_dir (created here, with the output folder) -> steps 05, 08,
#     11, 13-15, 17-19 save results there. scripts/tabflux_run_level.R waits for
#     save_dir (and stops if TABFLUX_RUN_DIR names a different folder), then keeps
#     every step's report output in save_dir/report_parts/;
#     scripts/run_multi_tax_levels.R rebuilds the folder name to find metrics/.
#   - cFMD input only: the downloads and three input files in the cache folder
#   - in the report: "Created new directory: <run folder name>" on a fresh run,
#     or "Using existing directory: <run folder name>" (the name only, not the
#     full path); with cFMD input also the cFMD notes and "Input source: cFMD
#     <release>, <n> samples x <n> taxa ..."; with importance.method "perm"
#     and mlp or tabpfn picked, the note that step 19 explains that learner
#     with SHAP if it turns out best
#
# Random numbers
#   set.seed(seed) right after execution.seed is read; nothing else here draws
#   (cfmd_prepare_inputs() included). Step 06 uses this stream first: a per-class
#   subsample (slice_sample) and a full row shuffle (sample_frac) fix the order of
#   the samples, and with it the row ids that later fold draws, model fits and SHAP
#   row choices work on. Step 07 then takes plot-only draws from it (row thinning
#   above viz_downsample_threshold, t-SNE start positions), which change only its
#   pictures. Later steps set their own seeds from seed, e.g. set.seed(seed + 300)
#   in step 09 before the outer folds are drawn.
#
# To run it by hand: run steps 01 and 02 first in the same R session; it creates the
# run folder (or reuses one of the same name). Normally scripts/tabflux_run_level.R
# runs all 19 steps (see docs/getting-started/interactive.md).
# =============================================================================

# ---- Step code (moved from the notebook chunk "settings") ----
# ── Execution settings ─────────────────────────────────────────────────────────
# Verbosity of mlr3 and bbotk (optimizer) loggers: "warn", "info", "debug", etc.
log_threshold <- as.character(tabflux_config$execution$log_threshold[[1]])
lgr::get_logger("mlr3")$set_threshold(log_threshold)
lgr::get_logger("bbotk")$set_threshold(log_threshold)

seed <- as.integer(tabflux_config$execution$seed[[1]])   # global RNG seed for reproducibility
set.seed(seed)

# num_threads: cores used *inside* a single learner (e.g. ranger/xgboost internal parallelism).
# Set to "auto" to use every core this R process may use, or an integer to cap usage.
# "auto" asks parallelly::availableCores(), not parallel::detectCores(): the
# latter counts every core of the machine, also those a limit keeps from this
# process. availableCores() takes the smallest of these limits: a container's
# CPU limit (docker run --cpus), a job scheduler's allocation (Slurm, PBS, SGE,
# LSF), the CPUs the process is pinned to (CPU affinity) and the R option
# mc.cores. Without any limit it gives the same number as detectCores().
# num_threads also decides how many worker R processes start (at most
# num_threads for num_jobs "auto", step 09), and the parallelly package,
# which the future package uses to start them, warns when there are more of
# them than availableCores() reports and refuses more than three times as
# many. (Permutation importance and SHAP with the R learners, step 19, start
# up to num_threads worker processes too, but never more than
# availableCores(), nor, for SHAP, more than there are samples to explain.)
# as.integer() keeps the bare number: availableCores() names it after the
# limit that set it (e.g. "cgroups2.cpu.max" for docker run --cpus).
num_threads_cfg <- tabflux_config$execution$num_threads[[1]]
if (is.character(num_threads_cfg) && identical(num_threads_cfg, "auto")) {
  num_threads <- as.integer(parallelly::availableCores())
} else {
  num_threads <- as.integer(num_threads_cfg)
}

# num_jobs: parallel R worker processes inside one tuning, i.e. how many inner
# folds / model fits run at the same time. The methods themselves are not
# parallel: train_methods() (R/tabflux_training_helpers.R) tunes them in a loop.
# "auto" = one worker per group when dataset.group is set, else one per inner
# fold (evaluation.inner_folds), capped by num_threads; step 09 (Define Task)
# resolves it once the groups are known. An integer pins it. With TabPFN in
# the run, train_methods() tunes TabPFN without workers and the R learners
# with this many.
num_jobs_cfg <- tabflux_config$execution$num_jobs[[1]]
num_jobs <- if (is.character(num_jobs_cfg) && tolower(num_jobs_cfg) %in% c("auto", "kfold")) {
  "auto"
} else {
  as.integer(num_jobs_cfg)
}

# Cap the size of objects that future is allowed to copy to worker processes.
# Increase this if large data objects cause "globals too large" errors.
future_globals_max_gb <- as.numeric(tabflux_config$execution$future_globals_max_gb[[1]])
options(future.globals.maxSize = future_globals_max_gb * 1024^3)

# Register progressr progress bars so long loops print updates to the console.
# Falls back to a plain text bar if the global handler is unavailable
# (e.g. when rendering non-interactively via Quarto CLI).
enable_progress_handlers <- function() {
  tryCatch({
    progressr::handlers(global = TRUE)
    invisible(TRUE)
  }, error = function(e) {
    message(
      "Skipping global progressr handlers in this run: ",
      conditionMessage(e)
    )
    tryCatch({
      progressr::handlers("txtprogressbar")
    }, error = function(e2) {
      message("Could not register local progressr handlers either: ", conditionMessage(e2))
    })
    invisible(FALSE)
  })
}

enable_progress_handlers()

# Turn the dataset.tax_level config value into a plain character vector.
# config.yaml may give one string ("genus") or a list of levels (the batch
# script renders one notebook per level; here more than one is an error).
# Same helper as in scripts/run_multi_tax_levels.R — keep the two in sync.
normalize_tax_levels_input <- function(x) {
  if (is.null(x)) {
    return("")
  }

  if (is.list(x)) {
    x <- unlist(x, recursive = TRUE, use.names = FALSE)
  }

  x <- trimws(as.character(x))
  x <- x[!is.na(x)]
  if (!length(x)) {
    return("")
  }

  x
}

# Validate a taxonomy-level string and return it lowercased. Empty or missing
# gives "" (nothing configured); "ASV" gives "asv" — different strings, hence
# the nzchar(tax_level_key) && !(tax_level_key %in% c("asv", "sgb")) test in the
# import chunk and the external-test guard before aggregating to a rank.
#
# "sgb" names the same thing again: the finest level the input provides, no
# aggregation. A shotgun profile's finest unit is a species-level genome bin,
# not an amplicon variant, so "ASV" in a report title would be wrong. Code that
# decides whether to aggregate treats "asv" and "sgb" alike; the list below is
# the only place that knows about both.
canonical_tax_level_value <- function(x = "") {
  valid_tax_levels <- c("", "asv", "sgb", "phylum", "class", "order", "family", "genus", "species")

  if (is.null(x) || length(x) == 0) {
    return("")
  }

  tax_level_value <- trimws(as.character(x[[1]]))
  if (is.na(tax_level_value) || !nzchar(tax_level_value)) {
    return("")
  }

  tax_level_key <- tolower(tax_level_value)
  if (!(tax_level_key %in% valid_tax_levels)) {
    stop(
      "Parameter 'tax_level' must be one of: \"\", \"ASV\", \"SGB\", \"phylum\", ",
      "\"class\", \"order\", \"family\", \"genus\", or \"species\"."
    )
  }

  tax_level_key
}

# Return a display label for the taxonomy level ("ASV", "genus", etc.) for use in plot titles.
format_tax_level_label <- function(x = "") {
  tax_level_key <- canonical_tax_level_value(x)
  if (identical(tax_level_key, "sgb")) {
    return("SGB")
  }
  if (!nzchar(tax_level_key) || identical(tax_level_key, "asv")) {
    return("ASV")
  }

  tax_level_key
}

# Lowercase version of the tax level label used in directory and file names
# (a "slug" = a short form of a name that is safe in file and folder names:
# letters, digits and dashes only). Must match the copy in
# scripts/run_multi_tax_levels.R, which recomputes the folder names.
make_tax_level_slug <- function(x = "") {
  tolower(format_tax_level_label(x))
}

# Turn the outcome column name into a file-name-safe version (letters, digits
# and dashes only, lowercase) so it can be used in output folder names.
make_target_slug <- function(x = "") {
  value <- trimws(as.character(x[[1]] %||% ""))
  if (!nzchar(value)) {
    value <- "unspecified"
  }
  value <- gsub("[^A-Za-z0-9]+", "-", value)
  value <- gsub("^-+|-+$", "", value)
  tolower(value)
}

# `x %||% y` reads "x, or y if x is NULL/empty". make_target_slug() above uses
# it; R only looks the operator up when that function is called, so
# defining it here, after the function, is fine.
`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0) y else x
}

# Assemble the output folder name for this run:
#   <run_date>_<dataset.id>_<dataset.version>_target_<target>_tax_<level>_saved_learners
# e.g. 2026-09-24_TabFlux_demo_target_category_tax_sgb_saved_learners for the
# cFMD demo. Date + dataset + version + target + rank make each run
# self-describing and stop runs from overwriting each other. Same helper as in
# the batch script.
build_tax_level_save_dir <- function(run_date, ds, ver, tax_level = "", target = "") {
  paste(
    run_date,
    ds,
    ver,
    paste0("target_", make_target_slug(target)),
    paste0("tax_", make_tax_level_slug(tax_level)),
    "saved_learners",
    sep = "_"
  )
}

# Rename taxa to names R accepts as column names, unquoted and unique. mlr3's
# feature selection uses column names as its own setting names, so a taxon like
# "Candidatus [Brocadia] sp. 1", or one starting with a digit, breaks it.
# Input: the columns of asv_df (import chunk, called once).
# Output: a tibble of original name → model name plus a 'renamed' flag. It stays
# in memory as feature_name_map, which the external-test chunk uses to translate
# back; the import chunk adds the figure label of each feature (feature_label),
# which the Feature Importance chunk shows. The feature_name_map.csv copy is for
# use outside this notebook and nothing here reads it back.
sanitize_feature_names <- function(feature_names,
                                   tax_level = "feature",
                                   reserved_names = c(
                                     "Sample", "target", "group", "pta",
                                     ".row_id", ".class_count_tmp", "n"
                                   )) {
  original_feature_names <- as.character(feature_names)
  original_feature_names[is.na(original_feature_names)] <- ""

  # Build a prefix (e.g. "tax_genus_") put in front of names that would
  # otherwise clash with the notebook's own columns (reserved_names above).
  tax_slug <- make_tax_level_slug(tax_level)
  tax_prefix <- paste0("tax_", tax_slug, "_")

  # Step 1 – replace accented or non-Latin letters (é, µ, Greek symbols) with
  # the nearest plain letter, so later R tools don't choke on them.
  transliterated_names <- suppressWarnings(iconv(
    original_feature_names,
    from = "",
    to = "ASCII//TRANSLIT",
    sub = ""
  ))
  # iconv returns NA when transliteration fails completely; keep the original in that case.
  transliterated_names[is.na(transliterated_names)] <- original_feature_names[is.na(transliterated_names)]

  # Step 2 – strip surrounding whitespace and quotes, collapse runs of
  # punctuation/whitespace into a single dot, and remove leading/trailing dots.
  cleaned_names <- trimws(transliterated_names)
  cleaned_names <- gsub("^['\"`]+|['\"`]+$", "", cleaned_names)
  cleaned_names <- gsub("[[:space:][:punct:]]+", ".", cleaned_names)
  cleaned_names <- gsub("\\.+", ".", cleaned_names)
  cleaned_names <- gsub("^\\.+|\\.+$", "", cleaned_names)

  # Step 3 – replace empty strings or uninformative placeholders (NA, unknown…)
  # with a generic prefixed name so nothing is truly anonymous.
  placeholder_idx <- !nzchar(cleaned_names) |
    tolower(cleaned_names) %in% c("na", "nan", "null", "none", "unknown")
  cleaned_names[placeholder_idx] <- paste0(tax_prefix, "feature")

  # Step 4 – apply make.names() to guarantee syntactic validity (no leading digits, etc.)
  model_feature_names <- make.names(cleaned_names, unique = FALSE)

  # Step 5 – prefix any name that collides with internal modeling columns
  # (Sample, target, group_col, pta, …) to prevent accidental overwriting.
  reserved_idx <- tolower(model_feature_names) %in% tolower(reserved_names)
  model_feature_names[reserved_idx] <- paste0(tax_prefix, model_feature_names[reserved_idx])

  empty_idx <- !nzchar(model_feature_names)
  model_feature_names[empty_idx] <- paste0(tax_prefix, "feature")

  # Step 6 – enforce global uniqueness so every feature has a distinct column name.
  model_feature_names <- make.names(model_feature_names, unique = TRUE)

  tibble(
    feature_original = original_feature_names,
    feature_model = model_feature_names,
    renamed = feature_original != model_feature_names  # TRUE = name was changed
  )
}

# Wall-clock tuning cap in minutes (config execution.term_min, 20 min).
# get_terminator_for_method() applies it to the SVM only, whose training time
# grows steeply with sample size; the search stops when the time is gone and
# keeps the best setting found by then. The random searches (xgboost, mlp) stop
# after a fixed number of settings (40 with fast_tuning, 80 without); the other
# learners stop when their own grid or Hyperband schedule is exhausted.
term_min <- as.integer(tabflux_config$execution$term_min[[1]])  # wall-clock tuning cap in minutes, SVM only

# How the final hyperparameter setting is picked from the tuning results.
# Tuning scores every setting on two measures (balanced accuracy, logloss),
# which yields a set of equally "best" trade-offs; this rule chooses one:
#   "one_se"   – lowest logloss among the settings within one standard error
#                of the best balanced accuracy (default; see train_methods())
#   "max_bacc" – highest balanced accuracy, logloss breaks ties
tuning_selection <- as.character(tabflux_config$execution$tuning_selection[[1]])
if (!tuning_selection %in% c("one_se", "max_bacc")) {
  stop("execution.tuning_selection must be 'one_se' or 'max_bacc' (got '", tuning_selection, "').")
}

# ── Preprocessing settings ─────────────────────────────────────────────────────
# The first three act in the "Preprocess Data" chunk; smote, filtering and
# selecting are consumed in "Prepare Modeling Inputs" / "Feature Selection";
# fast_tuning and learner_fallback in "Train models" (learner_fallback also in
# "Benchmark", "Prediction" and "Feature Importance").
min_samples_per_class <- as.integer(tabflux_config$preprocessing$min_samples_per_class[[1]])  # drop classes with fewer samples than this
samples_to_keep  <- as.numeric(tabflux_config$preprocessing$samples_to_keep[[1]])   # random subsample fraction per class (1.0 = keep all)
feat_to_keep     <- as.numeric(tabflux_config$preprocessing$feat_to_keep[[1]])      # top-abundance feature fraction to retain (1.0 = keep all)
# smote: "" is not off, it means "decide later" — "Prepare Modeling Inputs"
# switches SMOTE on only when the majority/minority ratio exceeds
# smote_imbalance_threshold (below) and every class is big enough. The variants
# differ in where the synthetic minority samples go: "smote" anywhere in the
# minority class, "blsmote" only near the border with the majority class,
# "adasyn" mostly where the minority is hardest to tell apart. "none" = never.
smote            <- as.character(tabflux_config$preprocessing$smote[[1]])            # "smote" | "blsmote" | "adasyn" | "balance" | "none" | "" (auto-decide)
# Checked here because an unrecognised value is not an error later: "Prepare
# Modeling Inputs" builds no balancing step for it, so a typo (smote: true, say)
# silently trains on the imbalanced data while the report claims balancing ran.
if (!smote %in% c("", "none", "smote", "blsmote", "adasyn", "balance")) {
  stop("preprocessing.smote must be one of: '' (auto), none, smote, blsmote, adasyn, balance (got '", smote, "').")
}
# filtering: how hard the unsupervised feature filter is. TRUE behaves exactly
# like "minimal", FALSE = no filter at all. Careful: whatever is set here is
# overridden to "minimal" in "Prepare Modeling Inputs" when selecting = TRUE, so
# that the model-based selection gets to see every candidate feature.
filtering        <- tabflux_config$preprocessing$filtering[[1]]                      # "varcor" | "infogain" | "minimal" | TRUE | FALSE
# Same reason: an unrecognised value leaves preprocessing_pipe NULL and drops
# the whole robustify stage (constant-column removal, type harmonisation)
# without saying so.
if (!(isTRUE(filtering) || isFALSE(filtering) ||
      (is.character(filtering) && filtering %in% c("minimal", "varcor", "infogain")))) {
  stop("preprocessing.filtering must be TRUE, FALSE, or one of: minimal, varcor, infogain (got '", filtering, "').")
}
# selecting: run model-based ("wrapper") feature selection in the "Feature
# Selection" chunk — refit the model on ever smaller feature sets and keep what
# still works (RFE), and/or combine several such runs into one ranking
# (ensemble) — instead of trusting the plain filter above.
selecting        <- isTRUE(tabflux_config$preprocessing$selecting[[1]])              # run wrapper feature selection (RFE / ensemble FS)?
# fast_tuning: cheaper tuners (get_tuner_for_method) — successive halving on
# row subsamples instead of the full grid for glmnet/kknn/svm, 1 Hyperband
# repetition instead of 3 for ranger, and 40 random-search settings instead of
# 80 for xgboost/mlp. The Define Task chunk switches it OFF whenever there are
# < 500 samples or < 25 features, so on a few hundred samples the flag has no
# effect.
fast_tuning      <- isTRUE(tabflux_config$preprocessing$fast_tuning[[1]])           # cheaper tuners (see above); auto-off on small data
# learner_fallback: put a majority-class stand-in behind every learner, TabPFN
# included (mlr3's classif.featureless, which ignores the taxa). If a fit or a
# prediction fails, the stand-in answers in its place, so one bad setting does
# not cost hours of tuning; every answer is warned about and recorded
# (metrics/stand_in_log.csv, and the stand-in columns of fold_metrics.csv and
# benchmark_metrics.csv). With it off, the first failure stops the run.
learner_fallback <- isTRUE(tabflux_config$preprocessing$learner_fallback[[1]])      # a recorded stand-in answers for a failed fit or prediction, instead of stopping the run

# Per-sample depth normalization ("none" | "tss" | "tss_log" | "tss_clr"; TSS
# = total-sum scaling, each sample's counts divided by that sample's total,
# i.e. relative abundance) and the fixed pseudocount used before log
# transforms. Validated here so a typo in the config stops the run
# immediately instead of silently changing behaviour.
normalization <- as.character(tabflux_config$preprocessing$normalization[[1]])
if (!normalization %in% c("none", "tss", "tss_log", "tss_clr")) {
  stop("preprocessing.normalization must be one of: none, tss, tss_log, tss_clr (got '",
       normalization, "').")
}
pseudocount <- as.numeric(tabflux_config$preprocessing$pseudocount[[1]])
if (!is.finite(pseudocount) || pseudocount <= 0) {
  stop("preprocessing.pseudocount must be a positive number (got '", pseudocount, "').")
}

# Which total the relative abundances divide by (preprocessing.relative_to):
#   "level"     (default) the sample's reads at the modelled level. After
#               aggregation to a rank these are only the reads named at that
#               rank, so a sample that lost many reads to "not named here" has
#               every remaining taxon inflated;
#   "all_reads" every read of the sample, counted in the import chunk before the
#               aggregation dropped any. The proportions then sum to the share
#               of reads kept instead of to 1.
# At ASV or SGB level no read is dropped and the two are the same.
relative_to <- as.character(tabflux_config$preprocessing$relative_to[[1]] %||% "level")
if (!relative_to %in% c("level", "all_reads")) {
  stop("preprocessing.relative_to must be 'level' or 'all_reads' (got '", relative_to, "').")
}

# Probability calibration ("platt" | "none"): fitted on out-of-fold benchmark
# probabilities in the Benchmark chunk, applied to the external test set.
calibration <- as.character(tabflux_config$preprocessing$calibration[[1]])
if (!calibration %in% c("platt", "none")) {
  stop("preprocessing.calibration must be 'platt' or 'none' (got '", calibration, "').")
}

# ── Importance settings ────────────────────────────────────────────────────────
# "shap" | "perm" | "none". "none" skips the whole feature-importance chunk —
# validated here because an unrecognized value would skip the plots silently
# while still paying for the explainer setup and a model retrain.
importance_method <- as.character(tabflux_config$importance$method[[1]])
if (!importance_method %in% c("shap", "perm", "none")) {
  stop("importance.method must be one of: shap, perm, none (got '",
       importance_method, "').")
}
# Permutation importance cannot run for mlp and tabpfn (their fitted model
# lives outside R; see step 19). When one of them turns out to be the best
# model, step 19 explains it with SHAP instead, with a warning. Said here, at
# the start of the run, so that SHAP files at the end of a run that asked for
# "perm" come as no surprise. The learners are those of methods.pick
# (`methods`, step 02); the best one is known only after step 14. A level
# that importance.levels leaves out reads "none" here
# (scripts/run_multi_tax_levels.R) and gets no note.
learners_without_perm <- intersect(c("mlp", "tabpfn"), names(methods))
if (importance_method == "perm" && length(learners_without_perm) > 0) {
  report_note(sprintf(
    "importance.method is 'perm', but permutation importance cannot run for %s: if it turns out to be the best model, step 19 (Feature Importance) explains it with SHAP instead.",
    paste(learners_without_perm, collapse = " or ")
  ))
}

# ── Dataset settings ───────────────────────────────────────────────────────────
ds     <- as.character(tabflux_config$dataset$id[[1]])       # dataset identifier used in output folder names
ver    <- as.character(tabflux_config$dataset$version[[1]])  # dataset version tag (e.g. "v1")
target <- as.character(tabflux_config$dataset$target[[1]])   # metadata column name used as the outcome variable
# The grouping column (site, study, batch, ...): every sample of one group stays
# on the same side of every split. Under leave-one-dataset-out (LODO) each group
# is held out in turn, so the metrics measure transfer to an unseen group rather
# than fit within one.
# group_col and pta must not name the same column (checked below): a group held out
# of training has no samples in that fold to compute fairness gaps from.
group_col <- as.character(tabflux_config$dataset$group[[1]])  # grouping column: site / study / batch (empty = no grouping)
pta    <- as.character(tabflux_config$dataset$pta[[1]])      # protected attribute column for fairness metrics (empty = disabled)
if (nzchar(trimws(group_col)) && identical(trimws(group_col), trimws(pta))) {
  stop("dataset.group and dataset.pta both name '", trimws(group_col), "'. They cannot be the same column: ",
       "a group held out of training has no samples left in that fold to compute fairness gaps from. ",
       "Use a different protected attribute, or leave dataset.pta empty.")
}

# Taxonomic resolution: "asv" (default) or a rank name ("genus", "species", etc.).
# Only one level per notebook run; use run_multi_tax_levels.R for batch runs.
tax_levels <- normalize_tax_levels_input(tabflux_config$dataset$tax_level)
if (length(tax_levels) > 1) {
  stop(
    "Multiple taxonomic levels detected in 'dataset.tax_level'. ",
    "Run 'Rscript scripts/run_multi_tax_levels.R', which runs the levels one at a time, ",
    "or keep a single level in the config."
  )
}
# Three spellings of the same setting. The display label ("ASV", "SGB" or the
# rank name) is built in the import chunk as feature_level.
tax_level       <- tax_levels[[1]]                        # raw value from config (e.g. "genus")
tax_level_key   <- canonical_tax_level_value(tax_level)  # lowercase validated key  (e.g. "genus")
tax_level_slug  <- make_tax_level_slug(tax_level)        # file-name-safe form      (e.g. "genus")

positive_class <- as.character(tabflux_config$dataset$positive_class[[1]])  # class treated as positive in binary tasks (empty = auto-select minority)

# ── Input paths ────────────────────────────────────────────────────────────────
# Two input layouts are supported (see the import chunk for the details):
#   Three-file (recommended): counts_path + taxa_path + meta_path
#   Legacy single-file:       asv_path + meta_path
counts_path <- as.character(tabflux_config$input$counts_path[[1]])  # feature_id + raw counts per sample
taxa_path   <- as.character(tabflux_config$input$taxa_path[[1]])    # feature_id + sequence/ranks/taxonomy
asv_path    <- as.character(tabflux_config$input$asv_path[[1]])     # legacy combined feature table
meta_path   <- as.character(tabflux_config$input$meta_path[[1]])    # sample metadata CSV

# Optional external test set (three-file layout). Predictions and per-group
# metrics are produced after the internal evaluation when these are set.
test_counts_path <- as.character(tabflux_config$input$test_counts_path[[1]])
test_taxa_path   <- as.character(tabflux_config$input$test_taxa_path[[1]])
test_meta_path   <- as.character(tabflux_config$input$test_meta_path[[1]])
test_group       <- as.character(tabflux_config$input$test_group[[1]])  # metadata column for per-group test metrics ("" = overall only)

# Resolve relative input paths against the project root so knitr's working-directory
# restoration between chunks does not cause file-not-found errors.
resolve_input_path <- function(path) {
  if (nzchar(path) && !is_absolute_path(path)) file.path(WORKDIR, path) else path
}

# ── Input source: your own files, or a public cFMD release ────────────────────
# input.source = "cfmd" replaces the three training paths with files built from
# a release of the curated Food Metagenomic Data (SegataLab/cFMD): profiles are
# downloaded, cached by content hash and rewritten in the same counts / taxa /
# metadata layout, so everything below runs unchanged. Settings under
# input.cfmd, details in R/tabflux_cfmd_helpers.R. input.test_* is untouched.
input_source <- tolower(as.character(tabflux_config$input$source[[1]]))
if (!input_source %in% c("files", "cfmd")) {
  stop("input.source must be 'files' or 'cfmd' (got '", input_source, "').")
}
if (input_source == "cfmd") {
  cfmd_cfg <- tabflux_config$input$cfmd
  cfmd_datasets <- unlist(cfmd_cfg$datasets, use.names = FALSE)
  cfmd_files <- cfmd_prepare_inputs(
    repo = as.character(cfmd_cfg$repo[[1]]),
    ref = as.character(cfmd_cfg$ref[[1]]),
    data_path = as.character(cfmd_cfg$data_path[[1]]),
    datasets = if (length(cfmd_datasets)) as.character(cfmd_datasets) else NULL,
    completeness_threshold = as.numeric(cfmd_cfg$completeness_threshold[[1]]),
    min_samples_per_dataset = as.integer(cfmd_cfg$min_samples_per_dataset[[1]]),
    cache_dir = resolve_input_path(as.character(cfmd_cfg$cache_dir[[1]]))
  )
  counts_path <- cfmd_files$counts_path
  taxa_path   <- cfmd_files$taxa_path
  meta_path   <- cfmd_files$meta_path
  asv_path    <- ""
  cat(sprintf("Input source: cFMD %s, %d samples x %d taxa from %d datasets\n",
              as.character(cfmd_cfg$ref[[1]]), cfmd_files$n_samples, cfmd_files$n_features, cfmd_files$n_datasets))
}
counts_path      <- resolve_input_path(counts_path)
taxa_path        <- resolve_input_path(taxa_path)
asv_path         <- resolve_input_path(asv_path)
meta_path        <- resolve_input_path(meta_path)
test_counts_path <- resolve_input_path(test_counts_path)
test_taxa_path   <- resolve_input_path(test_taxa_path)
test_meta_path   <- resolve_input_path(test_meta_path)

# Exactly one training input layout must be configured.
three_file_input <- nzchar(counts_path) && nzchar(taxa_path)
if (!three_file_input && !nzchar(asv_path)) {
  stop("No training input configured: set input.counts_path + input.taxa_path ",
       "(recommended) or the legacy input.asv_path.")
}
if (three_file_input && nzchar(asv_path)) {
  stop("Both input layouts are configured. Set either counts_path + taxa_path ",
       "or asv_path, not both.")
}

# The external test set is optional, but half-configured is an error — caught
# here, at the start, not hours later when the external chunk finally runs.
external_test_configured <- nzchar(test_counts_path)
if (external_test_configured && !nzchar(test_meta_path)) {
  stop("input.test_counts_path is set but input.test_meta_path is not. ",
       "The external test set needs both.")
}
if (external_test_configured && !nzchar(test_taxa_path) &&
    nzchar(tax_level_key) && !(tax_level_key %in% c("asv", "sgb"))) {
  stop("The external test set must be aggregated to the '", tax_level_key,
       "' level, which needs its taxonomy: set input.test_taxa_path.")
}

# ── Output / run settings ──────────────────────────────────────────────────────
run_date <- as.character(tabflux_config$output$run_date[[1]])   # date prefix for the output folder (empty = today)
# Where the run folder and the report are written. Empty means the project
# root, the usual case. A container mounts a volume and points this at it, so
# results survive the container; the code stays read-only in the image.
output_dir <- as.character(tabflux_config$output$dir[[1]] %||% "")
output_dir <- if (nzchar(output_dir)) resolve_input_path(output_dir) else WORKDIR
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
# Stop here if results cannot be written, rather than hours later. file.access()
# mode 2 tests write permission (0 = allowed). A common cause: a folder that
# Docker created as root for a bind mount, used by a container that runs as you.
if (file.access(output_dir, 2) != 0) {
  stop("Cannot write to the output folder '", output_dir, "' (output.dir). ",
       "Check that it exists and belongs to the user running TabFlux.")
}

# ── Evaluation design ─────────────────────────────────────────────────────────
# How the reported performance is estimated (config `evaluation`; terms defined
# at the top of R/tabflux_evaluation_helpers.R). Two independent decisions:
# test_split reserves an internal test set before anything learns (0 = none);
# outer/nested/inner say how the training-data estimate is made. The outer folds
# are what gets reported; nested = TRUE repeats feature selection and tuning
# inside every fold. The reserved and external test sets are scored once by the
# final models, in Prediction and External Test.
eval_test_split    <- as.numeric(tabflux_config$evaluation$test_split[[1]])
eval_outer         <- tolower(as.character(tabflux_config$evaluation$outer[[1]]))
eval_outer_folds   <- as.integer(tabflux_config$evaluation$outer_folds[[1]])
eval_outer_repeats <- as.integer(tabflux_config$evaluation$outer_repeats[[1]])
eval_nested        <- isTRUE(tabflux_config$evaluation$nested[[1]])
# evaluation.prior_correction: every learner's predicted category is the largest
# probability divided by the class's training frequency (apply_prior_correction(),
# training helpers) - the decision rule balanced accuracy rewards. Default TRUE.
eval_prior_correction <- !isFALSE(tabflux_config$evaluation$prior_correction[[1]])
eval_inner         <- tolower(as.character(tabflux_config$evaluation$inner[[1]]))
eval_inner_folds   <- as.integer(tabflux_config$evaluation$inner_folds[[1]])
eval_inner_repeats <- as.integer(tabflux_config$evaluation$inner_repeats[[1]])
if (is.na(eval_test_split) || eval_test_split < 0 || eval_test_split >= 0.5) {
  stop("evaluation.test_split must be 0 (no internal test set) or a fraction below 0.5 (got ", eval_test_split, ").")
}
if (!eval_outer %in% c("subsampling", "cv", "repeated_cv", "loo", "lodo")) {
  stop("evaluation.outer must be one of: subsampling, cv, repeated_cv, loo, lodo (got '", eval_outer, "').")
}
if (!eval_inner %in% c("auto", "cv", "repeated_cv", "loo")) {
  stop("evaluation.inner must be one of: auto, cv, repeated_cv, loo (got '", eval_inner, "').")
}
if (eval_outer == "lodo" && !nzchar(trimws(group_col))) {
  stop("evaluation.outer = 'lodo' needs dataset.group set to the grouping column (study, site, ...).")
}

# ── Visualization settings ────────────────────────────────────────────────────
viz_downsample_threshold <- as.integer(tabflux_config$visualization$downsample_threshold[[1]])  # max samples before PCA/t-SNE downsampling kicks in
viz_downsample_size      <- as.integer(tabflux_config$visualization$downsample_size[[1]])       # number of samples to keep after downsampling
viz_prevalence_threshold <- as.numeric(tabflux_config$visualization$prevalence_threshold[[1]])  # min feature prevalence (fraction of samples > 0) for ordination plots

# ── SMOTE settings ────────────────────────────────────────────────────────────
# One class-size rule for everything: the same
# min_samples_per_class that drops tiny classes also guards SMOTE.
smote_min_samples_per_class <- min_samples_per_class                                                  # minimum class size required to apply SMOTE safely
smote_imbalance_threshold   <- as.numeric(tabflux_config$preprocessing$smote_imbalance_threshold[[1]])  # majority/minority ratio above which SMOTE is triggered

# ── SHAP settings ─────────────────────────────────────────────────────────────
# SHAP splits one prediction into a contribution per feature, estimated by
# querying the model again and again with feature values swapped in from other
# samples. shap_sample_size = how many such draws per Shapley value; more =
# steadier numbers, proportionally slower. TabPFN re-runs the whole model for
# every draw, so it gets a smaller number (tabpfn_shap_sample_size) and SHAP is
# computed for at most tabpfn_shap_max_rows training samples.
shap_max_rows            <- as.integer(tabflux_config$importance$shap_max_rows[[1]])        # training rows explained, any learner
shap_sample_size_default <- as.integer(tabflux_config$importance$shap_sample_size[[1]])     # draws per Shapley value, see above (all models except TabPFN)
tabpfn_shap_sample_size  <- as.integer(tabflux_config$importance$tabpfn_shap_sample_size[[1]])  # reduced sample size for TabPFN (very slow per-query)
tabpfn_shap_max_rows     <- as.integer(tabflux_config$importance$tabpfn_shap_max_rows[[1]])     # max training rows to compute SHAP for in TabPFN mode

# ── Output folder for this run ─────────────────────────────────────────────────
# Everything a later reader or an external prediction needs lands here:
# <method>_tuned_learner.rds / _tuned_instance.rds (train models chunk),
# feature_name_map.csv (import), normalization.json + reference_features.csv
# (normalize), and metrics/ with every exported CSV. The batch script passes a
# fixed run_date so all taxonomic levels of one batch share the same date.
if (run_date == "" || is.na(run_date)) {
  run_date <- as.character(Sys.Date())
}
# Save each run in its own dated folder so old results are not overwritten and finished tuning can be picked up again
save_dir <- file.path(output_dir, build_tax_level_save_dir(
  run_date = run_date,
  ds = ds,
  ver = ver,
  tax_level = tax_level,
  target = target
))
metrics_dir <- file.path(save_dir, "metrics")

# The two notes name the run folder by its name only (basename(): the last
# part of the path). The name holds the date, dataset, version, target and
# level, which is what tells runs apart; the full path would only show where
# output.dir sits on this machine. The error keeps the full path: it is for
# the person who has to fix the folder.
if (!dir.exists(save_dir)) {
  dir.create(save_dir, recursive = TRUE)
  if (!dir.exists(save_dir)) stop("Could not create the run folder '", save_dir, "'.")
  report_note("Created new directory: ", basename(save_dir))
} else {
  report_note("Using existing directory: ", basename(save_dir))
}
# Create the metrics folder up front: several chunks before "Save Metrics"
# already export CSVs into it (selected features, predictions, LODO metrics),
# and on a fresh run the folder would otherwise not exist yet.
dir.create(metrics_dir, recursive = TRUE, showWarnings = FALSE)
# ---- End of step code ----
