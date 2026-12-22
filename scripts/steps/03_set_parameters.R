# =============================================================================
# Step 03 of 19: Set Parameters
# =============================================================================
# Why this step
#   Turns the config into plain R variables that the later steps read: which
#   samples and taxa are kept, how counts are corrected for sequencing depth,
#   how learners are tuned and how performance is estimated. Only step 04
#   reads the config itself (title, author). A typo, a value out of range or
#   a missing input file stops the run here, not hours into tuning. Also sets
#   the seed and creates the run folder, so runs do not overwrite each other
#   and a rerun reuses what was saved.
#
# Takes in
#   - step 01: WORKDIR
#   - step 02: tabflux_config, methods, is_absolute_path(), helpers from R/
#   - files: cFMD input only, the release on GitHub or its copy in the cache
# What it does (in code order)
#   1. execution settings: log level, seed, cores, workers, progress bars
#   2. helpers: level spellings, run-folder name, `%||%`, valid taxon names
#   3. tuning, preprocessing and importance settings, with checks
#   4. dataset settings (one taxonomic level; group and pta must differ)
#   5. input paths (input.source "cfmd" builds the training files), checked
#      and tested to exist; output folder, created and tested for write access
#   6. evaluation design and plot settings, checked; SMOTE and SHAP settings
#   7. creates the run folder save_dir (stops if not writable) and metrics/;
#      stops a rerun into a folder whose saved results came from other input
#      or settings
# Produces (each block below names the steps that read its variables)
#   - one R variable per setting (seed, num_threads, smote, eval_*, ...)
#     -> steps 04-19; format_tax_level_label() -> steps 04 and 05;
#     sanitize_feature_names() -> step 05; `%||%` -> step 18
#   - save_dir (run folder), metrics_dir -> steps 05, 08, 11, 13-15, 17-19
#     write there; the step runner saves report output in save_dir/report_parts/
#   - save_dir/input_record.csv: the input files' checksums and data settings,
#     compared by this step on a rerun
#   - R session settings: mlr3/bbotk log level, future.globals.maxSize,
#     progress bars; cFMD input only: downloads and input files in the cache
#   - In the report: "Created new directory: <run folder name>" or "Using
#     existing directory: <run folder name>"; with cFMD input the cFMD notes,
#     warnings and "Input source: cFMD ..."; with importance.method "perm"
#     and mlp or tabpfn picked, a note that step 19 may explain that learner
#     with SHAP
# Random numbers
#   set.seed(seed); nothing else here draws (cfmd_prepare_inputs() included).
#   Steps 06 and 07 draw from this stream; steps 09, 11, 13-15, 18 and 19 base
#   their own seeds on seed (see the seed block below).
# Run by hand: run steps 01 and 02 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs all 19.
# Former notebook chunk: "settings" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# ── Execution settings ─────────────────────────────────────────────────────────
# Every setting in this step is read from tabflux_config, the config as step 02
# loaded it (defaults filled in for keys the file leaves out).
# Config `execution` (term_min and tuning_selection are read under Tuning
# settings, below): log level, seed, cores, workers, data limit per worker;
# then the progress bars. The seed changes the results; so can num_jobs, which
# sets how many random settings xgboost and mlp try per batch (see step 09).

# Log level of mlr3 and bbotk (its tuning engine): "off" (default), "warn",
# "info", "debug". Set for the whole R session, so it holds in later steps.
# Checked here: lgr's own error for an unknown level names no setting (and
# lists "off" as allowed). YAML reads a bare off (also no, false) as the
# logical FALSE, not as the text "off"; the user meant "off", so FALSE
# becomes "off". tolower(): lgr knows only lowercase names, so "Off" or
# "WARN" are accepted too.
log_threshold_cfg <- tabflux_config$execution$log_threshold[[1]]
if (isFALSE(log_threshold_cfg)) {
  log_threshold_cfg <- "off"
}
log_threshold <- tolower(as.character(log_threshold_cfg))
allowed_log_thresholds <- c("off", "fatal", "error", "warn", "info", "debug", "trace", "all")
if (length(log_threshold) != 1 || !(log_threshold %in% allowed_log_thresholds)) {
  stop("execution.log_threshold must be one of: ", paste(allowed_log_thresholds, collapse = ", "),
       " (got '", paste(log_threshold_cfg, collapse = ", "), "'). ",
       "Write it in quotes, e.g. log_threshold: \"warn\".", call. = FALSE)
}
lgr::get_logger("mlr3")$set_threshold(log_threshold)
lgr::get_logger("bbotk")$set_threshold(log_threshold)

# The run's seed (default 42). set.seed() starts the stream that steps 06 and
# 07 draw from: step 06 first (class subsample, row shuffle: they fix the
# sample order and the row ids), then step 07's plots. Nothing else in this
# step draws. Steps 09, 11, 13-15, 18 and 19 base their own seeds on it (e.g.
# step 09: seed + 300).
seed <- as.integer(tabflux_config$execution$seed[[1]])
set.seed(seed)

# num_threads: the CPU cores TabFlux may use. ranger and xgboost split them
# among the fits that run at the same time, and num_threads caps num_jobs
# "auto" (step 09) and the worker processes of feature importance (step 19).
# Read by steps 09, 11, 13, 14 and 19.
# "auto" = the cores this R process may use: parallelly::availableCores()
# takes the smallest of: the machine's cores, a container's CPU limit (docker
# run --cpus), a job scheduler's allocation (Slurm, PBS, SGE, LSF), the CPUs
# the process is pinned to and the R option mc.cores. parallel::detectCores()
# would count every core of the machine instead; parallelly, which future uses
# to start worker processes, warns when there are more of them than
# availableCores() and refuses more than three times as many.
# as.integer() keeps the bare number (availableCores() names it after the
# limit that set it, e.g. "cgroups2.cpu.max" for docker run --cpus).
# "auto" is matched in any letter case ("Auto"). Any other value must be a
# whole number of 1 or more, checked here by read_whole_number_setting()
# (R/tabflux_config_helpers.R): 0, -1 or a word such as "all" (common ways
# to say "all cores" elsewhere) would otherwise pass and stop the run in step
# 11 or 13 with a ranger or R error that does not name this setting.
num_threads_cfg <- tabflux_config$execution$num_threads[[1]]
if (is.character(num_threads_cfg) && identical(tolower(num_threads_cfg), "auto")) {
  num_threads <- as.integer(parallelly::availableCores())
} else {
  num_threads <- read_whole_number_setting(
    num_threads_cfg, "execution.num_threads", minimum = 1,
    hint = " For all the cores this run may use, write auto."
  )
}

# num_jobs: parallel R worker processes inside one tuning, i.e. how many
# inner-fold fits run at the same time. The learners themselves are tuned one
# after another by train_methods() (R/tabflux_training_helpers.R), TabPFN
# without workers (one fit at a time). "auto" (or "kfold", read the same way)
# is resolved in step 09 once the groups are known: one worker per group when
# dataset.group is set, else one per inner fold (evaluation.inner_folds), at
# most num_threads. A number pins it. Read by steps 09 and 13.
# A number is checked like num_threads: a typo ("atuo") would otherwise stop
# step 13 with "missing value where TRUE/FALSE needed", and 0 or -1 would
# quietly run the tuning on one worker.
num_jobs_cfg <- tabflux_config$execution$num_jobs[[1]]
num_jobs <- if (is.character(num_jobs_cfg) && tolower(num_jobs_cfg) %in% c("auto", "kfold")) {
  "auto"
} else {
  read_whole_number_setting(
    num_jobs_cfg, "execution.num_jobs", minimum = 1,
    hint = " Or write auto (one worker per group or inner fold)."
  )
}

# Size limit (GB, default 2) for the data future copies to each worker process,
# set as the R option future.globals.maxSize for the rest of the run. Raise it
# when future refuses to send a worker its data (an error naming that option).
# Step 19 reads future_globals_max_gb too: before it starts SHAP workers, it
# checks that they can receive their data.
# Checked here, at the start of the run. A unit ("8GB"), other text, 0 or a
# negative number would otherwise fail only when the first workers start
# (tuning in step 13 with num_jobs above 1, or step 19 after all the
# training), with a future message that does not name this setting.
# suppressWarnings(): the stop below names the key; R's "NAs introduced by
# coercion" does not. is.na(), not is.finite(), so that .inf (YAML for
# infinity) still removes the limit. 0.001 GB is far below anything a real
# run sends, but keeps 0 ("no limit" in some tools) from passing.
future_globals_max_gb_cfg <- tabflux_config$execution$future_globals_max_gb[[1]]
future_globals_max_gb <- suppressWarnings(as.numeric(future_globals_max_gb_cfg))
if (length(future_globals_max_gb) != 1 || is.na(future_globals_max_gb) || future_globals_max_gb < 0.001) {
  stop("execution.future_globals_max_gb must be a plain number of GB, 0.001 or more, without a unit, ",
       "e.g. 8 (.inf removes the limit); got '", paste(future_globals_max_gb_cfg, collapse = ", "), "'.",
       call. = FALSE)
}
options(future.globals.maxSize = future_globals_max_gb * 1024^3)

# Progress bars: mlr3 (resample(), benchmark()) and bbotk report progress
# through the progressr package. enable_progress_handlers() asks progressr to
# show it for the whole R session (handlers(global = TRUE)). R refuses that
# while any code that catches errors or messages is active, such as the
# tryCatch() below (and the step runner), so the fallback always runs: it
# prints a message (console; under the step runner also the step's log,
# output.txt, never the report) and selects the plain text bar. That bar
# shows only inside progressr::with_progress(), which no step calls, so a run
# shows no progress bar.
# Returns, invisibly, TRUE when the global handler is in place, else FALSE.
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

# ── Helpers: taxonomic level, run-folder name, taxon names ─────────────────────

# Turn dataset.tax_level into a plain character vector: YAML gives a string
# for one level and a list for several; missing or empty gives "" (= ASV
# level). Used once, for tax_levels below, which stops on more than one level.
# The wrapper (scripts/run_multi_tax_levels.R) has a copy: keep the two in sync.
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

# Check one taxonomic level and return its lowercase key: "", "asv", "sgb" or
# a rank (phylum ... species); anything else stops the run. "" (nothing set),
# "asv" and "sgb" all mean "no aggregation, keep the finest level the input
# provides"; step 05 (aggregate_requested) and the external-test check below
# both test nzchar(key) && !(key %in% c("asv", "sgb")). "sgb" is for shotgun
# profiles, whose finest unit is a species-level genome bin, not an amplicon
# sequence variant, so that reports and folder names say "SGB", not "ASV".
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

# Display label of a level: "ASV" (also for ""), "SGB", or the rank name.
# Step 04 shows it in the report title; step 05 keeps it as feature_level, for
# messages, the feature-name prefix and the tax_level column of the metric
# tables (step 17).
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

# File-safe form ("slug") of the level for folder and file names: the label in
# lowercase ("asv", "sgb", "genus"). The wrapper has a copy that must give the
# same result, or the run folder it expects differs from the one made below.
make_tax_level_slug <- function(x = "") {
  tolower(format_tax_level_label(x))
}

# File-safe form of the target column name, for the run-folder name:
# lowercase, every run of characters other than letters and digits becomes "-"
# (none kept at either end); an empty target gives "unspecified". Same rule as
# in the wrapper.
make_target_slug <- function(x = "") {
  value <- trimws(as.character(x[[1]] %||% ""))
  if (!nzchar(value)) {
    value <- "unspecified"
  }
  value <- gsub("[^A-Za-z0-9]+", "-", value)
  value <- gsub("^-+|-+$", "", value)
  tolower(value)
}

# `x %||% y`: x, or y when x is NULL or has no elements (an empty text ""
# counts as a value). Used in make_target_slug() above (R finds the operator
# when that function runs, so defining it after the function is fine), further
# down, and in step 18. R/tabflux_config_helpers.R defines the same operator.
`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0) y else x
}

# Name of the run folder:
#   <run_date>_<dataset.id>_<dataset.version>_target_<target>_tax_<level>_saved_learners
# e.g. 2026-09-24_TabFlux_demo_target_category_tax_sgb_saved_learners for the
# cFMD demo. The wrapper has a copy: it builds the name itself, to find each
# level's metrics/, and passes the full path as TABFLUX_RUN_DIR; if the two
# copies differ, the step runner stops after this step and prints both paths.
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

# Rename taxa to valid, unique R column names. mlr3's feature selection uses
# column names as names of its own settings, so a taxon such as
# "Candidatus [Brocadia] sp. 1", or one starting with a digit, would break it.
# Input: the taxon names (columns of asv_df; step 05 calls this once) and the
# level label, for the prefix of generated names. Output: a tibble
# feature_original -> feature_model, plus a 'renamed' flag. Step 05 keeps it
# as feature_name_map, adds each feature's figure label (feature_label) and
# saves a copy, feature_name_map.csv, for use outside TabFlux (no step reads
# it back). Step 18 aligns an external test set through it; step 19 takes its
# figure labels from it.
sanitize_feature_names <- function(feature_names,
                                   tax_level = "feature",
                                   reserved_names = c(
                                     "Sample", "target", "group", "pta",
                                     ".row_id", ".class_count_tmp", "n"
                                   )) {
  original_feature_names <- as.character(feature_names)
  original_feature_names[is.na(original_feature_names)] <- ""

  # Prefix for generated names and for names that clash with TabFlux's own
  # columns (reserved_names above), e.g. "tax_genus_".
  tax_slug <- make_tax_level_slug(tax_level)
  tax_prefix <- paste0("tax_", tax_slug, "_")

  # 1. Replace accented letters and symbols such as µ with the nearest plain
  #    letter (é -> e, µ -> u), so later R tools do not choke on them.
  #    Letters with no plain form, such as Greek α or γ, become "?" here and
  #    then a dot (2.).
  transliterated_names <- suppressWarnings(iconv(
    original_feature_names,
    from = "",
    to = "ASCII//TRANSLIT",
    sub = ""
  ))
  # iconv() gives NA when transliteration fails; keep the original name then.
  transliterated_names[is.na(transliterated_names)] <- original_feature_names[is.na(transliterated_names)]

  # 2. Strip surrounding whitespace and quotes, turn each run of punctuation or
  #    whitespace into one dot, and drop dots at either end.
  cleaned_names <- trimws(transliterated_names)
  cleaned_names <- gsub("^['\"`]+|['\"`]+$", "", cleaned_names)
  cleaned_names <- gsub("[[:space:][:punct:]]+", ".", cleaned_names)
  cleaned_names <- gsub("\\.+", ".", cleaned_names)
  cleaned_names <- gsub("^\\.+|\\.+$", "", cleaned_names)

  # 3. Empty names and placeholders (na, nan, null, none, unknown) get the
  #    generic name "<prefix>feature" (told apart in 6.).
  placeholder_idx <- !nzchar(cleaned_names) |
    tolower(cleaned_names) %in% c("na", "nan", "null", "none", "unknown")
  cleaned_names[placeholder_idx] <- paste0(tax_prefix, "feature")

  # 4. make.names(): valid R names (e.g. an "X" before a leading digit).
  model_feature_names <- make.names(cleaned_names, unique = FALSE)

  # 5. Prefix names equal to one of TabFlux's own columns (Sample, target,
  #    group, pta, ...; any letter case), so that no taxon overwrites them.
  reserved_idx <- tolower(model_feature_names) %in% tolower(reserved_names)
  model_feature_names[reserved_idx] <- paste0(tax_prefix, model_feature_names[reserved_idx])

  # Any name still empty gets the generic name too.
  empty_idx <- !nzchar(model_feature_names)
  model_feature_names[empty_idx] <- paste0(tax_prefix, "feature")

  # 6. Make every name unique (make.names() appends .1, .2, ... to repeats).
  model_feature_names <- make.names(model_feature_names, unique = TRUE)

  tibble(
    feature_original = original_feature_names,
    feature_model = model_feature_names,
    renamed = feature_original != model_feature_names  # TRUE = name was changed
  )
}

# ── Tuning settings ────────────────────────────────────────────────────────────

# term_min: wall-clock cap on the SVM's tuning, in minutes (default 20); its
# training time grows steeply with sample size. When the time is up, the search
# keeps the best setting found so far. The other learners stop on their own
# schedule (get_terminator_for_method(), R/tabflux_training_helpers.R): 40
# random settings (80 without fast_tuning) for xgboost and mlp; the end of the
# grid, of successive halving or of Hyperband for the rest. The last two try
# many settings on a small budget (a share of the rows, or few trees), keep
# the better half, double its budget, and repeat; Hyperband does this from
# several starting budgets. Read by steps 13 and 14.
term_min <- as.integer(tabflux_config$execution$term_min[[1]])

# tuning_selection: how the final setting is picked. Tuning scores every
# setting on balanced accuracy and logloss (a penalty on the predicted
# probabilities: confident wrong answers cost most; lower is better). The
# settings no other setting beats on both are equally good trade-offs, and
# this rule picks one:
#   "one_se"   (default) lowest logloss among the settings whose balanced
#              accuracy is within one standard error of the best (the SE of
#              each setting's fold-by-fold difference to the best)
#   "max_bacc" highest balanced accuracy, logloss breaks ties
# Applied by train_methods() (R/tabflux_training_helpers.R) in steps 13 and 14.
tuning_selection <- as.character(tabflux_config$execution$tuning_selection[[1]])
if (!tuning_selection %in% c("one_se", "max_bacc")) {
  stop("execution.tuning_selection must be 'one_se' or 'max_bacc' (got '", tuning_selection, "').")
}

# ── Preprocessing settings ─────────────────────────────────────────────────────
# Read by: step 06 (the first three); step 10 (smote, filtering, selecting;
# selecting also 11, 12, 14, smote also 14); steps 13 and 14 (fast_tuning,
# learner_fallback; fast_tuning first checked in 09, learner_fallback also 15
# and 19); steps 08 and 18 (normalization, pseudocount, relative_to;
# normalization also 12); step 14 (calibration).
min_samples_per_class <- as.integer(tabflux_config$preprocessing$min_samples_per_class[[1]])  # drop classes with fewer samples than this
samples_to_keep  <- suppressWarnings(as.numeric(tabflux_config$preprocessing$samples_to_keep[[1]]))   # random subsample fraction per class (1.0 = keep all)
feat_to_keep     <- suppressWarnings(as.numeric(tabflux_config$preprocessing$feat_to_keep[[1]]))      # top-abundance feature fraction to retain (1.0 = keep all)
# Both are fractions, above 0 and at most 1. Checked here, because a percent
# written by habit fails quietly or late: step 06 keeps every sample for
# samples_to_keep 50 (a full-length run instead of the quick test, with no
# message), and stops only there on feat_to_keep 50 (its stopifnot() stays
# as a second guard). suppressWarnings() above: a text such as "50%" gives NA,
# and the stop below names the key, which R's coercion warning does not. The
# message shows the value as written in the config.
if (is.na(samples_to_keep) || samples_to_keep <= 0 || samples_to_keep > 1) {
  stop("preprocessing.samples_to_keep must be a fraction above 0 and at most 1 ",
       "(1 = all samples, 0.3 = 30 %); got '", tabflux_config$preprocessing$samples_to_keep[[1]], "'.",
       call. = FALSE)
}
if (is.na(feat_to_keep) || feat_to_keep <= 0 || feat_to_keep > 1) {
  stop("preprocessing.feat_to_keep must be a fraction above 0 and at most 1 ",
       "(1 = all taxa, 0.5 = the most abundant half); got '", tabflux_config$preprocessing$feat_to_keep[[1]], "'.",
       call. = FALSE)
}

# smote: class balancing of the training rows, decided in step 10. "" (default)
# = automatic, "none" = off, "balance" = copy rows until every class is as
# large as the largest; "smote", "adasyn", "blsmote" = synthetic samples for
# the smaller class (anywhere in it / where it is hardest to tell apart / near
# the border with the larger class), two classes only (step 10 uses "balance"
# on more). Balancing applies only when the majority/minority ratio exceeds
# smote_imbalance_threshold and every class has min_samples_per_class samples.
# With evaluation.prior_correction on (default), which corrects the same
# imbalance, "" leaves balancing off and a named method stops the run whenever
# balancing would apply. "blsmote" stops the run whenever it would balance,
# also with prior_correction off (step 10 says why).
# YAML reads a bare no (also off, false) as the logical FALSE, not as text:
# the user meant "none", so FALSE becomes "none" (it would otherwise be
# reported below as 'FALSE').
smote_cfg        <- tabflux_config$preprocessing$smote[[1]]
if (isFALSE(smote_cfg)) {
  smote_cfg <- "none"
}
smote            <- as.character(smote_cfg)
# Checked here: step 10 builds no balancing for an unknown value, so a typo
# (smote: true, say) could leave the classes unbalanced without an error.
if (!smote %in% c("", "none", "smote", "blsmote", "adasyn", "balance")) {
  stop("preprocessing.smote must be one of: '' (auto), none, smote, blsmote, adasyn, balance (got '", smote, "'). ",
       "Write the method name in quotes, e.g. smote: \"smote\", or smote: \"\" for automatic.", call. = FALSE)
}

# filtering: the feature filter step 10 puts in front of every learner:
# "minimal" (default) or TRUE = clean-up only (impute, encode, drop constant
# columns); "varcor" also drops the taxa of lowest variance and those most
# correlated with others (each filter keeps a tuned share, half to all);
# "infogain" keeps the taxa most informative of the class; FALSE = nothing,
# not even the clean-up or the scaling the other modes end with. With
# selecting = TRUE step 10 uses "minimal" whatever is set here, so that the
# filters do not drop taxa the feature selection kept.
filtering        <- tabflux_config$preprocessing$filtering[[1]]
# Checked here, so that a typo stops the run at its start. A quoted "true" or
# "false" arrives here already as TRUE/FALSE (load_tabflux_config(),
# R/tabflux_config_helpers.R).
if (!(isTRUE(filtering) || isFALSE(filtering) ||
      (is.character(filtering) && filtering %in% c("minimal", "varcor", "infogain")))) {
  stop("preprocessing.filtering must be true, false, or one of: minimal, varcor, infogain (got '",
       filtering, "').", call. = FALSE)
}

# On/off switches (selecting, fast_tuning and learner_fallback below;
# evaluation.nested and evaluation.prior_correction under Evaluation design)
# are already TRUE or FALSE here: load_tabflux_config() turned a quoted
# "true"/"false" into TRUE/FALSE and stopped the run on anything else (a
# typo, 1), naming the key. isTRUE() / !isFALSE() below then read them as
# written.

# selecting (default TRUE): model-based ("wrapper") feature selection in step
# 11, and inside every outer fold when evaluation.nested is TRUE: an
# information-gain prefilter, then recursive feature elimination (a random
# forest refit on ever smaller taxon sets); on very few samples an ensemble of
# four learners on 50 subsamples instead (three on more than two classes).
selecting        <- isTRUE(tabflux_config$preprocessing$selecting[[1]])

# fast_tuning (default TRUE): cheaper tuning schedules (get_tuner_for_method()
# and get_terminator_for_method(), R/tabflux_training_helpers.R): successive
# halving on row subsamples instead of the full grid for glmnet, kknn and svm;
# 1 Hyperband repetition instead of 3 for ranger; 40 random-search settings
# instead of 80 for xgboost and mlp. Step 09 switches it off below 500 samples
# or 25 features, where the shortcuts save nothing.
fast_tuning      <- isTRUE(tabflux_config$preprocessing$fast_tuning[[1]])

# learner_fallback (default FALSE): put a majority-class stand-in (mlr3's
# classif.featureless, which ignores the taxa) behind every learner, TabPFN
# included. If a fit or prediction fails, the stand-in answers instead, so one
# bad setting does not cost hours of tuning; every answer is warned about and
# recorded (metrics/stand_in_log.csv, column stand_in of fold_metrics.csv,
# stand_in_folds of benchmark_metrics.csv). Off: the first failure stops the
# run.
learner_fallback <- isTRUE(tabflux_config$preprocessing$learner_fallback[[1]])

# normalization: per-sample depth normalization, "none" | "tss" | "tss_log"
# (default) | "tss_clr". TSS = total-sum scaling: each sample's counts divided
# by its total, i.e. relative abundance; tss_log then takes log10, tss_clr the
# centred log-ratio (normalize_abundance(), R/tabflux_data_helpers.R).
# pseudocount (default 1e-6, proportion scale): added before the logs; fixed,
# so that training data and any new sample are transformed alike. Both are
# checked so that a typo stops the run at its start.
normalization <- as.character(tabflux_config$preprocessing$normalization[[1]])
if (!normalization %in% c("none", "tss", "tss_log", "tss_clr")) {
  stop("preprocessing.normalization must be one of: none, tss, tss_log, tss_clr (got '",
       normalization, "').")
}
pseudocount <- as.numeric(tabflux_config$preprocessing$pseudocount[[1]])
if (!is.finite(pseudocount) || pseudocount <= 0) {
  stop("preprocessing.pseudocount must be a positive number (got '", pseudocount, "').")
}

# relative_to: which total the relative abundances divide by:
#   "level"     (default) the sample's reads at the modelled level. After
#               aggregation to a rank these are only the reads named at that
#               rank, so a sample that lost many reads to "not named here" has
#               every remaining taxon inflated;
#   "all_reads" every read of the sample, counted by step 05 before the
#               aggregation dropped any. The proportions then sum to the share
#               of reads kept instead of to 1.
# At ASV or SGB level nothing is aggregated, so the two are the same unless
# feat_to_keep < 1 has removed taxa in step 06.
relative_to <- as.character(tabflux_config$preprocessing$relative_to[[1]] %||% "level")
if (!relative_to %in% c("level", "all_reads")) {
  stop("preprocessing.relative_to must be 'level' or 'all_reads' (got '", relative_to, "').")
}

# calibration: "platt" (default) or "none". For a binary target, step 14 fits
# Platt scaling (a two-parameter correction of the predicted probabilities) on
# the best model's out-of-fold probabilities; step 18 applies it to the
# external test set.
calibration <- as.character(tabflux_config$preprocessing$calibration[[1]])
if (!calibration %in% c("platt", "none")) {
  stop("preprocessing.calibration must be 'platt' or 'none' (got '", calibration, "').")
}

# ── Importance settings ────────────────────────────────────────────────────────
# importance.method: how step 19 explains the best model: "shap" (default),
# "perm" (permutation importance) or "none" (step 19 only prints a skip note).
# Step 14 reads it too, to name the analysis in its best-model line.
# Checked here: with an unknown value step 19 would load the model and build
# the explainer, then skip the plots silently.
importance_method <- as.character(tabflux_config$importance$method[[1]])
if (!importance_method %in% c("shap", "perm", "none")) {
  stop("importance.method must be one of: shap, perm, none (got '",
       importance_method, "').")
}
# Permutation importance cannot run for mlp and tabpfn: their fitted model
# lives outside R (torch, Python; see step 19). If one of them turns out best
# (known after step 14), step 19 explains it with SHAP instead, with a warning;
# this note says so at the start of the run. `methods` (step 02) holds the
# learners of methods.pick. A level that importance.levels leaves out runs
# with "none" (set by the wrapper) and gets its note in step 19. report_note()
# (R/tabflux_config_helpers.R, sourced by step 02) prints a note into the
# report; it also writes the run-folder notes at the end of this step.
learners_without_perm <- intersect(c("mlp", "tabpfn"), names(methods))
if (importance_method == "perm" && length(learners_without_perm) > 0) {
  report_note(sprintf(
    "importance.method is 'perm', but permutation importance cannot run for %s: if it turns out to be the best model, step 19 (Feature Importance) explains it with SHAP instead.",
    paste(learners_without_perm, collapse = " or ")
  ))
}

# ── Dataset settings ───────────────────────────────────────────────────────────
# ds, ver and tax_level (with target) make the report title (step 04);
# target, group_col, pta, positive_class and the tax_level spellings are read
# from step 05 onward.
ds     <- as.character(tabflux_config$dataset$id[[1]])       # dataset identifier used in output folder names
ver    <- as.character(tabflux_config$dataset$version[[1]])  # run label (e.g. "v1"), not the TabFlux version
target <- as.character(tabflux_config$dataset$target[[1]])   # metadata column with the class labels
# group_col (dataset.group): the column naming each sample's site, study or
# batch. Samples of one group always stay on the same side of a split; with
# evaluation.outer "lodo" each group is held out in turn, so the scores
# measure transfer to an unseen group. pta (dataset.pta): protected attribute
# for fairness metrics. Both optional; they must name different columns
# (checked below, the error says why).
group_col <- as.character(tabflux_config$dataset$group[[1]])  # grouping column: site / study / batch (empty = no grouping)
pta    <- as.character(tabflux_config$dataset$pta[[1]])      # protected attribute column for fairness metrics (empty = disabled)
if (nzchar(trimws(group_col)) && identical(trimws(group_col), trimws(pta))) {
  stop("dataset.group and dataset.pta both name '", trimws(group_col), "'. They cannot be the same column: ",
       "a group held out of training has no samples left in that fold to compute fairness gaps from. ",
       "Use a different protected attribute, or leave dataset.pta empty.")
}

# Taxonomic level: "" (default) or "ASV" = no aggregation, "SGB" for shotgun
# profiles, or a rank (phylum ... species) to aggregate to. One level per run;
# the wrapper (scripts/run_multi_tax_levels.R) runs several one after another.
tax_levels <- normalize_tax_levels_input(tabflux_config$dataset$tax_level)
if (length(tax_levels) > 1) {
  stop(
    "Multiple taxonomic levels detected in 'dataset.tax_level'. ",
    "Run 'Rscript scripts/run_multi_tax_levels.R', which runs the levels one at a time, ",
    "or keep a single level in the config."
  )
}
# Three spellings of the level; step 05 adds the display label (feature_level).
tax_level       <- tax_levels[[1]]                        # as in the config (e.g. "SGB", "Genus", "")
tax_level_key   <- canonical_tax_level_value(tax_level)  # checked, lowercase ("sgb", "genus", "")
tax_level_slug  <- make_tax_level_slug(tax_level)        # for file and folder names ("sgb", "genus", "asv")

# positive_class: the class counted as "positive" in binary metrics (AUC,
# recall, ...); empty = the smaller class, chosen in step 06.
positive_class <- as.character(tabflux_config$dataset$positive_class[[1]])

# ── Input paths ────────────────────────────────────────────────────────────────
# Two layouts for the training data (step 05 reads them):
#   Three-file (recommended): counts_path + taxa_path + meta_path
#   Legacy single-file:       asv_path + meta_path
counts_path <- as.character(tabflux_config$input$counts_path[[1]])  # feature_id + raw counts per sample
taxa_path   <- as.character(tabflux_config$input$taxa_path[[1]])    # feature_id + sequence/ranks/taxonomy
asv_path    <- as.character(tabflux_config$input$asv_path[[1]])     # legacy combined feature table
meta_path   <- as.character(tabflux_config$input$meta_path[[1]])    # sample metadata table

# Optional external test set (three-file layout) and test_group: step 18
# (External Test Set) reads them and scores the set with the final models.
test_counts_path <- as.character(tabflux_config$input$test_counts_path[[1]])
test_taxa_path   <- as.character(tabflux_config$input$test_taxa_path[[1]])
test_meta_path   <- as.character(tabflux_config$input$test_meta_path[[1]])
test_group       <- as.character(tabflux_config$input$test_group[[1]])  # metadata column for per-group test metrics ("" = overall only)

# Make a relative path from the config a full one, counted from the project
# folder (WORKDIR, step 01): the step runner runs every step from analysis/,
# where a relative path would otherwise be looked for. "" stays "", and so
# does a full path (is_absolute_path(), step 02). Used for the input paths,
# the cFMD cache folder and output.dir.
# A leading ~ means the home folder, as everywhere else in R: path.expand()
# writes it out first. Without that, "~/runs" would count as relative and
# become a folder literally named ~ inside the project folder. The wrapper
# expands output.dir the same way, so both agree on the run folder.
resolve_input_path <- function(path) {
  path <- path.expand(path)
  if (nzchar(path) && !is_absolute_path(path)) file.path(WORKDIR, path) else path
}

# ── Input source: your own files, or a public cFMD release ────────────────────
# input.source: "files" (default) = the paths above; "cfmd" = the three
# training files are built from a release of the curated Food Metagenomic Data
# (SegataLab/cFMD on GitHub) by cfmd_prepare_inputs() (R/tabflux_cfmd_helpers.R,
# settings under input.cfmd): profiles are downloaded into
# input.cfmd.cache_dir, reused while the cached copy's own hash equals
# GitHub's (checked on every run; a damaged copy is downloaded again), and
# written in the three-file layout, which step 05 reads like any other input.
# input_source is read later by build_feature_matrix() (step 05; step 18 for
# the external test set), for its note on feature IDs and figure labels, and
# by step 08, which labels cFMD totals as percentages instead of reads.
# input.test_* is not touched. GITHUB_TOKEN, if set, is sent with the one
# request that lists the release's files (GitHub allows 60 API requests per
# hour without a token); without a connection, only the datasets already in
# the cache can be used: a requested dataset that is not cached stops the run,
# and datasets [] (all) means the cached ones, with a warning in the report.
input_source <- tolower(as.character(tabflux_config$input$source[[1]]))
if (!input_source %in% c("files", "cfmd")) {
  stop("input.source must be 'files' or 'cfmd' (got '", input_source, "').")
}
if (input_source == "cfmd") {
  cfmd_cfg <- tabflux_config$input$cfmd
  cfmd_datasets <- unlist(cfmd_cfg$datasets, use.names = FALSE)

  # The two sample filters of the cFMD module, checked before anything is
  # downloaded. completeness_threshold is a percent (default 99): a sample
  # whose profile sums to less is dropped. "95%" would give NA and stop
  # cfmd_prepare_inputs() with an R error naming no setting; a fraction
  # (0.99) would quietly drop almost nothing, hence the warning.
  # min_samples_per_dataset (default 10): smaller datasets are dropped; 0
  # keeps every dataset. The types passed on are fixed (completeness a
  # decimal number, min_samples an integer): the name of the cached subset
  # folder is computed from these values, and another type would rename it.
  cfmd_completeness <- suppressWarnings(as.numeric(cfmd_cfg$completeness_threshold[[1]]))
  if (length(cfmd_completeness) != 1 || !is.finite(cfmd_completeness) ||
      cfmd_completeness < 0 || cfmd_completeness > 100) {
    stop("input.cfmd.completeness_threshold must be a number from 0 to 100, in percent, ",
         "without the % sign (default 99); got '", paste(cfmd_cfg$completeness_threshold, collapse = ", "), "'.",
         call. = FALSE)
  }
  if (cfmd_completeness > 0 && cfmd_completeness <= 1) {
    report_warning("input.cfmd.completeness_threshold is a percent (99 = 99 %): ", cfmd_completeness,
                   " keeps almost every sample. Write 99, not 0.99, for 99 %.")
  }
  cfmd_min_samples <- read_whole_number_setting(
    cfmd_cfg$min_samples_per_dataset[[1]], "input.cfmd.min_samples_per_dataset", minimum = 0
  )

  cfmd_files <- cfmd_prepare_inputs(
    repo = as.character(cfmd_cfg$repo[[1]]),
    ref = as.character(cfmd_cfg$ref[[1]]),
    data_path = as.character(cfmd_cfg$data_path[[1]]),
    datasets = if (length(cfmd_datasets)) as.character(cfmd_datasets) else NULL,
    completeness_threshold = cfmd_completeness,
    min_samples_per_dataset = cfmd_min_samples,
    cache_dir = resolve_input_path(as.character(cfmd_cfg$cache_dir[[1]]))
  )
  counts_path <- cfmd_files$counts_path
  taxa_path   <- cfmd_files$taxa_path
  meta_path   <- cfmd_files$meta_path
  asv_path    <- ""
  cat(sprintf("Input source: cFMD %s, %d samples x %d taxa from %d datasets\n",
              as.character(cfmd_cfg$ref[[1]]), cfmd_files$n_samples, cfmd_files$n_features, cfmd_files$n_datasets))
}
# Full paths from here on: step 05 reads the training files, step 18 the
# external test set.
counts_path      <- resolve_input_path(counts_path)
taxa_path        <- resolve_input_path(taxa_path)
asv_path         <- resolve_input_path(asv_path)
meta_path        <- resolve_input_path(meta_path)
test_counts_path <- resolve_input_path(test_counts_path)
test_taxa_path   <- resolve_input_path(test_taxa_path)
test_meta_path   <- resolve_input_path(test_meta_path)

# Exactly one training input layout must be configured; three_file_input tells
# step 05 which one.
three_file_input <- nzchar(counts_path) && nzchar(taxa_path)
if (!three_file_input && !nzchar(asv_path)) {
  stop("No training input configured: set input.counts_path + input.taxa_path ",
       "(recommended) or the legacy input.asv_path.")
}
if (three_file_input && nzchar(asv_path)) {
  stop("Both input layouts are configured. Set either counts_path + taxa_path ",
       "or asv_path, not both.")
}

# The external test set is optional, but half-configured is an error, caught
# here at the start, not hours later in step 18. To aggregate to a rank, the
# test set also needs its taxonomy (test_taxa_path). external_test_configured
# tells step 18 whether there is a test set (if not, it skips with a note),
# and step 14 whether its best-model line mentions the external test set.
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
# An external test set cannot be used with SGB features (MetaPhlAn / cFMD
# profiles that are not aggregated to a rank): step 18 matches unaggregated
# taxa between the two datasets only by their ASV sequence, so it always
# stops there, after all the training. cFMD input left at tax_level "" or
# "ASV" has SGB names as features too, so it is caught here as well. The
# answer is certain from the config alone, so the run stops now, before any
# training (with cFMD input, after the release was fetched above).
sgb_features <- identical(tax_level_key, "sgb") ||
  (identical(input_source, "cfmd") && tax_level_key %in% c("", "asv"))
if (external_test_configured && sgb_features) {
  # The level as the message shows it. For cFMD input at "" or "ASV" the level
  # name alone does not say why the features count as SGBs, so add the reason.
  sgb_level_shown <- paste0("'", tax_level, "'")
  if (!identical(tax_level_key, "sgb")) {
    sgb_level_shown <- paste0(sgb_level_shown, ": cFMD profiles not aggregated to a rank have SGB features")
  }
  stop("An external test set is not supported for SGB features (dataset.tax_level ", sgb_level_shown, "): ",
       "leave input.test_counts_path empty, or set dataset.tax_level to a rank such as species ",
       "(with input.test_taxa_path).", call. = FALSE)
}

# Check that the input files exist. The training files are first read in
# step 05; the external test files only in step 18, after feature selection,
# tuning and the outer folds. A typo in one of these paths, or a file in a
# folder not mounted into the container, would stop the run only then, with a
# data.table error that names no setting. Only the files this run will read
# are checked: the training layout chosen above, plus the external set when
# input.test_counts_path is set (a stale path in an unused key does no harm).
# With input.source "cfmd" the training files were written above, so they
# pass. file_test("-f") is TRUE only for an existing file, not for a folder.
files_to_read <- c(input.meta_path = meta_path)
if (three_file_input) {
  files_to_read <- c(files_to_read, input.counts_path = counts_path, input.taxa_path = taxa_path)
} else {
  files_to_read <- c(files_to_read, input.asv_path = asv_path)
}
if (external_test_configured) {
  files_to_read <- c(files_to_read, input.test_counts_path = test_counts_path,
                     input.test_meta_path = test_meta_path)
  if (nzchar(test_taxa_path)) {
    files_to_read <- c(files_to_read, input.test_taxa_path = test_taxa_path)
  }
}
for (config_key in names(files_to_read)) {
  input_file_path <- files_to_read[[config_key]]
  if (!file_test("-f", input_file_path)) {
    stop(config_key, " names a file that does not exist: '", input_file_path, "'. ",
         "A path that does not start with / is read from the TabFlux folder (", WORKDIR, "); ",
         "in the container, the file must be in a folder mounted with -v.", call. = FALSE)
  }
}

# ── Output / run settings ──────────────────────────────────────────────────────
run_date <- as.character(tabflux_config$output$run_date[[1]])   # date prefix for the output folder (empty = today)
# output.dir: where the run folder and the report are written. Empty (default)
# = the project folder. The demo and case-study configs set "/work/out", the
# folder mounted into the container, so the results outlive the container.
# Created if missing.
output_dir <- as.character(tabflux_config$output$dir[[1]] %||% "")
output_dir <- if (nzchar(output_dir)) resolve_input_path(output_dir) else WORKDIR
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
# Stop here if results cannot be written, rather than hours later. file.access()
# mode 2 tests write permission (0 = allowed). It cannot tell the causes
# apart, so the message names all of them: a read-only folder (a :ro mount,
# or the image's own /work when output.dir is empty in the container), or a
# folder that belongs to another user (often one Docker created as root for a
# bind mount, used by a container that runs as you).
if (file.access(output_dir, 2) != 0) {
  stop("Cannot write to the output folder '", output_dir, "' (output.dir). ",
       "It is read-only (a :ro mount, or the image's /work when output.dir is empty) ",
       "or belongs to another user. In the container set output.dir to the writable mount, ",
       "e.g. \"/work/out\"; if that folder belongs to root, see 'Container outputs are owned by root' ",
       "in the troubleshooting page.", call. = FALSE)
}

# ── Evaluation design ─────────────────────────────────────────────────────────
# How the reported performance is estimated (config `evaluation`; terms
# defined at the top of R/tabflux_evaluation_helpers.R). test_split reserves an
# internal test set before anything learns (0 = none, the default); it and the
# external test set are scored once by the final models (steps 15 and 18).
# outer, outer_folds and outer_repeats give the folds the reported scores come
# from; nested = TRUE redoes feature selection and tuning inside every outer
# fold; inner, inner_folds and inner_repeats are the tuning folds. Step 09
# builds the split and the folds; also read: prior correction by steps 10, 11,
# 13-15 and 18, nested and outer by 14, the inner folds by 13 and 14.
eval_test_split    <- as.numeric(tabflux_config$evaluation$test_split[[1]])
eval_outer         <- tolower(as.character(tabflux_config$evaluation$outer[[1]]))
eval_outer_folds   <- as.integer(tabflux_config$evaluation$outer_folds[[1]])
eval_outer_repeats <- as.integer(tabflux_config$evaluation$outer_repeats[[1]])
eval_nested        <- isTRUE(tabflux_config$evaluation$nested[[1]])
# prior_correction (default TRUE; false turns it off): each learner's
# predicted class is the one with the largest probability divided by the
# class's training frequency (apply_prior_correction(),
# R/tabflux_training_helpers.R), the decision rule balanced accuracy rewards.
eval_prior_correction <- !isFALSE(tabflux_config$evaluation$prior_correction[[1]])
eval_inner         <- tolower(as.character(tabflux_config$evaluation$inner[[1]]))
eval_inner_folds   <- as.integer(tabflux_config$evaluation$inner_folds[[1]])
eval_inner_repeats <- as.integer(tabflux_config$evaluation$inner_repeats[[1]])
# Stop on a test_split that is missing, negative or 0.5 or more; on an outer
# or inner scheme not in its list; and on "lodo" (leave one group out)
# without a grouping column.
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
# Ordination plots (PCA, t-SNE) of steps 07 and 12; no effect on the models.
# suppressWarnings(): a word such as 'all' becomes NA without R's "NAs
# introduced by coercion" warning; check_ordination_settings() below then
# stops and shows the value as written.
viz_downsample_threshold <- suppressWarnings(as.integer(tabflux_config$visualization$downsample_threshold[[1]]))  # max samples before PCA/t-SNE downsampling kicks in
viz_downsample_size      <- suppressWarnings(as.integer(tabflux_config$visualization$downsample_size[[1]]))       # number of samples to keep after downsampling
viz_prevalence_threshold <- suppressWarnings(as.numeric(tabflux_config$visualization$prevalence_threshold[[1]]))  # min feature prevalence (fraction of samples > 0) for ordination plots
# prevalence_threshold is a fraction from 0 to below 1 (0.05 = taxa present in
# at least 5 % of the samples). A percent (5) would leave no taxon to plot and
# stop the whole run in step 07 with a message that names neither the key nor
# its unit; 1 or more keeps no taxon either. Checked here instead.
if (is.na(viz_prevalence_threshold) || viz_prevalence_threshold < 0 || viz_prevalence_threshold >= 1) {
  stop("visualization.prevalence_threshold must be a fraction from 0 to below 1 ",
       "(0.05 = taxa present in at least 5 % of the samples); got '",
       tabflux_config$visualization$prevalence_threshold[[1]], "'.", call. = FALSE)
}
# Stop now if the two downsampling settings are missing or contradict each
# other (downsample_size larger than downsample_threshold): otherwise step 07
# or 12 would stop later with an R error that names no setting.
# check_ordination_settings() is in R/tabflux_figure_helpers.R; it gets the
# values as written too, for its message.
check_ordination_settings(viz_downsample_threshold, viz_downsample_size,
                          threshold_as_written = tabflux_config$visualization$downsample_threshold[[1]],
                          size_as_written = tabflux_config$visualization$downsample_size[[1]])

# ── SMOTE settings ────────────────────────────────────────────────────────────
# Read by step 10. One class-size rule for everything: the same
# min_samples_per_class that drops tiny classes (step 06) also guards SMOTE.
smote_min_samples_per_class <- min_samples_per_class                                                  # minimum class size required to apply SMOTE safely
smote_imbalance_threshold   <- as.numeric(tabflux_config$preprocessing$smote_imbalance_threshold[[1]])  # majority/minority ratio above which balancing applies

# ── SHAP settings ─────────────────────────────────────────────────────────────
# SHAP splits one prediction into a contribution per feature, estimated by
# querying the model again and again with feature values swapped in from other
# samples. shap_sample_size = how many such draws per Shapley value (more =
# steadier numbers, proportionally slower); shap_max_rows = training samples
# explained, any learner. TabPFN has its own pair: each explained sample costs
# one TabPFN prediction call, in a fresh R process, so tabpfn_shap_max_rows is
# what bounds the step. On the GPU workstation (TabFlux 1.7.0) a call took
# about 14 s in the amplicon demo and about 19 s in the cFMD case study (step
# 19's time divided by its calls). Read by step 19.
# All four must be whole numbers of 1 or more, checked here by
# read_whole_number_setting() (R/tabflux_config_helpers.R). 0, a negative
# number or a word such as "all" would otherwise stop step 19, after all the
# training, with an R or dplyr error that does not name the setting (and a
# rerun would repeat it). Checked whatever importance.method says, so that a
# multi-level run stops at its first level, before any training, even when
# only a later level computes importance. There is no "no limit" value: a
# number at least as large as the number of samples explains them all.
shap_rows_hint <- paste0(" There is no 'no limit' value: a number at least as large as the ",
                         "number of training samples explains them all.")
# Training rows explained, any learner.
shap_max_rows <- read_whole_number_setting(
  tabflux_config$importance$shap_max_rows[[1]], "importance.shap_max_rows", hint = shap_rows_hint
)
# Draws per Shapley value, see above (all models except TabPFN).
shap_sample_size_default <- read_whole_number_setting(
  tabflux_config$importance$shap_sample_size[[1]], "importance.shap_sample_size"
)
# Draws per Shapley value for TabPFN.
tabpfn_shap_sample_size <- read_whole_number_setting(
  tabflux_config$importance$tabpfn_shap_sample_size[[1]], "importance.tabpfn_shap_sample_size"
)
# Training rows explained for TabPFN.
tabpfn_shap_max_rows <- read_whole_number_setting(
  tabflux_config$importance$tabpfn_shap_max_rows[[1]], "importance.tabpfn_shap_max_rows", hint = shap_rows_hint
)

# ── Output folder for this run ─────────────────────────────────────────────────
# save_dir holds what a later reader or an external prediction needs:
# feature_name_map.csv (step 05), normalization.json and reference_features.csv
# (step 08), <method>_tuned_learner.rds and _tuned_instance.rds (step 13),
# calibration.json (step 14, binary target with calibration "platt"),
# metrics/ with the exported tables, report_parts/ (each step's report
# output, saved by the step runner) and input_record.csv (this step, below).
# The wrapper sets one run_date for all levels of a run.
if (run_date == "" || is.na(run_date)) {
  run_date <- as.character(Sys.Date())
}
# One folder per date, dataset, version, target and level: runs do not
# overwrite each other, and a rerun into the same folder reuses the tuning
# saved there. The path goes into run_folder first; it becomes save_dir only
# after the two checks below have passed (see there why).
run_folder <- file.path(output_dir, build_tax_level_save_dir(
  run_date = run_date,
  ds = ds,
  ver = ver,
  tax_level = tax_level,
  target = target
))
# A run folder left by an earlier run may belong to another user (usually
# root: a docker run without --user), so this run cannot write into it.
# Checked before save_dir is set, on purpose: the step runner starts saving
# the steps' report output into save_dir as soon as that variable exists,
# even when this step stops, and those saves would fail with R's bare
# "cannot open the connection" in place of this message.
if (dir.exists(run_folder) && file.access(run_folder, 2) != 0) {
  stop("Cannot write to the run folder '", run_folder, "'. An earlier run left it ",
       "owned by another user, usually root (a docker run without --user). Give the output ",
       "folder back to your user with the command under 'Container outputs are owned by root' ",
       "in the troubleshooting page, then run again.", call. = FALSE)
}

# What the run folder is made from: the training files (by their content,
# an md5 checksum) and the settings that change the data the models learn
# from (input_record_table(), R/tabflux_config_helpers.R). Settings left out
# on purpose: methods.*, importance.*, output.*, visualization.*, runtime and
# thread settings, preprocessing.calibration, fast_tuning and
# learner_fallback, and input.test_* (adding a learner, redoing feature
# importance, scoring a new external test set with the saved models must
# keep working in the same folder); evaluation.* other than test_split (its
# changes have their own stops in steps 09, 13 and 14); dataset.positive_class
# (checked in steps 13 and 14 on the class order the saved results were made
# with). evaluation.test_split is recorded: it changes which samples the
# models train on, so a change of it is stopped here, before steps 05 to 12.
input_record_now <- input_record_table(
  input_files = c(
    "input.counts_path" = counts_path,
    "input.taxa_path" = taxa_path,
    "input.asv_path" = asv_path,
    "input.meta_path" = meta_path
  ),
  settings = list(
    "dataset.group" = group_col,
    "preprocessing.min_samples_per_class" = min_samples_per_class,
    "preprocessing.samples_to_keep" = samples_to_keep,
    "preprocessing.feat_to_keep" = feat_to_keep,
    "preprocessing.normalization" = normalization,
    "preprocessing.pseudocount" = pseudocount,
    "preprocessing.relative_to" = relative_to,
    "preprocessing.filtering" = filtering,
    "preprocessing.selecting" = selecting,
    "preprocessing.smote" = smote,
    "preprocessing.smote_imbalance_threshold" = smote_imbalance_threshold,
    "evaluation.test_split" = eval_test_split,
    "execution.seed" = seed
  )
)
# A rerun into an existing folder that holds saved tunings or fold
# predictions: stop here when they were made from other input files or
# settings (check_input_record(), R/tabflux_config_helpers.R). Without this
# check, steps 05 to 12 would overwrite the folder's files and a later check
# would stop only in step 13 or 14, leaving the folder a mix of two runs.
# The check runs before save_dir exists: the step runner removes the
# folder's earlier report_parts/ as soon as save_dir names a folder, even
# after a stop in this step. write_record says whether to save this run's
# record once the folder exists (below).
write_record <- check_input_record(run_folder, input_record_now)
save_dir <- run_folder
metrics_dir <- file.path(save_dir, "metrics")

# The step runner holds every step's report output until save_dir exists,
# stops if it is not the folder the wrapper expects (TABFLUX_RUN_DIR), then
# saves the output in save_dir/report_parts/ (removing an earlier run's first).
# The two notes name the run folder by its name only (basename(): the last
# part of the path): the name tells runs apart, while the full path would only
# show where output.dir sits on this machine. The error keeps the full path,
# for whoever has to fix the folder.
if (!dir.exists(save_dir)) {
  dir.create(save_dir, recursive = TRUE)
  if (!dir.exists(save_dir)) stop("Could not create the run folder '", save_dir, "'.")
  report_note("Created new directory: ", basename(save_dir))
} else {
  report_note("Using existing directory: ", basename(save_dir))
}
# Save this run's record as input_record.csv in the run folder, for the
# check of the next rerun (above). Not written into a folder that holds saved
# results but no record: those results were made before TabFlux kept the
# record, and a record written now would vouch for them unchecked.
if (write_record) write_input_record(save_dir, input_record_now)
# Create metrics/ here: steps before step 17 (Save Metrics) already write into
# it (11: selected features; 14: fold and LODO metrics, predictions; 15: test
# predictions).
dir.create(metrics_dir, recursive = TRUE, showWarnings = FALSE)
# ---- End of step code ----
