# =============================================================================
# Config reading, report notes and safe saving (R/tabflux_config_helpers.R)
# =============================================================================
# Why: every choice of a run (input, learners, evaluation design, output)
#   comes from one YAML config file. A user's config is usually partial, and
#   YAML can write one setting in more than one shape, so the file is read
#   here, the same way for the steps and the wrapper: a built-in default for
#   every key, the user's values merged over them, outdated settings
#   translated with a note, and a stop when the file is missing. Most values
#   are checked in step 03 (scripts/steps/03_set_parameters.R), where they
#   become plain R variables; methods.pick and runtime.tabpfn in step 02.
#   Three small tools shared by the steps and the other helper files live
#   here too: report_note() and report_warning() put TabFlux's own notes and
#   warnings into the report, and write_complete_file() saves a file that a
#   rerun reads back so that it is never found cut short.
# Used by: step 02 (scripts/steps/02_methods_and_libraries.R) sources it into
#   the R session and reads the config with it (tabflux_config, read by steps
#   02 to 04); the wrapper (scripts/run_multi_tax_levels.R) reads the config
#   with it before writing one copy per taxonomic level; the step runner
#   (scripts/tabflux_run_level.R) loads its own copy for write_complete_file();
#   most other R/ helper files use the three tools, and the tests source it.
# Main functions:
#   load_tabflux_config()      - config file -> tabflux_config (nested list)
#   tabflux_default_config()   - the default value of every key
#   tabflux_first_non_empty()  - first non-empty of several candidate values
#   tabflux_resolve_hf_token() - Hugging Face token for TabPFN v2.x weights
#   report_note(), report_warning() - notes and warnings shown in the report
#   write_complete_file()      - save under a temporary name, check, rename
# =============================================================================

# The built-in default of every config key, in the sections and nesting of
# config.yaml. A key the user's config leaves out, or leaves blank, keeps the
# value listed here (tabflux_merge_config()), so every key the steps read
# exists. What each key means in full: config.yaml (the commented template)
# and docs/reference/configuration.md; the comments below give the allowed
# values and where each setting takes effect.
# Output: the complete nested list. Used only by load_tabflux_config().
tabflux_default_config <- function() {
  list(
    # Learners to train, always listed explicitly: any of glmnet, kknn, mlp,
    # ranger, svm, tabpfn, xgboost (step 02 stops on any other name, and on
    # mlp together with tabpfn: they cannot share one R session).
    # Default: TabPFN alone.
    methods = list(
      pick = c("tabpfn")
    ),
    # TabPFN's Python environment, read only when tabpfn is picked: by step 02
    # (resolve_tabpfn_runtime(); model_version just after it) and by the
    # wrapper (conda_root, env_name, python), which puts a Conda environment's
    # lib/ on LD_LIBRARY_PATH for the step runner. An empty value falls back
    # to its TABPFN_* environment variable, then to:
    #   conda_root    - the conda installation found on the machine
    #   env_name      - "tabflux-tabpfn35-gpu", the environment built from
    #                   conda/tabflux-tabpfn35-gpu.yml (loads the v3.5 weights)
    #   python        - <environment>/bin/python
    #   model_version - "v3.5"; the other choice is "v2.5", which config.yaml
    #                   pairs with the tabflux-tabpfn-gpu environment
    # env_name and model_version are not empty here, so TABPFN_ENV_NAME and
    # TABPFN_MODEL_VERSION count only when the config sets them to "".
    # hf_token: the Hugging Face token, needed for the v2.x weights only (the
    # 3.x weights need a one-time Prior Labs licence acceptance instead,
    # TABPFN_TOKEN in a non-interactive run). Better kept in ~/.Renviron than
    # here (tabflux_resolve_hf_token()).
    runtime = list(
      tabpfn = list(
        conda_root = "",
        env_name = "tabflux-tabpfn35-gpu",
        python = "",
        model_version = "v3.5",
        hf_token = ""
      )
    ),
    # How the run computes, not what it learns (step 03 reads these):
    #   seed          - the run's base seed: set.seed(seed) in step 03, and
    #                   later steps derive their own seeds from it
    #   num_threads   - CPU cores for ranger and xgboost, shared among the
    #                   num_jobs tuning workers (each fit gets
    #                   num_threads / num_jobs, rounded up), and the most
    #                   worker processes SHAP and permutation importance
    #                   start; "auto" = the cores this R process may use
    #                   (parallelly::availableCores(): all of the machine's,
    #                   or fewer under a container CPU limit, a job
    #                   scheduler's allocation, CPU affinity or the R option
    #                   mc.cores)
    #   num_jobs      - parallel R worker processes inside one tuning, i.e.
    #                   inner folds fitted at the same time (the learners
    #                   themselves are tuned one after another, TabPFN without
    #                   workers); "auto" (and the outdated "kfold") = one per
    #                   group when dataset.group is set, else
    #                   evaluation.inner_folds, at most num_threads (resolved
    #                   in step 09, once the groups are known)
    #   future_globals_max_gb - size limit (GB) of the data sent to each worker
    #   term_min      - wall-clock tuning cap in minutes, SVM only; the other
    #                   learners stop when their tuner's schedule ends, xgboost
    #                   and mlp (random search, no schedule of its own) after
    #                   40 settings with fast_tuning, 80 without
    #   log_threshold - logging of mlr3 and of bbotk, its tuning engine: "off"
    #                   keeps the report clean; "warn", "info", "debug" print
    #                   more
    execution = list(
      seed = 42L,
      num_threads = "auto",
      num_jobs = "auto",
      future_globals_max_gb = 2,
      term_min = 20L,
      # Rule that picks the final setting from the tuning results
      # (train_methods()): "one_se" = lowest logloss among the settings within
      # one standard error of the best balanced accuracy; "max_bacc" = highest
      # balanced accuracy.
      tuning_selection = "one_se",
      log_threshold = "off"
    ),
    # What is modeled (step 03 reads these):
    #   id, version    - name the run folder; version is your run label, not
    #                    the TabFlux version
    #   target         - the metadata column with the class labels
    #   group          - the grouping column (site, study, batch, ...): samples
    #                    that share a value are never split across a fold
    #                    boundary; "" = no grouping
    #   pta            - protected attribute: a metadata column (e.g. country)
    #                    whose groups the fairness metrics compare; binary
    #                    targets only (step 06), must differ from group;
    #                    "" = off
    #   tax_level      - the rank the counts are summed to (phylum ...
    #                    species); "", "asv" or "sgb" = the input's own
    #                    features, no aggregation. A list of ranks runs only
    #                    through the wrapper, one level at a time
    #   positive_class - the class counted as "positive" in the metrics;
    #                    "" = the minority class of a two-class target (step 06)
    dataset = list(
      id = "TabFlux",
      version = "v1.0.0",
      target = "",
      group = "",
      pta = "",
      tax_level = "",
      positive_class = ""
    ),
    # Input tables. Relative paths count from the project folder (step 03).
    # Step 05 reads the training files, step 18 the external test set.
    input = list(
      # Three-file layout (recommended; mirrors MetaFlux output):
      #   counts_path – feature_id + one raw-count column per sample
      #   taxa_path   – feature_id, sequence (optional), rank columns and/or
      #                 a semicolon-delimited 'taxonomy' string
      #   meta_path   – sample metadata; first column = sample IDs
      counts_path = "",
      taxa_path = "",
      # Single-file layout, in place of counts_path + taxa_path (the amplicon
      # demo reads MetaFlux's asv_table_seqs.txt this way): a sample x feature
      # table, or a BIOM-style feature x sample table with a trailing
      # 'taxonomy' column.
      asv_path = "",
      meta_path = "",
      # Optional external test set (three-file layout only): the trained
      # models predict these samples after the internal evaluation (step 18).
      test_counts_path = "",
      test_taxa_path = "",
      test_meta_path = "",
      # Where the training tables come from: "files" = the paths above;
      # "cfmd" = a public release of the curated Food Metagenomic Data,
      # downloaded and rewritten in the three-file layout by
      # R/tabflux_cfmd_helpers.R (the training paths above are then ignored).
      # With cFMD set dataset.target to "category", "type", "subtype" or
      # "country", and dataset.group to "dataset", so that the samples of one
      # dataset are never split across a fold boundary.
      source = "files",
      # cFMD settings, read only with source "cfmd" (step 03 passes them to
      # cfmd_prepare_inputs()); repo and data_path name the source on GitHub.
      cfmd = list(
        repo = "SegataLab/cFMD",
        ref = "v1.3.2",                 # release tag; never mix releases (taxonomy changed in v1.3.0)
        data_path = "cFMD_data",
        datasets = list(),              # empty = every dataset with a profile; or dataset folder names
        completeness_threshold = 99,    # minimum per-sample abundance sum (percent)
        min_samples_per_dataset = 10L,  # smaller datasets are dropped (a held-out fold needs samples)
        cache_dir = "input/cfmd_cache"  # downloads and the written files, per release
      ),
      # Metadata column of the external test set that breaks its metrics down
      # by group (e.g. a site or study column). "" = overall metrics only.
      test_group = ""
    ),
    # Which samples and taxa enter the models, and how the learners are tuned
    # (step 03 reads and checks these; the step named in a line uses them):
    #   min_samples_per_class - classes with fewer samples are dropped (step 06)
    #   samples_to_keep - random fraction of each class kept (step 06); 1 = all,
    #                     < 1 only for quick test runs
    #   feat_to_keep    - fraction of the most abundant taxa kept (step 06);
    #                     1 = all
    #   smote           - class balancing of the training rows (step 10):
    #                     "" = automatic, "none" = off, "smote", "adasyn" or
    #                     "blsmote" (synthetic samples for the smaller class;
    #                     two-class targets, more classes get "balance"; blsmote
    #                     stops the run wherever it would balance two classes),
    #                     "balance" (copies rows until every class matches the
    #                     largest; any target). Balancing applies only when the
    #                     majority/minority ratio exceeds
    #                     smote_imbalance_threshold and every class has at
    #                     least min_samples_per_class samples; "" then picks
    #                     "smote" on two classes, "balance" on more. With
    #                     evaluation.prior_correction TRUE (the default), ""
    #                     stays off and a named method stops the run whenever
    #                     balancing would apply: both correct the same imbalance
    #   filtering       - feature filter in front of every learner: "minimal",
    #                     "varcor", "infogain", TRUE (= "minimal") or FALSE;
    #                     forced to "minimal" while selecting is TRUE (step 10)
    #   selecting       - wrapper feature selection, i.e. refits on ever smaller
    #                     taxon sets (step 11, select_features() in
    #                     R/tabflux_selection_helpers.R; repeated inside the
    #                     outer folds of a nested run)
    #   fast_tuning     - cheaper tuners (get_tuner_for_method()): successive
    #                     halving on row subsamples instead of a full grid for
    #                     glmnet, kknn and svm; one Hyperband repetition
    #                     instead of three for ranger; 40 instead of 80 random
    #                     settings for xgboost and mlp; TabPFN has one setting
    #                     either way. Step 09 turns it off below 500 samples or
    #                     25 features, where the shortcuts save nothing
    #   learner_fallback - TRUE: a majority-class stand-in answers for any fit
    #                     or prediction that fails, for every learner, TabPFN
    #                     included; each answer is warned about and listed in
    #                     metrics/stand_in_log.csv. A crash in a learner's
    #                     compiled code still ends the run (TabPFN excepted).
    #                     FALSE: the first failure stops the run
    preprocessing = list(
      min_samples_per_class = 5L,
      samples_to_keep = 1,
      feat_to_keep = 1,
      smote = "",
      smote_imbalance_threshold = 1.5,
      filtering = "minimal",
      selecting = TRUE,
      fast_tuning = TRUE,
      learner_fallback = FALSE,
      # Per-sample depth normalization before the modeling task is built
      # (step 08; step 18 for the external test set): "none", "tss" (total-sum
      # scaling: each count divided by the sample's total, i.e. relative
      # abundance), "tss_log" (log10 of that) or "tss_clr" (centred log-ratio
      # of that). See normalize_abundance() in R/tabflux_data_helpers.R.
      normalization = "tss_log",
      # Added to relative abundances before the log (proportion scale). A fixed
      # constant, not derived from the data, so the training data and any
      # later sample are transformed the same way.
      pseudocount = 1e-6,
      # What the relative abundances divide by: "level" = the sample's reads at
      # the modelled level (after aggregation to a rank, only the reads named
      # at that rank); "all_reads" = every read of the sample, also those not
      # named at that rank. The same at ASV or SGB level. See
      # normalize_abundance() and docs/workflow/data-preparation.md.
      relative_to = "level",
      # Probability calibration, binary targets only: "platt" fits a
      # two-parameter correction of the best model's probabilities on its
      # out-of-fold predictions (step 14, no test data involved) and applies
      # it to the external test set, reported next to the raw result
      # (step 18); "none" switches it off.
      calibration = "platt"
    ),
    # Where the results go (step 03 builds the run folder from these):
    #   run_date - date prefix of the run folder; "" = today. The wrapper fixes
    #              one date for a whole multi-level run, so every taxonomic
    #              level gets its own folder under that date
    #              (<date>_<ds>_<ver>_target_<t>_tax_<level>_saved_learners)
    #              and the levels share only the stacked metrics tables
    #              (<date>_<ds>_<ver>_multi_tax_results/)
    #   dir      - folder for the run folders and reports; "" = the project
    #              root, the usual case. Set it when code and results must
    #              live apart, e.g. a container writing to a mounted volume or
    #              a read-only checkout on a cluster; a relative path counts
    #              from the project root
    output = list(
      run_date = "",
      dir = "",
      # Title and author at the top of the HTML report (step 04). "" = the
      # title "Predicting <target> from <tax_level>-level profiles", with
      # "<dataset.id> · run <dataset.version>" as subtitle, and no author line.
      report_title = "",
      report_author = ""
    ),
    # Feature importance of the best model (step 19: which taxa drive its
    # predictions).
    importance = list(
      # "shap", "perm" (permutation importance; a best model from mlp or
      # tabpfn gets SHAP instead) or "none" (step 19 only prints a skip note:
      # no explainer is built and no model is reloaded or refitted).
      method = "shap",
      # Multi-level runs only (read by the wrapper): the taxonomic levels that
      # get feature importance; empty = all. E.g. ["genus"] computes it at
      # genus only and avoids paying the slow TabPFN SHAP at every level.
      levels = list(),
      # SHAP cost grows with rows x features x classes x sample_size, so the
      # row cap keeps the step bounded on a large training set:
      #   shap_sample_size - permutation draws per Shapley value
      #   shap_max_rows    - training rows explained, any learner
      #   tabpfn_*         - smaller values for TabPFN, which runs the whole
      #                      model again for every query
      shap_sample_size = 100L,
      shap_max_rows = 300L,
      tabpfn_shap_sample_size = 10L,
      tabpfn_shap_max_rows = 20L
    ),
    # How the reported performance is estimated (terms: header of
    # R/tabflux_evaluation_helpers.R; outdated `split` and "holdout" settings
    # are translated by load_tabflux_config()). Two separate choices: reserve
    # an internal test set or not, and how to resample the rest.
    #   test_split    - fraction set aside as an INTERNAL test set before
    #                   anything learns from it: 0 = none (the outer folds are
    #                   the estimate; the right choice below ~1000 samples),
    #                   0.2 = 20 % (whole groups when dataset.group is set,
    #                   stratified by class otherwise; must stay below 0.5).
    #                   Scored by the final models in step 15 (Prediction),
    #                   like an external test set
    #   outer         - how the training data is resampled: "cv",
    #                   "repeated_cv", "subsampling" (repeated random splits),
    #                   "loo" (one fold per sample), "lodo" (one fold per group
    #                   in dataset.group)
    #   outer_folds / outer_repeats - their fold count and repetitions
    #                   (subsampling tests 1/outer_folds of the samples per
    #                   split)
    #   nested        - TRUE: feature selection and tuning repeated inside
    #                   every outer fold (honest); FALSE: done once on all
    #                   training data, folds only refit and scored (fast,
    #                   mildly optimistic)
    #   inner / inner_folds / inner_repeats - resampling of the tuning, inside
    #                   the outer folds of a nested run and for the final
    #                   models alike: "auto" (chosen per learner,
    #                   choose_tuning_resampling()) or "cv", "repeated_cv",
    #                   "loo" for every learner. TabPFN's one fixed setting is
    #                   fitted once, without inner folds, unless filtering
    #                   ("varcor", "infogain") or smote ("smote", "adasyn")
    #                   adds settings to tune
    # With dataset.group set, the test split and every outer strategy keep
    # whole groups together.
    evaluation = list(
      test_split = 0,
      outer = "cv",
      outer_folds = 10L,
      outer_repeats = 3L,
      nested = TRUE,
      inner = "auto",
      inner_folds = 5L,
      inner_repeats = 3L,
      # Predicted class = largest probability divided by the class's training
      # frequency, for every learner: the decision rule that maximises
      # balanced accuracy. Probabilities are unchanged. FALSE = largest
      # probability (serves plain accuracy on unbalanced classes).
      prior_correction = TRUE
    ),
    # Ordination plots only (PCA, t-SNE in steps 07 and 12; no effect on the
    # models): above downsample_threshold samples a random downsample_size of
    # them is plotted; step 07 leaves out taxa present in fewer than
    # prevalence_threshold (a fraction) of the samples, step 12 only with
    # normalization "none".
    visualization = list(
      downsample_threshold = 10000L,
      downsample_size = 1000L,
      prevalence_threshold = 0.05
    )
  )
}

# Merge the user's config over the defaults.
# Input:  defaults  - the full list from tabflux_default_config();
#         overrides - the user's config as yaml::read_yaml() returned it
#                     (usually partial).
# Output: one complete list shaped like the defaults: a key the user set
#         replaces the default, every other key keeps it, and a key the
#         defaults lack (e.g. an outdated one) is copied in as it is.
#         Used only by load_tabflux_config().
# Sections merge key by key (the function calls itself on each nested list),
# so `execution: {seed: 7}` keeps term_min, num_jobs and the rest of that
# section. A value that is not a section (a text, a number, a vector of
# texts) replaces the default as a whole.
tabflux_merge_config <- function(defaults, overrides) {
  # No user values (an empty YAML file reads as NULL): the defaults as they are.
  if (is.null(overrides)) {
    return(defaults)
  }

  for (nm in names(overrides)) {
    default_value <- defaults[[nm]]
    override_value <- overrides[[nm]]
    if (is.null(override_value)) {
      # A key left blank in the YAML ("asv_path:" with no value) reads as
      # NULL, and assigning NULL into a list deletes the element: the default
      # would vanish and later code would fail far from the config. A blank
      # key keeps the default.
      next
    }
    # Both sides are sections: merge them key by key. Otherwise the user's
    # value replaces the default (or is added, for a key the defaults lack).
    if (is.list(default_value) && is.list(override_value)) {
      defaults[[nm]] <- tabflux_merge_config(default_value, override_value)
    } else {
      defaults[[nm]] <- override_value
    }
  }

  defaults
}

# Turn methods.pick into a plain character vector of learner names.
# yaml::read_yaml() gives one name as a text (`pick: tabpfn`), several as a
# character vector (`pick: [ranger, tabpfn]` or a bulleted list), and an R
# list when the list is empty (`[]`) or has an entry that is blank or not a
# text. Step 02 matches the names against its list of learners and needs a
# flat character vector. Blank (NULL) and NA entries are dropped.
# Input:  methods$pick of the merged config.
# Output: a character vector, possibly empty; load_tabflux_config() writes it
#         back into the config, and step 02 reads it as pick_method.
tabflux_normalize_pick_method <- function(x) {
  if (is.null(x)) {
    return(character())
  }

  if (is.list(x)) {
    x <- unlist(x, recursive = TRUE, use.names = FALSE)
  }

  x <- as.character(x)
  x[!is.na(x)]
}

# Return the first candidate that is not NULL, NA or blank, as one text (only
# the first element of each candidate is looked at); `default` when none is.
# One call expresses an order of precedence, which the caller sets: step 02
# passes the config value, then the TABPFN_* environment variable, then a
# detected value or a default (TabPFN runtime and model version);
# tabflux_resolve_hf_token() puts the environment variables first and the
# config last.
tabflux_first_non_empty <- function(..., default = "") {
  candidates <- list(...)
  for (value in candidates) {
    if (is.null(value) || length(value) == 0) {
      next
    }
    value <- as.character(value[[1]])
    if (!is.na(value) && nzchar(trimws(value))) {
      return(value)
    }
  }
  default
}

# Read a .Renviron file into the R session; do nothing when the path is empty
# or the file does not exist.
# A .Renviron file holds plain KEY=value lines, the usual place for secrets
# such as the Hugging Face token, out of the config and out of git. At
# start-up R reads only one such file: the one in the folder it starts in, if
# there is one, else ~/.Renviron. The wrapper starts the step runner in
# analysis/, so a .Renviron in the project root is not read at start-up;
# hence tabflux_resolve_hf_token() reads both files with this function.
# Output: TRUE/FALSE invisibly ("was a file read"); the only caller,
#         tabflux_resolve_hf_token(), ignores it.
tabflux_read_renviron_if_exists <- function(path) {
  if (is.null(path) || length(path) == 0) {
    return(invisible(FALSE))
  }

  path <- trimws(path.expand(as.character(path[[1]])))
  if (!nzchar(path) || !file.exists(path)) {
    return(invisible(FALSE))
  }

  readRenviron(path)
  invisible(TRUE)
}

# Find the Hugging Face access token and export it for TabPFN's Python.
# Only the v2.x TabPFN weights need it (TabFlux requires HF_TOKEN for them);
# the 3.x weights are unlocked by a one-time Prior Labs licence acceptance
# instead (TABPFN_TOKEN in a non-interactive run), which this function does
# not handle.
# Search order, first non-empty value wins:
#   1. the environment variables HF_TOKEN, HUGGINGFACE_HUB_TOKEN and
#      HUGGING_FACE_HUB_TOKEN, after reading ~/.Renviron and then the
#      project's .Renviron (read second, so its values win; a value in either
#      file also replaces one set in the shell before R started);
#   2. runtime.tabpfn.hf_token in the config (discouraged: configs get
#      shared).
# huggingface_hub, the Python library TabPFN downloads its weights with,
# reads HF_TOKEN, or HUGGING_FACE_HUB_TOKEN (its older name) when HF_TOKEN is
# not set; the token is exported under all three names searched above.
# reticulate (the R package that runs Python from R) runs Python inside the
# R session, and Python sees only the environment variables set before it
# starts; step 02 calls this function before it starts Python.
# Input:  tabpfn_cfg - tabflux_config$runtime$tabpfn; project_dir - WORKDIR.
# Output: the token, or "" when none was found. Every variable of the two
#         .Renviron files stays set in the R session.
# Called once by step 02, only when TabPFN is picked. When it returns "",
# step 02 stops for v2.x weights and prints a message for 3.x weights.
tabflux_resolve_hf_token <- function(tabpfn_cfg = list(), project_dir = getwd()) {
  project_renviron <- file.path(project_dir, ".Renviron")
  tabflux_read_renviron_if_exists("~/.Renviron")
  tabflux_read_renviron_if_exists(project_renviron)

  token <- tabflux_first_non_empty(
    Sys.getenv("HF_TOKEN", unset = ""),
    Sys.getenv("HUGGINGFACE_HUB_TOKEN", unset = ""),
    Sys.getenv("HUGGING_FACE_HUB_TOKEN", unset = ""),
    tabpfn_cfg$hf_token,
    default = ""
  )

  if (!nzchar(token)) {
    return("")
  }

  Sys.setenv(
    HF_TOKEN = token,
    HUGGINGFACE_HUB_TOKEN = token,
    HUGGING_FACE_HUB_TOKEN = token
  )
  token
}

# Read a config file into tabflux_config: the defaults, the user's values
# merged over them, methods.pick tidied, and outdated settings translated
# (see below).
# Input:  path of the config file. Step 02 takes it from TABFLUX_CONFIG
#         (unset = config.yaml in the project folder); the wrapper takes it
#         from its first command-line argument and hands each child run a
#         one-level copy through TABFLUX_CONFIG.
# Output: the complete nested list tabflux_config; steps 02 to 04 read it,
#         and step 03 turns most of it into plain variables.
# A missing file stops the run: running on the built-in defaults instead
# (TabPFN alone, no input files) would fail later, with an error far from the
# real mistake, a config path that did not resolve.
load_tabflux_config <- function(path = "config.yaml") {
  config <- tabflux_default_config()

  if (!file.exists(path)) {
    stop(
      "Config file not found at '", normalizePath(path, mustWork = FALSE), "'. ",
      "Set the TABFLUX_CONFIG environment variable to the config's full path, ",
      "or place config.yaml in the project root."
    )
  }

  # Merge the user's values over the defaults, then tidy methods.pick, which
  # YAML can write in several shapes.
  user_config <- yaml::read_yaml(path)
  config <- tabflux_merge_config(config, user_config)

  config$methods$pick <- tabflux_normalize_pick_method(config$methods$pick)

  # Outdated settings: configs written for older TabFlux versions still run.
  # Each block below translates one outdated setting to its current form; the
  # notes (report_note()) say what to change in the config.

  # dataset.lodo, the name of dataset.group before TabFlux 1.5.0: its value
  # fills dataset.group unless that is set too, and the old key is removed.
  if (!is.null(user_config$dataset$lodo)) {
    if (!nzchar(as.character(config$dataset$group %||% ""))) {
      config$dataset$group <- user_config$dataset$lodo
    }
    config$dataset$lodo <- NULL
    report_note(
      "dataset.lodo is now dataset.group (it names the grouping column; ",
      "evaluation.outer chooses the fold design). Rename it in config.yaml to silence this."
    )
  }

  # A `split` block and no `evaluation` block (configs before TabFlux 1.2.0),
  # translated so the run computes what those versions did:
  #   dataset.group set    -> outer "lodo", test_split = lodo_test_group_ratio
  #                           (whole groups reserved as the internal test set)
  #   dataset.group empty  -> outer "cv", test_split = 1 - train_ratio
  # and nested = FALSE in both cases: those versions had no nested resampling.
  if (is.null(user_config$evaluation) && !is.null(user_config$split)) {
    group_col <- as.character(config$dataset$group %||% "")
    group_ratio <- as.numeric(user_config$split$lodo_test_group_ratio %||% 0.2)
    train_ratio <- as.numeric(user_config$split$train_ratio %||% 0.8)
    if (nzchar(group_col)) {
      config$evaluation$outer <- "lodo"
      config$evaluation$test_split <- max(0, group_ratio)
    } else {
      config$evaluation$outer <- "cv"
      config$evaluation$test_split <- 1 - train_ratio
    }
    config$evaluation$nested <- FALSE
    report_note(sprintf(
      "Legacy 'split' settings translated to evaluation: outer = %s, test_split = %s, nested = FALSE. Add an 'evaluation' block to config.yaml to silence this.",
      config$evaluation$outer, config$evaluation$test_split
    ))
  }

  # evaluation.outer = "holdout" (TabFlux 1.2.x: one train/test split, with
  # holdout_ratio = the training share) becomes the same reserved test set,
  # test_split = 1 - holdout_ratio, plus an outer resampling of the training
  # part ("lodo" when dataset.group is set, else "cv"), which adds an
  # estimate with its spread.
  if (identical(tolower(as.character(config$evaluation$outer %||% "")), "holdout")) {
    holdout_ratio <- as.numeric(user_config$evaluation$holdout_ratio %||% 0.8)
    group_col <- as.character(config$dataset$group %||% "")
    config$evaluation$test_split <- 1 - holdout_ratio
    config$evaluation$outer <- if (nzchar(group_col)) "lodo" else "cv"
    report_note(sprintf(
      "evaluation.outer = 'holdout' is no longer a strategy: translated to test_split = %s, outer = %s. Update config.yaml to silence this.",
      config$evaluation$test_split, config$evaluation$outer
    ))
  }

  # execution.kfold / execution.repeats (before TabFlux 1.4.0) set the tuning
  # folds: copied to evaluation.inner_folds / inner_repeats unless the config
  # sets those too. num_jobs "kfold" becomes "auto", with or without them,
  # and this one change prints no note.
  if (!is.null(user_config$execution$kfold) || !is.null(user_config$execution$repeats)) {
    if (is.null(user_config$evaluation$inner_folds) && !is.null(user_config$execution$kfold)) {
      config$evaluation$inner_folds <- as.integer(user_config$execution$kfold)
    }
    if (is.null(user_config$evaluation$inner_repeats) && !is.null(user_config$execution$repeats)) {
      config$evaluation$inner_repeats <- as.integer(user_config$execution$repeats)
    }
    report_note("execution.kfold / repeats are no longer read (v1.4.0): the tuning folds come from evaluation.inner_folds / inner_repeats. Remove them from config.yaml to silence this.")
  }
  if (identical(tolower(as.character(config$execution$num_jobs %||% "")), "kfold")) {
    config$execution$num_jobs <- "auto"
  }
  # A top-level `smote` block (before TabFlux 1.4.0): its imbalance_threshold
  # becomes preprocessing.smote_imbalance_threshold (unless that is set too),
  # and the block is removed. The minimum class size for balancing is
  # preprocessing.min_samples_per_class.
  if (!is.null(user_config$smote)) {
    if (!is.null(user_config$smote$imbalance_threshold) && is.null(user_config$preprocessing$smote_imbalance_threshold)) {
      config$preprocessing$smote_imbalance_threshold <- as.numeric(user_config$smote$imbalance_threshold)
    }
    config$smote <- NULL
    report_note("The top-level 'smote' block is no longer read (v1.4.0): use preprocessing.smote_imbalance_threshold and preprocessing.min_samples_per_class.")
  }

  config
}

# `x %||% y`: x, or y when x is NULL or has no elements (an empty text ""
# counts as a value; base R's own %||% looks at NULL only). Used by
# load_tabflux_config() above (R looks the operator up when the function runs,
# so it may be defined after it) and by the wrapper. Step 03 defines the same
# operator again for the later steps.
`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x


# ── Notes and warnings the report must show ───────────────────────────────────

# Print a note about what the run did (which config was read, how many reads
# survived the aggregation to a rank, why a section was skipped) where the
# reader of the report sees it.
# The step runner turns a step's printed text into the report, while messages
# and warnings reach only the console and the step's log
# (report_parts/<step>/output.txt), so that package messages stay out of the
# report. While it runs the steps, the option knitr.in.progress is TRUE
# (prepare_render_like_session(), R/tabflux_runner_helpers.R), and the note is
# printed with cat(). Anywhere else (steps run by hand, the wrapper, the
# tests) it is an ordinary message().
# Input:  pieces of text, pasted together without a separator (as message()
#         does).
# Output: the text, invisibly. Used by the steps and the R/ helper files in
#         place of message() for everything that describes the run.
report_note <- function(...) {
  text <- paste0(...)
  if (isTRUE(getOption("knitr.in.progress"))) {
    cat(text, "\n", sep = "")
  } else {
    message(text)
  }
  invisible(text)
}

# The same for a warning the reader must not miss (an answer of the
# majority-class stand-in, a class missing from a fold, IDs that only mean
# something inside one dataset): while the step runner runs the steps it
# prints "Warning: <text>" into the report; anywhere else it raises an
# ordinary R warning, which the tests catch by its text. `call.` is passed
# on to warning(); FALSE by default, so no call is shown (as with
# warning(..., call. = FALSE)).
report_warning <- function(..., call. = FALSE) {
  text <- paste0(...)
  if (isTRUE(getOption("knitr.in.progress"))) {
    cat("Warning: ", text, "\n", sep = "")
  } else {
    warning(text, call. = call.)
  }
  invisible(text)
}


# ── Saving files that a later run reads back ──────────────────────────────────

# Save a file that a rerun reads back, so that it is never found cut short:
# write it under a temporary name in the same folder, check that it reads back
# in full, and only then rename it to its final name.
# Why: a rerun into an existing run folder reuses what an earlier run saved
# there: <method>_tuned_instance.rds and <method>_tuned_learner.rds (tuning
# archive and model), each outer fold's predictions_<method>.rds and
# design.csv, stand_in.csv (records of the majority-class stand-in),
# timings.csv and <method>_shap_values.rds; a cFMD run reuses its list of
# downloads (manifest.rds, in the cFMD cache folder). Written straight into
# the final file, a save cut short (Ctrl+C, a stopped job, a full disk) would
# leave an incomplete file there, and the rerun would stop on it with an R
# error that names no file ("error reading from connection", "no lines
# available in input").
# Input:  writer - the writing function, called as writer(object, <path>, ...):
#                  saveRDS, utils::write.csv, readr::write_csv, or the step
#                  runner's write_step_log();
#         object - what to write;
#         file   - the final path (.rds and .csv files are checked when read
#                  back, see written_file_problem());
#         ...    - more arguments for the writer, e.g. row.names = FALSE.
# Output: the final path, invisibly. On failure an error, and `file` keeps its
#         old content (or does not appear if there was none).
# Used by: train_methods(), start_stand_in_record() and record_stand_in()
#   (R/tabflux_training_helpers.R); run_outer_evaluation()
#   (R/tabflux_evaluation_helpers.R); cfmd_prepare_inputs()
#   (R/tabflux_cfmd_helpers.R); step 19 (the SHAP values); the step runner's
#   save_step_output() (R/tabflux_runner_helpers.R), for each step's
#   report_parts/<step>/output.rds (read by the report) and output.txt (the
#   step's log).
write_complete_file <- function(writer, object, file, ...) {
  # Temporary name "<file>.partial-<process id>-<random part>", in the same
  # folder: a rename within one folder cannot stop halfway. The process id
  # (the number the system gives each running program) keeps apart R
  # processes on one machine; the random part keeps apart runs in separate
  # containers, which often give R the same process id (e.g. two runs sharing
  # a cFMD cache). tempfile() draws the random part with a generator of its
  # own, so R's random numbers, and the run's seeds, are not touched. The name
  # does not end in the file's extension, so this function does not suit
  # writers that choose the format from the name (readr and data.table
  # compress a file whose name ends in .gz).
  temporary_file <- paste0(file, ".partial-", Sys.getpid(), "-", basename(tempfile("")))

  # Delete the temporary file whenever this function ends before the rename
  # below has worked: after an error, a failed check or a stop (Ctrl+C, the
  # Stop button of RStudio or Positron). on.exit() runs its code however the
  # function ends. A process killed outright (e.g. by the system when memory
  # runs out) runs no more R code and leaves its *.partial-* file behind;
  # nothing reads such files, and they can be deleted.
  renamed <- FALSE
  on.exit({
    if (!renamed) {
      unlink(temporary_file)
    }
  }, add = TRUE)

  writer(object, temporary_file, ...)

  # Read the new file back before it replaces anything. On a full disk the
  # writers do not always report the failure: saveRDS() and readr::write_csv()
  # can end normally after leaving an empty or cut-short file, and write.csv()
  # only warns. Renamed, such a file would replace a complete earlier one.
  problem <- written_file_problem(temporary_file, object, file)
  if (!is.null(problem)) {
    stop("Could not save ", file, ": the file written cannot be read back in full (",
         problem, "). A full disk can cause this, or too little memory to read the file ",
         "back. The earlier file, if there was one, is left as it was.",
         call. = FALSE)
  }

  # Give the file its final name, replacing an older file of that name (until
  # here the old and the new file both take space on the disk). Not covered:
  # after a power cut or a crash of the operating system, some filesystems
  # lose what was written in the last seconds, also into a renamed file; R
  # cannot make the system put the data on the disk first.
  renamed <- file.rename(temporary_file, file)
  if (!renamed) {
    stop("Could not rename ", temporary_file, " to ", file, ".", call. = FALSE)
  }
  invisible(file)
}

# Check that a file just written by write_complete_file() reads back in full,
# before it replaces the earlier file.
# Input:  path   - the file just written (write_complete_file()'s temporary
#                  file);
#         object - what was written into it;
#         file   - its final name, whose extension says how to read it back.
# Output: NULL when the file reads back in full, or when its name ends in
#         neither .rds nor .csv (the only such file is a step's output.txt,
#         the step runner's log, read by people only: not checked);
#         otherwise a short text saying what is wrong (R's own message when
#         reading back fails, e.g. "error reading from connection" or "cannot
#         allocate vector of size 230 Mb"), which write_complete_file() puts
#         into its error.
# Cost: one more read of the file, a few seconds for the largest (usually a
# tuning archive, <method>_tuned_instance.rds), and, while it is read, memory
# for the copy read back, which can be many times the file's size.
written_file_problem <- function(path, object, file) {
  read_back <- function() {
    # .rds: readRDS() must read the file without an error or a warning.
    if (grepl("[.]rds$", file, ignore.case = TRUE)) {
      readRDS(path)
      return(NULL)
    }
    # .csv: the file must end with a newline, and read.csv() must read it
    # without an error or a warning and find as many rows as `object` has.
    # The newline test catches a cut inside the last line: both CSV writers
    # (utils::write.csv, readr::write_csv) end every line, the last one too,
    # with a newline, and read.csv() reports an incomplete last line only in a
    # table of up to four rows; a longer table cut there reads with all its
    # rows, the last one cut short. A cut at the end of a line reads as a
    # shorter table (the row count catches it); a cut inside quoted text gives
    # the warning "EOF within quoted string".
    if (grepl("[.]csv$", file, ignore.case = TRUE)) {
      # The tables written this way (stand_in.csv, timings.csv, a fold's
      # design.csv) are small, so reading all their bytes costs nothing.
      file_bytes <- readBin(path, "raw", file.size(path))
      newline <- as.raw(10)
      if (length(file_bytes) == 0) {
        return("the file is empty")
      }
      if (file_bytes[length(file_bytes)] != newline) {
        return("its last line is cut short")
      }
      table_read <- utils::read.csv(path, check.names = FALSE)
      if (nrow(table_read) != nrow(object)) {
        return(sprintf("%d of %d rows", nrow(table_read), nrow(object)))
      }
      return(NULL)
    }
    # Any other extension (a step's output.txt): not checked.
    NULL
  }
  # A warning while reading back counts as a failure: withCallingHandlers()
  # turns it into an error, and tryCatch() turns any error into the text
  # returned.
  tryCatch(
    withCallingHandlers(
      read_back(),
      warning = function(w) stop(conditionMessage(w), call. = FALSE)
    ),
    error = function(e) conditionMessage(e)
  )
}
