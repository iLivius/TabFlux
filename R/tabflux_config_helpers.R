# =============================================================================
# Config reading, report notes and safe saving (R/tabflux_config_helpers.R)
# =============================================================================
# Why: every choice of a run (input, learners, evaluation design, output)
#   comes from one YAML config file. A user's config is usually partial, and
#   YAML can write one setting in more than one shape, so the file is read
#   here, the same way for the steps and the wrapper: a built-in default for
#   every key, the user's values merged over them (a section written as a
#   single value stops the run), outdated settings translated with a note,
#   unknown key names warned about, and a stop when the file is missing (or
#   when an on/off switch or dataset.id / dataset.version has a wrong form).
#   Most values are checked in step 03 (scripts/steps/03_set_parameters.R),
#   where they become plain R variables; methods.pick and runtime.tabpfn in
#   step 02.
#   Three small tools shared by the steps and the other helper files live
#   here too: report_note() and report_warning() put TabFlux's own notes and
#   warnings into the report, and write_complete_file() saves a file that a
#   rerun reads back so that it is never found cut short. Last, the record
#   step 03 keeps of what a run folder was made from (input_record.csv).
# Used by: step 02 (scripts/steps/02_methods_and_libraries.R) sources it into
#   the R session and reads the config with it (tabflux_config, read by steps
#   02 to 04, and by step 19 for importance.levels in its skip note); the
#   wrapper (scripts/run_multi_tax_levels.R) reads the config with it before
#   writing one copy per taxonomic level; the step runner
#   (scripts/tabflux_run_level.R) loads its own copy for write_complete_file();
#   most other R/ helper files use the three tools, and the tests source it.
# Main functions:
#   load_tabflux_config()      - config file -> tabflux_config (nested list)
#   tabflux_default_config()   - the default value of every key
#   tabflux_unknown_keys()     - user keys the defaults lack (misspelt, misplaced)
#   tabflux_first_non_empty()  - first non-empty of several candidate values
#   tabflux_detect_conda_root(), tabflux_choose_tabpfn_python(),
#   tabflux_normalize_tabpfn_model_version() - TabPFN's Python and model
#                                version, for step 02
#   tabflux_resolve_hf_token() - Hugging Face token for TabPFN v2.x weights
#   read_config_switch(), check_run_labels(), read_whole_number_setting()
#                              - checks of single values (loader and step 03)
#   report_note(), report_warning() - notes and warnings shown in the report
#   write_complete_file()      - save under a temporary name, check, rename
#   check_input_record()       - stop a rerun into a run folder made from other
#                                input files or settings (step 03)
#   stop_check_if_missing()    - in a check, stop on missing R packages instead
#                                of installing them (step 02)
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
      # title "Predicting <target> from <level>-level profiles" (ASV, SGB or
      # the rank name), with "<dataset.id> · run <dataset.version>" as
      # subtitle, and no author line. No backslash in either (step 04 stops).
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
      # SHAP cost grows with rows x features x sample_size (per explained row
      # the model predicts 2 x sample_size x features made-up rows, all
      # classes at once), so the row cap keeps the step bounded on a large
      # training set:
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
#                     (usually partial);
#         path      - where in the config these keys sit, as a dotted prefix
#                     ("" at the top, "input." inside input, ...). Only used
#                     to name the key in the stop message below; the function
#                     fills it in itself when it goes into a section.
# Output: one complete list shaped like the defaults: a key the user set
#         replaces the default, every other key keeps it, and a key the
#         defaults lack (e.g. an outdated one) is copied in as it is.
#         Used only by load_tabflux_config().
# The shape of each default decides how the user's value is taken:
#   - A section (a default that is a non-empty list of named keys: methods,
#     importance, evaluation, input.cfmd, ...) merges key by key (the
#     function calls itself on it), so `execution: {seed: 7}` keeps term_min,
#     num_jobs and the rest of that section. The user's value must then be a
#     block of keys too; a single value or a plain list there
#     (`importance: none`, `methods: [ranger, glmnet]`) stops the run with a
#     message naming the key. Without that stop the whole section would be
#     replaced and a later line would fail with R's bare "$ operator is
#     invalid for atomic vectors", which names neither key nor fix.
#   - Anything else (a text, a number, a plain list such as
#     input.cfmd.datasets or importance.levels) replaces the default as a
#     whole. A list entry left blank (`- ` alone, or `- # comment`) reads as
#     NULL inside the list; step 03 and the wrapper unlist() these lists,
#     which drops it, so the other entries still count.
tabflux_merge_config <- function(defaults, overrides, path = "") {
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

    # Is the default a section, and is the user's value a block of keys?
    # yaml::read_yaml() gives a block ("key: value" lines, or {key: value})
    # as a list with names, and a sequence ([a, b], or "- " lines) as a plain
    # vector or a list without names. An empty [] or {} counts as a block
    # with no keys: every key of the section keeps its default.
    default_is_section <- is.list(default_value) && length(default_value) > 0 &&
      !is.null(names(default_value))
    user_is_block <- is.list(override_value) &&
      (length(override_value) == 0 || !is.null(names(override_value)))

    # A section given as a single value or a plain list: stop now, naming the
    # key, the layout it needs (built from the section's own first key) and
    # what the file holds instead.
    if (default_is_section && !user_is_block) {
      first_key <- names(default_value)[1]
      given_value <- paste(unlist(override_value), collapse = ", ")
      stop("'", path, nm, "' in the config must be a block of settings: '", nm,
           ":' on its own line, then its keys indented below it, e.g.\n  ",
           nm, ":\n    ", first_key, ": ...\n",
           "It holds '", given_value, "' instead.", call. = FALSE)
    }

    # A section: merge it key by key. Otherwise the user's value replaces the
    # default (or is added, for a key the defaults lack).
    if (default_is_section) {
      section_path <- paste0(path, nm, ".")
      defaults[[nm]] <- tabflux_merge_config(default_value, override_value, section_path)
    } else {
      defaults[[nm]] <- override_value
    }
  }

  defaults
}

# Every key of a config as a dotted path ("dataset", "dataset.tax_level",
# "runtime.tabpfn.version", ...): sections and the keys inside them. Goes into
# a key only when it is a non-empty list of named keys (a section), so a plain
# list such as importance.levels is one key, not walked into.
# Input:  config - a nested list, here tabflux_default_config();
#         prefix - the dotted path of the section being listed ("" at the top).
# Output: a character vector of paths; tabflux_unknown_keys_message() picks a
#         suggestion for a misspelt key from it.
tabflux_config_key_paths <- function(config, prefix = "") {
  key_paths <- character()
  for (nm in names(config)) {
    this_path <- paste0(prefix, nm)
    key_paths <- c(key_paths, this_path)
    value <- config[[nm]]
    is_section <- is.list(value) && length(value) > 0 && !is.null(names(value))
    if (is_section) {
      key_paths <- c(key_paths, tabflux_config_key_paths(value, paste0(this_path, ".")))
    }
  }
  key_paths
}

# The keys of the user's config that TabFlux does not know at the place where
# they are written, as dotted paths ("dataset.tax_levels",
# "preprocessing.normalisation"). tabflux_merge_config() copies such a key in
# and no step ever reads it, so the setting the user meant keeps its default
# without a word; load_tabflux_config() warns about them.
# A key counts as unknown when its name is not among the default keys of the
# same section. The search goes into a key only when both the default and the
# user's value are blocks of named keys; a plain list (tax_level: [genus,
# family], importance.levels, input.cfmd.datasets) is a value and is never
# walked into.
# Input:  user     - the user's config as yaml::read_yaml() returned it;
#         defaults - tabflux_default_config(), or the matching section of it;
#         prefix   - dotted path of the section ("" at the top).
# Output: a character vector of dotted paths, empty when every key is known.
tabflux_unknown_keys <- function(user, defaults, prefix = "") {
  # An empty file (NULL) or a value with no key names: nothing to check.
  if (is.null(user) || is.null(names(user))) {
    return(character())
  }

  unknown_keys <- character()
  for (nm in names(user)) {
    this_path <- paste0(prefix, nm)
    if (!(nm %in% names(defaults))) {
      unknown_keys <- c(unknown_keys, this_path)
      next
    }
    default_value <- defaults[[nm]]
    user_value <- user[[nm]]
    default_is_block <- is.list(default_value) && !is.null(names(default_value))
    user_is_block <- is.list(user_value) && !is.null(names(user_value))
    if (default_is_block && user_is_block) {
      unknown_keys <- c(unknown_keys,
                        tabflux_unknown_keys(user_value, default_value, paste0(this_path, ".")))
    }
  }
  unknown_keys
}

# The warning text for unknown config keys: each key with a hint at the key
# the user probably meant, so the fix is clear without opening the manual.
# The hint, tried in this order:
#   1. The name is a whole known path written on one line ("dataset.tax_level:"
#      at the top of the file, copied from the manual's dotted form): say to
#      write it as a block instead, naming every part of the path
#      ("input:", then "cfmd:", then "datasets:").
#   2. A key of the same section a letter or two away ("normalisation" for
#      preprocessing.normalization, "dataset" for input.cfmd.datasets), by
#      edit distance (the number of letters to add, drop or change, from
#      utils::adist()), up to max_letters_apart_in_section. Tried first, as a
#      near-miss in the right section is the most common slip.
#   3. The last part of the name is a known key (not a section) of another
#      section ("preprocessing.nested", where nested belongs under
#      evaluation): name that key. Section names such as dataset or input are
#      left out, so "input.cfmd.dataset" is never sent to the dataset block.
#   4. The closest known key anywhere, if it is only a few letters away (up to
#      max_letters_apart), by the same edit distance on the whole path.
# A key that matches none of these is listed with no hint. A hint is a guess
# from the spelling only, so the message asks "did you mean ...?".
# Input:  unknown_keys - dotted paths from tabflux_unknown_keys();
#         defaults     - tabflux_default_config().
# Output: one text, used by load_tabflux_config() in report_warning().
tabflux_unknown_keys_message <- function(unknown_keys, defaults) {
  max_letters_apart_in_section <- 2
  max_letters_apart <- 3
  known_keys <- tabflux_config_key_paths(defaults)
  known_last_parts <- sub("^.*[.]", "", known_keys)

  # The section each known key sits in ("input.cfmd" for
  # "input.cfmd.datasets", "" for a top-level name), and the known keys that
  # are themselves sections (the ones some other key sits in). Rule 2 uses
  # the first to find the keys of the same section; rule 3 uses the second to
  # compare only with keys that hold a value.
  known_sections <- ifelse(grepl(".", known_keys, fixed = TRUE),
                           sub("[.][^.]*$", "", known_keys), "")
  section_keys <- unique(known_sections[nzchar(known_sections)])
  is_value_key <- !(known_keys %in% section_keys)

  described_keys <- character()
  for (unknown_key in unknown_keys) {
    hint <- ""
    unknown_last_part <- sub("^.*[.]", "", unknown_key)
    unknown_section <- ""
    if (grepl(".", unknown_key, fixed = TRUE)) {
      unknown_section <- sub("[.][^.]*$", "", unknown_key)
    }

    # For rule 2: the keys of the same section and how many letters each
    # last part is from the unknown one.
    in_same_section <- known_sections == unknown_section
    same_section_keys <- known_keys[in_same_section]
    same_section_letters_apart <- as.vector(utils::adist(unknown_last_part,
                                                         known_last_parts[in_same_section]))
    # For rule 3: value keys of any section with the same last part.
    same_last_part <- known_keys[is_value_key & known_last_parts == unknown_last_part]

    if (unknown_key %in% known_keys) {
      # Case 1: "section.key" written as one name. Split it back into its parts
      # and name every part, outermost first, so a three-part key such as
      # input.cfmd.datasets is told to go under input: as well as cfmd:.
      # Naming only the last two parts would leave a stray cfmd: block at the
      # top, still ignored. Each further part goes one indent deeper.
      key_parts <- strsplit(unknown_key, ".", fixed = TRUE)[[1]]
      hint <- paste0("write it as a block: '", key_parts[1], ":' on one line")
      for (part_number in seq_along(key_parts)[-1]) {
        indented_below <- "it"
        if (part_number > 2) {
          indented_below <- "that"
        }
        hint <- paste0(hint, ", then '", key_parts[part_number], ":' indented below ",
                       indented_below)
      }
    } else if (length(same_section_keys) > 0 &&
               min(same_section_letters_apart) <= max_letters_apart_in_section) {
      # Case 2: a near-miss of a key in the same section.
      closest_in_section <- which.min(same_section_letters_apart)
      hint <- paste0("did you mean ", same_section_keys[closest_in_section], "?")
    } else if (length(same_last_part) > 0) {
      # Case 3: the same key name, known in another section.
      hint <- paste0("did you mean ", same_last_part[1], "?")
    } else {
      # Case 4: the closest known key, if it is only a few letters away.
      letters_apart <- as.vector(utils::adist(unknown_key, known_keys))
      closest <- which.min(letters_apart)
      if (letters_apart[closest] <= max_letters_apart) {
        hint <- paste0("did you mean ", known_keys[closest], "?")
      }
    }

    if (nzchar(hint)) {
      described_keys <- c(described_keys, paste0(unknown_key, " (", hint, ")"))
    } else {
      described_keys <- c(described_keys, unknown_key)
    }
  }

  paste0("Config keys not recognised and ignored (the settings they were meant for keep their defaults): ",
         paste(described_keys, collapse = ", "),
         ". Check the spelling and the section in docs/reference/configuration.md.")
}

# Turn methods.pick into a plain character vector of learner names.
# yaml::read_yaml() gives one name as a text (`pick: tabpfn`), several as a
# character vector (`pick: [ranger, tabpfn]` or a bulleted list), and an R
# list when the list is empty (`[]`) or has an entry that is blank or not a
# text. Step 02 matches the names against its list of learners and needs a
# flat character vector. Blank (NULL) and NA entries are dropped.
# Two more fixes, because both would otherwise go wrong without a clear stop:
#   - `pick: ranger, glmnet` written without brackets reaches R as ONE text,
#     "ranger, glmnet"; it is split at the commas (no learner name holds a
#     comma), so it means what the user wrote;
#   - a learner named twice would be trained and scored twice, and every fold
#     table would repeat its rows (wrong number of folds, wrong fold spread).
#     Each name is kept once, with a note that names the repeated learner.
# Input:  methods$pick of the merged config.
# Output: a character vector of unique learner names, possibly empty (step 02
#         stops on an empty list); load_tabflux_config() writes it back into
#         the config, and step 02 reads it as pick_method.
tabflux_normalize_pick_method <- function(x) {
  if (is.null(x)) {
    return(character())
  }

  if (is.list(x)) {
    x <- unlist(x, recursive = TRUE, use.names = FALSE)
  }

  x <- as.character(x)
  x <- x[!is.na(x)]

  # Split a comma-separated line into its names and drop the blanks a stray
  # comma leaves behind ("ranger," gives "ranger" and "").
  split_names <- unlist(strsplit(x, ",", fixed = TRUE), use.names = FALSE)
  split_names <- trimws(split_names)
  split_names <- split_names[nzchar(split_names)]

  # Keep each learner once; say which ones were listed more than once.
  repeated_names <- unique(split_names[duplicated(split_names)])
  if (length(repeated_names) > 0) {
    report_note("methods.pick lists ", paste(repeated_names, collapse = ", "),
                " more than once; each method runs once.")
  }
  unique(split_names)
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

# ── TabPFN's Python: where it is and which weights it loads ──────────────────
# The three functions below serve step 02's resolve_tabpfn_runtime() and the
# lines just after it. They live here, not in the step, so that the tests
# can check them without starting Python.

# Find the Conda installation root (the folder that holds envs/), so that the
# TabPFN environment can be found by its name. Step 02 calls this only when
# neither runtime.tabpfn.conda_root nor TABPFN_CONDA_ROOT gives the root.
# Where the conda program is looked for, in this order:
#   1. CONDA_EXE, which `conda activate` sets in the shell;
#   2. the `conda` found on the PATH;
#   3. reticulate's own guess (reticulate::conda_binary()).
# reticulate comes last on purpose: it prefers micromamba, mamba and its own
# Miniconda over conda, and two folders above ~/.local/bin/micromamba is
# ~/.local, which holds no environments. That would hide a TabPFN environment
# that exists in the real Conda installation.
# The root is two folders above the program (<root>/bin/conda or
# <root>/condabin/conda); normalizePath() first follows a link, such as
# /usr/local/bin/conda, to the real file. A root counts only if it has an
# envs/ folder. The first root whose envs/ holds env_name wins; if none holds
# it, the first root with any envs/ folder (step 02's "Python not found" stop
# then shows a readable path).
# Input:  env_name - the TabPFN environment's name (runtime.tabpfn.env_name,
#         else TABPFN_ENV_NAME, else the default); "" = no preference.
# Output: the root folder, or "" when no candidate has an envs/ folder.
tabflux_detect_conda_root <- function(env_name = "") {
  conda_programs <- c(Sys.getenv("CONDA_EXE"), unname(Sys.which("conda")))
  if (requireNamespace("reticulate", quietly = TRUE)) {
    reticulate_conda <- tryCatch(reticulate::conda_binary(), error = function(e) "")
    conda_programs <- c(conda_programs, reticulate_conda)
  }
  conda_programs <- conda_programs[nzchar(conda_programs)]

  # The root above each program, in the order above.
  candidate_roots <- character()
  for (conda_program in conda_programs) {
    real_program <- normalizePath(conda_program, mustWork = FALSE)
    candidate_roots <- c(candidate_roots, dirname(dirname(real_program)))
  }

  # Only roots with an envs/ folder are Conda installations we can use.
  roots_with_envs <- candidate_roots[dir.exists(file.path(candidate_roots, "envs"))]
  if (length(roots_with_envs) == 0) {
    return("")
  }

  # Prefer the root that actually holds the TabPFN environment.
  if (nzchar(env_name)) {
    roots_with_env <- roots_with_envs[dir.exists(file.path(roots_with_envs, "envs", env_name))]
    if (length(roots_with_env) > 0) {
      return(roots_with_env[1])
    }
  }
  roots_with_envs[1]
}

# Choose TabPFN's Python program and record where the choice came from, so
# that step 02's messages can name the setting that decided it (and give
# advice that works for that setting).
# Order, first non-blank wins (the config is the project's own record, the
# variable a machine-wide fallback):
#   1. runtime.tabpfn.python (config)        -> "runtime.tabpfn.python"
#   2. the TABPFN_PYTHON environment variable -> "TABPFN_PYTHON" (the
#      container image sets it to its own Python)
#   3. <environment folder>/bin/python       -> "env_name" (the folder comes
#      from runtime.tabpfn.env_name / TABPFN_ENV_NAME and the Conda root)
# "Blank" is judged as tabflux_first_non_empty() judges it, so a value of only
# spaces cannot pick a different route from the one that sets the path.
# Input:  config_python - runtime.tabpfn.python; env_python -
#         Sys.getenv("TABPFN_PYTHON"); env_prefix - the environment's folder.
# Output: list(python = path of the program, python_source = one of the three
#         names above). Used by step 02's resolve_tabpfn_runtime().
tabflux_choose_tabpfn_python <- function(config_python, env_python, env_prefix) {
  python_from_config <- tabflux_first_non_empty(config_python)
  python_from_env <- tabflux_first_non_empty(env_python)

  if (nzchar(python_from_config)) {
    return(list(python = python_from_config, python_source = "runtime.tabpfn.python"))
  }
  if (nzchar(python_from_env)) {
    return(list(python = python_from_env, python_source = "TABPFN_PYTHON"))
  }
  list(python = file.path(env_prefix, "bin", "python"), python_source = "env_name")
}

# Write a TabPFN model version the way the tabpfn package accepts it: a
# lowercase 'v' followed by the number ("v3.5", "v2.5", "v3.5-fast").
# YAML reads an unquoted `model_version: 3.5` as the number 3.5, and a user
# may write "V3.5" or " v3.5"; Python's tabpfn rejects all of these at import
# with an error that names neither the setting nor the fix. Spaces are
# trimmed, the text lowercased, and a missing 'v' added with a message.
# A version that does not exist (e.g. 3.6 -> "v3.6") is left to the import
# check in step 02, which then names the setting.
# Input:  the chosen version as text (step 02: runtime.tabpfn.model_version,
#         else TABPFN_MODEL_VERSION, else "v3.5").
# Output: the corrected version; step 02 exports it as TABPFN_MODEL_VERSION
#         and its Hugging Face token check reads it.
tabflux_normalize_tabpfn_model_version <- function(version) {
  raw_version <- as.character(version)
  clean_version <- tolower(trimws(raw_version))
  if (grepl("^[0-9]", clean_version)) {
    clean_version <- paste0("v", clean_version)
    message("TabPFN model version '", raw_version,
            "' (runtime.tabpfn.model_version or TABPFN_MODEL_VERSION) has no 'v'; using '",
            clean_version, "'. Write it in quotes with the 'v', e.g. \"v3.5\".")
  }
  clean_version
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
# Called once by step 02, only when TabPFN is picked, and first in its TabPFN
# set-up: the TABPFN_* lines of the two files are then read before step 02
# chooses the Python and the model version, so they rank behind the config as
# documented. When it returns "", step 02 stops for v2.x weights.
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
# merged over them, methods.pick tidied, unknown key names warned about, and
# outdated settings translated (see below); dataset.id / dataset.version are
# checked and the on/off switches turned into TRUE/FALSE (stops on a wrong
# form, naming the key).
# Input:  path of the config file. Step 02 takes it from TABFLUX_CONFIG
#         (unset = config.yaml in the project folder); the wrapper takes it
#         from its first command-line argument and hands each child run a
#         one-level copy through TABFLUX_CONFIG.
# Output: the complete nested list tabflux_config; steps 02 to 04 read it
#         (step 19 too, for importance.levels in its skip note), and step 03
#         turns most of it into plain variables.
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

  # dataset.id and dataset.version name the run folder, the combined
  # cross-level folder and (version) the report file. Checked here, right
  # after the merge, so the wrapper, the step runner and a run by hand all stop
  # before any computing. check_run_labels() (below) needs both the file as
  # read (user_config: was the value written as text?) and the merged config
  # (config: the label actually used, default included).
  check_run_labels(user_config, config)

  config$methods$pick <- tabflux_normalize_pick_method(config$methods$pick)

  # Key names the defaults do not have: a misspelt key ("tax_levels",
  # "normalisation") or a key in the wrong section ("preprocessing.nested")
  # is copied in by the merge but never read, so the setting the user meant
  # silently keeps its default (an ASV-level run instead of genus, tss_log
  # instead of CLR). Warn, listing each such key with the key it most likely
  # stands for; the run goes on, as a config with an extra key always has.
  # The outdated keys translated below are known and left out of the list.
  # Input: the user's file as read (user_config), not the merged config, so
  # only what the user wrote is checked. The wrapper reads the config first,
  # so the warning shows before any level runs; each level's report shows it
  # again, as step 02 reads the level's copy of the config.
  # This check comes before the outdated-key blocks so the warning is raised
  # even when one of those blocks stops on an odd config (e.g. a lone
  # "execution.seed: 7" written at the top with no execution: block).
  outdated_keys <- c("dataset.lodo", "split", "evaluation.holdout_ratio",
                     "execution.kfold", "execution.repeats", "smote")
  unknown_keys <- tabflux_unknown_keys(user_config, tabflux_default_config())
  unknown_keys <- setdiff(unknown_keys, outdated_keys)
  if (length(unknown_keys) > 0) {
    report_warning(tabflux_unknown_keys_message(unknown_keys, tabflux_default_config()))
  }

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

  # On/off switches. YAML reads a quoted "true" or "false" as text, not as
  # TRUE/FALSE. Step 03 tests the switches with isTRUE() (and
  # prior_correction with !isFALSE()), which treat any text as "not TRUE" /
  # "not FALSE": a quoted "true" would quietly switch nested evaluation or
  # feature selection off, and a quoted "false" would leave prior_correction
  # on. read_config_switch() (below) turns the text "true"/"false" (any case)
  # into TRUE/FALSE and stops on anything else, naming the key. Done here, at
  # the end of the function, which every path goes through (the legacy
  # translations above only ever set a real FALSE): the wrapper, the copy of
  # the config it writes for each level, and every step then see the same
  # TRUE/FALSE value.
  config$preprocessing$selecting <- read_config_switch(
    config$preprocessing$selecting, "preprocessing.selecting")
  config$preprocessing$fast_tuning <- read_config_switch(
    config$preprocessing$fast_tuning, "preprocessing.fast_tuning")
  config$preprocessing$learner_fallback <- read_config_switch(
    config$preprocessing$learner_fallback, "preprocessing.learner_fallback")
  config$evaluation$nested <- read_config_switch(
    config$evaluation$nested, "evaluation.nested")
  config$evaluation$prior_correction <- read_config_switch(
    config$evaluation$prior_correction, "evaluation.prior_correction")

  # preprocessing.filtering takes true/false or a mode name ("minimal",
  # "varcor", "infogain"), so it cannot go through read_config_switch(): only
  # a quoted "true"/"false" is turned into TRUE/FALSE here. Step 03 checks the
  # value against the allowed list and stops on anything else.
  filtering_value <- config$preprocessing$filtering
  if (is.character(filtering_value) && length(filtering_value) == 1) {
    filtering_word <- tolower(trimws(filtering_value))
    if (filtering_word %in% c("true", "false")) {
      config$preprocessing$filtering <- filtering_word == "true"
    }
  }

  config
}


# ── Checks of single config values ────────────────────────────────────────────
# Small readers for config values whose wrong form would otherwise slip
# through and fail much later, with an R or package error that does not name
# the setting. Each one stops with a message that names the config key and
# what to write instead. Used by load_tabflux_config() above and by step 03
# (scripts/steps/03_set_parameters.R); tested in tests/test_config_helpers.R.

# Read one on/off setting as TRUE or FALSE.
# Input:  value - the setting as yaml::read_yaml() gave it: TRUE/FALSE when
#                 written bare (true, false, yes, no, on, off), text when
#                 written in quotes ("true");
#         key   - its name in the config, for the message
#                 (e.g. "evaluation.nested").
# Output: TRUE or FALSE. The text "true" / "false" (any case, spaces around
#         ignored) counts as the switch it names; anything else (a typo, 1,
#         "yes" in quotes, a list) stops the run and names the key.
# The length check comes first: `&&` stops with R's own error when one side
# has more than one value, and that error would not name the setting.
read_config_switch <- function(value, key) {
  if (is.character(value) && length(value) == 1) {
    switch_word <- tolower(trimws(value))
    if (switch_word %in% c("true", "false")) {
      value <- switch_word == "true"
    }
  }
  if (!(isTRUE(value) || isFALSE(value))) {
    stop(key, " must be true or false (got '", paste(unlist(value), collapse = ", "), "').",
         call. = FALSE)
  }
  value
}

# Stop early on a dataset.id or dataset.version that would give a wrong run
# folder or report name.
# Input:  user_config - the config file as yaml::read_yaml() read it (shows
#                       whether a value was written as text);
#         config      - the merged config (the label used, a default
#                       included).
# Output: TRUE, invisibly; otherwise a stop that names the key.
# Two checks, for each of the two keys:
#   1. The value must be text. YAML turns an unquoted number into a number
#      and yes/no into TRUE/FALSE: 1.10 becomes 1.1, 1.0 becomes 1, 010
#      becomes 8. Two different labels can then name the same run folder, and
#      a rerun meant to start fresh would quietly reuse an earlier run's
#      folder (its saved tuning) and overwrite its report. The message gives
#      the label the earlier run used, so that run can still be continued.
#   2. Only letters, digits, '.', '_' and '-'. A slash makes an extra folder
#      level; spaces and brackets break the report render after all steps.
# A key left out or left blank keeps the default ("TabFlux", "v1.0.0"), which
# passes both checks.
check_run_labels <- function(user_config, config) {
  for (key in c("id", "version")) {
    config_key <- paste0("dataset.", key)

    # 1. Written as text? (NULL = not in the file: the default is used.)
    typed_value <- user_config$dataset[[key]]
    if (!is.null(typed_value) && !is.character(typed_value)) {
      read_as <- paste(unlist(typed_value), collapse = ", ")
      stop(config_key, " was read as ", read_as, ", not as text: YAML turns unquoted numbers ",
           "and yes/no into numbers or true/false (1.10 becomes 1.1, 1.0 becomes 1). ",
           "Put the label in quotes. To continue an earlier run made ",
           "with this setting, write ", key, ": \"", read_as, "\".", call. = FALSE)
    }

    # 2. Only characters that are safe in a folder and file name.
    label <- as.character(config$dataset[[key]][[1]])
    if (!grepl("^[A-Za-z0-9._-]*$", label)) {
      stop(config_key, " '", label, "' may contain only letters, digits, '.', '_' and '-' ",
           "(no spaces, brackets or slashes): it names the run folder and the report file. ",
           "Use e.g. 'run-2'.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Read a setting that must be a whole number (a count of cores, workers,
# samples or draws).
# Input:  value   - the setting as read from the config (a number, or text if
#                   quoted or mistyped, e.g. "all" or "8GB");
#         key     - its name in the config, for the message
#                   (e.g. "execution.num_threads");
#         minimum - the smallest allowed value (1 for most counts);
#         hint    - optional extra sentence for the message, e.g. what to
#                   write instead of a "no limit" value. It is pasted
#                   straight after the main sentence, so start it with a
#                   space (" Or write auto.").
# Output: the value as an integer. A decimal is cut to its whole part (2.7
#         gives 2), as as.integer() does. A word, an empty or missing value,
#         or a number below `minimum` stops the run, naming the key and the
#         value as written.
# suppressWarnings(): as.integer("all") gives NA plus R's warning "NAs
# introduced by coercion", which names no setting; the stop below does.
read_whole_number_setting <- function(value, key, minimum = 1, hint = "") {
  number <- suppressWarnings(as.integer(value))
  if (length(number) != 1 || is.na(number) || number < minimum) {
    stop(key, " must be a whole number of ", minimum, " or more (got '",
         paste(unlist(value), collapse = ", "), "').", hint, call. = FALSE)
  }
  number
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


# ── R packages in a check ─────────────────────────────────────────────────────

# In a check (the wrapper's option --check, which sets TABFLUX_CHECK=1), stop
# and name the R packages that are not installed.
# Why: step 02 installs what is missing, which suits a run. A check has to
#   leave the machine as it is and end within seconds, so there it only says
#   what is missing.
# Input:  packages - package names.
# Output: nothing. In a run it does nothing; in a check it stops when a
#   package is missing. system.file() gives "" for a package that is not
#   installed, and does not load the others.
# Used by: step 02, before it installs anything.
stop_check_if_missing <- function(packages) {
  if (!identical(Sys.getenv("TABFLUX_CHECK"), "1")) {
    return(invisible(NULL))
  }
  missing_packages <- character(0)
  for (package in packages) {
    if (!nzchar(system.file(package = package))) {
      missing_packages <- c(missing_packages, package)
    }
  }
  if (length(missing_packages) > 0) {
    stop("R package(s) not installed: ", paste(missing_packages, collapse = ", "),
         ". A check installs nothing; a run would try to install them. To install them now: ",
         "Rscript conda/install_r_packages.R (see the installation page).", call. = FALSE)
  }
  invisible(NULL)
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
#   (R/tabflux_cfmd_helpers.R), also for the three input files it makes; step
#   19 (the SHAP values); the step runner's save_step_output()
#   (R/tabflux_runner_helpers.R), for each step's report_parts/<step>/
#   output.rds (read by the report) and output.txt (the step's log).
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


# ── Reruns: what a run folder was made from ──────────────────────────────────
# A run folder is named after output.run_date, dataset.id, dataset.version,
# dataset.target and the level only (step 03). A rerun with the same five
# values lands in the same folder and reuses the tunings and fold
# predictions saved there. That is what makes a stopped run resume, but it
# is wrong when the data have changed since: the saved models and scores
# would be reported as this run's. Three checks stop such a rerun, each as
# early as it can:
#   - step 03, before the run folder is touched: the input files and the
#     settings that shape the data (check_input_record(), below);
#   - step 09, before feature selection and tuning: the inner folds the
#     saved tunings were scored on (check_saved_tunings_early(),
#     R/tabflux_training_helpers.R, with check_saved_inner_folds());
#   - steps 13 and 14, before a saved tuning or saved fold predictions are
#     reused: the data they were made on and the class order
#     (task_data_fingerprint() and the checks that use it,
#     R/tabflux_evaluation_helpers.R).
# All of them end with the same advice (new_run_folder_advice(), below).

# The advice that ends every stop on a run folder made from other data: what
# to change to start a new run folder, or what to delete to compute again in
# this one. dataset.version goes in quotes because YAML reads an unquoted
# 1.10 as the number 1.1, which would name the folder of version 1.1.
# Output: one string. Used by check_input_record() (below),
#   check_saved_inner_folds(), check_saved_tuning_data() and
#   check_saved_fold_data() (R/tabflux_evaluation_helpers.R).
new_run_folder_advice <- function() {
  paste(
    "Use a new run folder: change dataset.version (in quotes, e.g. \"2\") and run again.",
    "To compute everything again in this run folder instead, delete the",
    "<method>_tuned_instance.rds and <method>_tuned_learner.rds files of every method and",
    "the outer_fold_*/ folders in it, or the whole run folder."
  )
}

# The record of what a run folder is made from: one row per input file and
# per setting that changes the data the models learn from.
# Why: step 03 writes it into the run folder (input_record.csv) and compares
#   it on a rerun, before steps 05 to 12 overwrite the folder's files
#   (feature_name_map.csv, normalization.json, reference_features.csv,
#   metrics/selected_features.csv) next to models made from other data.
# Input:  input_files - named text vector: config key -> full path of the
#                       training file (step 03's counts_path, taxa_path,
#                       asv_path, meta_path); "" = not set, left out;
#         settings    - named list: config key -> the value step 03 read
#                       (a single number, text or TRUE/FALSE).
# Output: data.frame(key, value), all text. A file's value is the md5
#   checksum of its content ("md5 <32 characters>"): a fingerprint that
#   changes when any byte of the file changes. The content is compared, not
#   the path, so the same file reached through another folder (the container's
#   /work, or a copy) passes, and an edited file of the same name does not.
#   tools::md5sum() is part of R itself.
input_record_table <- function(input_files, settings) {
  files_set <- input_files[nzchar(input_files)]
  file_checksums <- unname(tools::md5sum(files_set))
  file_rows <- data.frame(
    key = names(files_set),
    value = paste("md5", file_checksums),
    stringsAsFactors = FALSE
  )
  # Each setting as text; one with several values (none of those recorded
  # today has) would be joined with ";".
  setting_values <- vapply(settings, function(x) paste(as.character(x), collapse = ";"), character(1))
  setting_rows <- data.frame(
    key = names(settings),
    value = unname(setting_values),
    stringsAsFactors = FALSE
  )
  rbind(file_rows, setting_rows)
}

# Does a run folder hold results that a rerun would reuse: a saved tuning or
# model (<method>_tuned_instance.rds, <method>_tuned_learner.rds) or an
# outer fold's folder (outer_fold_01/, ...)?
# Input: run_dir - the run folder. Output: TRUE or FALSE.
# Used by check_input_record() (below): a folder without them has nothing a
#   rerun could take for its own, so it may be overwritten freely.
run_folder_has_saved_results <- function(run_dir) {
  saved_models <- list.files(run_dir, pattern = "_tuned_(instance|learner)[.]rds$")
  fold_folders <- list.files(run_dir, pattern = "^outer_fold_[0-9]+$")
  length(saved_models) > 0 || length(fold_folders) > 0
}

# Step 03's check of an existing run folder against the record of this run
# (input_record_table(), above), before the folder is named save_dir: the
# step runner removes the folder's earlier report_parts/ as soon as save_dir
# names it, so a stop here leaves the folder exactly as it was.
# Input:  run_dir    - the run folder this run would use (may not exist yet);
#         record_now - input_record_table() of this run.
# Output: TRUE when step 03 should write record_now into the folder
#   (write_input_record(), below), FALSE when it should leave the folder's
#   record alone. Stops when the folder holds saved results made from other
#   input files or settings, naming every difference.
#   The cases:
#     - no folder yet, or a folder without saved results (e.g. a first run
#       that stopped in step 05 on a data error, then fixed): TRUE, the
#       record is (re)written and nothing is compared;
#     - saved results but no readable record (a folder made before TabFlux
#       kept this record): FALSE, nothing to compare with; the checks of
#       steps 09, 13 and 14 still run;
#     - saved results and a record: compared; the same -> TRUE, different ->
#       stop.
check_input_record <- function(run_dir, record_now) {
  if (!dir.exists(run_dir)) return(TRUE)
  if (!run_folder_has_saved_results(run_dir)) return(TRUE)

  record_file <- file.path(run_dir, "input_record.csv")
  if (!file.exists(record_file)) return(FALSE)
  record_saved <- tryCatch(utils::read.csv(record_file, colClasses = "character"),
                           error = function(e) NULL)
  if (is.null(record_saved) || !all(c("key", "value") %in% names(record_saved))) return(FALSE)

  # Compare key by key, over the keys of both records: a file set now but
  # not then (or the other way round) is a difference too. An empty value
  # read back from the CSV can come back as NA; both count as "".
  all_keys <- union(record_saved$key, record_now$key)
  differences <- character(0)
  for (key in all_keys) {
    saved_value <- record_saved$value[match(key, record_saved$key)]
    value_now <- record_now$value[match(key, record_now$key)]
    if (is.na(saved_value)) saved_value <- ""
    if (is.na(value_now)) value_now <- ""
    if (!identical(saved_value, value_now)) {
      differences <- c(differences, input_record_difference_text(key, saved_value, value_now))
    }
  }
  if (length(differences) == 0) return(TRUE)

  stop(sprintf(
    "The run folder %s holds tunings or fold predictions made from other input files or other settings than this run uses (%s). Nothing in the folder was changed. %s",
    basename(run_dir), paste(differences, collapse = "; "), new_run_folder_advice()
  ), call. = FALSE)
}

# One difference between the saved record and this run's, in words, for the
# stop of check_input_record() (above). A file is described by the start of
# its checksum (8 characters tell two files apart well enough to read); a
# setting by its two values.
# Input: key, saved_value, value_now (text; "" = not set).
# Output: one string, e.g. "input.meta_path: other file content (md5 saved
#   1a2b3c4d, now 5e6f7a8b)" or "preprocessing.normalization: saved tss_log,
#   now tss_clr".
input_record_difference_text <- function(key, saved_value, value_now) {
  shown_saved <- if (nzchar(saved_value)) saved_value else "(not set)"
  shown_now <- if (nzchar(value_now)) value_now else "(not set)"
  is_file <- startsWith(saved_value, "md5 ") || startsWith(value_now, "md5 ")
  if (is_file) {
    shown_saved <- sub("^md5 (.{8}).*$", "\\1", shown_saved)
    shown_now <- sub("^md5 (.{8}).*$", "\\1", shown_now)
    return(sprintf("%s: other file content (md5 saved %s, now %s)", key, shown_saved, shown_now))
  }
  sprintf("%s: saved %s, now %s", key, shown_saved, shown_now)
}

# Save the record into the run folder as input_record.csv (columns key and
# value), under a temporary name first (write_complete_file(), above), so a
# run stopped during the save leaves no record cut short.
# Input: run_dir - the run folder (exists); record - input_record_table().
# Output: the file's path, invisibly. Called by step 03 when
#   check_input_record() returned TRUE.
write_input_record <- function(run_dir, record) {
  write_complete_file(utils::write.csv, record, file.path(run_dir, "input_record.csv"),
                      row.names = FALSE)
}
