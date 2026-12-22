# =============================================================================
# Learner training helpers (R/tabflux_training_helpers.R)
# =============================================================================
# Why: each picked learner is tuned together with step 10's preprocessing
#   graph (filters, scaling, class balancing) on inner folds of the training
#   samples only, then refit with the chosen setting on all of them and saved.
#   The same code tunes the final models (step 13) and the models of each
#   nested outer fold (step 14). Around it: one random stream per learner,
#   the class-prior decision rule, warnings before folds a learner cannot be
#   fitted on, and a record of every answer of the majority-class stand-in,
#   so that a failed fit never passes silently as the learner's result.
# Used by: steps 02 (sources it), 09, 10, 13, 14, 15, 18 and 19; the outer folds
#   in R/tabflux_evaluation_helpers.R (run_outer_evaluation()); the feature
#   selection in R/tabflux_selection_helpers.R (MeasureClassifBaccPrior).
# Main functions:
#   build_classification_learners() - one untuned learner per picked method
#   train_methods()       - tune, refit and save every method
#   check_saved_tunings_early() - step 09's early stop on saved tunings with
#                           other inner folds
#   tuning_front()        - the settings the final one is picked from (at the
#                           highest budget reached under Hyperband)
#   get_learner_search_params(), get_tuner_for_method(),
#   get_terminator_for_method() - what a tuning searches, how, for how long
#   choose_tuning_resampling()  - the inner folds for evaluation.inner: auto
#   report_inner_folds_without_class() - warns about folds that lack a class
#   PipeOpSmoteCapped, PipeOpADASCapped - SMOTE / ADASYN with K fitted to
#                           each training part (built in step 10)
#   apply_prior_correction(), MeasureClassifBaccPrior - class-prior decision
#   set_learner_seed()    - restarts the generator at one learner's seed
#   count_glmnet_convergence_warnings(), report_glmnet_convergence() -
#                           glmnet's convergence warnings as one counted line
#   set_stand_in(), report_stand_in_answer(), gather_stand_in_log() - the
#                           majority-class stand-in and its records
# Terms (mlr3 vocabulary):
#   learner        - a classifier wrapper, e.g. lrn("classif.ranger").
#   pipeop / graph - one preprocessing step / a chain of steps ending in a
#                    learner. as_learner(graph) makes the chain one learner,
#                    so filters and SMOTE are refit inside every fold and
#                    never see that fold's test samples.
#   hyperparameter - a setting fixed before training (number of trees,
#                    learning rate); tuning = trying values, keeping the best.
#   search space   - the ranges the tuner may try.
#   budget parameter - a knob that makes a fit cheaper or dearer (row
#                    fraction, number of trees); Hyperband-style tuners try
#                    many settings at low budget and promote the good ones.
#   R6 object      - mlr3 learners and tasks are references: changing one
#                    changes every variable pointing at it, hence
#                    clone(deep = TRUE).
# =============================================================================

# One untuned learner per method, each predicting class probabilities (needed
# for log-loss, AUC and the class-prior correction).
# Input:  methods  - the picked methods (methods.pick, step 02): names are the
#                    short ids ("ranger"), values the display names;
#         seed     - the run seed (config), handed to the MLP;
#         num_jobs - execution.num_jobs, as resolved by step 09.
# Output: list(learners, num_jobs, force_sequential). The five R learners
#   (glmnet, kknn, ranger, svm, xgboost) are always built, which is cheap;
#   mlp or tabpfn only when picked. With TabPFN, num_jobs is 1 and
#   force_sequential TRUE; no step reads these two, because train_methods()
#   sets the workers of each method itself. Called by step 13;
#   train_methods() uses only the learners named in its `methods`.
build_classification_learners <- function(methods, seed, num_jobs) {
  learners <- list(
    glmnet = lrn("classif.glmnet", predict_type = "prob"),
    kknn = lrn("classif.kknn", predict_type = "prob"),
    ranger = lrn("classif.ranger", predict_type = "prob"),
    # scale = FALSE: the SVM does not rescale the taxa itself. TabFlux's own
    # scaling step (po("scale"), step 10) already z-scores them, except with
    # preprocessing.filtering false, which promises unscaled taxa. e1071's own
    # scaling (its default) is all or nothing: a single taxon that is constant
    # in the training part (common in a fold, e.g. a taxon found only in the
    # held-out groups) switches it off for every taxon, with a "Cannot scale
    # data" warning. Left on, the tuning and outer-fold fits ran unscaled while
    # the final model on all samples, with no constant taxon, was scaled; and
    # under fast tuning every small row subsample was rescaled on its own.
    svm = lrn("classif.svm", type = "C-classification", predict_type = "prob", scale = FALSE),
    # booster = "gbtree" is xgboost's own default, but mlr3 makes
    # colsample_bylevel and colsample_bynode depend on it being SET, not just
    # defaulted. Without this line, tuning either of them fails when mlr3
    # reassembles the tuned learners to score them, after the whole tuning.
    xgboost = lrn("classif.xgboost", predict_type = "prob", booster = "gbtree")
  )

  force_sequential <- FALSE
  resolved_num_jobs <- num_jobs

  # The MLP (mlr3torch): a small feed-forward neural net.
  #   validate = NULL here; configure_final_learner() sets it to 20 %.
  #   measures_valid - early stopping watches the FIRST measure only.
  #     Log-loss goes first: it is defined per row, so it does not care which
  #     classes the validation slice contains. Balanced accuracy does: the
  #     slice is whole groups (set_validate() in configure_final_learner()
  #     keeps the group role), most cFMD studies carry a single class, so a
  #     slice often lacks one and bacc silently averages over the rest.
  #   patience / min_delta / eval_freq - stop after 10 epochs without any
  #     improvement, checked every epoch. The epoch count is tuned internally
  #     (the "internal_tuning" tag, mlp_search_params()) and reused by the
  #     refit in train_methods().
  #   num_threads = 1 - nets this small gain little from more torch threads,
  #     and the tuning already runs num_jobs fits in parallel, so extra
  #     threads per fit only crowd the cores.
  #   jit_trace = TRUE - compile the network once for faster training.
  # The `else if` below keeps MLP and TabPFN apart: torch and the
  # reticulate/Python stack clash in one R session, and step 02 stops a run
  # that picks both.
  if ("mlp" %in% names(methods)) {
    learners <- c(
      learners,
      mlp = lrn(
        "classif.mlp",
        activation = nn_relu,
        loss = t_loss("cross_entropy"),
        # CPU on purpose: the image carries the CPU build of libtorch, so a
        # second CUDA runtime never loads beside the Python one TabPFN uses.
        device = "cpu",
        optimizer = t_opt("adamw"),
        # AdamW's decoupled decay, fixed: the second regulariser next to the
        # tuned dropout. Set here rather than left to the optimiser's default
        # so that the value is visible.
        opt.weight_decay = 0.01,
        measures_valid = msrs(c("classif.logloss", "classif.bacc")),
        measures_train = msrs(c("classif.logloss", "classif.bacc")),
        # "history" feeds internal_valid_scores, which the refit reads.
        # "progress" is not attached: it prints a block per validation round,
        # and with eval_freq 1 and up to 200 epochs it would bury every MLP
        # run in the report and the console log.
        callbacks = list(t_clbk("history")),
        validate = NULL,
        eval_freq = 1,
        predict_type = "prob",
        patience = 10,
        min_delta = 0,
        num_threads = 1L,
        seed = seed,
        jit_trace = TRUE
      )
    )
  # TabPFN is pre-trained: it takes the training table and the samples to
  # classify as one input and predicts directly, with no training run of its
  # own. ignore_pretraining_limits skips its size checks (TabPFN-3.5:
  # 1,000,000 rows and 20,000 features; v2.5: 50,000 rows and 2,000
  # features) and its CPU row cap (5,000 rows for 3.5, 1,000 for v2.x), so a
  # larger table runs instead of stopping with an error. The class limit
  # (160 for 3.5, 10 for v2.5) still applies. device "auto" uses a GPU if
  # one is visible.
  # balance_probabilities is OFF: it divides TabPFN's probabilities by the
  # training class frequencies, a correction no other learner gets, which
  # would make the comparison unequal. TabFlux applies that correction to
  # every learner's decision instead (evaluation.prior_correction,
  # apply_prior_correction()).
  # TabPFN runs through reticulate and Python, which is less reliable under
  # parallel tuning: train_methods() tunes it without worker processes, and
  # the R learners with the requested workers (its tuning_workers argument).
  # num_jobs = 1 and force_sequential = TRUE below: see the comment above
  # this function.
  } else if ("tabpfn" %in% names(methods)) {
    force_sequential <- TRUE
    resolved_num_jobs <- 1L

    learners <- c(
      learners,
      tabpfn = lrn(
        "classif.tabpfn",
        ignore_pretraining_limits = TRUE,
        device = "auto",
        balance_probabilities = FALSE,
        predict_type = "prob",
        n_jobs = 1
      )
    )
  }

  list(
    learners = learners,
    num_jobs = resolved_num_jobs,
    force_sequential = force_sequential
  )
}

# Make mlr3's parallel worker processes load one more package.
# Why: with more than one tuning worker the fits run in worker R processes
#   (train_methods()), which load the learner's packages and those on
#   mlr_reflections$loaded_packages. mlr3fairness, attached by step 02 when
#   dataset.pta is set, gives every task the column role "pta" (mlr3 sorts a
#   task's columns into roles: feature, target, group, ...; step 09 leaves
#   this one empty) but does not put itself on that list. A worker without
#   it rejects the task at every preprocessing step that rewrites column
#   roles ("Names must be a permutation of set {...}, but has extra elements
#   {'pta'}"): every parallel tuning fit fails, and the run stops or the
#   majority-class stand-in answers every fit (preprocessing.learner_fallback).
# Input:  package - an installed package, e.g. "mlr3fairness".
# Output: the updated list, invisibly. mlr_reflections is an environment
#   (changed in place), so every worker loads the package for the rest of
#   the R session. Called by step 02 when dataset.pta is set.
add_mlr3_worker_package <- function(package) {
  reflections <- mlr3::mlr_reflections
  reflections$loaded_packages <- union(reflections$loaded_packages, package)
  invisible(reflections$loaded_packages)
}

# xgboost's own early-stopping metrics for the target type.
# Input:  dataset_attr - "binary" or "multi-class" (step 06, from the number
#         of target classes).
# Output: metric names xgboost itself understands (error + logloss, or
#   merror + mlogloss). Step 13 computes them; train_methods() hands them to
#   prepare_method_learner(), where xgboost stops adding trees once they stop
#   improving on its held-back validation rows. No other learner uses them.
get_eval_metrics <- function(dataset_attr) {
  if (dataset_attr == "binary") {
    c("error", "logloss")
  } else if (dataset_attr == "multi-class") {
    c("merror", "mlogloss")
  } else {
    stop("Unsupported dataset_attr for xgboost evaluation metrics: ", dataset_attr)
  }
}

# Counts of a training task that size the tuning.
# Input:  task_train - training samples x taxa: step 13's task_train (after
#         normalisation and any feature selection), or the training part of
#         an outer fold (run_outer_evaluation()). task$data() holds the
#         target and the taxa only, so the grouping column is not counted.
# Output: a list:
#   min_count - size of the rarest class; decides whether inner_folds folds
#               are possible (choose_tuning_resampling()) and caps kknn's
#               k in get_learner_search_params();
#   num_feat  - number of taxa; passed on to get_learner_search_params(),
#               which sets no range from it;
#   num_obs   - number of training samples; bounds kknn's k and picks the
#               inner resampling (choose_tuning_resampling()).
get_training_task_stats <- function(task_train, target_col = "target") {
  task_data <- task_train$data()
  list(
    min_count = task_data %>%
      dplyr::count(.data[[target_col]]) %>%
      dplyr::arrange(n) %>%
      dplyr::slice_head(n = 1) %>%
      dplyr::pull(n),
    num_feat = ncol(task_data) - 1L,
    num_obs = nrow(task_data)
  )
}

# The inner resampling for evaluation.inner: auto - how each candidate
# setting is scored during tuning - chosen from what the data can
# support. (The outer folds are built in step 09, build_outer_resampling().)
#   group column in tab - whole groups stay together, so tuning rewards
#     settings that transfer between groups (studies, sites), not just between
#     samples. Up to max(inner_folds, 10) groups, counted in tab (all samples,
#     also those outside the training part): rsmp("loo"), which on a task
#     with the group role is leave-one-group-out; above that, k-fold over the
#     groups (inner_folds folds).
#   rare class (min_count <= inner_folds) - min_count folds (at least 2), so
#     every fold still holds every class; a fold missing one leaves balanced
#     accuracy undefined.
#   500 samples or more, or a costly learner (mlp, tabpfn, xgboost) - plain
#     k-fold.
#   everything else - repeated k-fold: steadier scores for cheap learners.
# Input:  tab (step 06; only its group column is read), min_count and num_obs
#   (get_training_task_stats()), evaluation.inner_folds / inner_repeats, and
#   the learner's short name.
# Output: an mlr3 Resampling, folds not drawn yet; train_methods() gets it
#   through inner_resampling_for_method() and hands it to ti().
choose_tuning_resampling <- function(tab, min_count, inner_folds, inner_repeats, num_obs, method) {
  if ("group" %in% names(tab)) {
    # mlr3 keeps groups whole for any scheme once the task has the group
    # role, so the choice is about cost: the inner folds only RANK the
    # candidate settings, their scores are never reported. Leave-one-group-out
    # fits once per group; with many groups (e.g. the 57 cFMD datasets)
    # k-fold over the groups ranks the settings for a fraction of the work
    # (the order of the candidates can differ from leave-one-group-out's).
    n_groups <- length(unique(stats::na.omit(tab$group)))
    if (n_groups <= max(as.integer(inner_folds), 10L)) rsmp("loo")
    else rsmp("cv", folds = as.integer(inner_folds))
  } else if (min_count <= inner_folds) {
    rsmp("cv", folds = max(2L, as.integer(min_count)))
  } else if (num_obs >= 500 || method %in% c("mlp", "tabpfn", "xgboost")) {
    rsmp("cv", folds = inner_folds)
  } else {
    rsmp("repeated_cv", repeats = inner_repeats, folds = inner_folds)
  }
}

# The inner resampling one learner is tuned with: a copy of the scheme the
# config names (evaluation.inner: cv, repeated_cv or loo; built once by
# build_inner_resampling() in step 09 and handed in as inner_resampling), or,
# for evaluation.inner: auto (inner_resampling NULL), the choice of
# choose_tuning_resampling() for this learner and training part.
# One function, because two callers must choose alike: train_methods(),
# before it tunes a learner or reads its saved tuning, and
# run_outer_evaluation() (R/tabflux_evaluation_helpers.R), for a nested outer
# fold it skips because its predictions are saved.
# Input:  method; inner_resampling (folds not drawn) or NULL; tab, min_count,
#   inner_folds, inner_repeats, num_obs as for choose_tuning_resampling()
#   (min_count and num_obs of the training part, get_training_task_stats()).
# Output: a new Resampling, folds not drawn yet (a copy, so drawing its folds
#   leaves the one handed in untouched for the next learner). The callers
#   apply TabPFN's single fit ("insample") and the cap at the number of
#   groups of the training part (fit_inner_folds_to_groups()).
inner_resampling_for_method <- function(method, inner_resampling, tab, min_count, inner_folds,
                                        inner_repeats, num_obs) {
  if (!is.null(inner_resampling)) {
    return(inner_resampling$clone())   # explicit choice from the config, same for every method
  }
  choose_tuning_resampling(
    tab = tab,
    min_count = min_count,
    inner_folds = inner_folds,
    inner_repeats = inner_repeats,
    num_obs = num_obs,
    method = method
  )
}

# ── Classes missing from a fold's training part ──────────────────────────────
# With dataset.group set, inner and outer folds hold out whole groups and are
# not stratified by class (mlr3 cannot do both). A class found in one group,
# or in a few groups held out together, is then missing from that fold's
# training part, or keeps a single sample there. Under leave-one-group-out
# (evaluation.inner: auto with 10 groups or fewer, whatever
# evaluation.inner_folds says) every class found in a single group is
# missing from one fold. Without a group column the target is also a stratum
# (step 09: every fold keeps the class ratio) and the fold count is capped by
# the rarest class, so a training part normally keeps every class.
# What happens on a training part that lacks a class:
#   - glmnet stops: "one multinomial or binomial class has 1 or 0
#     observations". It also stops on a class with a single sample, unless
#     preprocessing.smote: balance (po("classbalancing"), step 10) copies
#     that sample first; smote and adasyn leave such a part unbalanced
#     (PipeOpSmoteCapped, below);
#   - svm stops when a single class is left, as always on a binary target:
#     "Model is empty!". With two or more classes left it is fitted;
#   - ranger, xgboost, kknn and mlp are fitted without the class and cannot
#     predict it there, so the tuning ranks settings partly on folds that
#     cannot give credit for it (ranger only warns "Dropped unused factor
#     level(s) in dependent variable"; xgboost and kknn give no sign);
#   - with preprocessing.smote: adasyn (po("adas"), binary targets only) the
#     class balancing stops before any learner is fitted: "missing value
#     where TRUE/FALSE needed". A training part that keeps a single sample of
#     a class can still lose it: in the tuning, xgboost and mlp hold back a
#     fifth of the rows (whole groups) for early stopping, that slice can
#     take the group with the sample, and ADASYN then stops on a single class.
# None of these errors says why. A stop ends the run, unless
# preprocessing.learner_fallback lets the majority-class stand-in answer for
# that fit. The functions below warn before the first fit, name the learners
# concerned and say what to change.

# Warn when the training part of an inner (tuning) fold lacks a class and,
# for glmnet, when it keeps a single sample of one; note when the class
# balancing lowers K in some folds (inner_folds_k_note_text()). A class
# missing from the whole task (an outer fold's training part) is not seen
# here, because each fold is compared with the task's own classes:
# run_outer_evaluation() warns about it (outer_fold_class_warning_text()).
# Input:  method       - the learner's short name; picks effect and advice;
#         task         - the task tuned: task_train, or the one kept in a
#                        saved tuning;
#         resampling   - its inner folds, already drawn (instantiated);
#         dir          - the tuning's folder; an outer fold's folder puts the
#                        fold in the text ("outer fold 2, tuning");
#         learner      - the GraphLearner tuned, or NULL; only its class
#                        balancing pipeops are looked at;
#         search_space - the settings tried, or NULL; only the largest K of
#                        the class balancing (smote.K, adas.K) is read;
#         learner_fallback - preprocessing.learner_fallback of this run: with
#                        it on, the text says the stand-in answers for the
#                        fits that cannot run, instead of advising to turn it on.
# Output: invisibly, the number of inner folds whose training part lacks a
#   class: 0 = none, NA = the check failed (a note says why; the run goes
#   on). Reads the folds only: no random numbers, nothing changed. Called by
#   train_methods() (new and saved tunings) and by run_outer_evaluation() (a
#   nested fold skipped because its predictions are saved).
report_inner_folds_without_class <- function(method, task, resampling, dir, learner = NULL,
                                             search_space = NULL, learner_fallback = FALSE) {
  label <- stand_in_label(dir, "tuning")

  # Go through the folds one by one and collect the classes missing from each
  # fold's training part. Inside tryCatch, so that a failure of the check
  # (for example on folds not drawn yet) becomes a note instead of stopping
  # the run.
  counts <- tryCatch({
    task_classes <- unique(as.character(task$truth()))
    n_folds <- resampling$iters
    folds_without_class <- 0L
    missing_classes <- character(0)
    # The smallest number of classes any fold's training part keeps: svm
    # cannot be fitted on a training part with a single class.
    fewest_classes_left <- length(task_classes)
    # The samples of the smaller class in each fold's training part (NA for
    # a part left with a single class), for the note about the K of the
    # class balancing (inner_folds_k_note_text(), below).
    smaller_class_sizes <- rep(NA_integer_, n_folds)
    # Folds whose training part keeps a single sample of some class, and
    # those classes (glmnet stops there; see the section comment above).
    folds_with_single_sample <- 0L
    single_sample_classes <- character(0)
    for (k in seq_len(n_folds)) {
      fold_train_rows <- resampling$train_set(k)
      fold_train_truth <- as.character(task$truth(rows = fold_train_rows))
      fold_train_classes <- unique(fold_train_truth)
      classes_not_in_fold <- setdiff(task_classes, fold_train_classes)
      if (length(classes_not_in_fold) > 0) {
        folds_without_class <- folds_without_class + 1L
        missing_classes <- union(missing_classes, classes_not_in_fold)
        fewest_classes_left <- min(fewest_classes_left, length(fold_train_classes))
      }
      samples_per_class <- table(fold_train_truth)
      if (length(samples_per_class) >= 2) {
        smaller_class_sizes[k] <- as.integer(min(samples_per_class))
      }
      classes_with_one_sample <- names(samples_per_class)[samples_per_class == 1]
      if (length(classes_with_one_sample) > 0) {
        folds_with_single_sample <- folds_with_single_sample + 1L
        single_sample_classes <- union(single_sample_classes, classes_with_one_sample)
      }
    }
    list(
      n_folds = n_folds,
      folds_without_class = folds_without_class,
      missing_classes = sort(missing_classes),   # in a fixed order, whatever fold found them first
      fewest_classes_left = fewest_classes_left,
      smaller_class_sizes = smaller_class_sizes,
      folds_with_single_sample = folds_with_single_sample,
      single_sample_classes = sort(single_sample_classes),
      has_groups = length(task$col_roles$group) > 0,
      n_classes = length(task_classes)   # two classes: merging or dropping one leaves a single class
    )
  }, error = function(e) {
    report_note(sprintf("%s, %s: the check for inner folds without a class could not run (%s).",
                        method, label, short_failure_message(e)))
    NULL
  })

  if (is.null(counts)) return(invisible(NA_integer_))

  # With preprocessing.smote: smote or adasyn, a note when some folds keep
  # too few samples of the smaller class for the largest K tried, so that K
  # is lowered there (inner_folds_k_note_text(), below). Given whether or not
  # a class is missing, so before the return below.
  k_note <- inner_folds_k_note_text(method, label, counts, learner, search_space)
  if (!is.null(k_note)) report_note(k_note)

  # glmnet: a warning when some folds keep a single sample of a class,
  # unless po("classbalancing") (preprocessing.smote: balance) in its graph
  # copies that sample first. Given before the warning about folds without a
  # class (below), which can follow, and whether or not there is one, so
  # before the return below. It leaves the returned number as it is.
  balance_in_graph <- inherits(learner, "GraphLearner") && "classbalancing" %in% names(learner$graph$pipeops)
  if (method == "glmnet" && !balance_in_graph && counts$folds_with_single_sample > 0) {
    single_class_list <- paste(counts$single_sample_classes, collapse = ", ")
    if (length(counts$single_sample_classes) == 1) {
      single_found_text <- sprintf("%s, %s: in %d of %d inner folds the training part keeps a single sample of class %s.",
                                   method, label, counts$folds_with_single_sample, counts$n_folds, single_class_list)
    } else {
      single_found_text <- sprintf("%s, %s: in %d of %d inner folds the training part keeps a single sample of at least one of the classes %s.",
                                   method, label, counts$folds_with_single_sample, counts$n_folds, single_class_list)
    }
    if (counts$has_groups) {
      single_why_text <- " The inner folds hold out whole groups (dataset.group), so a class found in one or a few groups can be left with a single sample."
    } else {
      single_why_text <- ""
    }
    # What glmnet does there (stops, or the stand-in answers, by
    # preprocessing.learner_fallback), and what to change: the classes
    # (class_change_advice(), below) and, unless it is on already, the
    # stand-in.
    single_effect_text <- cannot_fit_text("glmnet needs at least two samples of each class, so it cannot be fitted on such a fold",
                                          "\"one multinomial or binomial class has 1 or 0 observations\"",
                                          learner_fallback)
    single_pronoun <- if (length(counts$single_sample_classes) == 1) "it" else "them"
    single_advice <- advice_sentence(c(class_change_advice(counts$has_groups, counts$n_classes, single_pronoun),
                                       stand_in_advice(learner_fallback)))
    report_warning(single_found_text, single_why_text, " ", single_effect_text, " ", single_advice,
                   call. = FALSE)
  }

  if (counts$folds_without_class == 0) return(invisible(0L))

  # The warning, in four parts: what was found, why (grouped tasks only), what
  # it does to this learner, and what to change. With several missing classes
  # a counted fold may lack only one of them, hence "at least one of".
  one_class <- length(counts$missing_classes) == 1
  class_list <- paste(counts$missing_classes, collapse = ", ")
  that_noun <- if (one_class) "that class" else "those classes"
  pronoun <- if (one_class) "it" else "them"
  if (one_class) {
    found_text <- sprintf("%s, %s: in %d of %d inner folds the training part has no sample of class %s.",
                          method, label, counts$folds_without_class, counts$n_folds, class_list)
  } else {
    found_text <- sprintf("%s, %s: in %d of %d inner folds the training part lacks at least one of the classes %s.",
                          method, label, counts$folds_without_class, counts$n_folds, class_list)
  }
  if (counts$has_groups) {
    why_text <- " The inner folds hold out whole groups (dataset.group), so a class found in one or a few groups can be held out entirely."
  } else {
    why_text <- ""
  }
  # What to change about the classes (by grouping and number of classes,
  # class_change_advice(), below), and the stand-in as a further way out
  # where a fit cannot run, unless preprocessing.learner_fallback is on
  # already (stand_in_advice(), empty then).
  change_items <- class_change_advice(counts$has_groups, counts$n_classes, pronoun)
  fallback_items <- stand_in_advice(learner_fallback)
  # The verb for a learner that would fail on such a fold too: it stops the
  # run, or with the stand-in on it is answered for.
  fail_verb <- if (isTRUE(learner_fallback)) "fail" else "stop"
  # With preprocessing.smote: adasyn, po("adas") sits in the learner's graph
  # (step 10) and fails on any such fold, whatever the learner. Otherwise
  # glmnet stops on any such fold, and svm only on a fold left with a single
  # class (see the section comment above); the others are fitted without the
  # missing class. inherits() is FALSE for a learner of NULL.
  adasyn_in_graph <- inherits(learner, "GraphLearner") && "adas" %in% names(learner$graph$pipeops)
  # Whether the learner itself stops on such a fold, whatever balancing runs
  # before it (learner_stops_without_class(), below). adasyn runs on binary
  # targets only, where a fold without a class is left with a single class,
  # so svm then always stops too.
  learner_stops_too <- learner_stops_without_class(method, counts$fewest_classes_left)
  if (adasyn_in_graph) {
    effect_text <- cannot_fit_text("The class balancing of preprocessing.smote: adasyn cannot run on such a fold",
                                   "\"missing value where TRUE/FALSE needed\"", learner_fallback,
                                   tail = ", whatever the learner")
    if (learner_stops_too) {
      # Another balancing method would not help: the learner stops there
      # anyway, so the advice leaves preprocessing.smote out.
      effect_text <- paste0(effect_text, " Without it, ", method, " would ", fail_verb, " there too.")
      advice_items <- c(change_items, fallback_items)
    } else {
      # blsmote is left out of the advice: step 10 stops any run that would
      # balance with it.
      advice_items <- c(change_items, "set preprocessing.smote to none, smote or balance", fallback_items)
    }
  } else if (method == "glmnet") {
    effect_text <- cannot_fit_text("glmnet cannot be fitted on such a fold",
                                   "\"one multinomial or binomial class has 1 or 0 observations\"", learner_fallback)
    advice_items <- c(change_items, fallback_items)
  } else if (method == "svm" && counts$fewest_classes_left == 1) {
    effect_text <- cannot_fit_text("svm cannot be fitted on a fold whose training part is left with a single class",
                                   "\"Model is empty!\"", learner_fallback)
    advice_items <- c(change_items, fallback_items)
  } else {
    effect_text <- sprintf("%s is fitted on such a fold without %s and cannot predict %s there, so the settings are ranked partly on folds that cannot give credit for %s.",
                           method, that_noun, pronoun, pronoun)
    advice_items <- change_items
  }
  report_warning(found_text, why_text, " ", effect_text, " ", advice_sentence(advice_items), call. = FALSE)
  invisible(counts$folds_without_class)
}

# Does a learner stop on a training part that lacks a class, whatever
# balancing runs before it? glmnet always, svm only when a single class is
# left; the others are fitted without the missing class (see "Classes
# missing from a fold's training part", above).
# Input:  method       - the learner's short name ("glmnet");
#         classes_left - how many classes the training part keeps.
# Output: TRUE or FALSE. Shared by report_inner_folds_without_class() and
#   outer_fold_class_warning_text(), so that the inner and the outer
#   warnings name the same learners.
learner_stops_without_class <- function(method, classes_left) {
  method == "glmnet" || (method == "svm" && classes_left == 1)
}

# The four pieces of text below are shared by the warnings about folds that
# lack a class or keep a single sample of one (inner: report_inner_folds_
# without_class(); outer: outer_fold_class_warning_text() and
# outer_fold_single_sample_warning_text()), so that they give the same advice
# for the same run. The advice follows the run: whether the folds hold out
# whole groups (dataset.group), how many classes the target has, and whether
# the majority-class stand-in (preprocessing.learner_fallback) is on.

# What happens to a fit that cannot run, as one sentence.
# Input:  cannot_text      - what cannot run, and where ("glmnet cannot be
#                            fitted on such a fold");
#         errors_text      - the error(s) it stops with, quoted, so that a
#                            user who meets the error can find the warning;
#         learner_fallback - preprocessing.learner_fallback of this run;
#         plural           - TRUE when cannot_text names several learners;
#         tail             - words that end the sentence (", whatever the
#                            learner").
# Output: with the stand-in off, "<cannot_text> and, with
#   preprocessing.learner_fallback false, stops the run with its own error
#   (<errors>)<tail>."; with it on, "<cannot_text><tail>; the majority-class
#   stand-in answers for those fits (preprocessing.learner_fallback: true)."
cannot_fit_text <- function(cannot_text, errors_text, learner_fallback, plural = FALSE, tail = "") {
  if (isTRUE(learner_fallback)) {
    return(paste0(cannot_text, tail,
                  "; the majority-class stand-in answers for those fits (preprocessing.learner_fallback: true)."))
  }
  if (plural) {
    stop_text <- " and, with preprocessing.learner_fallback false, stop the run with their own errors ("
  } else {
    stop_text <- " and, with preprocessing.learner_fallback false, stops the run with its own error ("
  }
  paste0(cannot_text, stop_text, errors_text, ")", tail, ".")
}

# The advice to turn the stand-in on, as a list item for advice_sentence();
# nothing when it is on already.
stand_in_advice <- function(learner_fallback) {
  if (isTRUE(learner_fallback)) return(character(0))
  "set preprocessing.learner_fallback: true to let the majority-class stand-in answer for those fits"
}

# What to change about the classes themselves, as list items for
# advice_sentence().
# Input:  has_groups - TRUE when the folds hold out whole groups
#                      (dataset.group);
#         n_classes  - the number of classes of the target;
#         pronoun    - "it" (one class named) or "them";
#         add_groups - TRUE to offer "add groups that carry <pronoun>" on a
#                      grouped target of more than two classes as well (the
#                      outer warnings; the inner ones keep their shorter
#                      advice).
# Why the cases: with groups, a class is lost because it sits in one or a
#   few groups, whatever its size, so preprocessing.min_samples_per_class
#   does not help; without groups (folds stratified by class) only a very
#   small class gets lost, and that setting is the way out. With two classes,
#   merging or dropping one (or a larger min_samples_per_class) leaves a
#   single class, and step 06 stops the run, so only more samples or groups
#   of the class can help.
class_change_advice <- function(has_groups, n_classes, pronoun, add_groups = FALSE) {
  two_classes <- n_classes <= 2
  if (has_groups && two_classes) {
    return(paste("add groups that carry", pronoun))
  }
  if (has_groups) {
    items <- "merge or drop classes found in only one or two groups"
    if (add_groups) items <- c(items, paste("add groups that carry", pronoun))
    return(items)
  }
  if (two_classes) {
    return(paste("add more samples of", pronoun))
  }
  "merge or drop classes with very few samples (preprocessing.min_samples_per_class)"
}

# Join pieces of advice into one sentence: "A, b, or c." (first letter
# capitalised; "A." for one piece; "" for none).
advice_sentence <- function(items) {
  items <- items[nzchar(items)]
  if (length(items) == 0) return("")
  if (length(items) == 1) {
    sentence <- paste0(items, ".")
  } else {
    sentence <- paste0(paste(items[-length(items)], collapse = ", "), ", or ", items[length(items)], ".")
  }
  paste0(toupper(substr(sentence, 1, 1)), substr(sentence, 2, nchar(sentence)))
}

# The warning that run_outer_evaluation() (R/tabflux_evaluation_helpers.R)
# gives once for each outer fold whose training part lacks a class.
# Why: with dataset.group, the outer folds hold out whole groups, so all groups
#   that carry a class can be held out together. Every held-out sample of it
#   is then scored wrong, and the learners that stop on such a training part
#   (see the section comment above) stop there: in a nested run in the first
#   fit of the fold's tuning, otherwise in the refit of the chosen settings
#   on the fold's training part. The inner check
#   (report_inner_folds_without_class()) is silent here, as the class is
#   missing from the whole task it compares, so this warning names those
#   learners and quotes their errors. Its advice follows the run as the inner
#   warning's does (class_change_advice(), above), and also offers to add
#   groups that carry the class.
# Input:  fold_index         - the outer fold's number;
#         missing_classes    - the classes in the fold's test part that its
#                              training part lacks;
#         classes_left       - how many classes the training part keeps (with
#                              missing_classes, every class of the task);
#         methods            - the learners' short names (names of
#                              methods.pick), in the order of the run;
#         preprocessing_pipe - step 10's graph, or NULL; po("adas") in it
#                              means preprocessing.smote: adasyn;
#         has_groups         - TRUE when the outer folds hold out whole groups
#                              (dataset.group);
#         learner_fallback   - preprocessing.learner_fallback of this run.
# Output: the text of the warning. With no learner that stops and no adasyn
#   it says only what was found, why (grouped folds) and what to change.
outer_fold_class_warning_text <- function(fold_index, missing_classes, classes_left, methods,
                                          preprocessing_pipe = NULL, has_groups = FALSE,
                                          learner_fallback = FALSE) {
  found_text <- sprintf("Outer fold %d: class(es) %s occur in the held-out part but not in the training part; every such sample will be scored wrong.",
                        fold_index, paste(missing_classes, collapse = ", "))
  # Why, on grouped folds: the class sits in the groups held out here. The
  # cause is where the class is, not how many samples it has.
  if (has_groups) {
    why_text <- "The outer folds hold out whole groups (dataset.group), so a class found in one or a few groups can be held out entirely."
    found_text <- paste(found_text, why_text)
  }
  # What to change: the classes (by grouping and number of classes; every
  # class of the task is either kept or missing here) and, where a fit
  # cannot run and the stand-in is off, the stand-in.
  n_classes <- classes_left + length(missing_classes)
  pronoun <- if (length(missing_classes) == 1) "it" else "them"
  change_items <- class_change_advice(has_groups, n_classes, pronoun, add_groups = TRUE)
  fallback_items <- stand_in_advice(learner_fallback)
  fail_verb <- if (isTRUE(learner_fallback)) "fail" else "stop"
  adasyn_in_graph <- !is.null(preprocessing_pipe) && "adas" %in% names(preprocessing_pipe$pipeops)
  # The run's learners that stop on this training part by themselves, and
  # the error each stops with (quoted, so that a user who meets the error can
  # find this warning).
  stopping <- methods[vapply(methods, learner_stops_without_class, logical(1), classes_left = classes_left)]
  learner_errors <- c(glmnet = "\"one multinomial or binomial class has 1 or 0 observations\"",
                      svm = "\"Model is empty!\"")
  stopping_names <- if (length(stopping) > 1) {
    paste(paste(stopping[-length(stopping)], collapse = ", "), "and", stopping[length(stopping)])
  } else {
    stopping
  }

  if (!adasyn_in_graph && length(stopping) == 0) {
    # Every learner is fitted without the missing class: only its samples
    # are lost.
    return(paste(found_text, advice_sentence(change_items)))
  }
  if (adasyn_in_graph) {
    effect_text <- cannot_fit_text("The class balancing of preprocessing.smote: adasyn cannot run on this training part",
                                   "\"missing value where TRUE/FALSE needed\"", learner_fallback,
                                   tail = ", whatever the learner")
    if (length(stopping) > 0) {
      # Another balancing method would not help those learners, so the
      # advice leaves preprocessing.smote out, as the inner warning does.
      effect_text <- paste0(effect_text, " Without it, ", stopping_names, " would ", fail_verb, " there too.")
      advice_items <- c(change_items, fallback_items)
    } else {
      advice_items <- c(change_items, "set preprocessing.smote to none, smote or balance", fallback_items)
    }
  } else if (length(stopping) == 1) {
    effect_text <- cannot_fit_text(sprintf("%s cannot be fitted on this training part", stopping),
                                   learner_errors[[stopping]], learner_fallback)
    advice_items <- c(change_items, fallback_items)
  } else {
    error_list <- paste(sprintf("%s: %s", stopping, learner_errors[stopping]), collapse = "; ")
    effect_text <- cannot_fit_text(sprintf("%s cannot be fitted on this training part", stopping_names),
                                   error_list, learner_fallback, plural = TRUE)
    advice_items <- c(change_items, fallback_items)
  }
  paste(found_text, effect_text, advice_sentence(advice_items))
}

# The warning that run_outer_evaluation() (R/tabflux_evaluation_helpers.R)
# gives once for each outer fold whose training part keeps a single sample
# of a class, when the run has glmnet.
# Why: glmnet needs two samples of each class and otherwise stops with an
#   error that does not say why. An outer fold that holds out most of the
#   groups carrying a class can leave one sample of it. In a nested run
#   glmnet stops in the fold's tuning, where the inner check warns too;
#   otherwise in the refit on the fold's training part, where only this
#   warning explains it. The other learners are fitted on such a part.
# Input:  fold_index         - the outer fold's number;
#         train_truth        - the classes of the fold's training samples;
#         methods            - the learners' short names (methods.pick);
#         preprocessing_pipe - step 10's graph, or NULL;
#         has_groups, learner_fallback - as for
#                              outer_fold_class_warning_text(), above: the
#                              advice follows the run in the same way.
# Output: the text, or NULL when there is nothing to warn about: no glmnet,
#   po("classbalancing") in the graph (preprocessing.smote: balance copies
#   the sample), or no class with a single sample. Not called for a fold
#   that lacks a class: that warning already names glmnet.
outer_fold_single_sample_warning_text <- function(fold_index, train_truth, methods, preprocessing_pipe = NULL,
                                                  has_groups = FALSE, learner_fallback = FALSE) {
  if (!("glmnet" %in% methods)) return(NULL)
  balance_in_graph <- !is.null(preprocessing_pipe) && "classbalancing" %in% names(preprocessing_pipe$pipeops)
  if (balance_in_graph) return(NULL)
  samples_per_class <- table(as.character(train_truth))
  single_sample_classes <- sort(names(samples_per_class)[samples_per_class == 1])
  if (length(single_sample_classes) == 0) return(NULL)
  found_text <- sprintf("Outer fold %d: the training part keeps a single sample of class(es) %s.",
                        fold_index, paste(single_sample_classes, collapse = ", "))
  if (has_groups) {
    found_text <- paste(found_text, "The outer folds hold out whole groups (dataset.group), so a class found in one or a few groups can be left with a single sample.")
  }
  # What glmnet does there, and what to change (shared pieces, above). No
  # class is missing from this training part, so its classes are all the
  # task's classes.
  effect_text <- cannot_fit_text("glmnet needs at least two samples of each class, so it cannot be fitted there",
                                 "\"one multinomial or binomial class has 1 or 0 observations\"", learner_fallback)
  n_classes <- length(samples_per_class)
  pronoun <- if (length(single_sample_classes) == 1) "it" else "them"
  advice_items <- c(class_change_advice(has_groups, n_classes, pronoun, add_groups = TRUE),
                    stand_in_advice(learner_fallback))
  paste(found_text, effect_text, advice_sentence(advice_items))
}

# ── class balancing that fits K to each training part ───────────────────────
# The class balancing of preprocessing.smote: smote and adasyn (step 10), as
# pipeops (steps of an mlr3pipelines graph) that lower K where a training
# part keeps too few samples of its smaller class.
#
# Why: SMOTE (smotefamily's SMOTE(), inside po("smote")) makes each new
# sample on the line between a sample of the smaller class and one of its K
# nearest neighbours in that class, so it needs K + 1 samples of that class;
# so does ADASYN (smotefamily's ADAS(), inside po("adas")). Step 10 tunes K
# from 2 up to at most 5, capped by the smallest class of the whole training
# data, but the training part of an inner or outer fold can keep fewer, most
# often with dataset.group set. With K samples or fewer, smotefamily warns
# "k should be less than sample size!" and can make new rows of missing
# values: glmnet, kknn, svm and mlp then stop the run, while ranger and
# xgboost are fitted on those rows without a word.
#
# What it does in each fit, with m = the samples of the smaller class in the
# training part it gets:
#   - K at most m - 1: the parent pipeop runs unchanged, with the same random
#     draws as po("smote") and po("adas");
#   - K larger: K is lowered to m - 1 for this fit only, then put back, so
#     the tuning archive and the saved model show the value tried;
#   - m - 1 below the smallest K the method can use (balancing_smallest_k,
#     below): no new samples, the training part is passed on unbalanced;
#   - a single class: left to the parent pipeop; the warnings about folds
#     without a class cover it (report_inner_folds_without_class(),
#     outer_fold_class_warning_text()).
# ADASYN weighs each sample of the smaller class by how many of its K nearest
# neighbours are of the other class and divides by their sum, so with any K
# it stops the run ("missing value where TRUE/FALSE needed") when none of
# them is, as when the few samples lie close together. A tuning can stop
# there (it always tries K = 2), and so can the refit of an outer fold with
# evaluation.nested false.
# The user is told by notes from the main R process (inner_folds_k_note_text()
# and outer_fold_k_note_text(), below), not from here: these fits run in
# worker processes, many times per tuning. The code is self-contained (base R
# and the pipeop's own self, private and super), because learners travel to
# worker processes and into saved .rds files, where these helpers are not
# sourced.

# The smallest K each balancing method can use: SMOTE handles K = 1 (one
# neighbour); ADASYN does not (smotefamily then stops with "object 'knc' not
# found"), so it needs K = 2, that is three samples of the smaller class.
# Read when the classes below are defined, and by the notes below.
balancing_smallest_k <- c(smote = 1L, adas = 2L)

# The training method both pipeops share (see above); it replaces the parent
# pipeop's private .train_task().
# Input:  the task of the training part (handed in by the graph in each fit).
# Output: the task with the new samples added, or as it came.
train_task_with_k_lowered <- function(task) {
  class_sizes <- table(droplevels(task$truth()))
  # A single class: nothing to compare against; left to the parent pipeop.
  if (length(class_sizes) < 2) {
    return(super$.train_task(task))
  }
  smaller_class_size <- min(class_sizes)
  k_asked <- self$param_set$values$K
  if (is.null(k_asked)) k_asked <- 5L   # the default of po("smote") and po("adas")
  # Enough samples for the K asked: the parent pipeop, unchanged.
  if (k_asked <= smaller_class_size - 1) {
    return(super$.train_task(task))
  }
  # Too few samples even for the smallest K: no new samples in this fit.
  if (smaller_class_size - 1 < private$.smallest_k) {
    return(task)
  }
  # K lowered for this fit; on.exit() puts the value tried back when the
  # function ends, also after an error.
  values_tried <- self$param_set$values
  on.exit(self$param_set$values <- values_tried, add = TRUE)
  self$param_set$values$K <- as.integer(smaller_class_size - 1)
  super$.train_task(task)
}

# po("smote") with K lowered where needed. Used by step 10 for
# preprocessing.smote: smote (PipeOpSmoteCapped$new()). Its id is "smote",
# as po("smote")'s, so the search space (smote.K, smote.dup_size) and step
# 14, which looks the pipeop up by id, find it.
PipeOpSmoteCapped <- R6::R6Class("PipeOpSmoteCapped",
  inherit = mlr3pipelines::PipeOpSmote,
  private = list(
    .smallest_k = balancing_smallest_k[["smote"]],
    .train_task = train_task_with_k_lowered
  )
)

# po("adas") with K lowered where needed. Used by step 10 for
# preprocessing.smote: adasyn (PipeOpADASCapped$new()). Its id is "adas", as
# po("adas")'s, so the search space (adas.K) finds it.
PipeOpADASCapped <- R6::R6Class("PipeOpADASCapped",
  inherit = mlr3pipelines::PipeOpADAS,
  private = list(
    .smallest_k = balancing_smallest_k[["adas"]],
    .train_task = train_task_with_k_lowered
  )
)

# Which of the two pipeops above a learner's graph holds.
# Input:  a learner (a GraphLearner from train_methods(), or any other
#         learner, or NULL).
# Output: "smote" or "adas" (the pipeop's id, which starts its settings:
#   smote.K, adas.K), or NULL when the graph holds neither, for example a
#   learner saved by a TabFlux version that used po("smote"), which does not
#   lower K. Used by the two notes below.
capped_balancing_in_graph <- function(learner) {
  if (!inherits(learner, "GraphLearner")) return(NULL)
  if (inherits(learner$graph$pipeops[["smote"]], "PipeOpSmoteCapped")) return("smote")
  if (inherits(learner$graph$pipeops[["adas"]], "PipeOpADASCapped")) return("adas")
  NULL
}

# The config value that puts each pipeop in the graph, for the notes.
balancing_setting_name <- c(smote = "smote", adas = "adasyn")

# The note for a tuning in which the class balancing lowers K in some inner
# folds (see PipeOpSmoteCapped, above). Without it, a K shown in the tuning
# archive or as the chosen setting would hide that some folds used less.
# Input:  method, label - the learner's short name and "tuning" or "outer
#                         fold 2, tuning" (stand_in_label());
#         counts        - the fold counts of report_inner_folds_without_class()
#                         (n_folds, smaller_class_sizes);
#         learner       - the learner being tuned (capped_balancing_in_graph());
#         search_space  - the settings the tuning tries, or NULL.
# Output: the text of the note, or NULL when there is nothing to say: no
#   such pipeop, no search space, no K in it, or every fold keeps at least
#   K + 1 samples of the smaller class for the largest K tried. Given by
#   report_inner_folds_without_class() once per tuning.
inner_folds_k_note_text <- function(method, label, counts, learner, search_space) {
  balancing_id <- capped_balancing_in_graph(learner)
  if (is.null(balancing_id) || is.null(search_space)) return(NULL)
  k_id <- paste0(balancing_id, ".K")
  if (!(k_id %in% search_space$ids())) return(NULL)
  largest_k <- as.integer(search_space$upper[[k_id]])
  # Folds left with a single class (NA) are the missing-class case, warned
  # about separately.
  sizes <- counts$smaller_class_sizes[!is.na(counts$smaller_class_sizes)]
  sizes_too_small <- sizes[sizes - 1 < largest_k]
  if (length(sizes_too_small) == 0) return(NULL)

  fewest <- min(sizes_too_small)
  most <- max(sizes_too_small)
  size_text <- if (fewest == most) as.character(fewest) else paste(fewest, "to", most)
  sample_word <- if (most == 1) "sample" else "samples"
  found_text <- sprintf("%s, %s: in %d of %d inner folds the training part keeps only %s %s of its smaller class, too few for the class balancing of preprocessing.smote: %s with K up to %d, which needs K + 1 of them.",
                        method, label, length(sizes_too_small), counts$n_folds, size_text, sample_word,
                        balancing_setting_name[[balancing_id]], largest_k)
  effect_text <- "In those folds a larger K is lowered to the number of samples minus one"
  if (fewest - 1 < balancing_smallest_k[[balancing_id]]) {
    too_few_text <- if (balancing_id == "smote") "a single sample" else "two samples or fewer"
    effect_text <- paste0(effect_text, ", and a training part with ", too_few_text, " of that class is left unbalanced")
  }
  paste0(found_text, " ", effect_text, ".")
}

# The note for an outer fold of a run with evaluation.nested false, where the
# class balancing lowers the chosen K in the refit on the fold's training
# part (see PipeOpSmoteCapped, above). That refit uses the settings chosen on
# the whole training data (step 13), whose smaller class can have many more
# samples than the fold's training part. (In a nested run each fold tunes
# its own settings, and the note on its inner folds covers the refit too:
# they keep fewer samples than the fold's whole training part.)
# Input:  fold_index - the outer fold's number;
#         method     - the learner's short name;
#         learner    - the learner refitted in the fold (learners_best[[method]]
#                      in run_outer_evaluation()), with its chosen settings;
#         task       - the fold's training part.
# Output: the text of the note, or NULL when K is not lowered there. Given by
#   run_outer_evaluation() (R/tabflux_evaluation_helpers.R) once per learner
#   and fold, also for a fold it skips because its predictions are saved.
outer_fold_k_note_text <- function(fold_index, method, learner, task) {
  balancing_id <- capped_balancing_in_graph(learner)
  if (is.null(balancing_id)) return(NULL)
  class_sizes <- table(droplevels(task$truth()))
  if (length(class_sizes) < 2) return(NULL)   # the missing-class warning covers it
  smaller_class_size <- as.integer(min(class_sizes))
  k_chosen <- learner$param_set$values[[paste0(balancing_id, ".K")]]
  if (is.null(k_chosen)) k_chosen <- 5L   # the default of po("smote") and po("adas")
  if (k_chosen <= smaller_class_size - 1) return(NULL)

  if (smaller_class_size - 1 < balancing_smallest_k[[balancing_id]]) {
    effect_text <- "this fit is left unbalanced"
  } else {
    effect_text <- sprintf("for this fit K is lowered to %d", smaller_class_size - 1L)
  }
  sample_word <- if (smaller_class_size == 1) "sample" else "samples"
  sprintf("%s, outer fold %d: the training part keeps only %d %s of its smaller class, too few for the class balancing of preprocessing.smote: %s with the chosen K of %d, which needs K + 1 of them; %s.",
          method, fold_index, smaller_class_size, sample_word, balancing_setting_name[[balancing_id]],
          as.integer(k_chosen), effect_text)
}

# TabPFN's own fallback model, which never answers in TabPFN's place (set by
# prepare_method_learner() below).
# Why: mlr3 runs a learner in a separate process only with a fallback model,
#   and asks that model to answer in two cases:
#   1. TabPFN raises an error: the `when` function in prepare_method_learner()
#      raises an error of its own before mlr3 gets that far;
#   2. TabPFN returns no probabilities (NaN) for some samples, without an
#      error: mlr3 asks the fallback for those samples and does not call
#      `when`. A majority-class dummy here, inside the pipeline, would answer
#      unnoticed: the pipeline throws away the log of the learner inside it
#      after each prediction, so no check for the majority-class stand-in
#      could see its answers. This model raises an error instead.
#   Either error stops the run, unless preprocessing.learner_fallback put the
#   majority-class stand-in behind TabPFN's whole pipeline (set_stand_in()):
#   it then answers for every sample of the failed fit or prediction, and
#   the error is recorded as its cause.
# Training does nothing: mlr3 trains the fallback after every TabPFN fit, in
# this R session, so it must be quick and must not draw random numbers (that
# would move the seeded random draws that come after it).
# Input: nothing. Output: a classification learner (an R6 object, like every
# mlr3 learner); prepare_method_learner() sets its predict_type to "prob".
LearnerClassifNoStandIn <- R6::R6Class("LearnerClassifNoStandIn",
  inherit = mlr3::LearnerClassif,
  public = list(
    initialize = function() {
      super$initialize(
        id = "classif.no_stand_in",
        feature_types = unname(mlr3::mlr_reflections$task_feature_types),
        predict_types = c("response", "prob"),
        # mlr3 compares these with TabPFN's; the same set avoids a warning
        properties = c("twoclass", "multiclass", "missings")
      )
    }
  ),
  private = list(
    .train = function(task) list(),
    .predict = function(task) {
      stop("TabPFN returned no probabilities for some samples (NaN).", call. = FALSE)
    }
  )
)

# Per-method settings, applied before the learner enters the preprocessing
# graph. Called by train_methods() for each method.
# Input:  method; base_learner - a deep copy of one learner from
#         build_classification_learners(); eval_metrics - get_eval_metrics().
#   tabpfn  - encapsulate("callr"): train and predict in a separate R process,
#             so a crash on the Python side cannot end the R session that
#             runs the steps. mlr3 needs a fallback model for that, here
#             LearnerClassifNoStandIn (above), which never answers; the
#             `when` function below turns any TabPFN error into an R error
#             with TabPFN's own message.
#   xgboost - early stopping: watch eval_metrics on the validation rows
#             (set_validate() in configure_final_learner()) and stop adding
#             trees after 10 rounds without improvement, so nrounds in the
#             search space is an upper limit, not the number used.
# Output: the same learner, changed in place (R6, see the top of this file).
# Next: build_training_graph().
prepare_method_learner <- function(method, base_learner, eval_metrics) {
  if (method == "tabpfn") {
    no_stand_in <- LearnerClassifNoStandIn$new()
    no_stand_in$predict_type <- "prob"
    base_learner$encapsulate(
      "callr",
      fallback = no_stand_in,
      # For an error raised by TabPFN, mlr3 calls this function to ask
      # whether to switch to the fallback. Instead of answering, it raises a
      # plain R error that names TabPFN, the stage ("train" or "predict") and
      # TabPFN's own message, e.g. the licence error when the weights are
      # missing and no TABPFN_TOKEN is set. Answering FALSE would make mlr3
      # raise TabPFN's error itself: a Python exception sent back by the
      # separate process, which the preprocessing graph cannot extend with
      # the name of the failed graph step, so the run would stop with
      # "Unable to assign value (object reference is NULL)" and the cause
      # would be lost.
      when = function(cond, stage) {
        stop(sprintf("TabPFN failed (%s): %s", stage, conditionMessage(cond)), call. = FALSE)
      }
    )
  } else if (method == "xgboost") {
    base_learner$param_set$set_values(
      eval_metric = eval_metrics,
      early_stopping_rounds = 10
    )
  }

  base_learner
}

# Chain the preprocessing graph and the prepared learner into one graph; in
# fast tuning, glmnet, kknn and svm get a row-subsampling step in between.
# Input:  method; base_learner (from prepare_method_learner());
#         preprocessing_pipe (step 10: robustify, variance/correlation or
#         info-gain filter, scaling, optional class balancing); fast_tuning.
#   po("subsample") - in fast tuning the share of training rows is the budget
#     parameter (subsample.frac in the search space): cheap learners are
#     compared on 10 % of the rows first, only the winners on all rows.
# Output: an mlr3 Graph; train_methods() wraps it with as_learner(), so the
#   whole chain is refit inside every resampling fold.
build_training_graph <- function(method, base_learner, preprocessing_pipe, fast_tuning) {
  # use_groups = FALSE, stratify = TRUE: po("subsample") honours the group role
  # by default, so on a grouped task a 10 % budget would draw whole studies -
  # e.g. two of twenty, possibly both of one class, which cannot be scored. The
  # budget has to be a class-balanced fraction of ROWS for the low rungs to
  # rank anything.
  sub <- po("subsample", use_groups = FALSE, stratify = TRUE)
  if (fast_tuning && method %in% c("glmnet", "kknn", "svm")) {
    preprocessing_pipe %>>% sub %>>% base_learner
    } else {
    preprocessing_pipe %>>% base_learner
  }
}

# TabPFN's one fixed setting, which depends on the model generation in use
# (TABPFN_MODEL_VERSION, set by step 02 from runtime.tabpfn.model_version
# before Python starts; v3.5 when unset):
#   v2.x - n_estimators 4, softmax_temperature 0.9, fixed so that v2.5 runs
#          stay reproducible;
#   v3.x - n_estimators 8 (the value stored in the 3.5 checkpoint) and NO
#          temperature: tabpfn (>= 9.0) reads 1.0 from the checkpoint when the
#          parameter is unset, and its docs warn against carrying 0.9 over
#          from older code.
# Single-value ranges: TabPFN has no real hyperparameters, so train_methods()
# fits this setting once on the training rows (a check that it runs) instead
# of once per inner fold; it stays in the tuning code for that check, resume
# and the refit. Used by get_learner_search_params().
tabpfn_search_params <- function(model_version = Sys.getenv("TABPFN_MODEL_VERSION", unset = "v3.5")) {
  if (grepl("^v?3", tolower(model_version))) {
    list(classif.tabpfn.n_estimators = p_int(lower = 8, upper = 8))
  } else {
    list(
      classif.tabpfn.n_estimators = p_int(lower = 4, upper = 4),
      classif.tabpfn.softmax_temperature = p_dbl(lower = 0.9, upper = 0.9)
    )
  }
}

# Does a search space hold exactly one setting?
# Input:  a paradox ParamSet (the joint search space train_methods() builds:
#         preprocessing knobs + the learner's own ranges).
# Output: TRUE when every parameter can take a single value: a number range
#   with equal bounds, or a factor with one level (paradox's nlevels = 1; a
#   real number range counts as infinitely many). An empty space counts too:
#   there is nothing to choose. TabPFN's space (tabpfn_search_params()) is
#   like that unless the preprocessing adds ranges of its own. Used by
#   train_methods() to fit TabPFN's fixed setting once instead of on every
#   inner fold.
search_space_has_one_setting <- function(search_space) {
  all(search_space$nlevels == 1)
}

# The MLP search space: one architecture family (constant-width stacks, one
# dropout rate) in both modes; the mode changes how hard it is searched, not
# what. Random search, not Hyperband: Hyperband promotes settings that score
# well at a low budget, and neither width (a wider net is not a cheaper
# version of a narrower one) nor batch size (a larger batch is FEWER updates,
# i.e. cheaper) is a budget in that sense.
#   fast   - 40 settings over width 32-256, depth 1-2: 40 draws cover a
#            smaller box better, and the corners left out cannot work at this
#            size (512 x 3 is 617k parameters on ~700 training rows);
#   normal - 80 settings over width 32-512, depth 1-3.
# Learning rate capped at 1e-2. Weight decay is not
# searched: AdamW's decay is fixed at 0.01 in build_classification_learners(),
# and dropout is the tuned regulariser. epochs is tuned internally by early
# stopping, and its inner-fold mean is what the final refit trains for.
# Input: fast_tuning. Output: a named list of paradox ranges, used by
# get_learner_search_params().
mlp_search_params <- function(fast_tuning = FALSE) {
  list(
    classif.mlp.neurons = p_int(32, if (fast_tuning) 256L else 512L, logscale = TRUE),
    classif.mlp.n_layers = p_int(1, if (fast_tuning) 2L else 3L),
    classif.mlp.batch_size = p_int(32, 32),
    classif.mlp.epochs = p_int(
      upper = 200,
      tags = "internal_tuning",
      aggr = function(x) as.integer(mean(unlist(x)))
    ),
    classif.mlp.p = p_dbl(0.1, 0.5),
    classif.mlp.opt.lr = p_dbl(1e-4, 1e-2, logscale = TRUE)
  )
}

# The class-prior correction (evaluation.prior_correction). A learner's
# predicted class is normally the one with the largest probability. On
# unbalanced classes that decision serves plain accuracy: with dairy at two
# thirds of the samples, dairy wins most close calls. For calibrated
# probabilities the decision that maximises BALANCED accuracy - TabFlux's
# headline metric - is the class with the largest probability divided by its
# frequency in the training data. For tree ensembles, whose probabilities
# are only roughly calibrated, it is an approximation, and for very rare
# classes it also magnifies noise. mlr3 applies exactly that rule when a
# prediction's threshold is set to the class frequencies; the probabilities
# are not changed, so log-loss and calibration are unaffected.
# Input:  train_truth - the true classes of the TRAINING rows the model was
#         fitted on; class_names - in the prediction's column order.
# Output: named thresholds for PredictionClassif$set_threshold(). A class
#   absent from the training rows gets 1: it is never pushed up (a 0 would
#   let a model that never saw the class predict it everywhere).
class_prior_threshold <- function(train_truth, class_names) {
  freq <- tabulate(factor(train_truth, levels = class_names), nbins = length(class_names)) / length(train_truth)
  freq[freq == 0] <- 1
  stats::setNames(freq, class_names)
}

# Apply the correction to a prediction, in place, and return it.
# Input:  prediction - an mlr3 PredictionClassif (returned unchanged when it
#         has no probabilities); train_truth - the true classes of the
#         training rows of the model that made it.
# Used, with evaluation.prior_correction on, wherever a prediction becomes a
# label or a score: the outer folds (run_outer_evaluation()), the internal
# test set (step 15) and the external test set (step 18).
apply_prior_correction <- function(prediction, train_truth) {
  if (is.null(prediction$prob)) return(prediction)
  # ties_method "first": mlr3's default breaks a tie at random, which makes a label
  # depend on the random-number state; a tie goes to the first class instead.
  prediction$set_threshold(class_prior_threshold(train_truth, colnames(prediction$prob)), ties_method = "first")
  prediction
}

# Balanced accuracy of the corrected decision, as an mlr3 measure, so that the
# TUNER ranks settings by the same rule the outer folds are scored with
# (tuning_measures(); also the feature selection,
# R/tabflux_selection_helpers.R). It keeps the id "classif.bacc": the tuning
# archive, the one-SE rule and every table read that column name. The scoring
# function is self-contained - base R and mlr3measures only - so that a
# tuning instance saved with saveRDS can be rescored after readRDS in an
# R session that has not sourced these helpers (archive$best(),
# resample_result$score() on resume).
MeasureClassifBaccPrior <- R6::R6Class("MeasureClassifBaccPrior",
  inherit = mlr3::MeasureClassif,
  public = list(
    initialize = function() {
      super$initialize(
        id = "classif.bacc",
        range = c(0, 1),
        minimize = FALSE,
        predict_type = "prob",
        properties = c("requires_task", "requires_train_set"),
        packages = "mlr3measures",
        label = "Balanced accuracy, class-prior corrected decision"
      )
    }
  ),
  private = list(
    .score = function(prediction, task, train_set, ...) {
      cls <- levels(prediction$truth)
      y <- task$truth(train_set)
      freq <- tabulate(factor(y, levels = cls), nbins = length(cls)) / length(y)
      freq[freq == 0] <- 1
      p <- prediction$clone(deep = TRUE)
      p$set_threshold(stats::setNames(freq, cls), ties_method = "first")
      mlr3measures::bacc(p$truth, p$response)
    }
  )
)

# The measures the tuner optimises, from their ids (train_measures, step 06:
# balanced accuracy and log-loss). With the correction on, balanced accuracy
# is MeasureClassifBaccPrior; log-loss is computed from the probabilities and
# needs no change. Used by train_methods() for ti() and the one-SE rule.
tuning_measures <- function(ids, prior_correction = FALSE) {
  lapply(ids, function(id) {
    if (isTRUE(prior_correction) && identical(id, "classif.bacc")) MeasureClassifBaccPrior$new() else msr(id)
  })
}

# Hyperparameter ranges for one learner; in fast tuning also its budget
# parameter. Called by train_methods() for each method.
# Input:  method; fast_tuning (as resolved by step 09); num_feat (sets no
#         range); num_obs and min_count (get_training_task_stats(): bound
#         kknn's k).
# Output: a named list of paradox ranges (p_int / p_dbl / p_fct), each named
#   after the pipeop it belongs to inside the graph
#   ("classif.ranger.mtry.ratio", "subsample.frac"). train_methods() joins
#   them with step 10's preprocessing ranges (filter fractions, SMOTE K) into
#   one search space, so preprocessing and model are tuned together.
# Conventions:
#   logscale = TRUE   - draw on a log scale; a 1e-4..1e4 range would
#                       otherwise be dominated by the large values.
#   tags = "budget"   - the cheap-to-expensive knob for Hyperband /
#                       successive halving: row fraction for cheap learners,
#                       trees for ranger.
#   tags = "internal_tuning" (mlp epochs, xgboost nrounds) - not drawn by the
#                       tuner: the learner's own early stopping on its
#                       validation rows finds the count, and `aggr` averages
#                       the counts across folds for the final refit.
#   depends = quote() - a parameter exists only for some values of another
#                       (svm gamma only for polynomial and radial kernels).
#   ranger num.trees  - the Hyperband budget, 100 to 1000 trees. Hyperband
#                       starts its widest bracket at the smallest budget, and
#                       forests of a few dozen trees give fold scores that are
#                       mostly noise, so the floor is 100. With eta = 2 this
#                       gives 35 evaluations per repetition (22 distinct
#                       settings, 8 of them at 125 trees in the widest bracket).
#   xgboost           - random search; nrounds is tuned internally (early
#                       stopping, up to 1,000), not a budget. eta floor 1e-2:
#                       at a smaller learning rate 1,000 rounds cannot move
#                       the model far from its starting score, and a
#                       log-scale draw from 1e-4 would put half the settings
#                       there.
#   glmnet s          - the penalty, 1e-4 to 1 on a log scale. glmnet builds
#                       its own path of penalties, starting at the smallest
#                       one that leaves only the intercept, and that start
#                       grows as 1 / max(alpha, 0.001). For alpha of about
#                       0.25 and above, s = 1 is at or above that start: the
#                       intercept-only model. For alpha = 0 (ridge) the path
#                       starts about 1,000 times higher, so there s = 1 is
#                       only moderate shrinkage. An s below the end of the
#                       path (at most down to 1e-4 x its start, or 1e-2 x
#                       its start when the training part has more taxa than
#                       samples; glmnet can stop earlier, once the explained
#                       deviance stops growing) gives the model at that end,
#                       so for ridge the low grid points can all be the
#                       same model. The range is kept: on the amplicon demo
#                       data, stronger ridge penalties did not score better.
#   mlp, tabpfn       - see mlp_search_params() and tabpfn_search_params().
# The fast and full blocks below otherwise share their ranges: edit both.
get_learner_search_params <- function(method, fast_tuning, num_feat, num_obs, min_count = NULL) {
  # kknn's largest k. A bound computed on the whole training split is not what
  # a learner actually meets: the inner resampling takes a fraction of it, and
  # in fast mode the row-subsample budget takes a fraction of that (the lowest
  # rung is 0.1). kknn then errors with "k must be smaller than the number of
  # observations". k above the rarest class is useless anyway - that class can
  # never win a vote - so both bounds apply.
  sub_floor <- if (isTRUE(fast_tuning)) 0.1 else 1
  rarest <- if (is.null(min_count)) num_obs else as.integer(min_count)
  knn_k_upper <- max(1L, min(
    50L,
    as.integer(rarest * sub_floor) - 1L,
    as.integer(num_obs * 0.6 * sub_floor) - 1L
  ))
  if (fast_tuning) {
    switch(
      method,
      glmnet = list(
        subsample.frac = p_dbl(0.1, 1.0, tags = "budget"),
        classif.glmnet.s = p_dbl(1e-4, 1, logscale = TRUE),   # see glmnet s above
        classif.glmnet.alpha = p_dbl(0, 1)
      ),
      kknn = list(
        subsample.frac = p_dbl(0.1, 1.0, tags = "budget"),
        classif.kknn.k = p_int(1, knn_k_upper, logscale = TRUE)   # see knn_k_upper above
      ),
      mlp = mlp_search_params(fast_tuning = TRUE),
      ranger = list(
        classif.ranger.num.trees = p_int(100, 1000, tags = "budget"),   # floor 100: see the ranger note above
        classif.ranger.mtry.ratio = p_dbl(0.1, 1),
        classif.ranger.sample.fraction = p_dbl(0.1, 1)
      ),
      svm = list(
        subsample.frac = p_dbl(0.1, 1.0, tags = "budget"),
        classif.svm.kernel = p_fct(levels = c("polynomial", "radial", "sigmoid")),
        classif.svm.cost = p_dbl(1e-2, 1e3, logscale = TRUE),
        # On standardised features a gamma far from 1/num_feat makes every
        # kernel entry 0 or 1, i.e. a constant prediction; 1e-4..1e4 spent most
        # of its grid there.
        classif.svm.gamma = p_dbl(
          1e-5,
          1e-1,
          logscale = TRUE,
          depends = quote(classif.svm.kernel %in% c("polynomial", "radial"))
        ),
        classif.svm.degree = p_int(
          1,
          5,
          depends = quote(classif.svm.kernel == "polynomial")
        )
      ),
      tabpfn = tabpfn_search_params(),
      xgboost = list(
        # Internally tuned, not a budget: xgboost early-stops on its own
        # validation slice, so a Hyperband promotion to a higher round cap
        # retrains the same model. mlr3learners already tags nrounds
        # "internal_tuning"; declaring it here with an aggregator makes the
        # inner folds' mean the number the final refit uses.
        classif.xgboost.nrounds = p_int(
          upper = 1000,
          tags = "internal_tuning",
          aggr = function(x) as.integer(mean(unlist(x)))
        ),
        classif.xgboost.eta = p_dbl(1e-2, 1, logscale = TRUE),   # below 1e-2, 1,000 rounds cannot fit a model
        classif.xgboost.max_depth = p_int(1, 20),
        classif.xgboost.colsample_bytree = p_dbl(0.1, 1),
        classif.xgboost.colsample_bylevel = p_dbl(0.1, 1),
        classif.xgboost.lambda = p_dbl(1e-3, 1e3, logscale = TRUE),
        classif.xgboost.alpha = p_dbl(1e-3, 1e3, logscale = TRUE),
        classif.xgboost.subsample = p_dbl(0.1, 1)
      ),
      stop(sprintf("No search space defined for method %s", method))
    )
  } else {
    switch(
      method,
      glmnet = list(
        classif.glmnet.s = p_dbl(1e-4, 1, logscale = TRUE),   # see glmnet s above
        classif.glmnet.alpha = p_dbl(0, 1)
      ),
      kknn = list(
        classif.kknn.k = p_int(1, knn_k_upper, logscale = TRUE)   # see knn_k_upper above
      ),
      mlp = mlp_search_params(fast_tuning = FALSE),
      ranger = list(
        classif.ranger.num.trees = p_int(100, 1000, tags = "budget"),   # floor 100: see the ranger note above
        classif.ranger.mtry.ratio = p_dbl(0.1, 1),
        classif.ranger.sample.fraction = p_dbl(0.1, 1)
      ),
      svm = list(
        classif.svm.kernel = p_fct(levels = c("polynomial", "radial", "sigmoid")),
        classif.svm.cost = p_dbl(1e-2, 1e3, logscale = TRUE),
        # On standardised features a gamma far from 1/num_feat makes every
        # kernel entry 0 or 1, i.e. a constant prediction; 1e-4..1e4 spent most
        # of its grid there.
        classif.svm.gamma = p_dbl(
          1e-5,
          1e-1,
          logscale = TRUE,
          depends = quote(classif.svm.kernel %in% c("polynomial", "radial"))
        ),
        classif.svm.degree = p_int(
          1,
          5,
          depends = quote(classif.svm.kernel == "polynomial")
        )
      ),
      tabpfn = tabpfn_search_params(),
      xgboost = list(
        # Internally tuned, not a budget: xgboost early-stops on its own
        # validation slice, so a Hyperband promotion to a higher round cap
        # retrains the same model. mlr3learners already tags nrounds
        # "internal_tuning"; declaring it here with an aggregator makes the
        # inner folds' mean the number the final refit uses.
        classif.xgboost.nrounds = p_int(
          upper = 1000,
          tags = "internal_tuning",
          aggr = function(x) as.integer(mean(unlist(x)))
        ),
        classif.xgboost.eta = p_dbl(1e-2, 1, logscale = TRUE),   # below 1e-2, 1,000 rounds cannot fit a model
        classif.xgboost.max_depth = p_int(1, 20),
        classif.xgboost.colsample_bytree = p_dbl(0.1, 1),
        classif.xgboost.colsample_bylevel = p_dbl(0.1, 1),
        classif.xgboost.lambda = p_dbl(1e-3, 1e3, logscale = TRUE),
        classif.xgboost.alpha = p_dbl(1e-3, 1e3, logscale = TRUE),
        classif.xgboost.subsample = p_dbl(0.1, 1)
      ),
      stop(sprintf("No search space defined for method %s", method))
    )
  }
}

# Set the graph learner's id, validation rows, threads and stand-in before
# tuning. Called by train_methods() for each method.
# Input:  final_learner - as_learner() of build_training_graph(); method;
#         num_threads (execution.num_threads); num_jobs (this method's tuning
#         workers); learner_fallback (preprocessing.learner_fallback).
#   id <- method      - the learner_id seen later in the benchmark tables;
#                       recode_method_labels() maps it to a display name.
#   keep_results      - keep each pipeop's output after training, so step 14
#                       can report which taxa passed the filters and the
#                       class counts after the class balancing.
#   set_validate(0.2) - mlp and xgboost hold back 20 % of the rows they are
#                       trained on for early stopping (epochs / boosting
#                       rounds); taken inside each fold, so it never touches
#                       the fold's test rows.
#   set_threads       - ranger and xgboost use several cores per fit: each of
#                       the num_jobs parallel fits gets an equal share of
#                       num_threads, so they do not fight for cores.
#   set_stand_in()    - with learner_fallback, the majority-class stand-in
#                       behind the whole pipeline (TabPFN included) answers a
#                       failed fit or prediction, so one bad setting does not
#                       abort hours of tuning; every answer is recorded (see
#                       "The majority-class stand-in" below). Without it a
#                       failure stops the run.
# Output: the same learner, changed in place, ready for ti().
configure_final_learner <- function(final_learner,
                                    method,
                                    num_threads,
                                    num_jobs,
                                    learner_fallback) {
  final_learner$id <- method
  final_learner$graph$keep_results <- TRUE

  if (method %in% c("mlp", "xgboost")) {
    set_validate(final_learner, 0.2)
  }

  if (method %in% c("ranger", "xgboost")) {
    set_threads(final_learner, n = ceiling(num_threads / num_jobs))
  }

  set_stand_in(final_learner, learner_fallback)

  final_learner
}

# The tuner (the search strategy over the search space) for each learner,
# matched to its cost; the terminator (next function) says when to stop.
# Called by train_methods() for each method.
#   grid_search  - try every combination of `resolution` values per parameter
#                  (5^k settings for k parameters); exhaustive, so cheap
#                  learners only. paradox collapses TabPFN's single-value
#                  ranges to one grid point at any resolution.
#   successive_halving / hyperband - start many random settings at a low
#                  budget (few rows, few trees), keep the best 1/eta of them
#                  and raise the budget, repeat; hyperband runs several such
#                  brackets with different starting budgets. Both need the
#                  "budget" tag in the search space.
#   random_search - mlp and xgboost, whose costly knobs are not budgets in
#                  that sense (mlp_search_params(), get_learner_search_params()).
#   batch_size   - settings evaluated in parallel per batch:
#                  floor(num_threads / num_jobs), the per-worker core share.
# Input:  method, fast_tuning, num_threads, num_jobs (this method's workers).
# Output: an mlr3tuning Tuner, used as tuner$optimize(instance).
get_tuner_for_method <- function(method, fast_tuning, num_threads, num_jobs) {
  batch_size <- max(1L, floor(num_threads / num_jobs))
  # Random search proposes a batch of settings at a time and scores them as
  # one benchmark over the num_jobs workers. With the grid-search value above
  # (1 when there are as many workers as threads) the MLP's 40 settings would
  # run one after another, each using only its inner folds' worth of workers.
  # The batch is the largest divisor of 40 that is not above num_jobs; it
  # also divides 80 (see the terminator), so the tuner stops at exactly the
  # evaluation count: whole batches are always evaluated, and 18 workers with
  # a batch of 18 would run 54 settings for a limit of 40. Each setting is
  # scored on every inner fold, so a batch of 10 still keeps 18 workers busy.
  random_batch <- max(Filter(function(d) d <= max(1L, as.integer(num_jobs)), c(1L, 2L, 4L, 5L, 8L, 10L, 20L, 40L)))

  if (fast_tuning) {
    switch(
      method,
      glmnet = tnr("successive_halving", eta = 2, repetitions = 3),
      kknn = tnr("successive_halving", eta = 2, repetitions = 3),
      mlp = tnr("random_search", batch_size = random_batch),
      svm = tnr("successive_halving", eta = 2, repetitions = 3),
      tabpfn = tnr("grid_search", resolution = 3, batch_size = batch_size),
      ranger = tnr("hyperband", eta = 2, repetitions = 1),
      xgboost = tnr("random_search", batch_size = random_batch)
    )
  } else {
    switch(
      method,
      glmnet = tnr("grid_search", resolution = 5, batch_size = batch_size),
      kknn = tnr("grid_search", resolution = 5, batch_size = batch_size),
      mlp = tnr("random_search", batch_size = random_batch),
      svm = tnr("grid_search", resolution = 5, batch_size = batch_size),
      tabpfn = tnr("grid_search", resolution = 3, batch_size = batch_size),
      ranger = tnr("hyperband", eta = 2, repetitions = 3),
      xgboost = tnr("random_search", batch_size = random_batch)
    )
  }
}

# When to stop tuning, per learner. Called by train_methods() for each method.
# Input:  method; term_min (execution.term_min, minutes); fast_tuning.
#   trm("none")     - no extra limit; the tuner stops when its own schedule is
#                     done: the grid or successive-halving schedule (glmnet,
#                     kknn; tabpfn, whose grid is a single setting), Hyperband
#                     (ranger).
#   trm("evals")    - a fixed number of settings for the random searches
#                     (mlp, xgboost): random search has no schedule of its own.
#   trm("run_time") - wall-clock cap, svm only: its training time grows
#                     steeply with sample size. The only use of
#                     execution.term_min.
# Hyperband (ranger) gets no evaluation cap on purpose: it scores a whole
# bracket before it checks the terminator, so a cap smaller than the first
# bracket would stop tuning there, with every forest at the lowest budget.
# Output: a Terminator, handed to ti() in train_methods().
get_terminator_for_method <- function(method, term_min, fast_tuning = TRUE) {
  switch(
    method,
    glmnet = trm("none"),
    kknn = trm("none"),
    # random search never stops on its own: 40 settings in fast mode, 80 in
    # full mode, each scored on the inner resampling
    mlp = trm("evals", n_evals = if (fast_tuning) 40L else 80L),
    svm = trm("run_time", secs = 60 * term_min),
    tabpfn = trm("none"),
    ranger = trm("none"),
    xgboost = trm("evals", n_evals = if (fast_tuning) 40L else 80L)
  )
}

# ── glmnet's convergence warnings, counted instead of printed ────────────────
# glmnet fits a model for a whole series of penalty values (lambda), from
# strong to weak. When the fit for one of the weakest penalties does not
# settle within glmnet's iteration limit, glmnet stops the series there,
# keeps the fits for the stronger penalties, and warns:
#   from glmnet C++ code (error code -100); Convergence for 100th lambda
#   value not reached after maxit=100000 iterations; solutions for larger
#   lambdas returned
# (mlr3pipelines adds a second line: "This happened in PipeOp
# classif.glmnet's $train()"). The fit is still usable: a setting that asks
# for a weaker penalty than the last one reached gets the fit at that last
# one (glmnet's predict() never goes past the ends of the series). It is
# common when the classes can be told apart perfectly on the training rows
# (often with many taxa and few samples): with a very weak penalty the
# model's weights then grow very large and the fit settles slowly. Class
# balancing (preprocessing.smote) can make it more frequent, since its
# synthetic samples sit between real ones of the same class and so keep the
# classes apart. A tuning fits glmnet many times, so the raw warnings can
# fill the log and the report.
# The two helpers below count them instead, and print one line.

# Run a piece of fitting work, and count and silence glmnet's convergence
# warnings while it runs. Every other warning passes on unchanged.
# How: withCallingHandlers() runs `expr` with a listener for warnings. The
# listener checks each warning's text: a glmnet convergence warning is
# counted and silenced (invokeRestart("muffleWarning") tells R to drop it
# and carry on); any other warning is left alone, so R shows it as before.
# R evaluates an argument only when it is first used, so `expr` runs inside
# withCallingHandlers(), with the listener on. Fits made in parallel worker
# processes (future) work too: future raises each worker's warnings again in
# this R process when it collects the result, and the listener sees them
# there.
# Input:  expr - the fitting call, e.g. tuner$optimize(instance) or
#                learner$train(task_train) (train_methods(), step 14,
#                run_outer_evaluation()).
# Output: a list: value - what expr returned; count - how many glmnet
#         convergence warnings were silenced (0 = none). The caller hands
#         count to report_glmnet_convergence() (below).
count_glmnet_convergence_warnings <- function(expr) {
  # The count is kept in an environment, which the listener can add to (a
  # number changed inside the listener would be a copy, lost when it
  # returns).
  counter <- new.env(parent = emptyenv())
  counter$count <- 0L
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      # The text of the warning as one string (mlr3 can give a message of
      # several pieces). Both fixed parts of glmnet's text must be there,
      # so no other warning is taken for this one.
      text <- paste(conditionMessage(w), collapse = "\n")
      from_glmnet <- grepl("from glmnet", text, fixed = TRUE)
      stopped_early <- grepl("solutions for larger lambdas returned", text, fixed = TRUE)
      if (from_glmnet && stopped_early) {
        counter$count <- counter$count + 1L
        invokeRestart("muffleWarning")
      }
    }
  )
  list(value = value, count = counter$count)
}

# Print the one line that stands for the counted glmnet convergence warnings
# of one method at one place (nothing when there were none).
# Input:  method - the learner's short name ("glmnet");
#         where  - which fits were counted, e.g. "tuning and refit",
#                  "outer fold 2, tuning and refit" (stand_in_label()),
#                  "refit" (tuning reused from disk), "final model",
#                  "outer folds, refit";
#         count  - from count_glmnet_convergence_warnings().
# Output: the line printed (report_note(): into the report and the log), or
#         NULL when count is 0.
# The line says "usually harmless", not "harmless": the scores are those of
# the fits glmnet really made, but the penalty (s) a tuning picked, as shown
# in the tuning archive and the best settings, can be weaker than the one the
# model really uses, and nothing here checks how early the series stopped.
report_glmnet_convergence <- function(method, where, count) {
  if (count == 0) {
    return(invisible(NULL))
  }
  fits_text <- count_text(count, "fit", "fits")   # "1 fit" or "12 fits"
  report_note(sprintf(
    "%s, %s: in %s glmnet stopped before the weakest penalty values (lambda), because the fit did not converge there. glmnet keeps the fits for the stronger penalties, and a setting with a weaker penalty uses the weakest one reached, so a tuned penalty can be weaker than the one the model uses. This is usually harmless; glmnet's warnings for these fits are not printed.",
    method, where, fits_text
  ))
}

# ── One random stream per learner ────────────────────────────────────────────
# Tuning and fitting draw random numbers: the inner folds, the settings a
# tuner tries, the trees of a forest, the synthetic samples of SMOTE, the 20 %
# of rows mlp and xgboost hold back to decide when to stop.
# Each stage that tunes several learners (the final models, and every outer
# fold) starts from a stage seed: seed + 200 for the final models, seed +
# 1000 x i for outer fold i. If its learners then drew from that one stream
# in turn, a learner's results would depend on what the learners before it
# had drawn, and on which finished learners a rerun skipped. So every learner
# restarts the generator from its own seed before each of its two random
# parts:
#   "tune"  - building the inner folds, the settings tried, the fits scored;
#   "refit" - the final fit of the chosen setting on all training rows. Its
#             own seed means the refit is the same model whether the tuning
#             ran in this run or was read back from disk.
# learner seed = stage seed + 10 x the learner's number below (+ 1 for the
# refit). The number belongs to the learner's NAME, not to its place in
# methods.pick, so adding, removing or reordering learners leaves the others'
# results unchanged. Never renumber a learner (that changes its results); a
# new learner gets the next free number. The learner seeds of one stage
# (stage + 10 ... stage + 81) never reach another stage's.
learner_seed_numbers <- c(
  glmnet  = 1L,
  kknn    = 2L,
  mlp     = 3L,
  ranger  = 4L,
  svm     = 5L,
  tabpfn  = 6L,
  xgboost = 7L,
  # mlr3's dummy model: it ignores the taxa and answers with the class
  # proportions of its training samples. methods.pick does not offer it; the
  # unit tests use it as a fast test learner, so it needs a number too.
  featureless = 8L
)

# The seed of one learner's tuning or refit within a stage.
# Input:  step_seed - the stage seed (seed + 200, or seed + 1000 x fold);
#         method    - the learner's short name ("ranger");
#         purpose   - "tune" or "refit".
# Output: one integer seed; an error for a learner without a number in
#   learner_seed_numbers. Used by set_learner_seed().
learner_seed <- function(step_seed, method, purpose = c("tune", "refit")) {
  purpose <- match.arg(purpose)
  if (!method %in% names(learner_seed_numbers)) {
    stop(sprintf("learner_seed(): no seed number for learner '%s'. Add it to learner_seed_numbers (R/tabflux_training_helpers.R) with the next free number.", method), call. = FALSE)
  }
  refit_offset <- if (purpose == "refit") 1L else 0L
  as.integer(step_seed) + 10L * learner_seed_numbers[[method]] + refit_offset
}

# Restart the random number generator at one learner's seed. The generator
# kind is fixed as well as the seed: set.seed() alone keeps whatever kind a
# package may have switched to, and the same seed in another kind gives other
# numbers. Called right before the first random draw of the learner's tuning
# or refit: in train_methods(), in the fold loop (run_outer_evaluation(),
# R/tabflux_evaluation_helpers.R), and where steps 14, 15 and 19 refit a
# final model.
set_learner_seed <- function(step_seed, method, purpose = c("tune", "refit")) {
  set.seed(learner_seed(step_seed, method, purpose),
           kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
}

# Can a saved TabPFN model be reused, or must train_methods() fit it again?
# Why: a tabpfn_tuned_learner.rds saved by TabFlux 1.6.0 or earlier carries,
#   inside the pipeline, a majority-class stand-in (classif.featureless, which
#   ignores the taxa) as TabPFN's fallback, which answered when a TabPFN fit
#   failed, whatever learner_fallback said. Every later fit of such a model
#   (the final refit in step 14, an outer fold resumed by
#   run_outer_evaluation()) would let it answer again, without a word.
#   Models saved by this version carry LearnerClassifNoStandIn (above), which
#   never answers; the stand-in of learner_fallback sits behind the whole
#   pipeline, where its answers are recorded, and every step that refits a
#   saved model sets it from the current run's setting (set_stand_in()). A
#   file that cannot be read (e.g. damaged by a power cut; a run stopped
#   while saving leaves no file cut short, see write_complete_file()) is not
#   reused either.
# Input:  learner_file - path of a saved <method>_tuned_learner.rds;
#         method       - the learner's short name ("tabpfn").
# Output: TRUE if train_methods() may reuse the file; FALSE, with a printed
#   reason naming the file relative to the run folder
#   (run_folder_file_label()), for a TabPFN model that is old or cannot be
#   read: train_methods() then refits TabPFN from its saved tuning and
#   overwrites the file. Any other learner: TRUE, without reading the file
#   (its stand-in, if any, sits behind the whole pipeline and is set again
#   before every refit).
saved_learner_is_current <- function(learner_file, method) {
  if (method != "tabpfn") return(TRUE)

  file_label <- run_folder_file_label(learner_file)
  saved <- tryCatch(readRDS(learner_file), error = function(e) NULL)
  if (is.null(saved)) {
    cat(" The saved TabPFN model cannot be read; TabPFN is fitted again:", file_label, "\n")
    return(FALSE)
  }

  # base_learner() is the learner at the end of the preprocessing graph, here
  # TabPFN; its fallback is the model mlr3 would let answer in its place.
  fallback <- tryCatch(saved$base_learner()$fallback, error = function(e) NULL)
  if (!inherits(fallback, "LearnerClassifNoStandIn")) {
    cat(" The saved TabPFN model is from TabFlux 1.6.0 or earlier, with a stand-in inside the pipeline that could answer for it unrecorded; TabPFN is fitted again:",
        file_label, "\n")
    return(FALSE)
  }
  TRUE
}

# How a printed line names a file of the run folder: by its path from the run
# folder, so the report shows no full path of the machine it ran on. A file in
# an outer fold's folder (nested runs) keeps that folder in front,
# "outer_fold_03/tabpfn_tuned_learner.rds"; a file in the run folder itself is
# named by its file name, "tabpfn_tuned_learner.rds". The same folder test as
# stand_in_label() below.
# Input:  file - the file's full path. Output: a string. Used by
#   saved_learner_is_current(), check_saved_inner_folds() and
#   check_saved_tuning_data() (R/tabflux_evaluation_helpers.R).
run_folder_file_label <- function(file) {
  folder <- basename(dirname(file))
  if (grepl("^outer_fold_[0-9]+$", folder)) {
    return(file.path(folder, basename(file)))
  }
  basename(file)
}

# ── The majority-class stand-in (preprocessing.learner_fallback) ─────────────
# With preprocessing.learner_fallback on, every learner, TabPFN included, has
# a stand-in behind its whole pipeline (the preprocessing steps and the
# learner): mlr3's classif.featureless, which ignores the taxa and gives every
# sample the class frequencies of the samples it was fitted on. Its label is
# therefore the majority class; with evaluation.prior_correction on (the
# default) every class ties after the correction, and the label is the first
# class (for a two-class target, the positive class). When a fit or a
# prediction of the learner fails, mlr3 lets the stand-in answer instead, and
# the run carries on. Its answers say nothing about the taxa (balanced
# accuracy 0.5 on any two-class problem, while plain accuracy can still look
# good on unbalanced data), so the functions in this section record every
# answer:
#   - a warning in the console and in the report, when it happens;
#   - a row in stand_in.csv, in the folder its result is saved in: the run
#     folder for the tuning, the final models, the test sets and the feature
#     importance; outer_fold_NN/ for a fold's tuning (nested folds) and its
#     predictions. A fold's file has a row for every learner's predictions,
#     "none" when the stand-in did not answer, so that a resumed run, which
#     reads a fold's saved predictions back, can tell "checked, no answer"
#     from "never checked";
#   - metrics/stand_in_log.csv: the answers of all those files in one table
#     (gather_stand_in_log(), called by steps 14, 15, 18 and 19);
#   - per outer fold, the column stand_in of metrics/fold_metrics.csv (step
#     14), and per method the column stand_in_folds of
#     metrics/benchmark_metrics.csv (step 17).
# With learner_fallback off the stand-in never answers: the first failed fit
# or prediction stops the run. The checks still run, so every run writes the
# same files and columns; they can find answers only in results that an
# earlier run into the same folder saved with the setting on (a saved
# tuning, a fold's saved predictions), which are reused and reported again.
#
# How an answer is found: mlr3 keeps a log in every fitted learner
# (learner$state$log, one row per message: its stage, "train" or "predict";
# its class, "output", "warning" or "error"; the message itself in the column
# condition). Every answer of the stand-in adds a row of its own
# (stand_in_log_messages below). A fit starts a new log, and each prediction
# adds to it. The final models of step 14 are the same R objects in steps 15,
# 18 and 19, so their logs keep growing: each check reads only the rows
# written since a row count taken just before (log_rows()). The feature
# importance (step 19) can predict in worker processes, with copies of the
# model whose logs stay there; its prediction function sends the rows of each
# answer back (build_predict_probabilities(), R/tabflux_prediction_helpers.R).
# The message texts are mlr3's (version 1.8, the one in the container image)
# and could change in another version; tests/test_training_helpers.R checks
# them.

# The two log messages that mark an answer of the stand-in (also handed to
# the prediction function of step 19, R/tabflux_prediction_helpers.R):
#   all     - it answered for every sample of a prediction, because the fit
#             had failed (an "error" row of the "train" stage, earlier in the
#             log) or the prediction failed (an "error" row of the "predict"
#             stage);
#   missing - it answered for the samples the learner returned without
#             probabilities (NaN), with no error. That can be some of the
#             samples or all of them: mlr3 writes the same message either way
#             and does not say how many, so the records do not claim either.
stand_in_log_messages <- c(
  all     = "Using fallback learner for predictions",
  missing = "Using fallback learner to impute predictions"
)

# The stand-in: mlr3's featureless learner, with probabilities like every
# learner in TabFlux. Used by set_stand_in() below.
stand_in_learner <- function() {
  mlr3::lrn("classif.featureless", predict_type = "prob")
}

# Put the stand-in behind a learner's whole pipeline, or take it away.
# Input:  learner          - a pipeline learner (a GraphLearner: the
#                            preprocessing steps and the learner, from
#                            build_training_graph() and as_learner()), new or
#                            read back from a saved .rds file;
#         learner_fallback - the config setting, TRUE or FALSE.
#   TRUE  - mlr3 runs every fit and prediction of the pipeline inside a safety
#           net (its "encapsulation") that catches an error, logs it and lets
#           the stand-in answer. The net is "evaluate": the pipeline runs in
#           this R session, or in the parallel worker that runs it, and the
#           net catches any R error raised there, also the one that
#           prepare_method_learner() raises for any TabPFN failure (TabPFN
#           itself runs in a separate R process of its own). Not "callr" (a
#           new R process per fit and prediction): there mlr3 loads, for a
#           prediction, only the packages the pipeline names, not
#           mlr3fselect, whose column role "always_included" every task
#           carries (step 02), so the robustify and colapply steps that start
#           nearly every pipeline of step 10 would fail at every prediction.
#           A parallel worker loads mlr_reflections$loaded_packages
#           (mlr3fselect, and mlr3fairness with dataset.pta:
#           add_mlr3_worker_package()), so it knows those roles. "evaluate"
#           cannot catch a crash in a learner's compiled code (C, C++,
#           Fortran), which raises no R error: that ends the run, as it does
#           with learner_fallback off.
#   FALSE - no net and no stand-in: an error stops the run.
# A saved model keeps the net it was saved with, so every step that reads a
# model back from a file calls this function before fitting it again: the
# setting of the current run decides, not that of the run that saved it.
# Output: the same learner, changed in place (R6, see the top of this file),
#   returned invisibly. Fit it (again) before it predicts.
set_stand_in <- function(learner, learner_fallback) {
  if (isTRUE(learner_fallback)) {
    learner$encapsulate("evaluate", fallback = stand_in_learner())
  } else {
    learner$encapsulate("none")
  }
  invisible(learner)
}

# Number of rows in a learner's log so far (0 before its first fit). Taken
# just before a prediction, it marks where the rows of that prediction start.
# Used by steps 15 and 18 and run_outer_evaluation() before they predict.
log_rows <- function(learner) {
  log <- learner$state$log
  if (is.null(log)) 0L else nrow(log)
}

# The message of each row of a learner's log, one string per row. A warning
# can carry a message of several strings (mlr3misc's warningf() with several
# values); joined with line breaks, such a row cannot break the checks below,
# which expect one string per row. condition_text()
# (R/tabflux_runner_helpers.R) does the same for the step runner.
# Input: the column `condition` of a learner's log (a list of conditions).
# Output: a character vector, one string per row.
log_messages <- function(conditions) {
  vapply(conditions, function(condition) paste(conditionMessage(condition), collapse = "\n"),
         character(1))
}

# A failure message, shortened for a warning or a table cell. mlr3 and the
# preprocessing graph frame a learner's error with symbols, line breaks, the
# name of the error class and the name of the failed graph step; those go,
# the learner's own words stay. A full stop at the end goes too, because the
# warnings put one after the message. At most 300 characters; a longer
# message is cut and ends with " [...]".
# Input: a condition (an error, as kept in the log, or one caught by a
# tryCatch()). Output: one string. Also used by run_outer_evaluation().
short_failure_message <- function(condition) {
  text <- paste(conditionMessage(condition), collapse = "\n")   # one string (see log_messages())
  text <- gsub("This happened in PipeOp .*$", " ", text)    # the graph step
  text <- gsub("→ Class: [A-Za-z0-9_]+", " ", text)     # "-> Class: Mlr3ErrorLearnerTrain"
  text <- gsub("[^[:print:]]|✖", " ", text)             # line breaks, the cross symbol
  text <- trimws(gsub("[[:space:]]+", " ", text))
  text <- sub("[.]+$", "", text)                             # the full stop at the end
  if (nchar(text) > 300) text <- paste0(substr(text, 1, 294), " [...]")
  text
}

# Did the stand-in answer, in the log rows written after row `since`?
# Input:  log   - a learner's log (learner$state$log), or NULL for none;
#         since - the number of rows before the predictions to check
#                 (log_rows(), taken just before them); 0 = the whole log.
# Output: NULL if the stand-in did not answer; otherwise a list:
#         samples - "all" (it answered for every sample of a prediction) or
#                   "missing" (for the samples the learner returned without
#                   probabilities: some or all, see stand_in_log_messages);
#         cause   - why, in words: "the fit failed: <the learner's error>"
#                   (a failed fit counts also when its row lies before
#                   `since`: the stand-in then answers every later
#                   prediction), else "the prediction failed: <error>", else
#                   that samples came back without probabilities.
stand_in_answer_in_log <- function(log, since = 0L) {
  if (is.null(log) || nrow(log) <= since) return(NULL)
  new_rows <- log[seq.int(since + 1L, nrow(log)), ]
  new_messages <- log_messages(new_rows$condition)
  answered_all <- any(startsWith(new_messages, stand_in_log_messages[["all"]]))
  answered_missing <- any(startsWith(new_messages, stand_in_log_messages[["missing"]]))
  if (!answered_all && !answered_missing) return(NULL)

  fit_errors <- log$condition[log$stage == "train" & log$class == "error"]
  new_errors <- new_rows$condition[new_rows$class == "error"]
  cause <- if (length(fit_errors) > 0) {
    paste("the fit failed:", short_failure_message(fit_errors[[1]]))
  } else if (length(new_errors) > 0) {
    paste("the prediction failed:", short_failure_message(new_errors[[1]]))
  } else {
    "the learner returned samples without probabilities"
  }
  list(samples = if (answered_all) "all" else "missing", cause = cause)
}

# The same, for a learner: the rows of its log after row `since`.
stand_in_answer <- function(learner, since = 0L) {
  stand_in_answer_in_log(learner$state$log, since)
}

# How many predictions did the stand-in answer, in the log rows written after
# row `since`? Each answered prediction adds one row (stand_in_log_messages).
# Used for the feature importance (step 19), which makes many predictions with
# one model.
# Input: log   - a learner's log, or the rows sent back from wherever the
#                predictions of the feature importance ran, the worker
#                processes included (collect_stand_in_rows(),
#                R/tabflux_prediction_helpers.R); NULL for none;
#        since - log_rows(), taken before the predictions; 0 = the whole log.
# Output: a count, 0 when the stand-in did not answer.
stand_in_calls_in_log <- function(log, since = 0L) {
  if (is.null(log) || nrow(log) <= since) return(0L)
  new_rows <- log[seq.int(since + 1L, nrow(log)), ]
  new_messages <- log_messages(new_rows$condition)
  sum(startsWith(new_messages, stand_in_log_messages[["all"]]) |
        startsWith(new_messages, stand_in_log_messages[["missing"]]))
}

# The same, for a learner: the rows of its log after row `since`.
stand_in_calls <- function(learner, since = 0L) {
  stand_in_calls_in_log(learner$state$log, since)
}

# Did the learner's last fit fail, so that the stand-in answers every
# prediction it makes? mlr3 then keeps no model of the learner
# (learner$model is NULL), only the stand-in's. Never TRUE without the
# stand-in: there, a failed fit stops the run.
# Input: a learner after $train(). Output: TRUE or FALSE.
fit_failed <- function(learner) {
  log <- learner$state$log
  !is.null(log) && any(log$stage == "train" & log$class == "error")
}

# The error of the failed fit, shortened (short_failure_message()). Call it
# only when fit_failed() is TRUE.
fit_failure_message <- function(learner) {
  log <- learner$state$log
  fit_errors <- log$condition[log$stage == "train" & log$class == "error"]
  short_failure_message(fit_errors[[1]])
}

# What the stand-in answered for, in words, for the record and the warning:
# "all 24 samples", or "the samples returned without probabilities (some or
# all of the 24)".
# Input: samples - "all" or "missing" (stand_in_answer()); n - samples
#        predicted.
answered_samples_text <- function(samples, n) {
  if (samples == "all") {
    sprintf("all %d samples", n)
  } else {
    sprintf("the samples returned without probabilities (some or all of the %d)", n)
  }
}

# How a warning names a result saved in `dir`: an outer fold's folder
# (outer_fold_02/, nested folds and fold predictions) puts the fold in front,
# "outer fold 2, tuning"; the run folder gives just `where`, "tuning". The
# same names as gather_stand_in_log() gives the rows of a fold.
# Input: dir - the folder of the record; where - the result. Output: a string.
stand_in_label <- function(dir, where) {
  folder <- basename(dir)
  if (!grepl("^outer_fold_[0-9]+$", folder)) return(where)
  paste0(sub("^outer_fold_0*", "outer fold ", folder), ", ", where)
}

# "1 evaluation" or "3 evaluations": a count with its noun, for the warnings.
count_text <- function(n, one, many) {
  sprintf("%d %s", n, if (n == 1) one else many)
}

# The common end of every stand-in warning: what the answers are worth, and
# where they are all listed.
stand_in_warning_end <- "The stand-in ignores the taxa: scores made from its answers are not the learner's. All its answers are listed in metrics/stand_in_log.csv."

# How many fits during a tuning did the stand-in answer for?
# Counted in fits, not evaluations: each evaluation (one row of the tuning
# archive: a setting scored once) fits and predicts the learner once per
# inner fold. (Hyperband and successive halving evaluate a promising setting
# again at a higher budget, as a row of its own.) The archive keeps every
# evaluation's resampling result with the log of each fit, also when the
# models are not kept (store_models = FALSE) and in a tuning read back from
# its .rds file; $learners gives one learner per inner fold with that fit's
# log. The archive's own `errors` column is no substitute: it counts errors
# in fits and predictions, but not the samples a learner returned without
# probabilities, which raise no error.
# A tuning made without the stand-in (learner_fallback false) is not read:
# no fit can have been answered for, so only the counts are worked out.
# Input:  instance - a tuning instance after the tuner ran (ti()), fresh or
#                    read back.
# Output: list(n_answered   = fits the stand-in answered for, for all their
#                              samples or for those without probabilities;
#              n_fits        = all fits;
#              n_evaluations = rows of the archive;
#              n_folds       = inner folds per evaluation;
#              cause         = the first answered fit's cause, or NULL).
tuning_stand_in_fits <- function(instance) {
  n_evaluations <- nrow(instance$archive$data)
  n_folds <- instance$objective$resampling$iters

  # Shortcut: a tuning whose learner had no stand-in attached (learner_fallback
  # false when it was tuned) cannot hold a stand-in answer, so the counts are
  # known without looking. Reading each fit's log means mlr3 rebuilds every
  # inner-fold learner (tens of milliseconds each), which on a rerun into a
  # finished run folder costs seconds to tens of seconds per learner for
  # nothing. The check follows the learner saved in the tuning, not the
  # current config: a tuning made with the stand-in and read back in a run
  # with learner_fallback false still gets the full count below.
  if (is.null(instance$objective$learner$fallback)) {
    return(list(n_answered = 0L, n_fits = n_evaluations * n_folds,
                n_evaluations = n_evaluations, n_folds = n_folds, cause = NULL))
  }

  evaluations <- instance$archive$benchmark_result$resample_results$resample_result
  n_fits <- 0L
  answers <- list()
  # One evaluation at a time, so that only one evaluation's learners are in
  # memory at once.
  for (evaluation in evaluations) {
    for (fitted in evaluation$learners) {
      n_fits <- n_fits + 1L
      answer <- stand_in_answer(fitted)
      if (!is.null(answer)) answers[[length(answers) + 1L]] <- answer
    }
  }
  list(
    n_answered = length(answers),
    n_fits = n_fits,
    n_evaluations = n_evaluations,
    n_folds = n_folds,
    cause = if (length(answers) > 0) answers[[1]]$cause else NULL
  )
}

# The warning text for stand-in answers during a tuning. A setting whose fits
# the stand-in answered for is scored on its answers, which can make a weak
# or broken setting look like a chance-level one, so the warning says so.
# A tuning of one fit only (TabPFN's single setting, fitted once on the
# training samples) gets a short form: there is no setting to compare.
# Input:  method - the learner's short name;
#         fits   - the list from tuning_stand_in_fits();
#         label  - how the warning names the tuning: "tuning", or "outer fold
#                  2, tuning" for a nested fold's (stand_in_label()).
# Output: one string, or NULL when the stand-in answered for no fit.
#         report_tuning_stand_in() passes it to report_warning().
tuning_stand_in_message <- function(method, fits, label = "tuning") {
  if (fits$n_answered == 0) return(NULL)
  if (fits$n_fits == 1) {
    return(sprintf("%s, %s: the majority-class stand-in answered for the only fit of the tuning, because %s. %s",
                   method, label, fits$cause, stand_in_warning_end))
  }
  sprintf("%s, %s: the majority-class stand-in answered for %d of %d fits (%s, each fitted on %s); the first time because %s. Settings were scored on its answers for those fits. %s",
          method, label, fits$n_answered, fits$n_fits,
          count_text(fits$n_evaluations, "evaluation", "evaluations"),
          count_text(fits$n_folds, "inner fold", "inner folds"),
          fits$cause, stand_in_warning_end)
}

# An empty record, the columns of stand_in.csv and metrics/stand_in_log.csv:
#   method   - the learner's short name;
#   where    - which result: "tuning", "final model", "test part" (the
#              held-out samples of an outer fold), "test set", "external test
#              set" or "importance"; gather_stand_in_log() puts "outer fold
#              <i>, " in front of the rows of a fold;
#   answered - what the stand-in answered for ("6 of 12 fits", "all 24
#              samples", ...), or "none" in a fold's row for a test part the
#              stand-in did not answer for (only in outer_fold_NN/; left out
#              of metrics/stand_in_log.csv);
#   cause    - why (stand_in_answer()$cause).
empty_stand_in_record <- function() {
  data.frame(method = character(), where = character(),
             answered = character(), cause = character())
}

# Start the record of a folder afresh: stand_in.csv with its header only.
# Step 13 calls it for the run folder before anything is fitted, because every
# result recorded there is checked again in every run (tuning also when it is
# read back). The folds' files are never started afresh: a resumed run reads
# the saved predictions of a finished fold back, and with them their record.
# Input: the folder. Output: nothing; the file is written, under a temporary
# name first (write_complete_file(), R/tabflux_config_helpers.R).
start_stand_in_record <- function(dir) {
  write_complete_file(utils::write.csv, empty_stand_in_record(), file.path(dir, "stand_in.csv"), row.names = FALSE)
  invisible(NULL)
}

# Keep the record of one result: the row of `method` and `where` in
# <dir>/stand_in.csv is replaced by the new answer, or removed when the
# stand-in did not answer this time (answered = NULL). The file is always
# written, with its header only when no row is left: a fold folder without the
# file has predictions from before these records existed (see
# saved_fold_stand_in(), R/tabflux_evaluation_helpers.R).
# Input:  dir      - the folder the result is saved in: the run folder, or an
#                    outer fold's folder (outer_fold_NN/);
#         method   - the learner;
#         where    - which result (see empty_stand_in_record());
#         answered - NULL, what the stand-in answered for, in words, or "none"
#                    (a fold's test part it did not answer for);
#         cause    - why ("" with "none").
# Output: nothing; the file is written. gather_stand_in_log() reads it.
record_stand_in <- function(dir, method, where, answered = NULL, cause = "") {
  file <- file.path(dir, "stand_in.csv")
  rows <- if (file.exists(file)) utils::read.csv(file, colClasses = "character") else empty_stand_in_record()
  rows <- rows[!(rows$method == method & rows$where == where), , drop = FALSE]
  if (!is.null(answered)) {
    rows <- rbind(rows, data.frame(method = method, where = where, answered = answered, cause = cause))
  }
  # The record is updated by reading the whole file (above), changing its rows
  # and writing the whole file again, never by adding lines to its end.
  # write_complete_file() (R/tabflux_config_helpers.R) writes it under a
  # temporary name and renames it once complete, so a run stopped here leaves
  # the earlier record, complete, and not a file cut short that the rerun
  # cannot read ("no lines available in input").
  write_complete_file(utils::write.csv, rows, file, row.names = FALSE)
  invisible(NULL)
}

# After one or more predictions of a learner: if the stand-in answered, warn
# and record it; if not, clear an older record of the same result, or, with
# record_none, record "none". Called by steps 15 and 18 and, for each outer
# fold, by run_outer_evaluation().
# Input:  learner     - the learner that predicted;
#         since       - log_rows(learner), taken just before the predictions;
#         method      - its short name;
#         where       - which result, as recorded: "test part" (an outer
#                       fold), "test set" or "external test set";
#         n_samples   - how many samples were predicted;
#         dir         - the folder of the record (record_stand_in());
#         label       - how the warning names the result: stand_in_label(),
#                       e.g. "outer fold 2, test part" for a fold's folder;
#         record_none - TRUE for a fold's test part: a row "none" when the
#                       stand-in did not answer, so that a resumed run can
#                       tell a checked prediction from an unchecked one
#                       (saved_fold_stand_in(), evaluation helpers).
# Output: NULL when the stand-in did not answer, else the list from
#         stand_in_answer() (samples "all" or "missing", and the cause),
#         invisibly.
report_stand_in_answer <- function(learner, since, method, where, n_samples, dir,
                                   label = stand_in_label(dir, where), record_none = FALSE) {
  answer <- stand_in_answer(learner, since)
  if (is.null(answer)) {
    record_stand_in(dir, method, where, answered = if (record_none) "none" else NULL)
  } else {
    answered <- answered_samples_text(answer$samples, n_samples)
    report_warning(sprintf("%s, %s: the majority-class stand-in answered for %s, because %s. %s",
                           method, label, answered, answer$cause, stand_in_warning_end), call. = FALSE)
    record_stand_in(dir, method, where, answered, answer$cause)
  }
  invisible(answer)
}

# After a learner's final fit (step 14, the models every later step uses): if
# the fit failed, the stand-in answers every prediction of this model, so warn
# and record it ("final model"); if not, clear an older record.
# Input:  learner - the learner after $train(); method - its short name;
#         dir     - the run folder.
# Output: TRUE if the fit failed, FALSE if not.
report_final_model_stand_in <- function(learner, method, dir) {
  if (!fit_failed(learner)) {
    record_stand_in(dir, method, "final model", answered = NULL)
    return(FALSE)
  }
  cause <- paste("the fit failed:", fit_failure_message(learner))
  report_warning(sprintf("%s, final model: %s. The majority-class stand-in answers every prediction of this model, on the test sets too, and step 19 computes no feature importance for it. %s",
                         method, cause, stand_in_warning_end), call. = FALSE)
  record_stand_in(dir, method, "final model", "every prediction of the model", cause)
  TRUE
}

# The model step 19 is to explain is the stand-in (its fit failed): its
# answers ignore the taxa, so no feature importance is computed. Warn and
# record it ("importance").
# Input:  learner - the model to explain, after its fit; method - its name;
#         dir     - the run folder.
# Output: nothing.
report_importance_skip <- function(learner, method, dir) {
  cause <- paste("the fit failed:", fit_failure_message(learner))
  report_warning(sprintf("%s, importance: not computed, because the model to explain is the majority-class stand-in (%s). The stand-in ignores the taxa, so there is nothing to explain. %s",
                         method, cause, stand_in_warning_end), call. = FALSE)
  record_stand_in(dir, method, "importance", "every prediction; importance not computed", cause)
  invisible(NULL)
}

# After the feature importance's predictions (step 19): did the stand-in
# answer some of them? If so, warn and record it ("importance"); if not,
# clear an older record.
# Input:  log    - the log rows to check, shaped like a learner's log: step
#                  19 passes, for permutation importance and for SHAP, which
#                  can predict in worker processes, the rows sent back from
#                  wherever a prediction ran (collect_stand_in_rows(),
#                  R/tabflux_prediction_helpers.R); a learner's own log
#                  (learner$state$log) works too;
#         since  - how many rows of `log` came before these predictions:
#                  0 for rows sent back (they are all new), or
#                  log_rows(learner), taken before the first prediction, for
#                  a learner's own log;
#         method - the model's name; dir - the run folder;
#         what   - "permutation importance" or "SHAP", for the warning.
# Output: the number of predictions the stand-in answered (0 = none).
report_importance_stand_in <- function(log, since, method, dir, what) {
  n_answered <- stand_in_calls_in_log(log, since)
  if (n_answered == 0) {
    record_stand_in(dir, method, "importance", answered = NULL)
  } else {
    answer <- stand_in_answer_in_log(log, since)
    report_warning(sprintf("%s, importance: the majority-class stand-in answered %d of the model's predictions for the %s, because %s. The importance values are partly the stand-in's. %s",
                           method, n_answered, what, answer$cause, stand_in_warning_end), call. = FALSE)
    record_stand_in(dir, method, "importance", sprintf("%d predictions (%s)", n_answered, what), answer$cause)
  }
  n_answered
}

# Check a tuning run for answers of the stand-in: warn and record them, or
# clear an older record ("tuning"). train_methods() calls it right after
# tuning and also when it reads a saved tuning back, so a resumed run reports
# the answers again.
# Input:  method - the learner; instance - the tuning instance;
#         dir    - where the tuning is saved: the run folder, or an outer
#                  fold's folder (nested folds), whose warning then names the
#                  fold (stand_in_label()).
# Output: nothing.
report_tuning_stand_in <- function(method, instance, dir) {
  fits <- tuning_stand_in_fits(instance)
  msg <- tuning_stand_in_message(method, fits, label = stand_in_label(dir, "tuning"))
  if (is.null(msg)) {
    record_stand_in(dir, method, "tuning", answered = NULL)
  } else {
    report_warning(msg, call. = FALSE)
    record_stand_in(dir, method, "tuning", sprintf("%d of %d fits", fits$n_answered, fits$n_fits), fits$cause)
  }
  invisible(NULL)
}

# Every answer of the stand-in in a run folder, in one table, written to
# metrics/stand_in_log.csv: the rows of stand_in.csv in the run folder, then
# those of each outer fold, whose `where` gets the fold's name in front
# ("outer fold 3, test part"). A fold's rows "none" (checked, no answer) are
# left out: the log lists answers only. Only methods of this run
# (methods.pick) are kept, so a method dropped from the config leaves no old
# rows behind. Steps 14, 15, 18 and 19 call it after their own records, so the
# file is complete up to the step that ran last.
# Input:  save_dir (the run folder), metrics_dir (its metrics/ folder), the
#         names of the methods in the run.
# Output: the table (data.frame: method, where, answered, cause), returned
#         invisibly. The file is written also when the table is empty, with
#         its header only: then no answer of the stand-in is behind any result
#         of the run folder.
gather_stand_in_log <- function(save_dir, metrics_dir, method_names) {
  read_rows <- function(dir) {
    file <- file.path(dir, "stand_in.csv")
    if (!file.exists(file)) return(NULL)
    rows <- utils::read.csv(file, colClasses = "character")
    if (nrow(rows) > 0) rows$where <- stand_in_label(dir, rows$where)
    rows
  }
  fold_dirs <- sort(Sys.glob(file.path(save_dir, "outer_fold_*")))
  all_rows <- c(list(read_rows(save_dir), empty_stand_in_record()),
                unname(lapply(fold_dirs, read_rows)))
  log <- do.call(rbind, Filter(Negate(is.null), all_rows))
  log <- log[log$method %in% method_names & log$answered != "none", , drop = FALSE]
  rownames(log) <- NULL
  utils::write.csv(log, file.path(metrics_dir, "stand_in_log.csv"), row.names = FALSE)
  invisible(log)
}

# The Pareto front a tuning's final setting is picked from: the settings no
# other setting beats on both balanced accuracy and log-loss.
# Why only the highest budget: under Hyperband or successive halving (a search
# space with a "budget" parameter: the number of trees for ranger, the share
# of training rows for glmnet, kknn and svm under fast tuning) the archive
# keeps one row per setting per budget. A setting scored on 20 % of the rows,
# or with 125 trees, is a cheap, noisy preview; a lucky score there would
# otherwise compete with full-budget scores and could win. So the front is
# built only from the rows at the highest budget the tuner reached. That is
# not always the top of the range: the tuner may stop early (svm's time cap,
# execution.term_min), and the halving steps of the row share can end below
# 1 (e.g. at 0.8 of the rows). Hyperband scores each budget in batches of
# its own (a batch = the settings evaluated together), so picking those
# batches picks that budget.
# Input:  instance - a tuning instance after the tuner ran (ti()), fresh or
#                    read back from <method>_tuned_instance.rds.
# Output: data.frame, one row per setting on the front (the archive's
#   columns: parameter values, classif.bacc, classif.logloss, uhash, ...);
#   with no budget parameter, the front over all rows. Used by
#   train_methods() (below), which picks one row from it.
tuning_front <- function(instance) {
  # Which parameter is the budget, if any (none for random search, grid
  # search and TabPFN's single setting).
  budget_id <- character()
  if (!is.null(instance$search_space)) {
    budget_id <- instance$search_space$ids(tags = "budget")
  }
  archive_rows <- instance$archive$data
  has_budget <- length(budget_id) == 1 && !is.null(archive_rows) &&
    nrow(archive_rows) > 0 && budget_id %in% names(archive_rows)
  if (!has_budget) {
    return(as.data.frame(instance$archive$best()))
  }

  # The highest budget reached, and the batches evaluated at it.
  top_budget <- max(archive_rows[[budget_id]], na.rm = TRUE)
  at_top_budget <- !is.na(archive_rows[[budget_id]]) & archive_rows[[budget_id]] == top_budget
  top_batches <- unique(archive_rows$batch_nr[at_top_budget])
  as.data.frame(instance$archive$best(batch = top_batches))
}

# Early check of the saved tunings in the run folder, run by step 09: stop
# now if a saved tuning used other inner folds than this run would draw.
# Why: train_methods() (below) makes the same check, but only in step 13,
#   after import, preprocessing and feature selection (minutes on large
#   data), and only when it reaches that learner: a learner listed before it
#   in methods.pick and not saved yet would be tuned in full first. Every
#   input the check needs is known in step 09: steps 10 to 12 change only
#   the taxa, not the samples or the groups, so the inner resampling chosen
#   now is the one step 13 will choose.
# TabPFN's single fit on the training rows (a saved resampling "insample")
#   is skipped: whether TabPFN gets it depends on step 10's preprocessing
#   ranges, not known yet. train_methods() still checks it, as it checks
#   every saved tuning again.
# Input:  methods          - named list of the picked learners (step 02);
#         save_dir         - the run folder (step 03);
#         task_train       - the training task (step 09);
#         tab              - step 06's table (read only for its group column);
#         inner_resampling - step 09's explicit inner resampling, or NULL for
#                            evaluation.inner "auto";
#         inner_folds, inner_repeats - evaluation.inner_folds, inner_repeats.
# Output: nothing; stops with check_saved_inner_folds()'s message
#   (R/tabflux_evaluation_helpers.R) on the first saved tuning that does not
#   match. Reads files only: draws no random numbers and gives no note
#   (fit_inner_folds_to_groups(..., quiet = TRUE)). A run folder without
#   saved tunings (a fresh run) costs nothing.
check_saved_tunings_early <- function(methods, save_dir, task_train, tab, inner_resampling,
                                      inner_folds, inner_repeats) {
  training_stats <- get_training_task_stats(task_train)
  for (method in names(methods)) {
    instance_file <- file.path(save_dir, paste0(method, "_tuned_instance.rds"))
    if (!file.exists(instance_file)) next
    saved_instance <- readRDS(instance_file)
    # identical(), not "==": a saved tuning without a resampling (NULL) must
    # not stop the run with an R error here (check_saved_inner_folds()
    # leaves it alone).
    if (identical(saved_instance$objective$resampling$id, "insample")) next

    # The inner resampling this run would give the learner, as
    # train_methods() builds it.
    resampling_now <- inner_resampling_for_method(
      method = method,
      inner_resampling = inner_resampling,
      tab = tab,
      min_count = training_stats$min_count,
      inner_folds = inner_folds,
      inner_repeats = inner_repeats,
      num_obs = training_stats$num_obs
    )
    resampling_now <- fit_inner_folds_to_groups(resampling_now, task_train, method, save_dir, quiet = TRUE)
    check_saved_inner_folds(saved_instance, resampling_now, task_train, method, instance_file)
  }
  invisible(NULL)
}

# Tune each picked method, refit its chosen setting, save both, and return
# the fitted learners. Called by step 13 for the final models (task_train,
# the run folder) and by run_outer_evaluation() for each nested outer fold
# (the fold's training part, outer_fold_NN/). For each method in `methods`:
#   1. copy the base learner, apply per-method settings, wrap it in the
#      preprocessing graph and build the joint search space;
#   2. draw the inner folds (with dataset.group, never more of them than
#      task_train has groups: fit_inner_folds_to_groups(),
#      R/tabflux_evaluation_helpers.R), warn if the training part of one has
#      no sample of a class (report_inner_folds_without_class()), then tune
#      on task_train with those folds, scoring each setting by
#      train_measures (balanced accuracy, log-loss);
#   3. refit the chosen setting on ALL of task_train and save it.
# Inputs: methods (step 02) and learners (build_classification_learners(),
# step 13); task_train (step 09; only the selected taxa when step 11 ran),
# preprocessing_pipe and preproc_params (step 10), tab (step 06; read only
# for its group column), train_measures (step 06), eval_metrics / min_count /
# num_feat / num_obs (helpers above); seed, inner_resampling and
# tuning_workers: see the top of the body; the rest from the config (step 03).
# Files in save_dir, each written under a temporary name and renamed once
# complete (write_complete_file(), R/tabflux_config_helpers.R), so a stopped
# run leaves no file cut short for the rerun to stop on:
#   <method>_tuned_instance.rds - the tuning archive (every setting tried and
#                                 its scores); lets a rerun skip tuning;
#   <method>_tuned_learner.rds  - the refit model; steps 14, 15 and 19 read
#                                 it when it is not in memory;
#   stand_in.csv (row "tuning", record_stand_in()) and timings.csv.
# Also assigns <method>_tuned_learner in assign_env (for step 13 the global
# environment, where step 14 looks first). Returns learners_best: only the
# learners fitted in THIS call (methods skipped because their files exist
# are missing; step 14 rebuilds its own list).
# Resume: a rerun into the same run folder skips finished methods (the file
# checks below). A saved tuning made with other inner folds than this run
# would draw (evaluation.inner changed since), on other data or with another
# class order stops the run instead of being reused
# (check_saved_inner_folds(), check_saved_tuning_data(),
# R/tabflux_evaluation_helpers.R).
# Random numbers: with `seed` given, each method's tuning and its refit start
# from that method's own seed (set_learner_seed()), so its results do not
# depend on the other methods, on their order, or on whether finished
# methods were skipped.
train_methods <- function(methods,
                          learners,
                          preprocessing_pipe,
                          task_train,
                          tab,
                          preproc_params,
                          save_dir,
                          train_measures,
                          fast_tuning,
                          learner_fallback,
                          num_threads,
                          tuning_workers = 1L,
                          inner_folds,
                          inner_repeats,
                          term_min,
                          eval_metrics,
                          min_count,
                          num_feat,
                          num_obs,
                          assign_env = .GlobalEnv,
                          selection_rule = c("one_se", "max_bacc"),
                          inner_resampling = NULL,
                          prior_correction = FALSE,
                          seed = NULL) {
  # seed: the stage seed - seed + 200 for the final models (step 13), seed +
  # 1000 x i for outer fold i (run_outer_evaluation()). Each method's tuning
  # and refit restart the generator from a seed derived from it and the
  # method's name (learner_seed()). NULL = no restart: the methods share the
  # caller's random stream (unit tests only).
  # inner_resampling: an mlr3 Resampling used for tuning every method (config
  # evaluation.inner set explicitly; step 09). NULL = "auto": picked per
  # method by choose_tuning_resampling().
  # tuning_workers: parallel R processes for tuning the R learners (one
  # inner-fold fit per process); TabPFN always stays single-process. See the
  # "Parallel plan per method" block inside the loop. 1 = sequential.
  # selection_rule: which Pareto-front setting gets refit
  # (execution.tuning_selection); see the block after the tuning.
  selection_rule <- match.arg(selection_rule)
  # Whenever this function ends, R's parallel back end (future) goes back to
  # the sequential plan (no worker processes): after the last method, and
  # also when it stops with an error or the user interrupts it, because
  # on.exit() runs its code in every case. Each method starts its own
  # workers in the loop below ("Parallel plan per method"). The caller must
  # not inherit them, and when the steps are run by hand, a stop must not
  # leave them running in the R session (memory, cores) with that plan set
  # for whatever runs next.
  on.exit(future::plan(future::sequential), add = TRUE)
  learners_best <- list()
  timing_rows <- list()   # one row per learner: how long tuning + the refit took
  fast_tuning_enabled <- isTRUE(fast_tuning)

  # fast_tuning arrives already resolved: step 09 decides it once, from the
  # task BEFORE feature selection, so every outer fold and the final models
  # tune under the same protocol. Deciding it here would mean reading each
  # fold's post-selection feature count, which differs from fold to fold.

  for (i in seq_along(methods)) {
    start_time <- Sys.time()
    cat("\n", "##### Method: ", methods[[i]], " ######", "\n")
    cat(" Start time: ", format(start_time, "%Y-%m-%d %H:%M:%S"), "\n")

    # Deep copy so the per-method settings below never leak into the shared
    # learner list (R6 objects are references, see top of file).
    method <- names(methods)[i]
    base_learner <- learners[[method]]$clone(deep = TRUE)
    base_learner <- prepare_method_learner(
      method = method,
      base_learner = base_learner,
      eval_metrics = eval_metrics
    )

    # The inner resampling: the config's evaluation.inner, or the "auto"
    # choice for this learner (inner_resampling_for_method(), above).
    tuning_resampling <- inner_resampling_for_method(
      method = method,
      inner_resampling = inner_resampling,
      tab = tab,
      min_count = min_count,
      inner_folds = inner_folds,
      inner_repeats = inner_repeats,
      num_obs = num_obs
    )

    # This learner after step 10's preprocessing graph, wrapped as one learner
    # so the whole chain is refit inside every fold; and the learner's own
    # ranges (get_learner_search_params()).
    learner_pipe <- build_training_graph(
      method = method,
      base_learner = base_learner,
      preprocessing_pipe = preprocessing_pipe,
      fast_tuning = fast_tuning_enabled
    )
    final_learner <- as_learner(learner_pipe)

    learner_params <- get_learner_search_params(
      method = method,
      fast_tuning = fast_tuning_enabled,
      num_feat = num_feat,
      num_obs = num_obs,
      min_count = min_count
    )

    # One joint search space: step 10's preprocessing knobs (filter
    # fractions, SMOTE K) + this learner's own ranges, so e.g. the best
    # filter fraction is chosen per learner rather than once for all.
    search_space <- do.call(ps, c(preproc_params, learner_params))

    print(search_space)

    # TabPFN has no real hyperparameters: tabpfn_search_params() gives one
    # fixed setting, so the inner folds have nothing to choose between, and
    # scoring it on each of them would cost a TabPFN fit and prediction per
    # fold (each in a fresh process) for a score nothing reads.
    # The setting is scored ONCE, trained and predicted on the training rows
    # themselves (resampling "insample"). That single fit still checks that
    # TabPFN runs: if the Python side fails, the fit raises the error
    # (prepare_method_learner()) and the run stops here, before anything is
    # scored or saved; with preprocessing.learner_fallback the majority-class
    # stand-in answers instead, and the tuning warning below says so. The
    # in-sample score is never used or reported. When the preprocessing adds
    # ranges of its own (preproc_params), there are settings to compare and
    # the inner folds are used as for every other learner.
    single_setting <- method == "tabpfn" && search_space_has_one_setting(search_space)
    if (single_setting) {
      tuning_resampling <- mlr3::rsmp("insample")
      cat(" ", method, ": one fixed setting, nothing to tune; fitted once on the training rows to check that it runs.\n", sep = "")
    }

    # With dataset.group set, each inner fold holds out whole groups, and
    # task_train can keep fewer groups than the inner resampling has folds:
    # the training part of a nested outer fold lacks the groups the fold
    # holds out. The folds are then lowered to the number of groups, with a
    # note, instead of leaving a fold empty, on which mlr3 would stop the run
    # (fit_inner_folds_to_groups(), R/tabflux_evaluation_helpers.R).
    # repeated_cv left with one group per fold would repeat the same split,
    # so it becomes cv there (scored once, with a note). A
    # training part with a single group stops the run here, with a message
    # that says why. Done before a saved tuning is read or new folds are
    # drawn (below); it draws no random numbers.
    tuning_resampling <- fit_inner_folds_to_groups(tuning_resampling, task_train, method, save_dir)

    # ── Parallel plan per method ─────────────────────────────────────────
    # TabPFN must run in one R process: its Python and GPU state cannot be
    # shared with workers. That must not hold the other learners back, so
    # each method sets its own plan: the R learners get `tuning_workers` R
    # processes (future multisession, one inner-fold fit each, with
    # ceiling(num_threads / workers) ranger or xgboost threads), TabPFN stays
    # sequential. The plan goes back to sequential when this function ends
    # (on.exit() at its top), also after an error.
    method_workers <- if (method == "tabpfn") 1L else max(1L, as.integer(tuning_workers))
    if (method_workers > 1) {
      future::plan(future::multisession, workers = method_workers)
    } else {
      future::plan(future::sequential)
    }
    cat(" Parallel workers for", method, ":", method_workers, "\n")

    # Set the learner's id, the 20 % of rows mlp and xgboost hold back for
    # early stopping, the threads per ranger or xgboost fit (num_threads
    # shared among the method_workers above) and, with learner_fallback,
    # the majority-class stand-in (configure_final_learner(), above).
    final_learner <- configure_final_learner(
      final_learner = final_learner,
      method = method,
      num_threads = num_threads,
      num_jobs = method_workers,
      learner_fallback = learner_fallback
    )

    # How this learner's settings are searched (tuner) and when the search
    # stops (terminator); then the files its tuning and its refit are saved to.
    tuner <- get_tuner_for_method(
      method = method,
      fast_tuning = fast_tuning_enabled,
      num_threads = num_threads,
      num_jobs = method_workers
    )
    terminator <- get_terminator_for_method(
      method = method,
      term_min = term_min,
      fast_tuning = fast_tuning_enabled
    )

    instance_file <- file.path(save_dir, paste0(method, "_tuned_instance.rds"))
    learner_file <- file.path(save_dir, paste0(method, "_tuned_learner.rds"))

    # glmnet's convergence warnings of this method's tuning and refit, added
    # up below and printed as one line after the refit
    # (report_glmnet_convergence(), above). Stays 0 for the other learners.
    glmnet_convergence_count <- 0L
    # Whether the tuning ran in this call. It stays FALSE when a saved tuning
    # is reused (below) and only the refit runs; the glmnet line then says
    # "refit" instead of "tuning and refit".
    tuning_ran_here <- FALSE

    # Reuse a tuning already on disk instead of starting over. Three cases:
    #   finished archive + fitted learner present -> nothing to do, `next`
    #     (the model is not loaded here; step 14 reads the .rds itself). Only
    #     a saved TabPFN model is read, to check it
    #     (saved_learner_is_current(), above): one from TabFlux 1.6.0 or
    #     earlier, or one that cannot be read, is treated as missing, as in
    #     the next case;
    #   archive present, learner missing -> skip tuning, refit the best setting
    #     from the saved archive below (no new tuning happens). This branch
    #     also catches an archive whose tuning did NOT finish (e.g. a crash
    #     mid-tuning): the best setting found so far is refit as if tuning
    #     were complete, not resumed. Delete <method>_tuned_instance.rds to
    #     tune that method from scratch.
    #   no archive -> tune from scratch. The inner folds are drawn and checked
    #     first (see there), then ti() bundles task, learner, inner
    #     resampling, measures, terminator and search space into a tuning
    #     instance; store_benchmark_result keeps every fold score in the
    #     archive, store_models = FALSE keeps the .rds file small.
    if (file.exists(instance_file)) {
      instance <- readRDS(instance_file)
      # Reuse it only if it scored its settings on the inner folds this run
      # would draw: same scheme, fold count, repeats and grouping as
      # tuning_resampling (set above). One saved before a change of
      # evaluation.inner, inner_folds or inner_repeats would otherwise be
      # reused without a word; the run stops instead and says what to delete
      # (check_saved_inner_folds(), R/tabflux_evaluation_helpers.R).
      check_saved_inner_folds(instance, tuning_resampling, task_train, method, instance_file)
      # ... and only if it was made on this run's data (the same samples,
      # classes, groups and taxon values) with the classes in this run's
      # order (dataset.positive_class). A tuning saved before a change of
      # the input files or of the preprocessing would otherwise give this run
      # another run's settings and model (check_saved_tuning_data(),
      # R/tabflux_evaluation_helpers.R).
      check_saved_tuning_data(instance, task_train, method, instance_file)
      # The check for inner folds whose training part lacks a class, as
      # before a new tuning (below), on the task, the folds and the learner
      # the saved instance keeps (instance$objective), so the report of a
      # resumed run gives the same warning as that of the first run. (An
      # outer fold that a nested run skips as a whole, because its
      # predictions are saved, gets the check in run_outer_evaluation().)
      # The check only reads the saved folds: it draws no random numbers and
      # changes nothing in the saved tuning. TabPFN's single fit on the
      # training rows has no inner folds, so there is nothing to check.
      if (!single_setting) {
        report_inner_folds_without_class(
          method = method,
          task = instance$objective$task,
          resampling = instance$objective$resampling,
          dir = save_dir,
          learner = instance$objective$learner,
          search_space = instance$search_space,
          learner_fallback = learner_fallback
        )
      }
      # Answers of the majority-class stand-in during that tuning (with
      # preprocessing.learner_fallback): reported and recorded again, as
      # after a fresh tuning below, so the report of a resumed run says the
      # same as that of a full run. The saved archive keeps the log of every
      # fit (report_tuning_stand_in(), above).
      report_tuning_stand_in(method, instance, save_dir)
      # "Finished" = $result is set, not $is_terminated: a terminator of
      # trm("none") leaves is_terminated FALSE even after Hyperband or the
      # grid has run its whole schedule, so a check on it would never pass
      # and every rerun would refit and overwrite the saved model. The tuner
      # sets $result when it finishes; it stays NULL after a crash.
      if (!is.null(instance$result) && file.exists(learner_file) &&
          saved_learner_is_current(learner_file, method)) {
        next
      } else {
        cat("Refit from saved tuning archive:", method, "\n")
      }
    } else {
      # The method's own random stream for tuning: from here on the inner
      # folds are drawn (next block), and the tuner draws the settings it
      # tries; future, which runs the fits (in parallel or one by one), gives
      # every fit a seed of its own, made from this stream in the main R
      # process, so the number of workers does not change them. Nothing
      # above draws random numbers, so this is the first draw of this
      # method's tuning.
      if (!is.null(seed)) set_learner_seed(seed, method, "tune")

      # Draw the inner folds now (which samples, or with dataset.group which
      # whole groups, each inner fold holds out), so that the class check
      # below has folds to look at. ti() draws folds only for a resampling
      # whose folds are not drawn yet, and keeps those of one that has them.
      # Drawn here, right after the seed, with nothing in between that draws
      # random numbers, they are the folds ti() would have drawn, so the
      # settings tried and every score stay the same. A resampling handed in
      # with its folds already drawn is kept as it is, as ti() would keep it.
      if (!tuning_resampling$is_instantiated) {
        tuning_resampling$instantiate(task_train)
      }
      # Warn when a fold's training part has no sample of a class
      # (report_inner_folds_without_class(), above), before the first fit:
      # glmnet stops the run on such a fold with an error that does not say
      # why. TabPFN's single fit on the training rows has no inner folds, so
      # there is nothing to check.
      if (!single_setting) {
        report_inner_folds_without_class(
          method = method,
          task = task_train,
          resampling = tuning_resampling,
          dir = save_dir,
          learner = final_learner,
          search_space = search_space,
          learner_fallback = learner_fallback
        )
      }
      instance <- ti(
        task_train,
        final_learner,
        tuning_resampling,
        tuning_measures(train_measures, prior_correction),
        terminator,
        search_space = search_space,
        store_benchmark_result = TRUE,
        store_models = FALSE
      )
      # Run the tuning. glmnet's convergence warnings (raised in the worker
      # processes, raised again here) are counted instead of printed one by
      # one (count_glmnet_convergence_warnings(), above); every other
      # warning shows as before. The count is printed after the refit below.
      # The tuning's result is kept in `instance` itself, so the returned
      # value is not needed.
      tuning_run <- count_glmnet_convergence_warnings(tuner$optimize(instance))
      glmnet_convergence_count <- glmnet_convergence_count + tuning_run$count
      tuning_ran_here <- TRUE

      # The majority-class stand-in (with learner_fallback, for every
      # learner; set_stand_in(), above) turns a failed fit or prediction into
      # a score from classif.featureless, which ignores the taxa. That is a
      # plausible-looking number on an unbalanced problem, so a silent
      # stand-in would ship a dummy under the learner's name. Count its
      # answers, warn and record them (report_tuning_stand_in(), above).
      report_tuning_stand_in(method, instance, save_dir)
      # Saved under a temporary name and renamed once complete
      # (write_complete_file(), R/tabflux_config_helpers.R): a run stopped
      # during the save leaves no archive cut short, which a rerun would read
      # above and stop on with "error reading from connection".
      write_complete_file(saveRDS, instance, instance_file)
    }

    # Pick one parameter set, refit it on the full training split, and save it.
    # ti() got TWO measures (balanced accuracy and log-loss), so
    # archive$best() returns a Pareto front: the settings no other setting
    # beats on both measures at once. Under Hyperband or successive halving
    # the front is built from the rows at the highest budget reached only
    # (tuning_front(), above), so every score compared below was measured at
    # the same budget. Several can tie, so a rule picks the
    # trade-off (config execution.tuning_selection):
    #   "one_se" (default) - the one-standard-error rule: among the settings
    #       whose balanced accuracy is within one PAIRED standard error of the
    #       best (each candidate's per-fold difference to the best setting on
    #       the same folds, see below), take the one with the LOWEST log-loss.
    #       Under leave-one-group-out the fold scores vary a lot, so this
    #       prefers a well-calibrated setting over one that wins on accuracy by
    #       an amount the data cannot separate from noise. The external test
    #       set's probabilities depend on calibration.
    #   "max_bacc" - highest balanced accuracy, log-loss as the tie-break.
    #       Sharper on the tuning folds, often overconfident.
    # Either way the chosen setting's FULL parameter list for the graph is
    # looked up by its archive id (uhash) and refit on all of task_train; that
    # refit is what gets benchmarked and used on the test sets. The fold models
    # from tuning are discarded.
    front <- tuning_front(instance)
    if (nrow(front) > 0) {
      best <- which.max(front$classif.bacc)
      # The budget each printed score was measured at, e.g. " (at
      # subsample.frac = 0.8)" or " (at classif.ranger.num.trees = 1000)",
      # empty without a budget parameter. A tuning score at a budget below
      # the top is not the score of the final model, which is refit at the
      # top of the range (below), so the budget is named next to the score.
      budget_col <- character()
      if (!is.null(instance$search_space)) {
        budget_col <- intersect(instance$search_space$ids(tags = "budget"), names(front))
      }
      at_budget <- function(i) {
        if (length(budget_col) != 1) return("")
        sprintf(" (at %s = %s)", budget_col, format(front[[budget_col]][i]))
      }
      if (single_setting) {
        # One setting (see the single_setting block above): nothing to choose,
        # and its score is in-sample, so it is not printed as if it meant
        # something.
        chosen <- 1L
        cat(" One fixed setting: refitting it on all training rows.\n")
      } else if (selection_rule == "one_se") {
        # The SE must be PAIRED. Taking the between-fold SE of the best
        # setting alone measures how much the FOLDS differ, which on grouped
        # data is far more than the settings differ: nearly every row would
        # qualify and the rule would quietly become "lowest logloss on the
        # front". Scoring each candidate against the best on the SAME folds
        # removes the fold-to-fold variation and leaves the difference
        # between settings.
        bacc_measure <- tuning_measures("classif.bacc", prior_correction)[[1]]   # the one the tuner used
        fold_bacc_of <- function(uh) {
          instance$archive$benchmark_result$resample_result(uhash = uh)$score(bacc_measure)$classif.bacc
        }
        best_folds <- fold_bacc_of(front$uhash[best])
        within_one_se <- vapply(seq_len(nrow(front)), function(i) {
          if (i == best) return(TRUE)
          d <- tryCatch(best_folds - fold_bacc_of(front$uhash[i]), error = function(e) NA_real_)
          if (length(d) < 2 || anyNA(d)) return(FALSE)
          se_d <- stats::sd(d) / sqrt(length(d))
          mean(d) <= se_d                      # no worse than the best by more than one paired SE
        }, logical(1))
        candidates <- which(within_one_se)
        chosen <- candidates[order(front$classif.logloss[candidates])][1]
        cat(sprintf(
          " Pareto front: %d setting(s). One-SE rule (paired): best bacc %.3f%s, %d within one SE; refitting bacc %.3f / logloss %.3f%s\n",
          nrow(front), front$classif.bacc[best], at_budget(best), length(candidates),
          front$classif.bacc[chosen], front$classif.logloss[chosen], at_budget(chosen)
        ))
      } else {
        chosen <- order(-front$classif.bacc, front$classif.logloss)[1]
        cat(sprintf(
          " Pareto front: %d setting(s). Max-bacc rule: refitting bacc %.3f / logloss %.3f%s\n",
          nrow(front), front$classif.bacc[chosen], front$classif.logloss[chosen], at_budget(chosen)
        ))
      }
      best_params <- instance$archive$learner_param_vals(uhash = front$uhash[chosen])
      # learner_param_vals() returns the setting AS EVALUATED. Two kinds of
      # parameter need another value for the refit:
      #   - a "budget" parameter (Hyperband, successive halving) is a
      #     fidelity knob, not a hyperparameter: the winning row was scored
      #     at the highest budget the tuner reached (tuning_front()), which
      #     can be below the top of the range, e.g. a cheap learner fitted on
      #     0.8 of the rows. The refit uses the top of the range instead (the
      #     loop below) - more trees never hurt a forest, and a full sample
      #     is what the model should ship with;
      #   - an internally tuned parameter (mlp epochs, xgboost nrounds) holds
      #     its cap (epochs = 200), not the value the inner folds settled on.
      #     That value (their mean, the `aggr` of get_learner_search_params())
      #     sits in the archive's internal_tuned_values. It is put in further
      #     below, and the machinery that produced it is switched off: no
      #     validation slice, so the refit uses every row, and no early
      #     stopping, so it trains exactly that many epochs instead of a fresh
      #     stop on one grouped 20 % holdout. (Refit with epochs = cap, the
      #     MLP would train past its own best epoch, since mlr3torch keeps the
      #     last one.)
      budget_ids <- intersect(instance$search_space$ids(tags = "budget"), names(best_params))
      for (b in budget_ids) {
        top <- instance$search_space$upper[[b]]
        if (identical(instance$search_space$class[[b]], "ParamInt")) top <- as.integer(top)
        if (!isTRUE(all.equal(best_params[[b]], top))) {
          cat(sprintf(" Refit at the top budget: %s = %s (tuned at %s)\n", b, format(top), format(best_params[[b]])))
        }
        best_params[[b]] <- top
      }

      tuned <- if ("internal_tuned_values" %in% names(front)) front$internal_tuned_values[[chosen]] else NULL
      if (!is.null(best_params) && length(tuned)) {
        best_params[names(tuned)] <- tuned
        # The MLP's early stopping is its own machinery, not mlr3's internal
        # tuning, so disable_internal_tuning() below does not reach it.
        for (pn in c("patience", "measures_valid")) {
          id <- paste0("classif.", method, ".", pn)
          if (id %in% final_learner$param_set$ids()) {
            best_params[[id]] <- if (pn == "patience") 0L else list()
          }
        }
        cat(sprintf(" Refit with tuned %s\n", paste(names(tuned), "=", unlist(tuned), collapse = ", ")))
      }
      if (!is.null(best_params)) {
        final_learner$param_set$values <- as.list(best_params)
        if (length(tuned)) {
          # Switch off what produced the tuned value: no validation slice, so
          # the refit uses every row, and no early stopping, so it runs for
          # exactly the number the inner folds settled on. For xgboost
          # disable_internal_tuning() also clears early_stopping_rounds.
          set_validate(final_learner, NULL)
          try(final_learner$param_set$disable_internal_tuning(names(tuned)), silent = TRUE)
        }
        # The method's own seed for the refit, separate from its tuning seed:
        # the refit then gives the same model whether the tuning ran just now
        # or its archive was read back from disk ("Refit from saved tuning
        # archive" above), and steps 14, 15 and 19 can fit the same model
        # again with the same seed.
        if (!is.null(seed)) set_learner_seed(seed, method, "refit")
        # The refit, with glmnet's convergence warnings counted as during
        # the tuning above (the learner is trained in place, so the
        # returned value is not needed).
        refit_run <- count_glmnet_convergence_warnings(final_learner$train(task_train))
        glmnet_convergence_count <- glmnet_convergence_count + refit_run$count
        # With preprocessing.learner_fallback a failed refit raises no error:
        # the majority-class stand-in answers in its place. Say so here,
        # where it happens (in a nested outer fold the warning names the
        # fold, stand_in_label()). No row is recorded for the refit itself:
        # the model is saved as it is, step 14 fits it again and warns and
        # records it ("final model") if that fit fails too; in a nested outer
        # fold, the fold's predictions are checked and recorded
        # (run_outer_evaluation()).
        if (fit_failed(final_learner)) {
          report_warning(sprintf("%s, %s: the fit of the chosen setting failed (%s); the majority-class stand-in answers in its place.",
                                 method, stand_in_label(save_dir, "refit"),
                                 fit_failure_message(final_learner)), call. = FALSE)
        }

        # Marshal mlr3torch models before saving, then print the chosen
        # network shape for the record. Marshalling converts the torch
        # network, which lives in C++ memory and cannot be saved by saveRDS,
        # into a plain R object; step 14 calls unmarshal() after loading.
        if (method == "mlp") {
          final_learner$marshal()
          chosen_x <- front$x_domain[[chosen]]
          cat(
            "Refit n_layers:", chosen_x$classif.mlp.n_layers, "\n",
            "Refit neurons: ", chosen_x$classif.mlp.neurons, "\n",
            "Balanced accuracy:", front$classif.bacc[chosen], "\n",
            "Logloss:", front$classif.logloss[chosen], "\n"
          )
        }

        # Under a temporary name first, renamed once complete
        # (write_complete_file(), R/tabflux_config_helpers.R), as the archive
        # above: a run stopped during the save leaves no model cut short.
        write_complete_file(saveRDS, final_learner, learner_file)
      } else {
        # The chosen row carries no parameter values, so there is no setting
        # to refit. Stop rather than go on with an untuned learner.
        stop(sprintf(
          "%s: tuning produced no usable setting (the chosen row of the tuning archive has no parameter values), so there is no tuned model to refit. Delete %s to tune %s again.",
          method, instance_file, method
        ), call. = FALSE)
      }
    } else {
      # An empty Pareto front means no tuning evaluation produced a score:
      # every setting tried failed. Refitting nothing and moving on would ship
      # an UNTUNED learner under this method's name - step 14 would train it
      # with its default parameter values, and the tables would look normal.
      # Stop the run instead, naming the method. No failed fit leads here:
      # with preprocessing.learner_fallback off, the first failure stops the
      # tuning above with the learner's own error, before the archive is
      # saved; with it on, the stand-in scores every failed fit, so the front
      # is never empty, and its answers are what the tuning warning above
      # reports. This stop guards against a saved archive that holds no
      # scored setting.
      stop(sprintf(
        "%s: every tuning evaluation failed, so the tuning archive holds no scored setting and there is no tuned model to refit. Check the errors printed above for %s, fix the cause, then delete %s to tune it again.",
        method, method, instance_file
      ), call. = FALSE)
    }

    # Publish the refit model two ways: as <method>_tuned_learner in
    # assign_env (for step 13 the global environment, where step 14 looks
    # first) and in the returned list. Reached after a successful refit, or,
    # with preprocessing.learner_fallback, after a refit the stand-in answers
    # for (warned above); both branches above that cannot refit stop the run.
    assign(paste(method, "tuned", "learner", sep = "_"), final_learner, envir = assign_env)
    learners_best[[method]] <- final_learner

    # One line for glmnet's convergence warnings of this method's tuning and
    # refit, in place of the raw warnings (nothing when there were none). The
    # place says "tuning and refit", or only "refit" when a saved tuning was
    # reused and only the refit ran here. In a nested outer fold it also
    # names the fold (stand_in_label()).
    if (tuning_ran_here) {
      counted_fits <- "tuning and refit"
    } else {
      counted_fits <- "refit"
    }
    report_glmnet_convergence(method, stand_in_label(save_dir, counted_fits), glmnet_convergence_count)

    # Time taken by this learner (tuning + refit): printed, and kept for
    # timings.csv, written after the loop.
    end_time <- Sys.time()
    cat(" End time:", format(end_time, "%Y-%m-%d %H:%M:%S"), "\n")
    time_diff <- difftime(end_time, start_time, units = "secs")
    if (time_diff < 60) {
      cat(" Time taken for algorithm", method, ":", time_diff, "seconds\n")
    } else {
      cat(" Time taken for algorithm", method, ":", round(time_diff / 60, 2), "minutes\n")
    }
    timing_rows[[method]] <- data.frame(
      method = method,
      seconds = round(as.numeric(time_diff), 1),
      started = format(start_time, "%Y-%m-%d %H:%M:%S"),
      finished = format(end_time, "%Y-%m-%d %H:%M:%S"),
      stringsAsFactors = FALSE
    )
  }

  # Wall-clock time per learner for this call, next to the learners it
  # produced. Step 14 gathers these files from the run folder (final models)
  # and every outer_fold_NN/ (nested folds) into metrics/timings.csv, so the
  # cost of a run is a table rather than something to scrape out of the
  # report. Written under a temporary name and renamed once complete
  # (write_complete_file(), R/tabflux_config_helpers.R). A later call that
  # fits nothing (every method already saved) leaves the file as it is, and
  # step 14 reads it again: a file cut short by a stop here would drop its
  # rows from metrics/timings.csv without a word.
  if (length(timing_rows) > 0) {
    write_complete_file(readr::write_csv, do.call(rbind, timing_rows), file.path(save_dir, "timings.csv"))
  }

  # The plan goes back to sequential as the function returns (on.exit() at
  # its top).
  learners_best
}
