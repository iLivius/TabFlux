# =============================================================================
# Step 19 of 19: Feature Importance
# =============================================================================
# Why this step
#   A good score does not say which taxa the model relies on, or for which
#   class. This last step explains step 14's best model on its training
#   samples, as importance.method says: "shap" (Shapley values: how far each
#   taxon moved each class's probability in each sample, so with direction),
#   "perm" (permutation importance: how much the error rises when a taxon is
#   shuffled; no direction; SHAP for mlp and tabpfn) or "none" (skip).
#
# Takes in
#   - step 02: methods, tabflux_config (importance.levels, for the skip note)
#   - step 03: target, importance_method, tax_level_slug, seed, save_dir,
#     metrics_dir, learner_fallback, num_threads, future_globals_max_gb,
#     shap_max_rows, shap_sample_size_default, tabpfn_shap_max_rows,
#     tabpfn_shap_sample_size
#   - step 05: feature_name_map, meta_df
#   - step 06: dataset_attr, positive_class (step 03's, or the minority class)
#   - step 08: tab, tab_counts, library_sizes, norm_feat_cols
#   - step 09: task_train, row_ids, sample_lookup
#   - step 11: task_train cut to the selected taxa (preprocessing.selecting)
#   - step 13: <method>_tuned_learner, or its file <method>_tuned_learner.rds
#   - step 14: best_model_id, learners_best
#   - files: <method>_shap_values.rds, every stand_in.csv in the run folder
# What it does
#   0. Removes the importance tables and figures an earlier run left.
#   1. Picks the model and the samples to explain; a model whose fit failed
#      is skipped with a warning (the majority-class stand-in answers for it).
#   2. perm: iml's FeatureImp, 100 shuffles per taxon, in parallel R processes;
#      one report line on how coarse the scores are (steps of 1/N, ties).
#   3. shap: saved values read back, or computed sample by sample; global
#      ranking, per-sample table, strength and direction per taxon and class.
#   4. Lists every answer of the majority-class stand-in in the run.
# Produces (no later step uses them; a rerun removes and rewrites them; see
#   docs/workflow/importance.md)
#   - shap: metrics/shap_values.csv, shap_importance.csv,
#     shap_class_contributions.csv; figures/importance_shap.png (the 30
#     strongest taxa, as importance_perm.png), importance_by_class.png;
#     <method>_shap_values.rds (read back by a rerun).
#   - perm: metrics/permutation_importance.csv, figures/importance_perm.png.
#   - Every figure also as .svg when svglite is installed.
#   - Row "importance" of stand_in.csv in the run folder, only if the fit
#     failed or the stand-in answered; metrics/stand_in_log.csv (always).
#   - In the report: the bar charts, notes and warnings, the model-call
#     count, and the table of the stand-in's answers, if any.
# Random numbers (seed = execution.seed; details at each block)
#   seed: the samples SHAP explains; seed + 200: a refit, as in step 14;
#   seed + 400: perm; seed + 400 + the sample's task row id: each SHAP sample.
# Run by hand: run steps 01 to 18 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs all 19.
# Former notebook chunk: "importance" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# A rerun into the same run folder (same day, or output.run_date set) with
# another importance.method, or with "none", must not leave the earlier
# run's importance files next to this run's: they would pass for this run's
# explanation of its best model. Remove the tables and figures this step can
# write first (save_report_figure(), R/tabflux_figure_helpers.R, writes each
# figure as .png and .svg); the code below writes again those this run
# produces. Kept: <method>_shap_values.rds, the saved SHAP values a rerun
# reads back instead of computing them again (block 3), from which the SHAP
# tables are rewritten. unlink() passes over files that do not exist. Done
# before the "none" check, so a skipped run leaves none of them either.
old_importance_files <- c(
  file.path(metrics_dir, c(
    "permutation_importance.csv",
    "shap_values.csv",
    "shap_importance.csv",
    "shap_class_contributions.csv"
  )),
  file.path(save_dir, "figures", c(
    "importance_perm.png", "importance_perm.svg",
    "importance_shap.png", "importance_shap.svg",
    "importance_by_class.png", "importance_by_class.svg"
  ))
)
unlink(old_importance_files)

# importance.method "none" (set in the config, or by
# scripts/run_multi_tax_levels.R for a level missing from a non-empty
# importance.levels; an empty list keeps importance at every level) skips
# everything down to the list of stand-in answers at the end. Checked first,
# before any model is loaded or refit.
if (importance_method == "none") {
  # The note says why. scripts/run_multi_tax_levels.R runs every level that a
  # non-empty importance.levels leaves out with importance.method "none"; the
  # level's config keeps the list (tabflux_config, step 02), so the note can
  # name it. This step cannot tell whether the wrapper or the config set
  # "none", so the advice is worded to be true in both cases.
  # tax_level_slug (step 03: "genus", "sgb", "asv", ...) is the name the
  # wrapper matches importance.levels against.
  importance_levels <- tolower(unlist(tabflux_config$importance$levels, use.names = FALSE))
  level_left_out <- length(importance_levels) > 0 && !(tax_level_slug %in% importance_levels)
  if (level_left_out) {
    report_note(sprintf(paste0(
      "importance.method = 'none' for this level: skipping feature importance. ",
      "importance.levels (%s) does not list '%s', and scripts/run_multi_tax_levels.R runs ",
      "every level it leaves out with importance.method 'none'. To compute it, add '%s' to ",
      "importance.levels or set importance.levels: [], with importance.method shap or perm."),
      paste(importance_levels, collapse = ", "), tax_level_slug, tax_level_slug))
  } else {
    report_note("importance.method = 'none': skipping feature importance.")
  }
} else {

# The model to explain: the best of step 14 (highest balanced accuracy over
# the outer folds, ties broken by log loss; never chosen on a test set).
method = best_model_id

# Permutation importance cannot run for mlp and tabpfn. Their fitted model
# lives outside R (torch for mlp, Python for TabPFN), so it cannot be copied
# into worker processes ("external pointer is not valid"), and in this
# R session FeatureImp stops on a package conflict (see the comment above
# future::plan() below). So for them "perm" gives SHAP values, computed in
# this R session with the SHAP settings (importance.shap_*, for TabPFN
# importance.tabpfn_shap_*). importance_method_used is the method this step
# runs; importance_method keeps the config's value. Step 03 notes at the
# start of the run that this can happen; the warning comes at the start of
# the SHAP branch, which runs only when the model can be explained.
importance_method_used <- importance_method
if (importance_method == "perm" && method %in% c("mlp", "tabpfn")) {
  importance_method_used <- "shap"
}

# Axis labels of the figures: model column name -> original taxon name; at
# ASV level, the ID plus the last two named ranks of its taxonomy
# (feature_name_map, step 05; read by label_features(),
# R/tabflux_figure_helpers.R). The CSV files keep the model column names;
# feature_name_map.csv in the run folder links the two.
figure_labels <- stats::setNames(feature_name_map$feature_label, feature_name_map$feature_model)

# Bars drawn at most in the importance bar charts (importance_shap,
# importance_perm). The figures have a fixed size (10 x 6.5 in, 10 x 7 in in
# the report): 30 taxon names fit at text size 10, more overprint. The CSVs
# in metrics/ keep every taxon.
n_bars_max <- 30L

# A guard only: step 05 stops the run when `target` is not a column of the
# sample metadata (meta_df, step 05), so in a normal run this is TRUE. If it
# were FALSE, no importance would be computed, without a word (the stand-in
# list at the end still runs).
if (target %in% colnames(meta_df)) {
  # task_train is the mlr3 task the model was fit on: the training samples x
  # taxa, with each sample's class and row id (step 09; step 11 cuts it to
  # the selected taxa when preprocessing.selecting is on).
  # iml works on plain tables, not on mlr3 tasks: temp_tab holds the
  # training samples' taxa (one row per sample, in task order; SHAP also
  # takes its swapped-in values from it), temp_targ their classes.
  feature_cols <- task_train$feature_names
  temp_tab  <- task_train$data(cols = feature_cols) %>% as.data.frame()
  temp_tab  <- temp_tab[, feature_cols, drop = FALSE]
  temp_targ <- task_train$data(cols = "target")[["target"]]

  # The model, from the first source that has it: (1) learners_best (the
  # final models of step 14), (2) the <method>_tuned_learner object of
  # step 13, (3) the file <method>_tuned_learner.rds that step 13 saved in
  # the run folder. Only (3) is refit here, to rebuild step 14's final
  # model: unpacked first (mlp models are saved "marshalled", as plain R
  # objects), then given this run's stand-in setting and refit with step
  # 14's refit seed. (The TabPFN copy for SHAP is refit below.)
  obj_name     <- paste(method, "tuned", "learner", sep = "_")
  learner_path <- file.path(save_dir, paste0(method, "_tuned_learner.rds"))
  imodel <- if (exists("learners_best")) learners_best[[method]] else NULL
  if (is.null(imodel) && exists(obj_name, envir = .GlobalEnv)) {
    imodel <- get(obj_name, envir = .GlobalEnv)
  }
  if (is.null(imodel) && file.exists(learner_path)) {
    imodel <- readRDS(learner_path)
    if ("unmarshal" %in% names(imodel)) {
      try(imodel$unmarshal(), silent = TRUE)
    }
    set_stand_in(imodel, learner_fallback)   # this run's stand-in setting, as in step 14
    set_learner_seed(seed + 200L, method, "refit")   # step 14's refit seed
    imodel$train(task_train)
  }
  if (is.null(imodel)) {
    stop("No tuned learner available for feature importance: ", method)
  }

  # Draws per Shapley value (importance.shap_sample_size, step 03): how many
  # random combinations of the other taxa iml averages over. More draws, less
  # noise, proportionally slower. Used by SHAP only.
  shap_sample_size <- shap_sample_size_default   # feature combinations per Shapley value
  # Which training samples SHAP explains: all, or shap_max_rows drawn at
  # random. The cost grows with samples x taxa x draws: iml predicts
  # 2 x draws x taxa made-up rows per sample, all classes at once (TabPFN:
  # one slow call per sample, with its own cap below), so a few hundred
  # samples could dominate the run. set.seed(seed) makes the draw the same on
  # every run; it does not name the generator kind (R's random-number
  # algorithm), as the refit, perm and SHAP seeds do, so it uses the kind in
  # effect. It also runs for perm, which ignores it.
  shap_row_ids <- seq_len(nrow(temp_tab))
  if (length(shap_row_ids) > shap_max_rows) {
    set.seed(seed)
    shap_row_ids <- sort(sample(shap_row_ids, size = shap_max_rows))
  }
  # set_param_if_present(): set one learner setting, only if the learner has
  # it. ids lists the setting's possible names, since a pipeline learner
  # names each setting after its step (classif.tabpfn.device for device).
  # Changes the learner in place and returns it. Used for the TabPFN copy.
  set_param_if_present <- function(learner, ids, value) {
    hit <- ids[ids %in% learner$param_set$ids()]
    if (length(hit)) {
      learner$param_set$values[[hit[1]]] <- value
    }
    learner
  }
  
  # TabPFN with SHAP. Every TabPFN prediction starts a fresh R process (the
  # learner runs encapsulated: prepare_method_learner(),
  # R/tabflux_training_helpers.R). With the cached predictions (below), each
  # explained sample costs one call, so SHAP takes about tabpfn_shap_max_rows
  # calls. On the GPU workstation (TabFlux 1.7.0) a call took about 14 s in
  # the amplicon demo and about 19 s in the cFMD case study (step 19's time
  # divided by its calls). On a CPU a call is slower, and its time also grows
  # with tabpfn_shap_sample_size and the number of taxa. SHAP explains a deep
  # copy (learners_best stays untouched) with memory-saving settings, which
  # take effect when the copy is refit on task_train.
  # benchmark_model keeps the model found above, for the fit check below.
  benchmark_model <- imodel
  if (importance_method_used == "shap" && identical(method, "tabpfn")) {
    imodel <- imodel$clone(deep = TRUE)
    imodel <- set_param_if_present(imodel, c("device", "classif.tabpfn.device"), "auto")
    imodel <- set_param_if_present(imodel, c("n_jobs", "classif.tabpfn.n_jobs"), 1L)
    imodel <- set_param_if_present(imodel, c("fit_mode", "classif.tabpfn.fit_mode"), "low_memory")
    imodel <- set_param_if_present(imodel, c("inference_precision", "classif.tabpfn.inference_precision"), "auto")
    imodel <- set_param_if_present(imodel, c("memory_saving_mode", "classif.tabpfn.memory_saving_mode"), "auto")
    # Step 14's refit seed. TabPFN draws no random numbers from R, but the
    # pipeline steps in front of it can (class balancing or SMOTE when
    # prior_correction is off, ties in a feature filter). Without it, the
    # model explained would change between a first run and a rerun, or when
    # another learner is added to methods.pick.
    set_learner_seed(seed + 200L, method, "refit")
    imodel$train(task_train)
    # TabPFN's own limits: tabpfn_shap_sample_size draws per Shapley value,
    # and at most tabpfn_shap_max_rows samples, drawn with set.seed(seed)
    # from those picked above, so shap_max_rows caps TabPFN too.
    shap_sample_size <- tabpfn_shap_sample_size
    if (length(shap_row_ids) > tabpfn_shap_max_rows) {
      set.seed(seed)
      shap_row_ids <- sort(sample(shap_row_ids, size = tabpfn_shap_max_rows))
    }
  }

  # Is there a model to explain? With preprocessing.learner_fallback, a
  # model whose fit failed is answered for by the majority-class stand-in,
  # which ignores the taxa: every importance would be 0, or noise. Checked
  # on the model found above (if its fit failed, step 14 already warned
  # that it gets no importance), then on the TabPFN copy that iml would
  # query, whose refit can fail on its own (for the other learners both are
  # the same model). A failed model gets a warning and a record instead
  # (below).
  failed_model <- if (fit_failed(benchmark_model)) {
    benchmark_model
  } else if (fit_failed(imodel)) {
    imodel
  } else {
    NULL
  }
  explain_model <- is.null(failed_model)

  # A one-row copy of the training task's table (same columns, types and
  # class levels): the prediction function repeats it for each of iml's
  # rows and fills in their values, to rebuild a valid mlr3 task.
  task_template <- as.data.frame(task_train$data()[1, , drop = FALSE])
  if ("target" %in% names(task_template)) {
    task_template$target <- factor(task_template$target, levels = levels(temp_targ))
  }
  task_roles <- task_train$col_roles  # preserve group/stratum roles when rebuilding tasks

  # iml treats the model as a black box that it queries through a Predictor:
  # the data, the classes, and a function that returns class probabilities
  # for any table. build_predict_probabilities()
  # (R/tabflux_prediction_helpers.R) makes that function: it turns iml's
  # table into an mlr3 task and returns one row of probabilities per sample,
  # matched by row id. It carries what it needs (feature_cols,
  # task_template, the classes, task_roles), so it also works in worker
  # processes, which have none of this step's objects, and it reports from
  # there each answer of the stand-in (recognised by stand_in_log_messages,
  # R/tabflux_training_helpers.R).
  # cache_reference_predictions() (R/tabflux_prediction_helpers.R) wraps it:
  # for every explained sample iml asks again for the predictions on temp_tab
  # and on the sample itself, both used only for its printout; one stored
  # prediction of temp_tab answers both. The values do not change; for TabPFN
  # this saves two of the three slow calls per sample. It hands iml the
  # probabilities as a matrix, so class labels that are not R names (with a
  # space, a hyphen or a leading digit) keep their real name in iml's results.
  predict_probabilities <- build_predict_probabilities(feature_cols, task_template, levels(temp_targ), task_roles,
                                                       stand_in_log_messages)
  predict_with_cache <- cache_reference_predictions(predict_probabilities, temp_tab)
  temp_pred = Predictor$new(
    model = imodel,
    data = temp_tab,
    y = temp_targ,
    predict.function = predict_with_cache,
    type = "prob"
  )

  # Where the work runs: in worker processes (background R processes started
  # by the future package, its "multisession" plan) or in this R session.
  #   - perm, R learners: FeatureImp shares the taxa out to perm_workers
  #     worker processes (one with one thread or one core).
  #   - shap, R learners: the explained samples are shared out to
  #     shap_workers worker processes when that is more than one (at most one
  #     per sample; more would sit idle). The SHAP branch starts them only
  #     when it computes the values, not when it reads them back. Otherwise
  #     the samples are explained one after another in this R session.
  #   - mlp and tabpfn: always in this R session, one sample after another
  #     ("perm" gives SHAP for them). torch keeps the mlp network outside R,
  #     behind an "external pointer" valid only in the R process that made
  #     it, so a worker's copy cannot predict. TabPFN already uses the GPU or
  #     several cores; R workers would only compete for them.
  # importance_worker_count() (R/tabflux_prediction_helpers.R) sets both
  # counts to num_threads (step 03), kept to the cores this R process may use
  # (parallelly::availableCores(), as for num_threads "auto" in step 03):
  # more would not run faster, and parallelly refuses to start more than
  # three times as many.
  # Why perm gets one worker process even with one thread, and SHAP in this
  # R session runs without future: under future's "sequential" plan (no
  # workers), FeatureImp or future_lapply() makes future attach every loaded
  # package here, and conflicted (step 02) then stops the run ("[conflicted]
  # set_names found in 2 packages"). Asked for a plain 1, future works in
  # this R session; I(1) ("take it as it is") prevents that. Larger numbers
  # stay plain: I() would also switch off parallelly's check against far
  # more workers than cores.
  # Memory grows with the number of workers: each attaches every package
  # loaded here and holds a copy of the model and the training table; a SHAP
  # worker also needs what one sample takes (iml's table of
  # 2 x shap_sample_size x taxa rows, and the model's copies of it). Each
  # worker computes on one thread: step 14 sets the models to one thread, and
  # with_importance_workers() starts every worker with OMP_NUM_THREADS=1 for
  # data.table (used by mlr3 and iml).
  # This R session keeps its threads.
  # with_importance_workers() (R/tabflux_prediction_helpers.R) starts the
  # workers right before the work and stops them right after, also after an
  # error or an interrupt. The stand-in's answers in a worker are reported
  # back, and the values are the same with any number of workers (see the
  # seeds in the perm and SHAP branches).
  # future::plan(sequential): start with no worker processes, whatever plan
  # earlier code in this R session left behind.
  future::plan(sequential)
  r_learner <- !method %in% c("mlp", "tabpfn")
  if (explain_model && importance_method_used == "perm" && r_learner) {
    perm_workers <- importance_worker_count(num_threads)
    if (perm_workers == 1) perm_workers <- I(1)
  }
  shap_workers <- importance_worker_count(num_threads, length(shap_row_ids))
  shap_in_workers <- importance_method_used == "shap" && r_learner && shap_workers > 1

  if (!explain_model) {
    report_importance_skip(failed_model, method, save_dir)
  } else if (importance_method_used == "perm") {
    # Permutation importance: shuffle one taxon at a time, which breaks its
    # link to the class, and measure how much the model's error rises.
    #   loss = "ce": iml's classification error (share of misclassified
    #     samples, Metrics::ce), not cross-entropy: iml turns the
    #     probabilities into the most likely class first.
    #   compare = "difference": shuffled error minus original error.
    #   n.repetitions = 100: 100 shuffles per taxon; importance is the median
    #     rise, importance.05 / importance.95 its 5th / 95th percentile (the
    #     error bars). Fixed here, not in the config: lower it if too slow.
    # set.seed(seed + 400), generator kind named, right before FeatureImp:
    # future gives each taxon its own random stream from it, so the scores
    # are the same on every run and with any number of workers. Starting the
    # workers draws no random number.
    # with_importance_workers() starts the perm_workers worker processes and
    # stops them when FeatureImp ends. If what each worker would receive is
    # more than execution.future_globals_max_gb allows, future refuses before
    # any taxon is shuffled, and the run stops with a message naming that
    # setting (`what` says whose work it was). There is no fallback to this
    # R session (see above), and what iml sends can only be measured inside
    # FeatureImp, so there is no check beforehand as for SHAP.
    # collect_stand_in_rows() (R/tabflux_prediction_helpers.R) gathers the
    # stand-in's answers, which the prediction function reports from the
    # workers too (no random draws); report_importance_stand_in()
    # (R/tabflux_training_helpers.R) then warns and records them as
    # "importance", or clears an older record.
    set.seed(seed + 400L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    permutation_run <- with_importance_workers(perm_workers, collect_stand_in_rows(FeatureImp$new(
      temp_pred,
      loss = "ce",
      n.repetitions = 100,
      compare = "difference"
    )), what = paste0(method, ", permutation importance"))
    feat_imp <- permutation_run$value
    report_importance_stand_in(permutation_run$log, 0L, method, save_dir, "permutation importance")
    
    # One row per taxon, every taxon (no top-N cut); distinct() only guards
    # against a taxon listed twice in iml's results.
    feat_imp_results <- feat_imp$results %>%
      dplyr::distinct(feature, .keep_all = TRUE)
    # One fixed order for the CSV and the figure: highest importance first,
    # equal scores by importance.95, then by name
    # (order_permutation_importance(), R/tabflux_figure_helpers.R). Without
    # it the two listed tied taxa in different orders.
    feat_imp_results <- order_permutation_importance(feat_imp_results)

    # The scores move in steps of 1 / number of training samples, so many
    # taxa can share a score. Say so in the report every time, with the
    # number of samples (temp_tab, the training samples the scores were
    # measured on), the step size and how many taxa share a score
    # (describe_permutation_scores(), R/tabflux_figure_helpers.R).
    n_train_samples <- nrow(temp_tab)
    cat(describe_permutation_scores(feat_imp_results$importance, n_train_samples), "\n", sep = "")

    # Plot data: the first n_bars_max rows of the ranking (top of this
    # step), plus a readable label per taxon (figure_labels, top of this
    # step), set up so the bars read top-down in the CSV's order
    # (importance_bar_data(), R/tabflux_figure_helpers.R). A copy, so
    # permutation_importance.csv keeps iml's columns only, every taxon, with
    # the model column names in 'feature'. The subtitle says when bars were
    # left out and where the full ranking is. The title takes the learner's
    # display name from methods (step 02).
    perm_plot_data <- importance_bar_data(feat_imp_results, n_bars_max, figure_labels)
    perm_subtitle <- importance_figure_subtitle(nrow(feat_imp_results), n_bars_max,
                                                "permutation_importance.csv",
                                                note = "equal scores in no meaningful order")
    feat_imp_plot <- ggplot(perm_plot_data, aes(x = label, y = importance)) +
      geom_bar(stat = "identity", fill = "mediumseagreen") +
      geom_errorbar(aes(ymin = importance.05, ymax = importance.95), width = 0.4) +
      coord_flip() +
      labs(
        title = paste("Permutation importance of", methods[[method]], "model"),
        subtitle = perm_subtitle,
        x = "Feature",
        y = "Importance (increase in classification error)"
      ) +
      theme_minimal() +
      theme(
        axis.text.y = element_text(size = 10),
        plot.title  = element_text(size = 14, face = "bold"),
        axis.title  = element_text(size = 12)
      )
    
    show_and_save_figure(feat_imp_plot, paste0("importance_", importance_method_used), save_dir)
    readr::write_csv(feat_imp_results, file.path(metrics_dir, "permutation_importance.csv"))

  } else if (importance_method_used == "shap") {
    # The config asked for "perm", which cannot run for mlp and tabpfn (see
    # importance_method_used at the top of this step): say so, and which
    # files to read instead. Placed here, the warning appears only when SHAP
    # values are shown; a model whose fit failed gets the skip warning.
    if (importance_method_used != importance_method) {
      report_warning(sprintf(
        "%s, importance: importance.method is 'perm', but permutation importance cannot run for mlp and tabpfn (their fitted model lives outside R, so it cannot be copied into the worker processes permutation importance uses, and in the run's own R process it stops on a package conflict). The best model, %s, is explained with SHAP instead: see metrics/shap_importance.csv, shap_values.csv and shap_class_contributions.csv and the figures importance_shap and importance_by_class; no permutation_importance.csv is written.",
        method, method
      ), call. = FALSE)
    }

    # Shapley values: phi = how far a taxon's value in one sample moved the
    # predicted probability of a class away from the average prediction
    # (positive = towards that class). iml explains one sample at a time, the
    # samples of shap_row_ids (above); mean |phi| per taxon then gives the
    # global ranking. The values are computed once, the same on every run:
    #  * The model's probabilities on temp_tab come first
    #    (stored_reference_prediction(), R/tabflux_prediction_helpers.R).
    #    iml reuses them for every sample and the workers get them ready-made.
    #    Made here, not inside the first sample's Shapley call, they do not
    #    fall between that sample's seed and its draws (a prediction can draw
    #    random numbers: ranger draws one per call). They also identify the
    #    model in the check below.
    #  * Each sample draws from its own seed (seed + 400 + its task row id),
    #    so its values do not depend on the other samples, their order, the
    #    R process or what ran before.
    #  * The values are saved in the run folder (<method>_shap_values.rds),
    #    with what they depend on (shap_inputs below) and the model's
    #    probabilities. A rerun that finds all of it unchanged reads them
    #    back (saved_shap_matches()); for TabPFN that saves one slow
    #    prediction call per sample. Any difference, and they are computed
    #    anew.
    # collect_stand_in_rows() keeps any stand-in answers to the stored
    # prediction, for the check below; it draws no random number.
    reference_run <- collect_stand_in_rows(stored_reference_prediction(predict_with_cache, imodel))
    reference_prob <- reference_run$value
    shap_inputs <- list(
      # Raise it when the computation below changes, so older saved values are
      # not reused. 2: class labels that are not R names ("root rot") keep
      # their real name; values saved by version 1 carry iml's renamed
      # labels ("root.rot") and are computed again (same numbers).
      shap_code_version = 2L,
      method            = method,
      iml_version       = as.character(utils::packageVersion("iml")),
      background        = as.matrix(temp_tab),               # the training rows iml takes the swapped-in values from
      training_classes  = as.character(temp_targ),           # the class of each of those rows
      explained_rows    = task_train$row_ids[shap_row_ids],  # the samples explained, as task row ids
      sample_size       = shap_sample_size,
      seed              = seed,
      # The model's settings and package versions. Its probabilities alone
      # cannot tell apart two models that both predict every training
      # sample with certainty (a kknn with k = 1, a large network), see
      # shap_model_identity() in R/tabflux_prediction_helpers.R.
      model_identity    = shap_model_identity(imodel)
    )
    shap_file  <- file.path(save_dir, paste0(method, "_shap_values.rds"))
    # The file is only a shortcut: one that cannot be read (for example one
    # damaged by a power cut while it was saved) is ignored, and the values are
    # computed again and the file written anew.
    saved_shap <- NULL
    if (file.exists(shap_file)) {
      saved_shap <- tryCatch(readRDS(shap_file), error = function(e) NULL)
    }
    if (saved_shap_matches(saved_shap, shap_inputs, reference_prob)) {
      shap_all <- saved_shap$shap_all
      report_note(sprintf(
        "SHAP: the values of the %d explained samples were read back from %s (same model, samples and settings as when they were computed).",
        length(shap_row_ids), basename(shap_file)
      ))
    } else {
      if (file.exists(shap_file)) {
        report_note(sprintf(
          "SHAP: the values saved in %s were not reused (the file could not be read; the model, the samples or a setting changed; or, for TabPFN, the GPU gave slightly different probabilities); they are computed again.",
          basename(shap_file)
        ))
      }
      # Explain the samples. build_explain_sample()
      # (R/tabflux_prediction_helpers.R) makes the function that explains the
      # sample at position i of temp_tab: its own seed, then iml's
      # Shapley$new() with shap_sample_size draws. It returns the values
      # (column sample_id = i) and the model calls the sample cost, and it
      # carries what it needs, so a sample gets the same values here and in a
      # worker process.
      #  * In worker processes (shap_in_workers), if they can receive it:
      #    future refuses to send a worker more than
      #    execution.future_globals_max_gb. shap_fits_in_workers() measures
      #    explain_sample as future does, before any worker starts; if it is
      #    too large, the samples are explained in this R session instead,
      #    with a note naming the setting to raise. with_importance_workers()
      #    starts shap_workers workers and stops them when the work ends,
      #    also after an error or an interrupt. future_lapply() sends each
      #    worker a block of shap_row_ids with explain_sample (and so the
      #    model and the table) and returns the results in shap_row_ids order.
      #      future.globals = FALSE: explain_sample carries all it needs.
      #        future's own search would send the objects inside it a second
      #        time, each copy counting against the size limit and memory.
      #      future.seed = TRUE: a random stream per sample, which the
      #        sample's seed replaces (without it, future warns that the
      #        samples draw random numbers). Making the streams moves this
      #        R session's generator on; nothing after it draws from it.
      #      future.packages = loadedNamespaces(): each worker attaches every
      #        package loaded here, as FeatureImp's workers do. The model
      #        names only the learners' packages, but the predictions also
      #        need mlr3fselect (step 02) and, with dataset.pta,
      #        mlr3fairness, which add column roles to every task; a shorter
      #        list would have to be checked for every learner and
      #        preprocessing step. Attaching takes a few seconds per worker.
      #  * In this R session (mlp or tabpfn; one thread, one core or one
      #    sample; or explain_sample too large): lapply(), one sample after
      #    another, without future (why: see above future::plan(sequential)).
      # Both run inside collect_stand_in_rows(), which gathers the stand-in's
      # answers wherever a prediction ran (check below).
      explain_sample <- build_explain_sample(temp_pred, temp_tab, task_train$row_ids, shap_sample_size, seed,
                                             predict_with_cache)
      shap_counter <- attr(predict_with_cache, "counter")
      model_calls_before <- shap_counter$model_calls
      reused_calls_before <- shap_counter$reused_calls
      if (shap_in_workers) {
        shap_in_workers <- shap_fits_in_workers(explain_sample, future_globals_max_gb, method,
                                                length(shap_row_ids), shap_workers)
      }
      if (shap_in_workers) {
        shap_run <- with_importance_workers(shap_workers, collect_stand_in_rows(future.apply::future_lapply(
          shap_row_ids,
          explain_sample,
          future.seed = TRUE,
          future.globals = FALSE,
          future.packages = loadedNamespaces()
        )), what = paste0(method, ", SHAP"))
      } else {
        shap_run <- collect_stand_in_rows(lapply(shap_row_ids, explain_sample))
      }

      # shap_run$value: one entry per explained sample, in shap_row_ids
      # order. The values are stacked into one table (shap_all), and the
      # model calls added up for the printout below.
      shap_results <- list()
      shap_model_calls <- model_calls_before
      shap_reused_calls <- reused_calls_before
      for (one_sample in shap_run$value) {
        shap_results[[length(shap_results) + 1L]] <- one_sample$results
        shap_model_calls <- shap_model_calls + one_sample$model_calls
        shap_reused_calls <- shap_reused_calls + one_sample$reused_calls
      }
      shap_all <- dplyr::bind_rows(shap_results)

      # Model calls: one per explained sample plus one for the stored
      # prediction, instead of three per sample (cache_reference_predictions()).
      # The counter of predict_with_cache sees only the calls made in this
      # R session; a worker counts in its own copy. So the count is the
      # counter before the samples plus what each sample returned: the same
      # number on both paths.
      cat(sprintf(
        "SHAP: %d samples explained with %d model prediction calls (%d repeated requests answered from one stored prediction).\n",
        length(shap_row_ids), shap_model_calls, shap_reused_calls
      ))
      # Did the majority-class stand-in answer some of SHAP's predictions (a
      # prediction failed, or the model left samples without probabilities)?
      # Its answers ignore the taxa, so the values they touch are not the
      # model's. collect_stand_in_rows() gathered them for the stored
      # prediction and for the samples, wherever they ran. If any,
      # report_importance_stand_in() (R/tabflux_training_helpers.R) warns and
      # records "importance", and the values are shown but not saved, so the
      # next run computes them again. If none, an older record is cleared and
      # the values are saved.
      shap_stand_in_rows <- data.table::rbindlist(list(reference_run$log, shap_run$log))
      n_stand_in_predictions <- report_importance_stand_in(shap_stand_in_rows, 0L, method, save_dir, "SHAP")
      if (n_stand_in_predictions == 0) {
        # Under a temporary name first, renamed once complete
        # (write_complete_file(), R/tabflux_config_helpers.R): a run stopped
        # during the save leaves the earlier file or none, never one cut short.
        write_complete_file(saveRDS, list(inputs = shap_inputs, reference_prob = reference_prob, shap_all = shap_all), shap_file)
      }
    }
    
    # Global ranking: mean |phi| per taxon over all explained samples and
    # classes, one row per taxon (every taxon). Higher = a larger average
    # effect on the predictions, in either direction.
    shap_agg <- shap_all %>%
      dplyr::group_by(feature) %>%
      dplyr::summarise(mean_abs_phi = mean(abs(phi)), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(mean_abs_phi))

    # Plot data: the first n_bars_max taxa of the ranking (shap_agg is
    # already strongest first; n_bars_max at the top of this step) plus a
    # readable label per taxon (figure_labels, top of this step). A copy, so
    # shap_importance.csv keeps its two columns and every taxon, with the
    # model column names in 'feature'. The subtitle says when bars were left
    # out and where the full ranking is (importance_figure_subtitle(),
    # R/tabflux_figure_helpers.R; NULL, no subtitle, when all fit). The
    # title takes the learner's display name from methods (step 02).
    shap_plot_data <- head(shap_agg, n_bars_max)
    shap_plot_data$label <- label_features(shap_plot_data$feature, figure_labels)
    shap_subtitle <- importance_figure_subtitle(nrow(shap_agg), n_bars_max, "shap_importance.csv")
    feat_imp_plot <- ggplot(shap_plot_data, aes(x = reorder(label, mean_abs_phi), y = mean_abs_phi)) +
      geom_bar(stat = "identity", fill = "royalblue3") +
      coord_flip() +
      labs(
        title = paste("Mean |Shapley values| of", methods[[method]], "model"),
        subtitle = shap_subtitle,
        x = "Feature",
        y = "Mean |Shapley value|"
      ) +
      theme_minimal() +
      theme(
        axis.text.y = element_text(size = 10),
        plot.title  = element_text(size = 14, face = "bold"),
        axis.title  = element_text(size = 12)
      )
    
    show_and_save_figure(feat_imp_plot, paste0("importance_", importance_method_used), save_dir)

    # Per-sample table (shap_values.csv). sample_id is a position in
    # temp_tab, not a task row id: it is translated through
    # task_train$row_ids before the sample names are joined (sample_lookup,
    # step 09: task row id -> sample name), or they would be misaligned
    # whenever the training task is a subset of the full table.
    shap_export <- shap_all %>%
      dplyr::mutate(row_id = task_train$row_ids[sample_id]) %>%
      dplyr::left_join(sample_lookup, by = "row_id")

    # iml's feature.value is only a text label ("taxon=value"). Added as
    # numbers: raw_count, proportion (raw_count / the sample's total) and
    # value_model (the normalised value the model saw). From step 08:
    # tab_counts (raw counts), tab (normalised values), library_sizes (each
    # sample's total: its reads at the modelled level, or all its reads with
    # preprocessing.relative_to: all_reads), norm_feat_cols (the taxon
    # columns of both). row_ids (step 09) are the task row ids, which are row
    # numbers in tab and tab_counts.
    counts_matrix <- as.matrix(tab_counts[, norm_feat_cols, drop = FALSE])
    model_matrix  <- as.matrix(tab[, norm_feat_cols, drop = FALSE])
    row_pos  <- match(shap_export$row_id, row_ids)                 # row in tab/tab_counts
    feat_pos <- match(shap_export$feature, norm_feat_cols)         # feature column
    shap_export$raw_count   <- counts_matrix[cbind(row_pos, feat_pos)]
    shap_export$proportion  <- shap_export$raw_count / library_sizes[row_pos]
    shap_export$value_model <- model_matrix[cbind(row_pos, feat_pos)]  # what the model saw (normalization applied)

    # ── Which taxa drive each class ─────────────────────────────────────────
    # One row per taxon x class, from the per-sample SHAP values above
    # (shap_class_summary(), R/tabflux_figure_helpers.R):
    #   mean_phi      – signed mean of phi, kept in the table for reference;
    #   mean_abs_phi  – mean |phi|: how far the taxon moves P(class), up or down
    #                   (the strength, and the bar length in the figure);
    #   direction_rho – Spearman correlation (a correlation on ranks) between
    #                   the taxon's value the model saw (value_model) and its
    #                   phi, across the explained samples; NA when either does
    #                   not vary, or when the taxon has no reads in any
    #                   explained sample (raw_count, above);
    #   direction     – its sign in words: "more of it: higher P(class)",
    #                   "more of it: lower P(class)" or "no variation".
    # Why not the signed mean as the direction: SHAP values are measured
    # against the average prediction, so over the explained samples a taxon's
    # pushes up and down largely cancel. The signed mean is not a direction
    # and hides strong taxa: in the cFMD case study (TabFlux 1.7.0,
    # metrics/shap_class_contributions.csv), S. thermophilus on dairy has a
    # mean |phi| of about 0.057 but a signed mean within 0.001 of zero.
    shap_class_table <- shap_class_summary(shap_export)

    # The figure: the strongest taxa of each class by mean |phi|, coloured by
    # direction. dataset_attr (step 06) says "binary" or "multi-class".
    # Multi-class: one panel per class. Binary: one panel, for the positive
    # class (step 03, or step 06's minority class), so the colours point the
    # same way as every binary metric.
    class_imp_plot <- plot_shap_by_class(
      shap_class_table,
      method_label = methods[[method]],
      positive_class = if (dataset_attr == "binary") positive_class else NULL,
      feature_labels = figure_labels
    )
    # Export size grows with the number of panels, two per row: the seven cFMD
    # categories make four rows (10.8 in tall), a binary target one (4.2 in).
    # The default 10 x 6.5 in would squeeze a multi-class figure.
    n_panels <- if (dataset_attr == "binary") 1L else length(unique(shap_class_table$class))
    show_and_save_figure(class_imp_plot, "importance_by_class", save_dir,
                         width = 11, height = 2 + 2.2 * ceiling(n_panels / 2))

    # Exports: per sample (shap_values.csv), global ranking
    # (shap_importance.csv) and per taxon x class (shap_class_contributions.csv,
    # columns feature, class, mean_phi, mean_abs_phi, direction_rho, direction).
    readr::write_csv(shap_export,      file.path(metrics_dir, "shap_values.csv"))
    readr::write_csv(shap_agg,         file.path(metrics_dir, "shap_importance.csv"))
    readr::write_csv(shap_class_table, file.path(metrics_dir, "shap_class_contributions.csv"))
  }
}

# Back to the sequential plan (no worker processes) at the end of the step.
# The importance's own workers have stopped already
# (with_importance_workers()); this leaves no plan behind for what runs
# next, also one set by other code run by hand in this R session.
future::plan(sequential)

}  # end of the if-block skipped when importance.method = "none"

# Every answer of the majority-class stand-in in this run, in one table:
# gather_stand_in_log() (R/tabflux_training_helpers.R) reads stand_in.csv in
# the run folder (records of steps 13, 14, 15, 18 and this step) and in each
# outer_fold_NN/ folder, keeps the learners of this run (names(methods),
# step 02) and writes metrics/stand_in_log.csv again. The table is printed if
# the stand-in answered at all, so the report ends with the full list. Runs
# whatever importance.method says.
stand_in_log <- gather_stand_in_log(save_dir, metrics_dir, names(methods))
if (nrow(stand_in_log) > 0) {
  cat("\nAnswers of the majority-class stand-in in this run (metrics/stand_in_log.csv):\n")
  print(stand_in_log, row.names = FALSE)
}
# ---- End of step code ----
