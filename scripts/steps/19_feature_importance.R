# =============================================================================
# Step 19 of 19: Feature Importance
# =============================================================================
# Report section "Feature Importance". This code was the chunk "importance" of
# the former notebook analysis/tabflux.qmd; it is copied below unchanged, apart
# from the records of the majority-class stand-in (preprocessing.learner_fallback,
# see "The majority-class stand-in" in R/tabflux_training_helpers.R). They
# replace the notebook's check for SHAP samples that got 0 for every taxon,
# which guessed at stand-in answers: the step now reads them in the model's
# log, skips the importance when the model to explain is the stand-in, warns
# about and records stand-in answers among the importance's predictions (SHAP
# values with any are not saved), gives a model read back from its .rds file
# the stand-in of this run before its refit, and ends with the table of every
# stand-in answer in the run. Also changed: the probabilities handed to iml
# are matched to the samples by mlr3's row id rather than by position,
# because the stand-in's answers come back last. And the function that hands
# iml the model's probabilities is now made by build_predict_probabilities()
# (R/tabflux_prediction_helpers.R), so that it also works in the worker
# processes (background R processes that share iml's work), where
# permutation importance stopped with "object 'feature_cols' not found", and
# reports the stand-in's answers given there, which the model's log in this
# R session does not hold. For permutation importance, one thread now
# means one worker process; before, future then did the work in this R
# session, where permutation importance fails (see the comment above
# future::plan() below). SHAP now uses the worker processes: for the R
# learners with more than one thread, the explained samples are shared out
# to them (the notebook started them for SHAP too, but explained one sample
# after another in this R session). Each sample is explained by a function
# made by build_explain_sample() (R/tabflux_prediction_helpers.R), with the
# same seed as before, so the values are the same wherever it runs; the
# model-call count and the stand-in's answers come back from the workers.
# For mlp and tabpfn, importance.method "perm" now gives SHAP values, with a
# warning; before, it stopped the run. Last, the SHAP values are saved under
# a temporary name and renamed once complete (write_complete_file(),
# R/tabflux_config_helpers.R), so a run stopped during the save leaves no
# <method>_shap_values.rds cut short. The worker processes now run only while
# they work: with_importance_workers() (R/tabflux_prediction_helpers.R)
# starts them for FeatureImp or for the SHAP samples and stops them when that
# work ends, also with an error or an interrupt; before, the step stopped them
# only at its end, so that, with the steps run by hand, a stop in between left
# them running in the R session; the comment above the step's last line, which
# sets the plan back, says so. It also starts each worker with one thread for
# data.table (OMP_NUM_THREADS = 1); before, every worker used half the machine's
# cores for it, so many workers ran far more threads than there are cores (on a
# 32-core machine, the step took about three times as long). Permutation
# importance now starts no more worker processes than the cores this R process
# may use, as SHAP already did (importance_worker_count()); before, a
# num_threads above three times the cores stopped the run here. When what each
# SHAP worker would receive is more than execution.future_globals_max_gb allows,
# SHAP now explains the samples in this R session instead, with a note
# (shap_fits_in_workers()); before, future's refusal stopped the run. For
# permutation importance, which cannot run here, the error now names that
# setting.
#
# What it is for
#   Finds the taxa the best model relies on to tell the classes apart (on its
#   training samples). importance.method picks how: "perm" (shuffle one taxon,
#   see how much the classification error rises), "shap" (Shapley values, phi:
#   per sample, how far each taxon moved each class's probability from the
#   average prediction, so also its direction) or "none" (skip; set for levels
#   missing from a non-empty importance.levels by scripts/run_multi_tax_levels.R).
#   Permutation importance cannot run for mlp and tabpfn: when one of them is
#   the best model, "perm" gives SHAP values instead, with a warning.
#
# Takes in
#   - best_model_id (made by step 14 Benchmark): the learner with the best
#     cross-validated balanced accuracy. Its model: learners_best[[best_model_id]]
#     (step 14), else the <method>_tuned_learner object (step 13 Train models),
#     else the file <method>_tuned_learner.rds (written by step 13).
#   - task_train (made by step 09 Define Task; cut to the selected taxa by step
#     11 Feature Selection when preprocessing.selecting is on): the mlr3 task
#     (the samples x taxa table plus which column is the target): training
#     table, labels, row ids, column roles.
#   - tab (the sample table made by step 06 Preprocess Data, normalised by step
#     08 Normalize Abundances), tab_counts, library_sizes, norm_feat_cols (made
#     by step 08), row_ids, sample_lookup (made by step 09): normalised values,
#     raw counts, read totals, taxon columns and sample names for the
#     per-sample SHAP table.
#   - feature_name_map (made by step 05 Import Data): taxon names for the axes;
#     meta_df (step 05) and target (step 03) only for a guard check.
#   - dataset_attr (made by step 06 Preprocess Data); positive_class (from the
#     config in step 03, or the minority class picked in step 06); methods (made
#     by step 02 Methods and Libraries): learner names for the titles.
#   - settings from step 03 Set Parameters: importance_method, shap_max_rows,
#     shap_sample_size_default, tabpfn_shap_max_rows, tabpfn_shap_sample_size,
#     learner_fallback, num_threads, future_globals_max_gb, seed, save_dir,
#     metrics_dir.
#   - files: <method>_shap_values.rds in the run folder (SHAP), if an earlier run
#     there saved it; <method>_tuned_learner.rds only when no in-memory copy
#     exists; stand_in.csv in the run folder and its outer_fold_NN/ folders
#     (the records of the majority-class stand-in, written by steps 13, 14, 15
#     and 18).
#
# What it does
#   1. With importance.method "perm" and mlp or tabpfn as the best model, the
#      step computes SHAP values instead (importance_method_used = "shap"; the
#      warning comes with 7): below, "SHAP" includes that case. Takes the
#      training table (task_train's taxa) and labels from task_train and
#      finds the model; of its three sources only the .rds copy is
#      re-trained at this point, with the majority-class stand-in of this run
#      (learner_fallback), or none (a TabPFN copy is re-trained in 3).
#   2. Picks the samples SHAP explains: all, or shap_max_rows drawn at random.
#   3. TabPFN with SHAP only: a copy of the model gets memory-saving settings and
#      is re-trained on task_train. SHAP explains this copy, on at most
#      tabpfn_shap_max_rows samples, tabpfn_shap_sample_size draws each.
#   Then, for every learner and both methods: if the fit of the model failed
#   (fit_failed()), the majority-class stand-in answers for it, and the
#   importance is not computed (a warning and a record instead of 6 and 7).
#   For TabPFN with SHAP this holds for the model of step 14 and for the copy
#   of 3: a copy that fits does not make up for a step 14 model that did not.
#   4. Wraps the model for iml (an R package that explains a model by querying
#      it): a function that turns iml's table into an mlr3 task and returns class
#      probabilities (made by build_predict_probabilities(), so that it carries
#      what it needs into worker processes and reports the stand-in's answers
#      from there), behind cache_reference_predictions(), which answers iml's
#      repeated requests on the training table from one stored prediction.
#   5. Decides where the work runs: in worker processes (background R
#      processes, started through the future package; each holds a copy of
#      the model and the training table) or in this R session. perm, R
#      learners: iml's FeatureImp spreads its work over num_threads worker
#      processes (no more than the cores this R process may use; one with
#      one thread). SHAP, R learners with num_threads above 1: the explained
#      samples are shared out to num_threads worker processes (at most one
#      per sample, and no more than the cores this R process may use),
#      started in 7 only when the values are computed, and only when what
#      each would receive fits under execution.future_globals_max_gb
#      (shap_fits_in_workers(); else this R session, with a note).
#      Otherwise SHAP explains the samples one after another in this R
#      session, without future. mlp and TabPFN always stay in this R
#      session: mlp's network, held by torch outside R, cannot be copied into
#      another R process, and TabPFN already uses the GPU or several cores.
#      The workers run only while they work (with_importance_workers()): they
#      stop when the work ends, also with an error or an interrupt. Each
#      computes on one thread.
#   6. perm: iml FeatureImp shuffles each taxon 100 times; bar chart and CSV of the
#      median rise in classification error, with 5th-95th percentile bars.
#      Stand-in answers among its predictions, in this R session or in a
#      worker process, are warned about and recorded.
#   7. shap: if the config asked for perm (see 1), a warning says that SHAP is
#      computed instead and which files to read. Reads the values back if
#      <method>_shap_values.rds matches the model, samples and settings
#      (saved_shap_matches()); else iml Shapley computes them, one explained
#      sample at a time (build_explain_sample()), in this R session or in the
#      worker processes of 5, prints the model-call count (added up over the
#      samples, wherever they ran) and saves them, unless the majority-class
#      stand-in answered some of those predictions, in this R session or in a
#      worker process (learner_fallback): then a warning, a record and no
#      save. Then a global
#      ranking (mean |phi| per taxon, bar chart); a per-sample table with raw
#      count, proportion and the value the model saw; per taxon x class the
#      strength (mean |phi|) and direction (Spearman correlation, a correlation
#      on ranks, of that value with phi; shap_class_summary()), one panel per
#      class (binary: the positive class).
#
# Produces
#   - objects (shap_all, shap_agg, shap_export, stand_in_log, ...): not used
#     later (last step).
#   - files in the run folder. SHAP (also for perm with mlp or tabpfn as the
#     best model): metrics/shap_values.csv, shap_importance.csv,
#     shap_class_contributions.csv; figures/importance_shap.png,
#     importance_by_class.png; <method>_shap_values.rds (if saved, see 7). perm:
#     metrics/permutation_importance.csv, figures/importance_perm.png. Figures
#     also as .svg when svglite is installed. -> read by the user
#     (docs/workflow/importance.md); the .rds by this step in a later run.
#   - the row "importance" of stand_in.csv in the run folder (only when the
#     importance was skipped because the fit failed, or the stand-in answered
#     some of its predictions); metrics/stand_in_log.csv, written again whatever
#     importance.method says (every answer of the majority-class stand-in in
#     the run) -> the user
#   - in the report: the skip note, or the bar charts, the warning that SHAP
#     replaces perm (mlp, tabpfn), the SHAP read-back or recompute note, the
#     note that SHAP's workers would receive too much (then this R session),
#     the model-call count, and any stand-in warning; at the end, the table
#     of every stand-in answer in the run, if there was one.
#
# Random numbers
#   - Model read from the .rds only: set_learner_seed(seed + 200, method, "refit")
#     (R/tabflux_training_helpers.R): step 14's refit seed, with R's generator
#     kind (its random-number algorithm) named too.
#   - Samples to explain, only if task_train has more rows than shap_max_rows:
#     set.seed(seed) (kind not named), then sample(); also runs, unused, for perm.
#   - TabPFN + SHAP: set_learner_seed(seed + 200, "tabpfn", "refit") before the
#     re-train; set.seed(seed) and sample() again above tabpfn_shap_max_rows rows.
#   - perm: set.seed(seed + 400, kind named) right before FeatureImp; future then
#     gives each taxon its own random stream for its shuffles, so the scores do
#     not depend on the number of worker processes, or on whether there are any.
#   - shap: per explained sample set.seed(seed + 400 + its task row id, kind
#     named), in this R session or in a worker process; iml Shapley then draws
#     which samples to mix in and the taxon order. No model call (ranger draws
#     one number per call) falls in between: the stored prediction is made
#     before the samples are explained and answers iml's earlier requests. So
#     the values do not depend on the number of worker processes, or on
#     whether there are any. With workers, future_lapply() first gives each
#     sample a random stream of its own (future.seed = TRUE), which the
#     sample's seed replaces; making those streams moves this R session's
#     generator on, and nothing after it draws from it.
#   - The figures draw no random numbers.
#
# To run it by hand: run steps 01 to 18 first in the same R session;
# normally scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md).
# =============================================================================

# ---- Step code (moved from the notebook chunk "importance") ----
# Which taxa drive the best model's call, and in which direction? The model is
# best_model_id, picked in the Benchmark chunk from the cross-validated scores,
# never from the test split.
# Method from importance.method in the config (Set Parameters chunk):
#   "perm" – permutation importance: shuffle one feature, measure the loss
#            (for mlp and tabpfn SHAP instead, see below)
#   "shap" – Shapley values via the iml package, per sample and per class
#   "none" – skip
# Input: task_train (training samples, selected features) and the fitted learner
# (learners_best, or the .rds saved by the Train models chunk).
# Output: plots in the report and CSVs in metrics_dir —
# permutation_importance.csv, or shap_values.csv (per sample x feature x class),
# shap_importance.csv (global ranking) and shap_class_contributions.csv (per
# taxon and class: strength as mean |phi|, and direction, i.e. whether more of
# the taxon goes with a higher or lower probability of the class). Nothing here
# reads them back; they feed downstream interpretation. The raw Shapley values
# are also saved in save_dir as <method>_shap_values.rds, which a re-render
# reads back when model, samples and settings are unchanged (SHAP branch).
# Random draws (rows explained, permutations, shuffles) are seeded from the
# run seed, so a re-render gives the same values.
#
# The skip is checked first, before the setup below loads (and, for TabPFN or a
# disk-loaded learner, retrains) the model and builds the iml Predictor.
if (importance_method == "none") {
  report_note("importance.method = 'none': skipping feature importance.")
} else {

# Run feature importance for the best-performing model (chosen in the Benchmark chunk).
method = best_model_id

# Permutation importance cannot run for mlp and tabpfn. Their fitted model
# lives outside R (torch for mlp, Python for TabPFN), so it cannot be copied
# into the worker processes that permutation importance uses (the copy
# stops with "external pointer is not valid"), and run in this R session,
# iml's FeatureImp has future attach every loaded package, after which
# conflicted (step 02) stops the run ("[conflicted] set_names found in 2
# packages"); see the comment above future::plan() below. So when the config
# asks for "perm" and the best model is one of them, this step computes SHAP
# values instead, in this R session, without future, and with the SHAP
# settings (importance.shap_* or, for TabPFN, importance.tabpfn_shap_*).
# importance_method_used is the method this step runs; importance_method
# keeps the config's value (step 03), and the warning about the switch comes
# at the start of the SHAP branch, which runs only when the model can be
# explained. Step 03 has already said, in a note, that this can happen.
importance_method_used <- importance_method
if (importance_method == "perm" && method %in% c("mlp", "tabpfn")) {
  importance_method_used <- "shap"
}

# Axis labels of the figures below: model column name -> feature_label from
# feature_name_map (Import Data chunk), i.e. the original taxon name, and at
# ASV level the ID with the last two named ranks of its taxonomy. Read with
# label_features() (R/tabflux_figure_helpers.R). The CSV files keep the model
# column names; feature_name_map.csv links them to the labels.
figure_labels <- stats::setNames(feature_name_map$feature_label, feature_name_map$feature_model)

# Belt-and-braces guard: the Import Data chunk already stops the run when
# `target` is missing from meta_df, so this branch cannot be skipped in a
# normal render. Kept for interactive runs where the import chunk was not
# executed; in that case the chunk silently does nothing.
if (target %in% colnames(meta_df)) {
  # Extract the training features and labels as plain data frames so the iml
  # Predictor can query the model freely without needing the mlr3 task wrapper.
  feature_cols <- task_train$feature_names
  temp_tab  <- task_train$data(cols = feature_cols) %>% as.data.frame()
  temp_tab  <- temp_tab[, feature_cols, drop = FALSE]
  temp_targ <- task_train$data(cols = "target")[["target"]]

  # Load the best learner, in this order: (1) the fitted object in
  # learners_best (Benchmark chunk), (2) the <method>_tuned_learner object the
  # Train models chunk left in the workspace, (3) the saved .rds file. Only
  # the .rds copy is re-trained on task_train here — it may carry the tuned
  # settings without a fitted model; the two in-memory objects are used as
  # they are. (TabPFN is re-trained further down after its settings change.)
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
    set_stand_in(imodel, learner_fallback)   # this run's stand-in, as in the Benchmark chunk
    set_learner_seed(seed + 200L, method, "refit")   # same model as the Benchmark chunk's refit
    imodel$train(task_train)
  }
  if (is.null(imodel)) {
    stop("No tuned learner available for feature importance: ", method)
  }

  # shap_sample_size (config importance.shap_sample_size, Set Parameters
  # chunk): how many random combinations of the other features iml averages
  # over to estimate each Shapley value. Larger = less noisy estimates,
  # proportionally slower. Only used in the "shap" branch.
  shap_sample_size <- shap_sample_size_default   # feature combinations per Shapley value
  # Which training rows to explain. The cost grows with the number of rows
  # explained: for the R learners each row means features x classes x
  # sample_size made-up rows to predict, for TabPFN one prediction call of about
  # 10 s (see below). An uncapped training set of a few hundred rows can
  # dominate the whole run, so shap_max_rows caps the rows explained. TabPFN
  # gets its own cap below.
  shap_row_ids <- seq_len(nrow(temp_tab))
  if (length(shap_row_ids) > shap_max_rows) {
    set.seed(seed)
    shap_row_ids <- sort(sample(shap_row_ids, size = shap_max_rows))
  }
  # Set a learner setting only if the learner has it. Works for both plain
  # learners and pipeline learners, where each setting is named after its
  # step (e.g. classif.tabpfn.device instead of device).
  set_param_if_present <- function(learner, ids, value) {
    hit <- ids[ids %in% learner$param_set$ids()]
    if (length(hit)) {
      learner$param_set$values[[hit[1]]] <- value
    }
    learner
  }
  
  # TabPFN SHAP is slow because every prediction call starts a fresh R process
  # (the learner runs encapsulated, see prepare_method_learner()): about 10 s
  # per call, almost all of it start-up, whatever the number of rows. With the
  # repeated calls answered from one stored prediction (cache_reference_
  # predictions() below), each explained sample costs one call, so the step
  # takes roughly tabpfn_shap_max_rows x 10-12 s; the number of features,
  # classes and tabpfn_shap_sample_size barely change that. Memory-saving
  # inference stays on, and at most tabpfn_shap_max_rows training rows are
  # explained (config importance.*). The clone keeps learners_best untouched;
  # the changed settings only take effect after the re-train on task_train.
  # benchmark_model keeps the model as found above (step 14's), for the check
  # after this block.
  benchmark_model <- imodel
  if (importance_method_used == "shap" && identical(method, "tabpfn")) {
    imodel <- imodel$clone(deep = TRUE)
    imodel <- set_param_if_present(imodel, c("device", "classif.tabpfn.device"), "auto")
    imodel <- set_param_if_present(imodel, c("n_jobs", "classif.tabpfn.n_jobs"), 1L)
    imodel <- set_param_if_present(imodel, c("fit_mode", "classif.tabpfn.fit_mode"), "low_memory")
    imodel <- set_param_if_present(imodel, c("inference_precision", "classif.tabpfn.inference_precision"), "auto")
    imodel <- set_param_if_present(imodel, c("memory_saving_mode", "classif.tabpfn.memory_saving_mode"), "auto")
    # Seeded like the Benchmark chunk's refit of TabPFN. TabPFN itself draws
    # no random numbers from R, but the steps in front of it can (class
    # balancing or SMOTE when prior_correction is off, ties in a feature
    # filter). Without this seed the model explained here would change
    # between a fresh render and a re-render, or when another learner is
    # added to methods.pick.
    set_learner_seed(seed + 200L, method, "refit")
    imodel$train(task_train)
    shap_sample_size <- tabpfn_shap_sample_size
    if (length(shap_row_ids) > tabpfn_shap_max_rows) {
      set.seed(seed)
      shap_row_ids <- sort(sample(shap_row_ids, size = tabpfn_shap_max_rows))
    }
  }

  # Is there a model to explain? With preprocessing.learner_fallback, a model
  # whose fit failed is answered for by the majority-class stand-in, which
  # ignores the taxa: every importance would be 0, or noise. Checked on the
  # model as found above (benchmark_model): if its fit failed, its test-set
  # scores are the stand-in's, and step 14 said that no importance would be
  # computed for it. Then on the model iml will query, the TabPFN copy refit
  # above, whose fit can fail on its own (for the other learners both are the
  # same model). A model that failed gets a warning and a record instead
  # (below), with its own error.
  failed_model <- if (fit_failed(benchmark_model)) {
    benchmark_model
  } else if (fit_failed(imodel)) {
    imodel
  } else {
    NULL
  }
  explain_model <- is.null(failed_model)

  # A single-row data frame with the same column names, column types and
  # factor levels the training task had; used as a template to rebuild a
  # valid mlr3 task inside the prediction function.
  task_template <- as.data.frame(task_train$data()[1, , drop = FALSE])
  if ("target" %in% names(task_template)) {
    task_template$target <- factor(task_template$target, levels = levels(temp_targ))
  }
  task_roles <- task_train$col_roles  # preserve group/stratum roles when rebuilding tasks

  # iml (behind FeatureImp and Shapley below) treats the model as a black box it
  # queries through a Predictor object: data + labels + a function returning
  # class probabilities for any data frame. iml hands over plain data frames but
  # our learner expects an mlr3 task, so the function stamps iml's newdata onto
  # task_template to restore column names, types and factor levels, wraps it in
  # a task, and returns a plain probability data frame.
  # build_predict_probabilities() (R/tabflux_prediction_helpers.R) makes it
  # and puts feature_cols, task_template, the classes and task_roles inside
  # it: permutation importance and SHAP call it in worker processes, which
  # have none of this step's objects. (The
  # notebook wrote the function out here, and permutation importance stopped
  # with "object 'feature_cols' not found" whenever it used worker processes.)
  # It also gets the beginnings of the stand-in's log messages
  # (stand_in_log_messages, R/tabflux_training_helpers.R), so that it can
  # report the stand-in's answers from the workers (perm and SHAP branches
  # below).
  # The function is wrapped by cache_reference_predictions()
  # (R/tabflux_prediction_helpers.R): iml asks again, for every explained
  # sample, for the predictions on temp_tab and on the sample itself, which it
  # only uses for its printout; those come from one stored prediction of
  # temp_tab. The values iml computes are unchanged; for TabPFN this removes
  # two of the three ~10 s calls per sample.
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

  # Where the work runs: in worker processes (background R processes that the
  # future package starts, its "multisession" plan) or in this R session.
  #   - perm, R learners: iml's FeatureImp below spreads the shuffled copies
  #     of the table over num_threads worker processes (with one thread or
  #     one core, one such process, see below). That is perm_workers.
  #   - SHAP, R learners with num_threads above 1: the explained samples are
  #     shared out to num_threads worker processes, at most one per sample
  #     (more would sit idle). That is shap_workers. The SHAP branch starts
  #     them just before it explains the samples, so a rerun that reads the
  #     saved values back starts none. With one thread, one core, or one
  #     sample to explain, SHAP runs in this R session, one sample after
  #     another, without future.
  #   - mlp and tabpfn: always in this R session, one sample after another
  #     (for them "perm" gives SHAP, see importance_method_used above):
  #       - mlp: torch keeps the network outside R, and R reaches it through
  #         an "external pointer" (an address valid only in the R process
  #         that made it). The copy a worker gets is empty, and its
  #         predictions stop with "external pointer is not valid";
  #       - tabpfn: it already runs on the GPU (or on several cores), and R
  #         workers on top would only compete for it.
  # perm_workers and shap_workers come from importance_worker_count()
  # (R/tabflux_prediction_helpers.R), which also keeps them to the cores this
  # R process may use (parallelly::availableCores(), as for num_threads
  # "auto" in step 03): more would not run faster, and parallelly refuses to
  # start more than three times as many, which would stop the run here,
  # after all the computing before it. Before, only shap_workers was kept to
  # the cores, so a num_threads above three times the cores (a config
  # written for a larger machine) stopped permutation importance.
  # Why SHAP in this R session runs without future, and why perm with one
  # thread (or one core) still gets one worker process: run in this R
  # session (future's "sequential" plan), FeatureImp, or future_lapply() as
  # the SHAP branch calls it, has future attach here every package loaded so
  # far, and conflicted (step 02) then stops the run on a function name that
  # two of them share ("[conflicted] set_names found in 2 packages"). This is also
  # why permutation importance cannot run for mlp and tabpfn. Asked for a
  # single worker, future would do the work in this R session, unless the 1
  # is wrapped in I() ("take it as it is"). Larger numbers stay as they are:
  # I() would also switch off the check (of the parallelly package) that
  # refuses to start far more worker processes than the cores this R process
  # may use.
  # Each worker attaches every package loaded in this R session (about
  # 0.4 GB in the container image) and holds its own copy of the model and
  # of the training table; a SHAP worker also needs, while it explains a
  # sample, the memory one sample takes here (iml's table of 2 x
  # shap_sample_size x taxa rows, one column per taxon, and the copies the
  # model makes of it). So the memory used grows with the number of
  # workers. Each computes on one thread: the model predicts with its own
  # thread setting, which step 14 sets to one thread, and
  # with_importance_workers() starts each worker with OMP_NUM_THREADS set to
  # 1, so data.table (the table package of mlr3 and iml) uses one thread
  # there too, instead of half the machine's cores in every worker. This R
  # session keeps its threads. (OpenBLAS, the library for matrix arithmetic,
  # keeps its threads in the workers, idle; see with_importance_workers().)
  # The answers the majority-class stand-in gives in a worker are reported
  # back (perm and SHAP branches below). The results are the same with any
  # number of worker processes (see the seeds in the perm and SHAP branches).
  # The workers run only while they work: with_importance_workers()
  # (R/tabflux_prediction_helpers.R) starts them right before FeatureImp in
  # the perm branch, or before the SHAP samples are explained, and stops
  # them right after, also when the work stops with an error or is
  # interrupted. Before, this block started the perm workers here and
  # stopped them only at the end of the step, so that, with the steps run
  # by hand, a stop in between left them running in the R session.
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
    # Permutation importance: shuffle one feature column at a time, breaking its
    # link to the labels, and measure how much the model's error rises. A large
    # increase = the feature matters. loss = "ce" is iml's classification error
    # (share of misclassified samples, Metrics::ce), NOT cross-entropy: iml
    # turns the probabilities into the most likely class before scoring.
    # compare = "difference" reports shuffled error minus original error.
    # n.repetitions = 100: each feature is shuffled 100 times, importance is the
    # median increase, importance.05/.95 the 5th and 95th percentile (error bars
    # below). Hard-coded, not in the config; lower it if this step is too slow.
    # The shuffles are random draws (one stream per feature, through future,
    # taken from the generator at this point): seeded here, the scores are the
    # same on every render instead of depending on what ran before, and the
    # same with any number of worker processes.
    # Did the majority-class stand-in (learner_fallback) answer some of these
    # predictions? Most of them are made in the worker processes, by copies of
    # the model whose logs stay there. The prediction function reports each
    # answer from wherever it runs (build_predict_probabilities()), and
    # collect_stand_in_rows() (both R/tabflux_prediction_helpers.R) gathers
    # those reports while FeatureImp runs; it draws no random number. Then a
    # warning and a record "importance" (report_importance_stand_in(),
    # R/tabflux_training_helpers.R).
    # FeatureImp runs inside with_importance_workers(), which starts the
    # perm_workers worker processes first and stops them when FeatureImp
    # ends (see the comment above future::plan(sequential)). Starting them
    # draws no random number, so they may start after the seed is set.
    # FeatureImp sends each worker the model and the training table, as iml
    # packs them. When future finds that more than
    # execution.future_globals_max_gb allows, it refuses before any taxon is
    # shuffled, and with_importance_workers() stops the run with a message
    # that names that setting ("what" says whose work it was). Permutation
    # importance cannot fall back to this R session (see above), and what
    # iml sends can only be measured inside FeatureImp, so there is no check
    # beforehand as for SHAP.
    set.seed(seed + 400L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    permutation_run <- with_importance_workers(perm_workers, collect_stand_in_rows(FeatureImp$new(
      temp_pred,
      loss = "ce",
      n.repetitions = 100,
      compare = "difference"
    )), what = paste0(method, ", permutation importance"))
    feat_imp <- permutation_run$value
    report_importance_stand_in(permutation_run$log, 0L, method, save_dir, "permutation importance")
    
    # One row per feature; nothing limits how many features are ranked or
    # plotted. distinct() is only a safety net against duplicated feature
    # rows in iml's results table.
    feat_imp_results <- feat_imp$results %>%
      dplyr::distinct(feature, .keep_all = TRUE)

    # Plot data: the results plus a readable axis label per feature
    # (figure_labels, top of this chunk). A copy, so the CSV written below
    # keeps iml's columns only, with the model names in 'feature'.
    perm_plot_data <- feat_imp_results
    perm_plot_data$label <- label_features(perm_plot_data$feature, figure_labels)
    feat_imp_plot <- ggplot(perm_plot_data, aes(x = reorder(label, importance), y = importance)) +
      geom_bar(stat = "identity", fill = "mediumseagreen") +
      geom_errorbar(aes(ymin = importance.05, ymax = importance.95), width = 0.4) +
      coord_flip() +
      labs(
        title = paste("Permutation importance of", methods[[method]], "model"),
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
    # The config asked for permutation importance, which cannot run for mlp
    # and tabpfn (see importance_method_used at the top of this step): say
    # so, and which files to read instead. Here, at the start of the SHAP
    # branch, the warning appears only when SHAP values are shown, computed
    # or read back; a model whose fit failed gets the skip warning instead.
    if (importance_method_used != importance_method) {
      report_warning(sprintf(
        "%s, importance: importance.method is 'perm', but permutation importance cannot run for mlp and tabpfn (their fitted model lives outside R, so it cannot be copied into the worker processes permutation importance uses, and in the run's own R process it stops on a package conflict). The best model, %s, is explained with SHAP instead: see metrics/shap_importance.csv, shap_values.csv and shap_class_contributions.csv and the figures importance_shap and importance_by_class; no permutation_importance.csv is written.",
        method, method
      ), call. = FALSE)
    }

    # Shapley values: phi = how far a feature's value in one sample moved the
    # predicted probability of a class away from the average prediction
    # (positive = towards that class). iml does one sample at a time: the
    # samples are explained one after another in this R session, or shared
    # out to worker processes (shap_in_workers, set above); mean |phi| per
    # feature then gives a global ranking.
    # shap_row_ids = at most shap_max_rows training rows (tabpfn_shap_max_rows
    # for TabPFN, which is very slow per prediction), chosen above.
    #
    # Same values on every render, computed once:
    #  * The model's probabilities on the background table (temp_tab) are made
    #    first (stored_reference_prediction(), R/tabflux_prediction_helpers.R).
    #    iml reuses them for every explained sample, and they identify the
    #    model in the check below. Made before the samples are explained,
    #    they do not fall between the first sample's seed and its random
    #    draws, and the worker processes get them ready-made.
    #  * Each explained sample draws from its own seed: the run seed + 400 +
    #    its row id. Its values then depend on the model, the data and that
    #    sample only: not on which other samples are explained, in which
    #    order, in which R process, or on what ran earlier in the render.
    #  * The values are saved in the run folder (<method>_shap_values.rds),
    #    together with what they depend on (shap_inputs below: the training
    #    samples and their classes, the samples explained, the SHAP settings,
    #    the seed, the model's settings and package versions) and the model's
    #    probabilities on the training samples. A re-render that finds all of
    #    it unchanged reads the values back instead of computing them again
    #    (saved_shap_matches()); any difference, and they are computed anew.
    #    For TabPFN that saves about 10 s per sample.
    # The stored prediction is made inside collect_stand_in_rows()
    # (R/tabflux_prediction_helpers.R), which keeps the answers the
    # majority-class stand-in may give for it, for the stand-in check below.
    # Gathering them draws no random number.
    reference_run <- collect_stand_in_rows(stored_reference_prediction(predict_with_cache, imodel))
    reference_prob <- reference_run$value
    shap_inputs <- list(
      shap_code_version = 1L,   # raise it when the computation below changes, so older saved values are not reused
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
      # (R/tabflux_prediction_helpers.R) makes the function that explains one
      # sample, given its position i in temp_tab: the sample's own seed, iml's
      # Shapley$new() on temp_pred with shap_sample_size draws, and back come
      # the values with the column sample_id = i, and the model calls and
      # repeated requests the sample cost. The function carries what it needs
      # with it, so it gives the same values in this R session and in a
      # worker process.
      #  * In worker processes (shap_in_workers, set above), if they can
      #    receive explain_sample: future refuses to send a worker more than
      #    execution.future_globals_max_gb allows. shap_fits_in_workers()
      #    (R/tabflux_prediction_helpers.R) measures explain_sample as future
      #    does, before the workers start; if future would refuse it, the
      #    samples are explained in this R session instead (lapply() below),
      #    with a note that names the setting to raise. The values are the
      #    same either way. Before, future's refusal stopped the run here.
      #    with_importance_workers() starts shap_workers worker processes and
      #    stops them once the samples are explained, or the work stops with
      #    an error or is interrupted. future.apply's
      #    future_lapply() cuts shap_row_ids into one block per worker, sends
      #    each block to its worker together with explain_sample (and so with
      #    the model and the table), and returns the results in the order of
      #    shap_row_ids.
      #    future.globals = FALSE: explain_sample carries everything it needs
      #    (build_explain_sample()), so future need not search it for more
      #    objects to send. Its search would find the objects inside
      #    explain_sample and send them a second time, separately, and every
      #    copy counts against execution.future_globals_max_gb (and takes
      #    memory in each worker). iml's FeatureImp sends its workers what they
      #    need the same way in the perm branch.
      #    future.seed = TRUE: future gives each sample a random stream of its
      #    own, which the sample's seed then replaces; without it, future
      #    would warn that the samples draw random numbers.
      #    future.packages = loadedNamespaces(): each worker attaches every
      #    package loaded in this R session, as iml's FeatureImp has its
      #    workers do in the perm branch. The predictions need the learners'
      #    packages, and the column roles that mlr3fselect (step 02) and,
      #    with dataset.pta, mlr3fairness add to every task; the model names
      #    only the learners' packages. With the list of permutation
      #    importance, the SHAP workers have what the perm workers have; a
      #    shorter list would have to be checked for every learner and
      #    preprocessing step. Attaching takes a few seconds per worker,
      #    little next to the time SHAP takes.
      #  * In this R session (one thread, one core or one sample to explain,
      #    or workers that could not receive explain_sample): lapply(), one
      #    sample after another, without future (why: see the comment above
      #    future::plan(sequential) further up).
      # Both run inside collect_stand_in_rows(), which gathers the answers
      # the majority-class stand-in gives, wherever a prediction ran (stand-in
      # check below).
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

      # shap_run$value holds one entry per explained sample, in the order of
      # shap_row_ids. The values are stacked into one table, shap_all, with
      # dplyr::bind_rows(), as the notebook's loop did (purrr::map_dfr()
      # stacks with it), so the table is the same as before, column for
      # column. The model calls are added up for the printout below.
      shap_results <- list()
      shap_model_calls <- model_calls_before
      shap_reused_calls <- reused_calls_before
      for (one_sample in shap_run$value) {
        shap_results[[length(shap_results) + 1L]] <- one_sample$results
        shap_model_calls <- shap_model_calls + one_sample$model_calls
        shap_reused_calls <- shap_reused_calls + one_sample$reused_calls
      }
      shap_all <- dplyr::bind_rows(shap_results)

      # What the step cost in model calls (see cache_reference_predictions()):
      # one per explained sample plus one for the stored table, instead of three
      # per sample. The counter attached to predict_with_cache counts the calls
      # made in this R session: the stored table, made before the samples, and
      # every sample's calls when the samples are explained in this R session.
      # A worker process counts in its own copy of the counter, which stays
      # there. So the count printed is the counter as it stood before the
      # samples, plus what each sample returned, wherever it ran: the same
      # number on both paths.
      cat(sprintf(
        "SHAP: %d samples explained with %d model prediction calls (%d repeated requests answered from one stored prediction).\n",
        length(shap_row_ids), shap_model_calls, shap_reused_calls
      ))
      # Did the majority-class stand-in answer some of SHAP's predictions
      # (learner_fallback: a prediction that failed, or samples the model
      # left without probabilities)? Its answers ignore the taxa, so the
      # values of the samples they touch are not the model's. The answers
      # come from collect_stand_in_rows(), for the stored prediction and for
      # the samples: in a worker process the model's log belongs to the
      # worker's copy of the model and stays there, so the prediction function
      # sends each answer on (build_predict_probabilities()), from this R
      # session and from the workers alike. Then a warning and a record
      # "importance" (report_importance_stand_in(),
      # R/tabflux_training_helpers.R), and the values are shown in this
      # report but not saved, so the next run computes them again instead of
      # reading them back. Otherwise they are saved. (Before, the notebook
      # flagged samples that got 0 for every taxon, a guess that also caught
      # models that are simply certain about a sample.)
      shap_stand_in_rows <- data.table::rbindlist(list(reference_run$log, shap_run$log))
      n_stand_in_predictions <- report_importance_stand_in(shap_stand_in_rows, 0L, method, save_dir, "SHAP")
      if (n_stand_in_predictions == 0) {
        # Under a temporary name first, renamed once complete
        # (write_complete_file(), R/tabflux_config_helpers.R): a run stopped
        # during the save leaves the earlier file or none, never one cut short.
        write_complete_file(saveRDS, list(inputs = shap_inputs, reference_prob = reference_prob, shap_all = shap_all), shap_file)
      }
    }
    
    # Aggregate raw per-sample Shapley values into a global importance score:
    # mean |phi| across all samples and all classes. Higher = feature has a
    # larger average impact on model predictions regardless of direction.
    shap_agg <- shap_all %>%
      dplyr::group_by(feature) %>%
      dplyr::summarise(mean_abs_phi = mean(abs(phi)), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(mean_abs_phi))
    # (group_by(feature) already collapses samples and classes into one row
    # per feature, so nothing limits how many features are ranked)

    # Plot data: the ranking plus a readable axis label per feature
    # (figure_labels, top of this chunk). A copy, so shap_importance.csv below
    # keeps its two columns, with the model names in 'feature'.
    shap_plot_data <- shap_agg
    shap_plot_data$label <- label_features(shap_plot_data$feature, figure_labels)
    feat_imp_plot <- ggplot(shap_plot_data, aes(x = reorder(label, mean_abs_phi), y = mean_abs_phi)) +
      geom_bar(stat = "identity", fill = "royalblue3") +
      coord_flip() +
      labs(
        title = paste("Mean |Shapley values| of", methods[[method]], "model"),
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

    # Per-sample SHAP export. Two fixes over the plain iml output:
    #  * sample_id from the SHAP loop is a POSITION in the training subset, not
    #    a task row id — translate through task_train$row_ids before joining
    #    sample names, or they are misaligned whenever the training task is a
    #    filtered subset of the full table.
    #  * iml's feature.value shows the value the MODEL saw (normalized), so the
    #    raw read count and the relative abundance are attached as well.
    shap_export <- shap_all %>%
      dplyr::mutate(row_id = task_train$row_ids[sample_id]) %>%
      dplyr::left_join(sample_lookup, by = "row_id")

    # tab_counts = raw counts kept aside in the Normalize Abundances chunk;
    # tab = the normalized table the models were trained on; library_sizes =
    # per-sample read totals from the same chunk. row_ids and sample_lookup
    # (Define Task chunk) translate task row ids back to sample names.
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
    #                   not vary;
    #   direction     – its sign in words: "more of it: higher P(class)",
    #                   "more of it: lower P(class)" or "no variation".
    # Why not the signed mean as the direction: SHAP values are measured
    # against the average prediction, so over the explained samples a taxon's
    # pushes up and down largely cancel. The signed mean is not a direction
    # and hides strong taxa: on the cFMD category run, S. thermophilus on dairy
    # has a signed mean of -0.001 but a mean |phi| of 0.114.
    shap_class_table <- shap_class_summary(shap_export)

    # The figure: the strongest taxa of each class by mean |phi|, coloured by
    # direction. Multi-class: one panel per class. Binary: one panel for the
    # positive class (set in the Preprocess Data chunk), so the colours point
    # the same way as every binary metric.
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
# The importance's own workers have stopped already, when their work ended
# (with_importance_workers(), R/tabflux_prediction_helpers.R); this line
# leaves no plan behind for whatever runs after the step, also when it was
# set by other code run by hand in this R session.
future::plan(sequential)

}  # end of the if-block skipped when importance.method = "none"

# Every answer of the majority-class stand-in in this run, in one table: the
# last step writes metrics/stand_in_log.csv once more
# (gather_stand_in_log(), R/tabflux_training_helpers.R) and, if the stand-in
# answered at all, prints the table, so the report ends with the full list.
stand_in_log <- gather_stand_in_log(save_dir, metrics_dir, names(methods))
if (nrow(stand_in_log) > 0) {
  cat("\nAnswers of the majority-class stand-in in this run (metrics/stand_in_log.csv):\n")
  print(stand_in_log, row.names = FALSE)
}
# ---- End of step code ----
