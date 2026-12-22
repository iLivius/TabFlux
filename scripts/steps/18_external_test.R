# =============================================================================
# Step 18 of 19: External Test Set
# =============================================================================
# Why this step
#   Steps 14 and 15 score the models on samples of the training dataset. An
#   independent dataset (another study or site; config input.test_*) shows
#   whether they hold on data that played no part in any decision. It gets the
#   training preparation, so score differences come from the samples. Samples
#   labelled with a training class are scored; the rest (controls, extra
#   conditions) get probabilities and quality-control (QC) numbers only.
#
# Takes in
#   - step 14: learners_best, bench_df, bench_spread, best_model_id,
#     best_method, platt_cal
#   - step 09 (cut by step 11 when selecting is on): task_train
#   - step 08: norm_feat_cols, level_read_totals
#   - step 06: tab$target, dataset_attr, bmr_measures, positive_class
#   - step 05: build_feature_matrix(), feature_name_map, aggregate_requested,
#     feature_level
#   - step 03: external_test_configured, test_*_path, test_group, target,
#     normalization, pseudocount, relative_to, eval_prior_correction, seed,
#     save_dir, metrics_dir
#   - step 02: methods
#   - files: the input.test_* tables; stand_in.csv (run folder, outer_fold_NN/)
# What it does (blocks 1-6 below; without input.test_counts_path only a note)
#   1. Builds the external samples x taxa table at the modelled rank (stops at
#      SGB level, and at ASV level without sequence-based IDs).
#   2. Aligns it to the reference taxa (missing -> zero, unknown -> dropped).
#   3. QC per sample; normalises the samples with reads in the reference taxa.
#   4. Reads labels and groups (input.test_group) from the metadata.
#   5. Every model predicts; with 2+ scoreable samples also metrics, bootstrap
#      95 % intervals and metrics per group.
#   6. Writes the tables and draws the figures.
# Produces (no later step uses this step's objects)
#   - in metrics/, for the user (docs/reference/output.md; no later step or the
#     wrapper reads them): external_predictions.csv (always);
#     per_class_recall_external.csv (1+ scoreable sample);
#     external_test_metrics.csv, external_test_metrics_ci.csv (2+);
#     external_test_metrics_by_group.csv (a group with 2+);
#     external_calibration.csv (Platt calibration, 2+)
#   - rows "external test set" in stand_in.csv and metrics/stand_in_log.csv
#     -> step 19, which gathers the rows again
#   - In the report: notes, counts, warnings, the tables, up to four figures
# Random numbers: the bootstrap calls set.seed(seed) once per model (all get
#   the same 1000 redraws); predictions and the last figure's jitter set none.
# Run by hand: run steps 01 to 17 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs all 19.
# Former notebook chunk: "external test" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# The external data get the training preparation, in this order:
#   1. the same rank, with the same code (build_feature_matrix(), step 05);
#   2. aligned to the reference taxa: taxa the models know but this dataset
#      lacks become zeros; taxa the models never saw are dropped and counted
#      (the count says how foreign the dataset is);
#   3. normalised per sample with the same method and pseudocount, reusing
#      nothing estimated from the training samples;
#   4. cut to task_train's taxa (those left after feature selection, the same
#      for every model), then predicted by each model.
# The order matters: by default normalisation divides each sample's counts by
# their sum over the table's taxa (TSS, total-sum scaling), and CLR also
# subtracts the sample's mean log-abundance over those taxa. Aligning first
# makes the table's taxa the training taxa, as in step 08; normalising before
# the cut keeps both independent of which taxa feature selection kept.
#
# Without input.test_counts_path: a note in the report, nothing else. The rest
# of the step sits in the else-block below (not indented), closed at the end.
if (!external_test_configured) {
  report_note("No external test set configured (input.test_counts_path is empty); skipping.")
} else {

# ── 1. Read and aggregate ─────────────────────────────────────────────────────
# The three-file layout of the training input (step 05): a counts table
# (input.test_counts_path; first column the feature ID, then one column of raw
# counts per sample), a taxonomy table keyed by the same feature IDs
# (input.test_taxa_path) and a metadata table keyed by sample name
# (input.test_meta_path, read in block 4). integer64 = "double" reads very
# large counts as ordinary numbers, as step 05 does. The feature IDs (made
# unique) become the row names; the remaining columns are the samples.
ext_counts_dt <- fread(test_counts_path, check.names = FALSE, showProgress = FALSE, integer64 = "double")
ext_counts_df <- as.data.frame(ext_counts_dt)
ext_feature_ids <- make.unique(as.character(ext_counts_df[[1]]))
ext_counts_df[[1]] <- NULL
rownames(ext_counts_df) <- ext_feature_ids

# Taxonomy table: needed to aggregate to a rank (and, at ASV level, for the
# sequence column that makes IDs comparable across datasets). Its rows are put
# in the counts' order, so the two tables line up feature by feature; extra
# rows are dropped, and a counted feature without a row stops the step.
ext_taxa_df <- NULL
if (nzchar(test_taxa_path)) {
  ext_taxa_df <- as.data.frame(fread(test_taxa_path, check.names = FALSE, showProgress = FALSE))
  ext_match <- match(ext_feature_ids, make.unique(as.character(ext_taxa_df[[1]])))
  if (anyNA(ext_match)) {
    stop(sprintf("%d external test feature(s) missing from '%s'.",
                 sum(is.na(ext_match)), basename(test_taxa_path)))
  }
  ext_taxa_df <- ext_taxa_df[ext_match, , drop = FALSE]
}

# Without aggregation (aggregate_requested FALSE, set by step 05 at ASV or SGB
# level) the step needs ASVs named by their sequence: IDs like ASV_12 are
# numbered per dataset, so only the sequence links an ASV across datasets. It
# stops unless step 05 named the training ASVs by sequence hash (ASV_ + 12
# hexadecimal characters) and the external taxonomy has a 'sequence' column,
# from which build_feature_matrix() makes the same hashes. SGB codes are not
# sequence hashes, so at SGB level the step always stops here: an external
# test set at SGB level is not supported.
if (!aggregate_requested) {
  ext_has_seq <- !is.null(ext_taxa_df) &&
    any(tolower(names(ext_taxa_df)) == "sequence")
  train_ids_hashed <- all(grepl("^ASV_[0-9a-f]{12}$", feature_name_map$feature_original))
  if (!ext_has_seq || !train_ids_hashed) {
    stop(
      "External test prediction at ASV level needs sequence-based feature IDs ",
      "on BOTH sides (a 'sequence' column in both taxon tables). Without them, ",
      "IDs like 'ASV_12' name different organisms in each dataset and any join ",
      "would silently match unrelated features. Aggregate to a taxonomic rank, ",
      "or provide the sequences."
    )
  }
}

# The samples x taxa table, made by the code that made the training table
# (build_feature_matrix(), step 05; it also reads aggregate_requested,
# tax_level_key and input_source). At a rank it sums the reads of each taxon,
# drops the reads not assigned there and reports how many were kept; at ASV
# level it names each ASV by its sequence hash.
ext_matrix <- build_feature_matrix(
  feature_counts = ext_counts_df,
  feature_ids = ext_feature_ids,
  taxa_info = ext_taxa_df,
  label = "External test"
)
# Every read of each external sample, counted before the aggregation: the
# total that preprocessing.relative_to "all_reads" divides by (block 3).
ext_total_reads <- attr(ext_matrix, "sample_total_reads")

# ── 2. Align to the training feature space ────────────────────────────────────
# The reference: every taxon of the training table before feature selection
# (norm_feat_cols, step 08; also saved as reference_features.csv). These are
# the models' column names, made R-safe by step 05, while the external table
# carries the original taxon names, so feature_name_map (step 05: model name
# <-> original taxon name) translates them first.
# align_features_to_reference() (R/tabflux_data_helpers.R) returns the counts
# on exactly the reference columns (missing taxa as zeros, unknown ones
# dropped) and, per sample, the reads for the QC table below.
reference_map <- feature_name_map[feature_name_map$feature_model %in% norm_feat_cols, ]
alignment <- align_features_to_reference(ext_matrix, reference_map$feature_original)

# In the report: sample and taxon counts, and how many taxa are shared with
# the training data, new (dropped) or absent here (zero-filled).
cat(sprintf(
  "\nExternal test set: %d samples, %d features at the '%s' level.\n",
  nrow(ext_matrix), ncol(ext_matrix), feature_level
))
cat(sprintf(
  "Feature alignment: %d shared with training, %d novel (dropped), %d unseen here (zero-filled).\n",
  ncol(ext_matrix) - length(alignment$novel_features),
  length(alignment$novel_features),
  length(alignment$missing_features)
))

ext_aligned <- alignment$data
# Back to the models' column names: the aligned columns follow reference_map's
# order, so the names match one to one.
colnames(ext_aligned) <- reference_map$feature_model

# ── 3. QC per sample, then normalize ──────────────────────────────────────────
# One QC row per sample, written with the predictions to
# external_predictions.csv (block 6) and not printed in the report. Reads are
# counted at the modelled rank (reads not assigned there are already gone, as
# for the training data): all of them, those in the reference taxa (the only
# ones the models see) and their percentage.
ext_qc <- data.frame(
  Sample = rownames(ext_aligned),
  reads_at_rank = alignment$reads_total,
  reads_in_reference = alignment$reads_covered,
  pct_reads_in_reference = round(alignment$pct_reads_covered, 1),
  # TRUE when the reads in the reference taxa are fewer than those of the
  # shallowest sample normalised in step 08 (level_read_totals, same rank;
  # internal test samples included): far below any training depth a
  # prediction is unreliable however the counts are scaled. Counted in the
  # reference taxa, because a sample full of unknown taxa would otherwise
  # look deep while the model sees little of it.
  below_training_min_depth = alignment$reads_covered < min(level_read_totals),
  row.names = NULL
)

# Samples with no reads in the reference taxa (reads_in_reference = 0) have an
# all-zero aligned row: nothing to predict from, and with relative_to "level"
# normalize_abundance() would stop the step on their zero total. Two cases end
# here: no reads at this rank, or reads only in taxa the models never saw
# (dropped in block 2), which a check on reads_at_rank would miss. They skip
# normalisation and prediction and keep a QC row in the export (block 6).
ext_empty <- ext_qc$Sample[ext_qc$reads_in_reference == 0]
if (length(ext_empty)) {
  report_note("External sample(s) with no reads in the model's reference taxa ",
          "(none at this rank, or only taxa the model never saw); no prediction possible: ",
          paste(ext_empty, collapse = ", "))
}
ext_usable <- setdiff(rownames(ext_aligned), ext_empty)
# What each sample is divided by, as in training (preprocessing.relative_to):
# "level" (the default; NULL here) = its reads in the reference taxa, the row
# sums; "all_reads" = every read of the sample, counted before aggregation.
ext_totals <- if (relative_to == "all_reads" && !is.null(ext_total_reads)) {
  unname(ext_total_reads[ext_usable])
} else {
  NULL
}
# Normalised like the training data in step 08 (normalize_abundance(),
# R/tabflux_data_helpers.R): same method and pseudocount, each sample on its
# own, so nothing is estimated from other samples.
ext_norm <- normalize_abundance(
  ext_aligned[ext_usable, , drop = FALSE],
  method = normalization,
  pseudocount = pseudocount,
  totals = ext_totals
)$data

# ── 4. Metadata: labels and grouping are both optional ────────────────────────
# The metadata table: its first column is the sample name (made unique, used
# as row names). A sample without a row gets no label and no group; a note
# lists such samples.
ext_meta_dt <- fread(test_meta_path, check.names = FALSE, showProgress = FALSE)
ext_meta <- as.data.frame(ext_meta_dt)
rownames(ext_meta) <- make.unique(as.character(ext_meta[[1]]))

meta_missing <- setdiff(rownames(ext_aligned), rownames(ext_meta))
if (length(meta_missing)) {
  report_note("External sample(s) without metadata row: ", paste(meta_missing, collapse = ", "))
}

# Labels come from the column named by dataset.target, as in training; without
# that column the step only predicts. class_levels = the training classes (the
# levels of tab$target: step 06 names the class column "target"; step 05
# makes a non-numeric class column a factor, step 09 a numeric one). A label
# outside them (a control, an extra treatment) makes the sample
# prediction-only.
class_levels <- levels(tab$target)
ext_label <- if (target %in% names(ext_meta)) {
  as.character(ext_meta[rownames(ext_aligned), target])
} else {
  report_note(sprintf("No '%s' column in the external metadata: predictions only, no metrics.", target))
  rep(NA_character_, nrow(ext_aligned))
}
# Groups for the metrics per group: the column input.test_group, when set.
ext_group <- if (nzchar(test_group) && test_group %in% names(ext_meta)) {
  as.character(ext_meta[rownames(ext_aligned), test_group])
} else {
  if (nzchar(test_group)) {
    # A typo here would otherwise just silently produce no per-group output.
    report_warning(sprintf(
      "input.test_group is '%s' but the external metadata has no such column (available: %s). Per-group metrics are skipped.",
      test_group, paste(names(ext_meta), collapse = ", ")
    ))
  }
  rep(NA_character_, nrow(ext_aligned))
}

# Scoreable = labelled with a training class and predictable (reads in the
# reference taxa, block 3); only these samples enter the metrics. The report
# then gets the counts of all, scoreable and prediction-only samples.
ext_info <- data.frame(
  Sample = rownames(ext_aligned),
  group = ext_group,
  label = ext_label,
  scoreable = !is.na(ext_label) & ext_label %in% class_levels &
    rownames(ext_aligned) %in% ext_usable,
  stringsAsFactors = FALSE
)
cat(sprintf(
  "\nSamples: %d total | %d scoreable (label in {%s}) | %d prediction-only\n",
  nrow(ext_info), sum(ext_info$scoreable), paste(class_levels, collapse = ", "),
  sum(!ext_info$scoreable)
))

# ── 5. Predict with every tuned model ─────────────────────────────────────────
# Every final model of step 14 (learners_best: one per method, fit on
# task_train) predicts, not only the best one. The lists collect one table per
# model (and per model x group); block 6 binds them.
# No seed is set: ranger draws one random number per prediction call, and
# mlr3 breaks (near-)ties between class probabilities at random. The
# probabilities never depend on these draws; a tied sample's label can, but
# only with evaluation.prior_correction off (with it on, a tie goes to the
# first class).
external_predictions <- list()
external_metrics <- list()
external_group_metrics <- list()
external_ci <- list()

for (method in names(learners_best)) {
  model <- learners_best[[method]]
  # Where this model's log stands before its predictions below; after them,
  # the new rows show whether the majority-class stand-in answered
  # (preprocessing.learner_fallback: a model that ignores the taxa, used where
  # a learner fails).
  rows_before <- log_rows(model)

  # Probabilities for every usable sample, labelled or not. predict_newdata()
  # runs the model's whole trained pipeline (step 10: e.g. imputation,
  # filters, scaling) with what it learned on the training data (the columns
  # kept, the means and SDs for scaling); nothing is re-estimated here.
  # task_train$feature_names = the taxa left after feature selection (step 11
  # cuts task_train to them when preprocessing.selecting is on); ext_norm
  # still holds the full reference list, so it is cut now, after the
  # normalisation (why the order matters: top of the step code).
  newdata <- ext_norm[, task_train$feature_names, drop = FALSE]
  # task = task_train hands mlr3 the training task's column types, class
  # levels and positive class, so the external rows (a plain data frame with
  # no target column) are interpreted exactly like training rows.
  pred_all <- model$predict_newdata(newdata, task = task_train)
  # evaluation.prior_correction (on by default): each label becomes the class
  # with the highest probability divided by its share of the training samples
  # (apply_prior_correction(), R/tabflux_training_helpers.R); the
  # probabilities stay as they are.
  if (eval_prior_correction) pred_all <- apply_prior_correction(pred_all, task_train$truth())
  # Put the predictions in the order of the samples in newdata, the order of
  # the column Sample below. mlr3 numbers the rows of newdata 1, 2, ... (its
  # row ids) and usually returns them in that order, but not when the
  # majority-class stand-in answered for the samples a learner returned
  # without probabilities (preprocessing.learner_fallback): mlr3 then puts the
  # stand-in's rows last, and by position samples would get each other's
  # predictions. Matching by row id puts every prediction next to its sample.
  sample_order <- match(seq_len(nrow(newdata)), pred_all$row_ids)
  prob_df <- as.data.frame(pred_all$prob[sample_order, , drop = FALSE])
  names(prob_df) <- paste0("prob_", names(prob_df))

  # check.names = FALSE keeps the "prob_<class>" column names exactly as
  # built: the default would run them through make.names(), and a class label
  # with a space or hyphen would then no longer match positive_prob_col below.
  external_predictions[[method]] <- data.frame(
    method = method,
    Sample = rownames(newdata),
    response = as.character(pred_all$response)[sample_order],
    prob_df,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  # Metrics (bmr_measures, step 06: the metrics to compute), only with 2+
  # scoreable samples. Those samples are predicted again through a task whose
  # target holds their labels (the prediction above has no truth), so the
  # scoring helpers of steps 14 and 15 apply unchanged.
  score_ids <- ext_info$Sample[ext_info$scoreable]
  if (length(score_ids) >= 2) {
    score_tab <- ext_norm[score_ids, task_train$feature_names, drop = FALSE]
    score_tab$target <- factor(ext_info$label[match(score_ids, ext_info$Sample)],
                               levels = class_levels)
    ext_task <- mlr3::as_task_classif(score_tab, target = "target")
    # Binary tasks (dataset_attr, step 06) keep the training positive class
    # (positive_class, step 06: dataset.positive_class, else the smaller
    # class): precision, recall, specificity, F1 and the AUCs refer to it.
    if (dataset_attr == "binary" && positive_class %in% class_levels) {
      ext_task$positive <- positive_class
    }
    pred_scored <- model$predict(ext_task)
    if (eval_prior_correction) pred_scored <- apply_prior_correction(pred_scored, task_train$truth())
    external_metrics[[method]] <- score_prediction_metrics(
      pred_scored, measures = bmr_measures
    ) %>% mutate(method = method, n = length(score_ids))
    # Bootstrap 95 % interval per metric (a single test set has no folds): the
    # scoreable samples redrawn with replacement 1000 times and rescored. A
    # redraw with one class only is skipped, so a set with one class only gets
    # no interval (NA); column n_boot_valid counts, per metric, the redraws
    # that gave a value. bootstrap_prediction_metrics()
    # (R/tabflux_prediction_helpers.R) calls set.seed(seed) without a
    # generator kind (the random-number algorithm; the active one stays,
    # normally R's default), so every model gets the same redraws. learner_id
    # keeps the method key; method and metric get the names the tables show.
    external_ci[[method]] <- bootstrap_prediction_metrics(
      pred_scored, measures = bmr_measures, n_boot = 1000L, seed = seed
    ) %>% mutate(learner_id = method, method = recode_method_labels(method),
                 metric = label_measure_name(metric))

    # Metrics per input.test_group group (e.g. site or study) with 2+
    # scoreable samples: the external counterpart of step 14's table per
    # held-out group (metrics/lodo_metrics.csv). Each group is predicted
    # again from a copy of ext_task cut to its samples.
    score_groups <- ext_info$group[match(score_ids, ext_info$Sample)]
    for (g in sort(unique(stats::na.omit(score_groups)))) {
      g_rows <- which(score_groups == g)
      if (length(g_rows) < 2) next   # a single sample cannot support a metric
      g_pred <- model$predict(ext_task$clone(deep = TRUE)$filter(ext_task$row_ids[g_rows]))
      if (eval_prior_correction) g_pred <- apply_prior_correction(g_pred, task_train$truth())
      external_group_metrics[[paste(method, g)]] <- score_prediction_metrics(
        g_pred, measures = bmr_measures
      ) %>% mutate(method = method, group = g, n = length(g_rows))
    }
  }

  # Did the majority-class stand-in answer in any prediction above? They all
  # predict external samples (all usable ones, the scoreable ones, each
  # group's), so one record covers them, counted on the usable samples: a
  # warning and a row "external test set" in stand_in.csv in the run folder
  # (save_dir); if it did not answer, an older such row is removed
  # (report_stand_in_answer(), R/tabflux_training_helpers.R).
  report_stand_in_answer(model, rows_before, method, "external test set", nrow(newdata), save_dir)
}

# Every answer of the stand-in in this run folder so far, external test set
# included, in one table: metrics/stand_in_log.csv (step 19 writes it again).
# It reads stand_in.csv in the run folder and in its outer_fold_NN/ folders,
# keeping the methods of this run (names(methods), step 02).
gather_stand_in_log(save_dir, metrics_dir, names(methods))

# ── 6. Exports ────────────────────────────────────────────────────────────────
# The export table: one row per predicted sample x method, with the label,
# group and scoreable flag (ext_info), the QC numbers (ext_qc) and the
# probabilities side by side. Samples that could not be predicted (block 3)
# are in no method's table, so the full_join with ext_info adds each of them
# once, with method and probabilities NA.
external_predictions_df <- bind_rows(external_predictions) %>%
  full_join(ext_info, by = "Sample") %>%
  left_join(ext_qc, by = "Sample") %>%
  mutate(method_label = recode_method_labels(method)) %>%
  arrange(method, group, Sample)

# Platt calibration (binary tasks, preprocessing.calibration "platt"): an
# S-curve, fitted in step 14 on the best model's out-of-fold probabilities,
# that maps a probability to the observed share of the positive class
# (platt_cal, step 14: its parameters; NULL when it did not run). Applied to
# the external probabilities of the best model only (best_model_id, step 14:
# its method key), as two extra columns: prob_<positive class>_calibrated and
# response_calibrated, labelled at platt_cal$cut (0.5, or the positive class's
# training share with the prior correction: the rule of the raw labels). The
# other models keep raw values.
if (!is.null(platt_cal) && exists("best_model_id")) {
  pos_col <- paste0("prob_", positive_class)
  neg_class <- setdiff(class_levels, positive_class)[1]
  best_rows <- !is.na(external_predictions_df$method) &
    external_predictions_df$method == best_model_id & !is.na(external_predictions_df[[pos_col]])
  # Clipped to [1e-6, 1 - 1e-6] so that the logit (qlogis) stays finite.
  raw_p <- pmin(pmax(external_predictions_df[[pos_col]][best_rows], 1e-6), 1 - 1e-6)
  cal_p <- stats::plogis(platt_cal$intercept + platt_cal$slope * stats::qlogis(raw_p))
  external_predictions_df[[paste0(pos_col, "_calibrated")]] <- NA_real_
  external_predictions_df[[paste0(pos_col, "_calibrated")]][best_rows] <- cal_p
  external_predictions_df$response_calibrated <- NA_character_
  external_predictions_df$response_calibrated[best_rows] <-
    ifelse(cal_p >= (platt_cal$cut %||% 0.5), positive_class, neg_class)   # same rule as the raw labels

  # With 2+ scoreable samples: balanced accuracy of the model's own labels
  # (raw) and of the calibrated ones, overall and per group with 2+ samples
  # -> printed under the best model's display name (best_method, step 14) and
  # written to metrics/external_calibration.csv.
  score_cal <- external_predictions_df[best_rows & external_predictions_df$scoreable, ]
  if (nrow(score_cal) >= 2) {
    # Balanced accuracy of two-class labels: the mean of the recall of the
    # positive and of the negative class. resp, truth: the predicted and the
    # true labels of the same samples. Used only for this table.
    bacc_of <- function(resp, truth) {
      mean(c(mean(resp[truth == positive_class] == positive_class),
             mean(resp[truth == neg_class] == neg_class)))
    }
    cal_rows <- list(data.frame(
      group = "OVERALL", n = nrow(score_cal),
      bacc_raw = round(bacc_of(score_cal$response, score_cal$label), 4),
      bacc_calibrated = round(bacc_of(score_cal$response_calibrated, score_cal$label), 4)
    ))
    for (g in sort(unique(stats::na.omit(score_cal$group)))) {
      gi <- score_cal$group == g
      if (sum(gi) < 2) next
      cal_rows[[length(cal_rows) + 1]] <- data.frame(
        group = g, n = sum(gi),
        bacc_raw = round(bacc_of(score_cal$response[gi], score_cal$label[gi]), 4),
        bacc_calibrated = round(bacc_of(score_cal$response_calibrated[gi], score_cal$label[gi]), 4)
      )
    }
    external_calibration <- bind_rows(cal_rows)
    cat(sprintf("\nExternal balanced accuracy, %s, raw vs Platt-calibrated threshold:\n", best_method))
    print(external_calibration)
    readr::write_csv(external_calibration, file.path(metrics_dir, "external_calibration.csv"))
  }
}

# Always written: every external sample, predicted or not.
readr::write_csv(external_predictions_df, file.path(metrics_dir, "external_predictions.csv"))

# Per-class recall on the scoreable samples (written when there are any): the
# share of each class each model gets right and, for the model with the
# highest mean recall, what each class is mistaken for
# (per_class_recall_table(), R/tabflux_prediction_helpers.R; it wants the
# columns method / truth / response). The `scoreable` filter drops the
# prediction-only rows first: a control's label is not NA, so the helper's own
# NA check would keep it and count it as a miss.
external_by_class <- per_class_recall_table(
  external_predictions_df %>%
    filter(scoreable) %>%
    transmute(method, truth = label, response)
)
if (!is.null(external_by_class)) {
  cat("\nPer-class recall, external test set:\n")
  print(external_by_class, row.names = FALSE)
  readr::write_csv(external_by_class, file.path(metrics_dir, "per_class_recall_external.csv"))
}

# Overall external metrics (2+ scoreable samples): one row per method, n =
# scoreable samples, with bench_df's readable metric names
# (label_measure_name(), R/tabflux_scoring_helpers.R), so the two tables
# compare directly.
if (length(external_metrics)) {
  external_metrics_df <- bind_rows(external_metrics) %>%
    rename_with(label_measure_name) %>%
    mutate(across(where(is.numeric), ~ round(., 4))) %>%
    relocate(method, n)
  cat("\nExternal test metrics (scoreable samples):\n")
  print(external_metrics_df)
  readr::write_csv(external_metrics_df, file.path(metrics_dir, "external_test_metrics.csv"))

  # Bootstrap intervals of every metric -> external_test_metrics_ci.csv; the
  # report shows balanced accuracy and AUC (AUC in binary tasks only).
  external_ci_df <- bind_rows(external_ci) %>%
    mutate(across(where(is.numeric), ~ round(., 4))) %>%
    relocate(method, learner_id, metric)
  cat("\nExternal bootstrap 95 % intervals (balanced accuracy, AUC):\n")
  print(external_ci_df %>% filter(metric %in% c("balanced accuracy", "auc")) %>%
          select(method, metric, estimate, ci_low, ci_high))
  readr::write_csv(external_ci_df, file.path(metrics_dir, "external_test_metrics_ci.csv"))

  # Figures: benchmark vs external "dumbbells" (two dots joined by a line),
  # the outer-fold mean (bench_df; bar: +/- 1 SD across folds, bench_spread;
  # both step 14) against the external score (bar: bootstrap interval), per
  # method and metric; step 16 draws the same for the internal test set.
  # plot_dumbbell() pairs the tables by the display name in `method`, so the
  # method keys are relabelled first. This step's figures (these two and the
  # two below) are shown in the report only, not saved in figures/.
  ext_for_plot <- external_metrics_df %>%
    mutate(learner_id = method, method = recode_method_labels(method))
  ext_dumbbells <- plot_dumbbell(bench_df, bench_spread, ext_for_plot, external_ci_df,
                                 test_label = "External test")
  print(ext_dumbbells$by_method)
  print(ext_dumbbells$by_metric)
}

# Metrics per group (groups with 2+ scoreable samples), printed and written
# to metrics/external_test_metrics_by_group.csv.
if (length(external_group_metrics)) {
  external_group_metrics_df <- bind_rows(external_group_metrics) %>%
    rename_with(label_measure_name) %>%
    mutate(across(where(is.numeric), ~ round(., 4))) %>%
    relocate(method, group, n)
  cat(sprintf("\nExternal test metrics per %s:\n", test_group))
  print(external_group_metrics_df)
  readr::write_csv(external_group_metrics_df,
                   file.path(metrics_dir, "external_test_metrics_by_group.csv"))

  # Figure: balanced accuracy per group and method, n above each bar, like
  # step 14's figure per held-out group. Chance (dotted line) = 1 / number of
  # classes the models were trained on (task_train), not of the classes this
  # external set happens to contain.
  external_chance <- 1 / length(task_train$class_names)
  print(
    ggplot(external_group_metrics_df,
           aes(x = group, y = `balanced accuracy`, fill = method)) +
      geom_col(position = position_dodge(width = 0.8), width = 0.7) +
      geom_hline(yintercept = external_chance, linetype = "dotted", color = "grey40") +
      geom_text(aes(label = sprintf("n=%d", n)),
                position = position_dodge(width = 0.8), vjust = -0.4, size = 3) +
      scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.08))) +
      labs(title = "External test set: balanced accuracy per group",
           subtitle = sprintf("Dotted grey = chance (%.2f).", external_chance),
           x = test_group, y = "Balanced accuracy", fill = "Method") +
      theme_bw(base_size = 14) +
      theme(plot.title = element_text(face = "bold"))
  )
}

# Figure (binary tasks): P(positive class) of every predicted sample, per
# group (x axis) and model (panels); prediction-only samples (controls, extra
# conditions) are hollow points. The dashed line is where the labels are cut:
# the positive class's training share with the prior correction, else 0.5.
# The jitter (a random sideways spread of the points) has no seed: it changes
# only the picture.
if (dataset_attr == "binary" && nrow(external_predictions_df)) {
  positive_prob_col <- paste0("prob_", positive_class)
  if (positive_prob_col %in% names(external_predictions_df)) {
    print(
      ggplot(
        external_predictions_df %>% filter(!is.na(.data[[positive_prob_col]])),
        aes(x = group, y = .data[[positive_prob_col]],
            color = ifelse(scoreable, label, "not scored"), shape = scoreable)
      ) +
        geom_jitter(width = 0.15, height = 0, size = 3, alpha = 0.8) +
        geom_hline(yintercept = if (eval_prior_correction) mean(task_train$truth() == positive_class) else 0.5,
                   linetype = "dashed", color = "grey40") +   # where the labels are cut
        scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
        facet_wrap(~method_label) +
        labs(
          title = sprintf("External test set: P(%s) per sample", positive_class),
          x = test_group, y = sprintf("P(%s)", positive_class), color = "Label"
        ) +
        theme_bw(base_size = 14) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              plot.title = element_text(face = "bold"))
    )
  }
}

}  # end of the else-block skipped when no external test set is configured
# ---- End of step code ----
