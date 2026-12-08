# =============================================================================
# Step 18 of 19: External Test Set
# =============================================================================
# Report section "External Test Set". This code was the chunk "external test" of
# the former notebook analysis/tabflux.qmd; it is copied below unchanged, apart
# from the records of the majority-class stand-in (preprocessing.learner_fallback,
# see "The majority-class stand-in" in R/tabflux_training_helpers.R): each
# model's predictions are checked for answers of the stand-in, which are warned
# about and recorded; and each sample's prediction is matched to the sample by
# mlr3's row id rather than by position (point 5), because the stand-in's
# answers come back last.
#
# What it is for
#   An optional check on an independent dataset that played no part in training
#   (config input.test_*). Its counts are prepared exactly like the training
#   counts (same rank, taxa and normalisation), so only the biology differs, and
#   every final model predicts it. Samples labelled with a training class are
#   scored; controls and extra conditions get probabilities and quality-control
#   (QC) numbers only. With input.test_counts_path empty it only prints a note.
#
# Takes in
#   - learners_best (made by step 14 Benchmark): the final models, fit on task_train.
#   - task_train (made by step 09 Define Task; cut to the selected taxa by step
#     11 Feature Selection when preprocessing.selecting is on): the mlr3 task
#     (the samples x taxa table plus which column is the target): the taxa the
#     models use, column types, training labels.
#   - tab$target (the class column of the sample table made by step 06
#     Preprocess Data): its levels are the classes the models know.
#   - norm_feat_cols, level_read_totals (made by step 08 Normalize Abundances):
#     the taxa the training table had when step 08 normalised it, before feature
#     selection (the reference list), and each training sample's reads at the
#     modelled rank (the smallest sets the depth flag).
#   - feature_name_map, build_feature_matrix(), aggregate_requested,
#     feature_level (made by step 05 Import Data): model name <-> original taxon
#     name, and the code that made the training samples x taxa table.
#   - dataset_attr, bmr_measures (made by step 06 Preprocess Data): binary or
#     multi-class, and the metrics to compute; positive_class (from the config
#     in step 03, or the minority class picked in step 06).
#   - bench_df, bench_spread, platt_cal, best_model_id, best_method (made by
#     step 14): cross-validated scores and their spread over the folds; the best
#     model's Platt calibration, an S-curve that rescales its probabilities
#     (binary tasks with preprocessing.calibration "platt").
#   - methods (made by step 02 Methods and Libraries): only its names, the
#     methods whose stand-in records are gathered.
#   - settings from step 03 Set Parameters: external_test_configured, the
#     test_*_path settings, test_group, target, normalization, pseudocount,
#     relative_to, eval_prior_correction, seed, save_dir, metrics_dir; also
#     tax_level_key and input_source, which build_feature_matrix() reads.
#   - files: the external counts (taxa x samples) and metadata tables, and the
#     taxonomy table if set (input.test_*). From the run folder only the
#     records of the majority-class stand-in (stand_in.csv in the run folder
#     and its outer_fold_NN/ folders), gathered into metrics/stand_in_log.csv.
#
# What it does
#   1. Reads the counts and, if set, the taxonomy (its rows put in the counts'
#      order; stops if a counted taxon has no taxonomy row) and makes a samples
#      x taxa table at the modelled rank with build_feature_matrix(), which
#      stops at a rank when there is no taxonomy. Without aggregation (ASV or
#      SGB level) it stops unless the training IDs come from sequences and the
#      external taxonomy has a 'sequence' column: IDs like ASV_12 do not match
#      across datasets. SGB IDs never come from sequences, so at SGB level the
#      step always stops here.
#   2. Lines it up with the reference taxa (align_features_to_reference(),
#      R/tabflux_data_helpers.R): taxa the model knows but this dataset lacks
#      become zero columns; taxa the model never saw are dropped and counted.
#   3. QC per sample: reads at the rank, reads in the reference taxa (and %),
#      and a flag when the latter fall below the smallest level_read_totals.
#      Samples with no reads in the reference taxa get no prediction; the rest
#      are normalised per sample like the training data (normalize_abundance():
#      same method and pseudocount, total chosen by preprocessing.relative_to).
#   4. Reads labels (target column) and groups (test_group) from the metadata,
#      both optional. Scoreable = predicted and labelled with a training class.
#   5. For each model: class probabilities on task_train's taxa for every
#      predicted sample, each matched to its sample by row id; with
#      evaluation.prior_correction on (the default) the label is the class
#      with the highest probability divided by its share of the training
#      samples. With 2+ scoreable samples also metrics, a bootstrap
#      95 % interval per metric (the metrics recomputed on 1000 random
#      resamples of the scored samples), and metrics per test_group group (2+
#      samples). The model's log is then checked for answers of the
#      majority-class stand-in (learner_fallback), which are warned about and
#      recorded ("external test set").
#   6. One export table: a row per predicted sample x model, plus each
#      unpredictable sample once. With Platt calibration the best model also
#      gets a calibrated probability and label, and a raw-vs-calibrated
#      balanced-accuracy table. Then per-class recall, metric tables, figures.
#
# Produces
#   - objects (external_predictions_df, external_metrics_df, ...): not used later.
#   - files in the run folder, metrics/: external_predictions.csv (always),
#     per_class_recall_external.csv (any scoreable sample),
#     external_test_metrics.csv and external_test_metrics_ci.csv (2+ scoreable
#     samples), external_test_metrics_by_group.csv (a test_group group with 2+
#     scoreable samples), external_calibration.csv (Platt, 2+ scoreable
#     samples) -> read by the user (docs/reference/output.md); no later step or
#     wrapper reads them.
#   - the rows "external test set" of stand_in.csv in the run folder (answers
#     of the majority-class stand-in), and metrics/stand_in_log.csv written
#     again -> step 19, the user
#   - in the report: the skip note, or build_feature_matrix()'s notes (taxa
#     assigned, reads kept at the rank), sample and taxon counts, notes on
#     unpredictable samples or missing metadata, a warning when the test_group
#     column is not in the metadata, any stand-in warnings, the tables, and up
#     to four figures (printed only, no files): benchmark vs external score (by
#     method, by metric), balanced accuracy per group, P(positive class) per
#     sample (binary only).
#
# Random numbers
#   - Bootstrap intervals (2+ scoreable samples): set.seed(seed) inside
#     bootstrap_prediction_metrics() (R/tabflux_prediction_helpers.R), once per
#     model, then 1000 resamples: the same for every model. It names no
#     generator kind (random-number algorithm), so it keeps the one active at
#     that moment (normally R's default).
#   - Predictions set no seed: ranger takes one random number per prediction
#     call and mlr3 breaks (near-)ties between class probabilities at random.
#     Probabilities do not depend on these draws; a tied sample's label can, but
#     only when evaluation.prior_correction is off (with it on, a tie goes to
#     the first class).
#   - geom_jitter in the P(positive class) figure (no seed): changes only the picture.
#
# To run it by hand: run steps 01 to 17 first in the same R session;
# normally scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md).
# =============================================================================

# ---- Step code (moved from the notebook chunk "external test") ----
# Predict an independent dataset with every tuned model.
# Input: the three external files from the config (test_counts_path,
# test_taxa_path, test_meta_path, plus test_group for per-group metrics) and the
# fitted learners in learners_best (Benchmark chunk).
# Output: external_predictions.csv, external_test_metrics.csv and
# external_test_metrics_by_group.csv in metrics_dir, plus two figures.
#
# Every sample with at least one read in the model's reference taxa gets a
# prediction; those with none get a QC row and empty predictions (step 3).
# Metrics use only samples labelled with one of the model's classes, so
# controls and extra conditions pass through with probabilities and QC without
# distorting them.
#
# The test data is prepared exactly like the training data:
#   1. aggregate to the same taxonomic rank (same build_feature_matrix code)
#   2. align to the training feature space — features the model knows but the
#      test set lacks become zeros; features the model never saw are dropped
#      and counted (the QC signal for "how foreign is this data?")
#   3. normalize with the same method and pseudocount — per sample, reusing no
#      parameter learned from the training data
#   4. subset to the model's selected features and predict
# The order matters: normalization divides a sample's counts by its read total
# (TSS = total-sum scaling), and CLR also subtracts its mean log-abundance.
# Aligning first computes both over the training taxa; normalizing before
# subsetting keeps them independent of which features survived selection.
if (!external_test_configured) {
  report_note("No external test set configured (input.test_counts_path is empty); skipping.")
} else {

# ── 1. Read and aggregate ─────────────────────────────────────────────────────
# Same file layout as the training input (Import Data chunk): a counts table
# with features as rows, first column = feature ID, one column per sample; an
# optional taxonomy table keyed by the same feature IDs; a metadata table
# keyed by sample name. build_feature_matrix() (Import Data chunk) turns the
# counts into a samples x features matrix aggregated to the modelled rank,
# exactly as it did for the training data.
ext_counts_dt <- fread(test_counts_path, check.names = FALSE, showProgress = FALSE, integer64 = "double")
ext_counts_df <- as.data.frame(ext_counts_dt)
ext_feature_ids <- make.unique(as.character(ext_counts_df[[1]]))
ext_counts_df[[1]] <- NULL
rownames(ext_counts_df) <- ext_feature_ids

# Taxonomy table: needed to aggregate to a rank (and, at ASV level, for the
# sequence column that makes IDs comparable across datasets). Its rows are
# reordered to match the counts so the two tables line up feature by feature.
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

# At ASV level, cross-dataset feature identity only exists through sequences
# (arbitrary IDs are dataset-local, and the hash IDs derive from sequences).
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

ext_matrix <- build_feature_matrix(
  feature_counts = ext_counts_df,
  feature_ids = ext_feature_ids,
  taxa_info = ext_taxa_df,
  label = "External test"
)
# Every read of each external sample before aggregation, for relative_to:
# "all_reads" (normalized the same way as the training data, step 3 below).
ext_total_reads <- attr(ext_matrix, "sample_total_reads")

# ── 2. Align to the training feature space ────────────────────────────────────
# The reference is the full list of taxa the model was trained on, before
# feature selection: norm_feat_cols, every feature column the training table
# still had when it was normalized (also written to reference_features.csv).
# Those are sanitized model names, while the external matrix carries original
# taxon names, so translate through feature_name_map (Import Data chunk) before
# matching. align_features_to_reference() (R/tabflux_data_helpers.R) returns the
# aligned matrix plus the read bookkeeping for the QC table below.
reference_map <- feature_name_map[feature_name_map$feature_model %in% norm_feat_cols, ]
alignment <- align_features_to_reference(ext_matrix, reference_map$feature_original)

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
# Original names -> the model's sanitized feature names (same order as the reference).
colnames(ext_aligned) <- reference_map$feature_model

# ── 3. QC per sample, then normalize ──────────────────────────────────────────
# Reads here are counted at the modeled rank (reads lost to "unassigned at this
# rank" are already gone, exactly as for the training data).
ext_qc <- data.frame(
  Sample = rownames(ext_aligned),
  reads_at_rank = alignment$reads_total,
  reads_in_reference = alignment$reads_covered,
  pct_reads_in_reference = round(alignment$pct_reads_covered, 1),
  # Depth far below anything seen in training makes a prediction unreliable
  # however the numbers are scaled, so flag it. Measured on the reads the model
  # can use (inside the reference feature space): a sample full of novel taxa
  # would otherwise look deep enough while the model sees almost none of it.
  # level_read_totals = training reads per sample at the modelled level
  # (Normalize Abundances chunk), so the threshold is the shallowest training
  # sample, counted the same way.
  below_training_min_depth = alignment$reads_covered < min(level_read_totals),
  row.names = NULL
)

# Samples with no reads in the model's reference taxa (reads_in_reference = 0)
# cannot be normalized or predicted: their aligned row is all zeros. Two cases
# end here: no reads at this rank at all, or reads only in taxa the model never
# saw (dropped in step 2). Checking reads_in_reference covers both; checking
# reads_at_rank would let the second case through to normalize_abundance(),
# which then stops the whole chunk. These samples are left out of the
# normalization below and stay in the QC/prediction export with empty
# predictions rather than vanishing.
ext_empty <- ext_qc$Sample[ext_qc$reads_in_reference == 0]
if (length(ext_empty)) {
  report_note("External sample(s) with no reads in the model's reference taxa ",
          "(none at this rank, or only taxa the model never saw); no prediction possible: ",
          paste(ext_empty, collapse = ", "))
}
ext_usable <- setdiff(rownames(ext_aligned), ext_empty)
# Same total as for training (preprocessing.relative_to): the reads in the
# model's feature space by default, or every read of the external sample.
ext_totals <- if (relative_to == "all_reads" && !is.null(ext_total_reads)) {
  unname(ext_total_reads[ext_usable])
} else {
  NULL
}
ext_norm <- normalize_abundance(
  ext_aligned[ext_usable, , drop = FALSE],
  method = normalization,
  pseudocount = pseudocount,
  totals = ext_totals
)$data

# ── 4. Metadata: labels and grouping are both optional ────────────────────────
ext_meta_dt <- fread(test_meta_path, check.names = FALSE, showProgress = FALSE)
ext_meta <- as.data.frame(ext_meta_dt)
rownames(ext_meta) <- make.unique(as.character(ext_meta[[1]]))

meta_missing <- setdiff(rownames(ext_aligned), rownames(ext_meta))
if (length(meta_missing)) {
  report_note("External sample(s) without metadata row: ", paste(meta_missing, collapse = ", "))
}

# Labels are optional: with a target column in the external metadata we can
# score, without it we only predict. class_levels = the training classes
# (tab$target, Define Task chunk); only labels found in this set are
# scoreable, everything else (controls, extra treatments) is prediction-only.
class_levels <- levels(tab$target)
ext_label <- if (target %in% names(ext_meta)) {
  as.character(ext_meta[rownames(ext_aligned), target])
} else {
  report_note(sprintf("No '%s' column in the external metadata: predictions only, no metrics.", target))
  rep(NA_character_, nrow(ext_aligned))
}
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

# Scoreable = the label is one of the classes the model can predict.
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
external_predictions <- list()
external_metrics <- list()
external_group_metrics <- list()
external_ci <- list()

for (method in names(learners_best)) {
  model <- learners_best[[method]]
  # Where this model's log stands before its predictions below; after them,
  # the new rows show whether the majority-class stand-in answered.
  rows_before <- log_rows(model)

  # Probabilities for every usable sample, labeled or not. predict_newdata()
  # runs the full trained pipeline (imputation, scaling, ...) with the values
  # learned on the training data — which columns were kept, the means and
  # standard deviations used for scaling — not values recomputed here.
  # task_train$feature_names = the features that survived selection; ext_norm
  # still holds the full reference list, so subset now, after normalization
  # (see the chunk header for why the order matters).
  newdata <- ext_norm[, task_train$feature_names, drop = FALSE]
  # task = task_train hands mlr3 the training task's column types, class
  # levels and positive class, so the external rows (a plain data frame with
  # no target column) are interpreted exactly like training rows.
  pred_all <- model$predict_newdata(newdata, task = task_train)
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

  # Metrics on the scoreable subset only, via a proper task so the same
  # scoring helpers as everywhere else apply.
  score_ids <- ext_info$Sample[ext_info$scoreable]
  if (length(score_ids) >= 2) {
    score_tab <- ext_norm[score_ids, task_train$feature_names, drop = FALSE]
    score_tab$target <- factor(ext_info$label[match(score_ids, ext_info$Sample)],
                               levels = class_levels)
    ext_task <- mlr3::as_task_classif(score_tab, target = "target")
    if (dataset_attr == "binary" && positive_class %in% class_levels) {
      ext_task$positive <- positive_class
    }
    pred_scored <- model$predict(ext_task)
    if (eval_prior_correction) pred_scored <- apply_prior_correction(pred_scored, task_train$truth())
    external_metrics[[method]] <- score_prediction_metrics(
      pred_scored, measures = bmr_measures
    ) %>% mutate(method = method, n = length(score_ids))
    # Bootstrap 95 % interval per metric (the external set has no folds):
    # resample its scoreable samples and rescore; see
    # bootstrap_prediction_metrics() in R/tabflux_prediction_helpers.R.
    external_ci[[method]] <- bootstrap_prediction_metrics(
      pred_scored, measures = bmr_measures, n_boot = 1000L, seed = seed
    ) %>% mutate(learner_id = method, method = recode_method_labels(method),
                 metric = label_measure_name(metric))

    # Per-group breakdown (e.g. per site or study): the external counterpart
    # of the LODO per-dataset table.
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

  # Did the majority-class stand-in answer in any of the predictions above
  # (learner_fallback)? They all predict the external samples (all usable
  # ones, then the scoreable ones, then each group's), so one record covers
  # them, counted on the usable samples. Warned about and recorded as
  # "external test set"; otherwise an older record of it is cleared
  # (report_stand_in_answer(), R/tabflux_training_helpers.R).
  report_stand_in_answer(model, rows_before, method, "external test set", nrow(newdata), save_dir)
}

# Every answer of the stand-in so far, external test set included, in one
# table (metrics/stand_in_log.csv).
gather_stand_in_log(save_dir, metrics_dir, names(methods))

# ── 6. Exports ────────────────────────────────────────────────────────────────
# One row per predicted sample x method, with label, QC, and probabilities
# side by side. Samples that could not be predicted (no reads in the reference
# taxa, step 3) are in no method's table, so the full_join with ext_info adds
# each of them once, with method and probabilities NA — they are not repeated
# per method.
external_predictions_df <- bind_rows(external_predictions) %>%
  full_join(ext_info, by = "Sample") %>%
  left_join(ext_qc, by = "Sample") %>%
  mutate(method_label = recode_method_labels(method)) %>%
  arrange(method, group, Sample)

# Apply the Platt correction (fitted in the Benchmark chunk, training data
# only) to the BEST model's external probabilities: an extra calibrated
# probability/response column pair, plus a raw-vs-calibrated balanced-accuracy
# table overall and per group. The other models keep raw values only.
if (!is.null(platt_cal) && exists("best_model_id")) {
  pos_col <- paste0("prob_", positive_class)
  neg_class <- setdiff(class_levels, positive_class)[1]
  best_rows <- !is.na(external_predictions_df$method) &
    external_predictions_df$method == best_model_id & !is.na(external_predictions_df[[pos_col]])
  raw_p <- pmin(pmax(external_predictions_df[[pos_col]][best_rows], 1e-6), 1 - 1e-6)
  cal_p <- stats::plogis(platt_cal$intercept + platt_cal$slope * stats::qlogis(raw_p))
  external_predictions_df[[paste0(pos_col, "_calibrated")]] <- NA_real_
  external_predictions_df[[paste0(pos_col, "_calibrated")]][best_rows] <- cal_p
  external_predictions_df$response_calibrated <- NA_character_
  external_predictions_df$response_calibrated[best_rows] <-
    ifelse(cal_p >= (platt_cal$cut %||% 0.5), positive_class, neg_class)   # same rule as the raw labels

  score_cal <- external_predictions_df[best_rows & external_predictions_df$scoreable, ]
  if (nrow(score_cal) >= 2) {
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

readr::write_csv(external_predictions_df, file.path(metrics_dir, "external_predictions.csv"))

# Per-class recall on the external samples that carry a training-set label.
# The helper wants columns named method / truth / response; here the label
# lives in `label`, and the prediction-only rows (controls, extra conditions)
# are dropped by the `scoreable` filter rather than by the helper's own NA
# check, so an unlabelled sample can never be counted as a miss.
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

# Overall external metrics: one row per method, n = scoreable samples, with
# the same readable measure labels as bench_df (label_measure_name in
# R/tabflux_scoring_helpers.R) so the tables can be compared directly.
if (length(external_metrics)) {
  external_metrics_df <- bind_rows(external_metrics) %>%
    rename_with(label_measure_name) %>%
    mutate(across(where(is.numeric), ~ round(., 4))) %>%
    relocate(method, n)
  cat("\nExternal test metrics (scoreable samples):\n")
  print(external_metrics_df)
  readr::write_csv(external_metrics_df, file.path(metrics_dir, "external_test_metrics.csv"))

  external_ci_df <- bind_rows(external_ci) %>%
    mutate(across(where(is.numeric), ~ round(., 4))) %>%
    relocate(method, learner_id, metric)
  cat("\nExternal bootstrap 95 % intervals (balanced accuracy, AUC):\n")
  print(external_ci_df %>% filter(metric %in% c("balanced accuracy", "auc")) %>%
          select(method, metric, estimate, ci_low, ci_high))
  readr::write_csv(external_ci_df, file.path(metrics_dir, "external_test_metrics_ci.csv"))

  # Benchmark vs external dumbbells: the outer-fold mean (+/- SD across
  # folds) against the external score (bootstrap interval), per metric and
  # method — the same figure the Performance Comparison section draws for an
  # internal test set. The external table uses method KEYS in its method
  # column; the plot wants the display labels, hence the relabelling.
  ext_for_plot <- external_metrics_df %>%
    mutate(learner_id = method, method = recode_method_labels(method))
  ext_dumbbells <- plot_dumbbell(bench_df, bench_spread, ext_for_plot, external_ci_df,
                                 test_label = "External test")
  print(ext_dumbbells$by_method)
  print(ext_dumbbells$by_metric)
}

if (length(external_group_metrics)) {
  external_group_metrics_df <- bind_rows(external_group_metrics) %>%
    rename_with(label_measure_name) %>%
    mutate(across(where(is.numeric), ~ round(., 4))) %>%
    relocate(method, group, n)
  cat(sprintf("\nExternal test metrics per %s:\n", test_group))
  print(external_group_metrics_df)
  readr::write_csv(external_group_metrics_df,
                   file.path(metrics_dir, "external_test_metrics_by_group.csv"))

  # Balanced accuracy per group and method — the per-group answer for the
  # external data, mirroring the per-held-out-group figure for the training
  # studies. Chance is 1 / number of classes, taken from the classes the models
  # were trained on (task_train) rather than from whatever this external set
  # happens to contain: a group missing a class is still scored against all of
  # them.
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

# Probability strip: where does every sample land on the class axis, including
# the prediction-only ones (controls, extra conditions)? For binary tasks the
# y axis is P(positive class); unscoreable samples are hollow points.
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

}  # end of the if-block skipped when no external test set is configured
# ---- End of step code ----
