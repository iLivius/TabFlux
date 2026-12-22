# =============================================================================
# Step 10 of 19: Prepare Modeling Inputs
# =============================================================================
# Why this step
#   Taxon tables can hold constant or near-duplicate taxa, abundances on very
#   different scales and classes of very uneven size (learners then lean towards
#   the largest class). This step defines the preprocessing in front of every
#   learner (clean-up, optional taxon filter, scaling, optional class balancing)
#   as an mlr3pipelines graph: operations fitted on training data, then applied
#   unchanged to new data. Not fitted here: step 13 joins it to each learner, so
#   each fit learns it from its own training part only, and its settings are
#   tuned together with the learner's own.
#
# Takes in
#   - step 02: report_note(), PipeOpSmoteCapped, PipeOpADASCapped, packages
#   - step 03: smote, filtering, selecting, eval_prior_correction,
#     smote_imbalance_threshold, smote_min_samples_per_class, eval_nested,
#     learner_fallback, save_dir
#   - step 06: dataset_attr, tab (normalized by step 08)
#   - step 09: task_train, outer_resampling; step 02: methods
#   - files read: none.
# What it does
#   1. Counts the training samples per class; prints the counts and the
#      majority/minority ratio; draws a bar chart.
#   2. Turns preprocessing.smote into the balancing method used (rules below).
#   3. Where balancing would run: stops if the method is blsmote, or if
#      preprocessing.smote names one and evaluation.prior_correction is on.
#   4. Builds the graph: clean-up (robustify), taxon filter (if any), scaling,
#      balancing (if on). preprocessing.filtering: false leaves only balancing
#      (plus the fast_tuning row subsample that train_methods() adds for
#      glmnet, kknn and svm), and only when selecting is off: with selecting
#      on, filtering is forced to "minimal" (robustify and scaling stay).
#   5. Removes mlr3torch's "lazy_tensor" type (only with mlp); prints the graph.
#   6. Sets the search ranges of its tuned settings (filter share, K, dup_size).
#   7. Grouped data: stops when a tuning is certain to fail on an inner fold
#      without a class (glmnet, svm, adasyn; learner_fallback off).
# Produces
#   - training_preprocessing_pipe (the untrained graph), training_preproc_params
#     (search ranges; empty if none) -> step 13, and step 14 (nested tuning).
#   - smote, overwritten with the method used (none, smote, adasyn or balance)
#     -> step 14, to find each final learner's last preprocessing operation.
#   - filtering, overwritten ("minimal" with selecting on); unused later.
#   - files written: none.
#   - In the report: class counts and ratio, the bar chart, notes on settings
#     changed or ignored, the "Final SMOTE decision" line, the printed graph.
# Run by hand: run steps 01 to 09 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs all 19.
# Former notebook chunk: "preprocess" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# Class sizes among the training samples (task_train, made by step 09; this
# step reads only its class counts). The ratio of the largest to the smallest
# class decides below whether class balancing is switched on.
class_counts <- table(task_train$data()$target)
majority_class <- names(which.max(class_counts))
minority_class <- names(which.min(class_counts))
imbalance_ratio <- class_counts[majority_class] / class_counts[minority_class]

# Print the counts, the largest and smallest class and their ratio.
cat("\nClass Distribution Analysis:\n")
print(class_counts)
cat("\nMajority Class:", majority_class, "with", class_counts[majority_class], "instances\n")
cat("Minority Class:", minority_class, "with", class_counts[minority_class], "instances\n")
cat("Imbalance Ratio:", round(imbalance_ratio, 2), ":", "1\n")

# Bar chart of the training samples per class (ggplot2, attached in step 02).
# The counts table becomes a data frame with one row per class (target, count).
class_counts_df <- as.data.frame(class_counts)
colnames(class_counts_df) <- c("target", "count")

# Not assigned to an object, so it is printed: the step runner saves that
# figure for the report. A plain source() does not print it; run by hand,
# use source(<file>, print.eval = TRUE) to see the chart.
ggplot(class_counts_df, aes(x = target, y = count, fill = target)) +
  geom_bar(stat = "identity", width = 0.6, show.legend = FALSE) +  
  geom_text(aes(label = count), vjust = -0.5, size = 5, fontface = "bold") +
  theme_minimal(base_size = 14) +
  labs(
    title = "Class Distribution",
    x = "Target Class",
    y = "Count"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# Class balancing adds training samples to the smaller classes, so that a
# learner does not simply favour the largest one. It runs inside the learner
# graph, so only on the training part of each fit. One gate for every method:
# on only when the ratio above exceeds smote_imbalance_threshold
# (preprocessing.smote_imbalance_threshold, default 1.5) AND every class has
# at least smote_min_samples_per_class samples
# (preprocessing.min_samples_per_class, default 5): a very small class cannot
# be resampled safely. Step 03 sets both from the config.
apply_smote <- imbalance_ratio > smote_imbalance_threshold &&
  all(class_counts >= smote_min_samples_per_class)

# Which method. smote holds preprocessing.smote as step 03 read it. The SMOTE
# family (smote, blsmote, adasyn; SMOTE = synthetic minority oversampling)
# makes each new sample on the line between a sample of the smallest class and
# one of its K nearest neighbours in that class. It serves that ONE class: on
# more than two classes it closes only the biggest gap. "balance"
# (po("classbalancing")) copies rows of every smaller class until all match
# the largest, so it fits any number of classes and invents nothing. Automatic
# mode ("") picks smote on two classes, balance on more (dataset_attr, set by
# step 06: "binary" or "multi-class"); an explicit SMOTE variant on more than
# two classes becomes balance, with a note in the report (report_note(), a
# helper loaded in step 02).
smote_is_binary_only <- smote %in% c("smote", "blsmote", "adasyn")
smote_was_auto <- identical(smote, "")   # used by the prior-correction check below
if (smote == "") {
  # Automatic mode: none when the gate is closed, else by the number of classes.
  smote <- if (!apply_smote) "none" else if (dataset_attr == "binary") "smote" else "balance"
} else if (smote_is_binary_only && dataset_attr != "binary") {
  report_note(sprintf(
    "preprocessing.smote = '%s' oversamples towards a single minority class and mis-balances a %s target. Using 'balance' (classbalancing) instead.",
    smote, dataset_attr
  ))
  smote <- "balance"
}

# Gate closed (classes even enough, or a class too small): no balancing,
# whatever preprocessing.smote asked for.
if (!apply_smote) {
  smote <- "none"
}

# Balancing and evaluation.prior_correction (eval_prior_correction from step
# 03, on by default: each learner predicts the class with the largest
# probability divided by its training frequency) both correct for class
# imbalance; together they correct twice and over-predict the small classes.
# Automatic mode gives way to the correction, with a note; an explicit method
# stops the run, so that the user keeps one of the two.
if (eval_prior_correction && smote != "none") {
  if (smote_was_auto) {
    report_note("Class imbalance ratio ", round(imbalance_ratio, 1), ": class balancing is left off, because ",
            "evaluation.prior_correction already corrects the decision for the class frequencies.")
    smote <- "none"
  } else {
    stop("preprocessing.smote = '", smote, "' and evaluation.prior_correction = true both correct for ",
         "class imbalance, and together they over-predict the small classes. Set one of them off.", call. = FALSE)
  }
}

# blsmote stops the run wherever it would balance. Its method, Borderline-SMOTE
# (smotefamily's BLSMOTE()), makes new samples only from the minority samples
# near the class border: those whose C nearest neighbours (from both classes)
# are half or more, but not all, of the majority class. It stops with "K cannot
# exceed the size of DANGER" whenever a training part has K or fewer such
# samples, and with "object 'knc' not found" whenever C is 1. That depends on
# the data, the fold and C, so it cannot be checked before the tuning, which
# tries many K and C: on a subset of the amplicon demo (2 diseased and 8
# healthy samples in each of its 9 fields), one in five of the (inner fold, C,
# K) combinations with C of 2 or more stopped it. Stopping here, before feature
# selection and tuning, saves that time and names the methods that work.
# Reached only when blsmote would run: a binary target, the gate open and
# evaluation.prior_correction off.
if (smote == "blsmote") {
  stop("preprocessing.smote = 'blsmote' cannot be used: its class balancing (Borderline-SMOTE) stops ",
       "the run with \"K cannot exceed the size of DANGER\" whenever a training part has K or fewer ",
       "minority samples near the border with the majority class, which depends on the data and on the ",
       "settings tried. Set preprocessing.smote to smote, adasyn or balance.", call. = FALSE)
}

# The method actually used: none, smote, adasyn or balance. smote keeps this
# value: step 14 reads it to find the last preprocessing operation of each
# final learner's graph (the balancing one; scaling for "none").
cat("\nFinal SMOTE decision:", smote, "\n")

# No balancing operation yet; it is chosen further down.
smote_pipe <- NULL

# The preprocessing graph: a chain of pipeops (pipeline operators, package
# mlr3pipelines) joined by %>>%, each fitted on the training part of a fit,
# then applied unchanged to the samples predicted. The filters (flt()) come
# from mlr3filters. Built from preprocessing.filtering (filtering, step 03):
#   "varcor"          - robustify + variance filter (keeps the most variable
#                       taxa) + Spearman correlation filter (drops taxa that
#                       closely track another taxon)
#   "minimal" or TRUE - robustify only (forced when selecting is on, below)
#   "infogain"        - robustify + information-gain filter (keeps the taxa
#                       whose abundance says most about the class; the score
#                       step 11 uses as pre-filter)
#   FALSE             - po("nop"): the table passes through unchanged
# ppl("robustify") is a ready-made chain: drop constant columns, impute missing
# values, encode factors. po("colapply") turns whole-number and TRUE/FALSE
# columns into decimals, so every learner gets the same column types. How many
# taxa a filter keeps (filter.frac) is not set here: the tuning sets it from
# the ranges at the end of this step (a filter without it cannot be fitted).
preprocessing_pipe <- NULL

# With selecting on (preprocessing.selecting, read by step 03), the filter is
# forced to "minimal" (filtering keeps that value): the wrapper feature
# selection of step 11 (taxa chosen by refitting a model on smaller and smaller
# sets) picks the taxa, and a variance or correlation filter after it would
# drop some of them. Step 11 does not use this graph (it fits its own learners
# on task_train); the graph joins the learners in step 13, after selection.
if (selecting && !identical(filtering, "minimal")) {
  report_note(sprintf("preprocessing.filtering = '%s' is ignored because selecting is true: wrapper selection replaces filtering (forced to 'minimal').", filtering))
}
if (selecting) filtering <- "minimal"

if (filtering == "varcor") {
  preprocessing_pipe <- ppl("robustify") %>>%
    po("filter", filter = flt("variance"), id = "variance_filter") %>>%
    po("filter", filter = flt("find_correlation"), method = "spearman", id = "correlation_filter") %>>%
    po("colapply", applicator = as.numeric, affect_columns = selector_type(c("integer", "logical", "numeric")))
} else if (filtering == TRUE || filtering == "minimal" || selecting == TRUE) {
  preprocessing_pipe <- ppl("robustify") %>>%
    po("colapply", applicator = as.numeric, affect_columns = selector_type(c("integer", "logical", "numeric")))
} else if (filtering == "infogain") {
  preprocessing_pipe <- ppl("robustify") %>>%
    po("filter", filter = flt("information_gain"), id = "infogain_filter") %>>%
    po("colapply", applicator = as.numeric, affect_columns = selector_type(c("integer", "logical", "numeric")))
} else if (filtering == FALSE) {
  preprocessing_pipe <- po("nop")
} else {
  # Unreachable: step 03 rejects any other value. Kept so that a value added
  # there without a branch here stops the run.
  stop("preprocessing.filtering = '", filtering, "' has no branch in the preprocessing graph.")
}

# Scaling, for every mode but FALSE: each taxon is shifted to mean 0 and
# divided by its standard deviation (both learned on the training part), so
# abundant taxa do not dominate.
if (filtering != FALSE) {
  preprocessing_pipe <- preprocessing_pipe %>>% po("scale", center = TRUE)
}

# The balancing pipeop for the method chosen above. It comes last, after any
# scaling, so SMOTE finds neighbours on the scaled taxa. It draws random
# numbers only when a learner holding this graph is trained, under that
# learner's own seed.
#   smote   - new samples anywhere in the smaller class
#   adasyn  - as many new samples as close the gap, more of them next to
#             samples with many neighbours of the other class
#   blsmote - new samples only near the class border (stopped above)
#   balance - copies of existing rows, every class up to the largest
smote_pipe <- NULL
if (apply_smote && smote %in% c("smote", "blsmote", "adasyn", "balance")) {
  smote_pipe <- switch(smote,
    # po("smote") and po("adas") that, in a fit whose training part keeps K or
    # fewer samples of the smaller class, lower K to one less than those
    # samples, or leave the part unbalanced when they are too few even for the
    # smallest K; otherwise they run exactly as po("smote") and po("adas").
    # With too few samples smotefamily can make rows of missing values. Their
    # ids are "smote" and "adas" (the prefix of their settings below). See
    # PipeOpSmoteCapped in R/tabflux_training_helpers.R (loaded by step 02).
    smote   = PipeOpSmoteCapped$new(),
    blsmote = po("blsmote"),
    adasyn  = PipeOpADASCapped$new(),
    # Every class is brought to the size of the largest by drawing copies of
    # its own rows: works for any number of classes and invents no community.
    balance = po("classbalancing", adjust = "all", reference = "major", shuffle = FALSE),
    NULL)
}

# Add the balancing step. On a grouped task (dataset.group set) the column
# "group" travels with the task, and SMOTE and ADASYN refuse to make up values
# for it (a synthetic sample belongs to no study). The folds are drawn before
# any fit, so the grouping has done its job: inside the graph the column is
# dropped (left with no role) before any balancing method. The check looks for
# that column in tab (the working table of step 06, normalized by step 08);
# this is the only use of tab in this step.
if (!is.null(smote_pipe)) {
  if ("group" %in% names(tab)) {
    preprocessing_pipe <- preprocessing_pipe %>>%
      po("colroles", new_role = list(group = character(0))) %>>% smote_pipe
    report_note("Class balancing on a grouped task: the grouping column is dropped inside the learner graph, where it is not a feature.")
  } else {
    preprocessing_pipe <- preprocessing_pipe %>>% smote_pipe
  }
}

# mlr3torch (attached in step 02 only when mlp is picked) adds the feature type
# "lazy_tensor" ("lt") to the types many pipeops accept. On these plain numeric
# tables that type makes some pipeops fail their type checks, so it is removed
# from each pipeop's private list of accepted types; the graph then behaves as
# a plain mlr3 graph for every learner. Without mlr3torch nothing is removed.
# (po is a loop variable here; calls to po() still find the function.)
for (po_name in names(preprocessing_pipe$pipeops)) {
  po <- preprocessing_pipe$pipeops[[po_name]]
  if (!is.null(po$.__enclos_env__$private$.feature_types)) {
    if ("lt" %in% names(po$.__enclos_env__$private$.feature_types)) {
      cat(sprintf("Removing 'lazy_tensor' from %s\n", po_name))
      po$.__enclos_env__$private$.feature_types <-
        po$.__enclos_env__$private$.feature_types[
          names(po$.__enclos_env__$private$.feature_types) != "lt"
        ]
    }
  }
}

# Print the final graph, its pipeops in order, into the report.
cat("\nFinal preprocessing pipeline:\n")
print(preprocessing_pipe)

# Search ranges of the graph's tuned settings (values chosen by trying them,
# not learned from the data). train_methods() (steps 13 and 14) joins them
# with each learner's own ranges into one search space, so each learner gets
# its own best filter share or K. Names are "<pipeop id>.<setting>", e.g.
# variance_filter.filter.frac = the share of taxa that filter keeps.
# p_dbl() / p_int() (paradox) give a decimal / whole-number range. logscale =
# TRUE spaces the values tried evenly in ratio, not in equal steps (a 5-value
# grid over 0.5-1: 0.5, 0.59, 0.71, 0.84, 1); it matters more for the wider
# 0.2-1 infogain range. The list stays empty when nothing in the graph is tuned.
preproc_params <- list()

if (filtering == "varcor") {
  preproc_params <- c(preproc_params, list(
    variance_filter.filter.frac = p_dbl(0.5, 1, logscale = TRUE),
    correlation_filter.filter.frac = p_dbl(0.5, 1, logscale = TRUE)
  ))
} else if (filtering == "infogain") {
  preproc_params <- c(preproc_params,
    list(
      infogain_filter.filter.frac = p_dbl(0.2, 1.0, logscale = TRUE)
    )
  )
}

if (!is.null(smote_pipe)) {
  # K = how many nearest neighbours of the same class a new sample can be
  # drawn towards; tried from 2 to smote_k_max. The cap: without groups, when
  # the smallest class has n samples (n <= evaluation.inner_folds), every inner
  # training part keeps at least n - 1 of them, and K needs K + 1, so
  # K <= n - 2; never above 5. max(2L, ...) keeps the range valid: at the
  # default min_samples_per_class (5) the cap is at least 3; set lower, a
  # smallest class of 3 gives K = 2 where 1 would fit. Where a training part
  # keeps too few for the K tried (other fold counts, folds of whole groups,
  # outer folds), PipeOpSmoteCapped / PipeOpADASCapped lower K for that fit,
  # with a note in the report. In the tuning of xgboost and mlp the graph is
  # trained on about four fifths of each training part (the rest is held back
  # for early stopping), so K can be lowered there too, without a note.
  smote_k_max <- max(2L, min(5L, as.integer(min(class_counts)) - 2L))
  if (smote == "smote") {
    # dup_size = new samples made per real sample of the smaller class.
    preproc_params <- c(preproc_params, list(
      smote.K = p_int(2L, smote_k_max),
      smote.dup_size = p_int(1, 5)
    ))
  } else if (smote == "blsmote") {
    # Not reached while the blsmote stop above is in place; kept correct so
    # that the stop can be lifted. po("blsmote") calls the new-sample count
    # dupSize. C = the neighbours, from both classes, that decide whether a
    # sample sits near the border; it starts at 2, as with C = 1 smotefamily
    # always stops ("object 'knc' not found").
    preproc_params <- c(preproc_params, list(
      blsmote.K = p_int(2L, smote_k_max),
      blsmote.dupSize = p_int(1, 5),
      blsmote.C = p_int(2, 5)
    ))
  } else if (smote == "adasyn") {
    # ADASYN makes as many new samples as close the gap between the classes,
    # so only K is tuned.
    preproc_params <- c(preproc_params, list(
      adas.K = p_int(2L, smote_k_max)
    ))
  }
}

# The two objects steps 13 and 14 hand to train_methods().
training_preprocessing_pipe <- preprocessing_pipe
training_preproc_params <- preproc_params

# A tuning certain to stop the run, caught before the long steps.
# With dataset.group set, every grouped inner scheme holds each group out
# once, so a class found in a single group of a training part is missing
# from one inner training part. glmnet cannot be fitted there, svm cannot
# when a single class is left, and preprocessing.smote: adasyn cannot run
# there for any learner; with preprocessing.learner_fallback false each stops
# the run with its own error, which does not say why. For the final models
# that would happen in step 13, after feature selection (step 11); in a
# nested run's outer folds in step 14, after both. The check is made here,
# not in step 09, because preprocessing.smote gets its final value above
# (adasyn can become none or balance). It reads the folds only and draws no
# random numbers; training parts whose tuning a rerun reuses from the run
# folder are left out (certain_inner_fold_stop_text(),
# R/tabflux_evaluation_helpers.R).
# Inputs: task_train and outer_resampling (step 09), methods (step 02),
# eval_nested, learner_fallback and save_dir (step 03).
if (!learner_fallback) {
  # TabPFN's own ranges are single values, so the preprocessing ranges above
  # decide whether it gets inner folds: with a single setting (for example
  # adas.K from 2 to 2 on a small class), train_methods() fits it once on the
  # whole training part instead, where adasyn has every class.
  preproc_search_space <- do.call(ps, training_preproc_params)
  tabpfn_has_inner_folds <- !search_space_has_one_setting(preproc_search_space)
  certain_stop_text <- certain_inner_fold_stop_text(
    task = task_train,
    outer_resampling = outer_resampling,
    method_names = names(methods),
    preprocessing_pipe = training_preprocessing_pipe,
    nested = eval_nested,
    save_dir = save_dir,
    tabpfn_has_inner_folds = tabpfn_has_inner_folds
  )
  if (!is.null(certain_stop_text)) stop(certain_stop_text, call. = FALSE)
}
# ---- End of step code ----
