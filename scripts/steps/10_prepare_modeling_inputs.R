# =============================================================================
# Step 10 of 19: Prepare Modeling Inputs
# =============================================================================
# Report section "Prepare Modeling Inputs". This code was the chunk "preprocess"
# of the former notebook analysis/tabflux.qmd; it is copied below unchanged,
# apart from preprocessing.smote: blsmote. Where its class balancing would run,
# the step now stops the run with a message that names the methods that work:
# Borderline-SMOTE (smotefamily) stops whenever a training part has too few
# minority samples near the class border, which the tuning cannot avoid. Its
# search ranges, unused while that stop is in place, now name dupSize (the
# notebook's dup_size does not exist, and the tuning ignored it) and start C at
# 2 (C = 1 always fails); the comments above the stop and on those ranges say
# why. preprocessing.smote: smote and adasyn now use PipeOpSmoteCapped and
# PipeOpADASCapped (R/tabflux_training_helpers.R) instead of po("smote") and
# po("adas"): where a fold's training part keeps K or fewer samples of the
# smaller class, they lower K for that fit, or leave the part unbalanced,
# instead of making rows of missing values; the comments above them and on the K
# range, which assumed folds stratified by class, say so.
#
# What it is for
#   Defines the preprocessing in front of every learner: drop constant and redundant
#   taxa, put all taxa on one scale, and rebalance very uneven classes so a learner
#   does not just predict the majority class. It is an mlr3pipelines graph (steps
#   fitted on training data, then applied the same way to new data), not fitted
#   here: step 13 joins it to each learner, so it is refitted in every fold on that
#   fold's training part only.
#
# Takes in
#   - task_train (made by step 09 Define Task): the training samples with every
#     taxon; only its class counts are used.
#   - dataset_attr (step 06): "binary" or "multi-class".
#   - tab (step 06, normalized by step 08): only checked for a group column.
#   - settings from step 03: smote, filtering, selecting (preprocessing.*),
#     smote_imbalance_threshold, smote_min_samples_per_class, eval_prior_correction.
#   - report_note() and the packages attached in step 02: mlr3pipelines,
#     mlr3filters, paradox, and ggplot2 (tidyverse) for the bar chart.
#   - files: none.
#
# What it does
#   1. Counts the training samples per class, prints the counts and the majority /
#      minority ratio, and draws the class bar chart.
#   2. Balancing is on only if that ratio exceeds smote_imbalance_threshold and every
#      class has at least smote_min_samples_per_class samples; otherwise smote
#      becomes "none", whatever the config asked for. Automatic mode (smote = "")
#      picks SMOTE (new minority samples between near neighbours) for two classes
#      and "balance" (copies rows until all classes match the largest) for more.
#      On more than two classes an explicit SMOTE variant (smote, blsmote, adasyn)
#      is replaced by "balance", with a note. When balancing would apply and
#      evaluation.prior_correction is on, automatic balancing is dropped (with a
#      note) and an explicit one stops the run (both together over-predict the
#      small classes). blsmote, when it would still run after all this, stops
#      the run too (see the comment above that stop).
#   3. Builds the graph: robustify (impute, encode, drop constant columns), the
#      filter from preprocessing.filtering (varcor = variance and Spearman
#      correlation filters, infogain = information-gain filter, minimal or TRUE =
#      no filter; minimal is forced when selecting is on), scaling to mean 0 and
#      SD 1, then balancing, after dropping the group role on a grouped task (a
#      synthetic sample belongs to no study). smote and adasyn lower K in a fit
#      whose training part has too few samples of the smaller class (see the
#      header above). With filtering FALSE the table passes through unchanged
#      (no robustify, filter or scaling); only balancing, if on, is added.
#   4. Strips mlr3torch's "lazy_tensor" type from each step (matters only when the
#      MLP is picked) and prints the graph.
#   5. Sets the search ranges of the preprocessing settings tuned together with
#      each learner (step 13, and step 14's nested folds): the share of taxa each
#      filter keeps and, depending on the SMOTE variant, K (neighbours used,
#      capped by the smallest class), dup_size (new samples per real one;
#      dupSize for blsmote) and C (blsmote only: neighbours that decide whether
#      a sample sits on the class border).
#
# Produces
#   - training_preprocessing_pipe (the untrained graph) and training_preproc_params
#     (its search ranges, empty when none) -> step 13 Train models and step 14
#     Benchmark (re-tuning in nested folds).
#   - smote, now the method actually used ("none", "smote", "balance", ...) -> step
#     14, which looks that step up in each trained learner's graph. filtering is
#     overwritten too ("minimal" under selecting); nothing reads it later.
#   - files in the run folder: none.
#   - in the report: class counts and imbalance ratio, the bar chart, notes on
#     changed settings, the final balancing decision and the printed graph.
#
# Random numbers
#   None. SMOTE and class balancing draw later, when a learner holding this graph
#   is trained, under that learner's own seed.
#
# To run it by hand: run steps 01 to 09 first in the same R session;
# normally scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md). A plain source() skips the figures
# made by lines that only show a plot: run the file with
# source(<file>, print.eval = TRUE), or line by line, to see them.
# =============================================================================

# ---- Step code (moved from the notebook chunk "preprocess") ----
# Define the preprocessing that sits in front of every learner: constant and
# redundant-taxa filters, scaling, and SMOTE oversampling when needed. Decided
# from the training split only.
#
# Input: task_train from the task chunk; config values smote, filtering,
#        selecting and the smote_* thresholds from the settings chunk.
# Output: training_preprocessing_pipe (an mlr3pipelines graph) and
#         training_preproc_params (its tunable settings), both handed to
#         train_methods() in "Train models", which puts the graph in front of
#         each learner. The graph being part of the learner, its filters are
#         re-fitted inside every fold, so a fold's test part never shapes them.

# Class balance of the training split: the majority/minority ratio decides
# whether SMOTE is switched on below.
class_counts <- table(task_train$data()$target)
majority_class <- names(which.max(class_counts))
minority_class <- names(which.min(class_counts))
imbalance_ratio <- class_counts[majority_class] / class_counts[minority_class]

# Print class distribution information
cat("\nClass Distribution Analysis:\n")
print(class_counts)
cat("\nMajority Class:", majority_class, "with", class_counts[majority_class], "instances\n")
cat("Minority Class:", minority_class, "with", class_counts[minority_class], "instances\n")
cat("Imbalance Ratio:", round(imbalance_ratio, 2), ":", "1\n")

# Plot Class Distribution

# Create dataframe for plotting
class_counts_df <- as.data.frame(class_counts)
colnames(class_counts_df) <- c("target", "count")

# Plot class distribution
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

# Decide on SMOTE (synthetic minority oversampling): it invents extra
# minority-class samples by interpolating between a sample and its K nearest
# minority neighbours, so the learner does not just vote for the majority class.
# It runs inside the pipeline, so only on the training part of each fold.
# Switched on only when the imbalance exceeds the threshold AND every class has
# enough samples for the K-nearest-neighbour interpolation — a heavily
# imbalanced but tiny minority class cannot be safely oversampled.
apply_smote <- imbalance_ratio > smote_imbalance_threshold &&
  all(class_counts >= smote_min_samples_per_class)

# The SMOTE family interpolates towards ONE minority class, so on a multi-class
# target it closes the biggest gap and leaves the smaller classes as they were:
# the balance it produces is not the balance you asked for. "balance" is the
# multi-class-safe option - po("classbalancing") resamples every class towards
# the same size by drawing rows, inventing nothing.
smote_is_binary_only <- smote %in% c("smote", "blsmote", "adasyn")
smote_was_auto <- identical(smote, "")   # read below, against evaluation.prior_correction
if (smote == "") {
  # Automatic: pick the method that suits the target, not only whether to act.
  smote <- if (!apply_smote) "none" else if (dataset_attr == "binary") "smote" else "balance"
} else if (smote_is_binary_only && dataset_attr != "binary") {
  report_note(sprintf(
    "preprocessing.smote = '%s' oversamples towards a single minority class and mis-balances a %s target. Using 'balance' (classbalancing) instead.",
    smote, dataset_attr
  ))
  smote <- "balance"
}

# Every method is off when the classes are already even enough, or when a class
# is too small to resample safely.
if (!apply_smote) {
  smote <- "none"
}

# Balancing the training rows (SMOTE, classbalancing) and correcting the
# decision for the class frequencies (evaluation.prior_correction) both aim at
# balanced accuracy. Applied together they correct the imbalance twice and
# over-predict the small classes: on an 80/20 binary task balanced accuracy fell
# from 0.69 to 0.57, with the minority class predicted for 88 % of samples. The
# automatic choice defers to the correction; an explicit choice of both stops.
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

# preprocessing.smote: blsmote cannot be used where it would balance. Its
# balancing, Borderline-SMOTE (smotefamily's BLSMOTE()), makes new samples only
# from the minority samples near the class border: those whose C nearest
# neighbours (from both classes) are half or more majority, but not all. It
# stops with "K cannot exceed the size of DANGER" whenever a training part has
# K or fewer such samples, and with "object 'knc' not found" whenever C is 1.
# How many border samples a training part has depends on the data, the fold
# and C, so it cannot be checked before the tuning, and the tuning tries many
# values of K and C: on a subset of the amplicon demo that keeps 2 diseased
# and 8 healthy samples in each of its 9 fields (90 samples), one in five of
# the (inner fold, C, K) combinations with C of 2 or more stopped it, in the
# leave-one-field-out inner folds. So stop here, before feature selection and
# tuning, and name the methods that work. Reached only when blsmote would
# really run (a binary target, uneven enough classes,
# evaluation.prior_correction off): on more than two classes it became
# "balance" above, and with even classes "none".
if (smote == "blsmote") {
  stop("preprocessing.smote = 'blsmote' cannot be used: its class balancing (Borderline-SMOTE) stops ",
       "the run with \"K cannot exceed the size of DANGER\" whenever a training part has K or fewer ",
       "minority samples near the border with the majority class, which depends on the data and on the ",
       "settings tried. Set preprocessing.smote to smote, adasyn or balance.", call. = FALSE)
}

# Print final decision on SMOTE
cat("\nFinal SMOTE decision:", smote, "\n")

# Initialize SMOTE pipeline as NULL
smote_pipe <- NULL

# Build the mlr3pipelines preprocessing graph: a chain of "pipeops" (pipeline
# operators) linked by %>>%, each fitted on training data and then applied the
# same way to new data. ppl("robustify") is a ready-made preset — impute missing
# values, encode factors, drop constant columns. The colapply step turns
# whole-number and TRUE/FALSE columns into decimals so every learner sees the
# same column types. Modes (config `filtering`):
#   "varcor"   – robustify + drop zero-variance + drop highly correlated taxa (Spearman)
#   "minimal"  – robustify only (forced when wrapper feature selection follows)
#   TRUE       – same as "minimal"
#   "infogain" – robustify + keep the taxa whose abundance says most about the
#                class (information gain, the score the Feature Selection chunk
#                uses as prefilter); the fraction kept is tuned
#   FALSE      – no-op (data passes through unchanged)
# Every mode but FALSE appends scaling: each taxon shifted to mean 0 and divided
# by its standard deviation, so abundant taxa do not dominate.
preprocessing_pipe <- NULL

# Switch to minimal filtering when wrapper feature selection is active,
# otherwise the variance / correlation filters would throw away taxa the wrapper
# deliberately kept. This graph is not in front of the wrapper: the Feature
# Selection chunk runs its learners directly on task_train, and the graph is
# attached to learners only in Train models, after selection.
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
  # Unreachable: the settings chunk already rejected anything else. Here so the
  # accepted list and the branches cannot drift apart without someone noticing.
  stop("preprocessing.filtering = '", filtering, "' has no branch in the preprocessing graph.")
}

# Add scaling for filtered pipelines
if (filtering != FALSE) {
  preprocessing_pipe <- preprocessing_pipe %>>% po("scale", center = TRUE)
}

# SMOTE variants: "smote" oversamples everywhere in the minority class,
# "blsmote" (borderline) only near the class boundary, "adasyn" adds more
# synthetic samples where the minority class is sparse.
smote_pipe <- NULL
if (apply_smote && smote %in% c("smote", "blsmote", "adasyn", "balance")) {
  smote_pipe <- switch(smote,
    # po("smote") and po("adas") with K lowered, in each fit, to one less
    # than the samples of the smaller class where K is larger (or no new
    # samples where they are too few even for the smallest K): the training
    # part of a fold can keep fewer of them than the search range below
    # assumes, and with K samples or fewer smotefamily can make rows of
    # missing values. Where K fits, they run exactly as po("smote") and po("adas").
    # The ids stay "smote" and "adas". See PipeOpSmoteCapped in
    # R/tabflux_training_helpers.R.
    smote   = PipeOpSmoteCapped$new(),
    blsmote = po("blsmote"),
    adasyn  = PipeOpADASCapped$new(),
    # classbalancing resamples rows so every class reaches the size of the
    # largest one: it copies existing samples rather than interpolating new
    # ones, so it works for any number of classes and cannot invent a
    # community that could not exist.
    balance = po("classbalancing", adjust = "all", reference = "major", shuffle = FALSE),
    NULL)
}

# Add SMOTE if needed.
# On a grouped task (dataset.group set) the grouping column travels with the task
# and SMOTE refuses to invent values for it — rightly, a synthetic sample belongs
# to no study. The folds were drawn before training, so the grouping has already
# done its job: the role is stripped from the copy flowing through the graph and
# SMOTE sees only features and target.
if (!is.null(smote_pipe)) {
  if ("group" %in% names(tab)) {
    preprocessing_pipe <- preprocessing_pipe %>>%
      po("colroles", new_role = list(group = character(0))) %>>% smote_pipe
    report_note("Class balancing on a grouped task: the grouping column is dropped inside the learner graph, where it is not a feature.")
  } else {
    preprocessing_pipe <- preprocessing_pipe %>>% smote_pipe
  }
}

# mlr3torch (loaded for the MLP learner) registers an extra feature type,
# "lazy_tensor" ("lt"), on every pipeop. On our plain numeric tables that
# tag makes some pipeops fail their type checks, so strip it from each
# pipeop's private feature-type list; the graph then behaves like a plain
# mlr3 graph for every learner.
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

cat("\nFinal preprocessing pipeline:\n")
print(preprocessing_pipe)

# Preprocessing settings tuned jointly with each learner's own hyperparameters —
# the knobs chosen by trying values (number of trees, SMOTE K, filter fraction),
# not learned from the data. The trying happens in the inner cross-validation
# inside train_methods(), separate from the benchmark folds, so each learner
# gets its own best filter fraction or SMOTE K.
# Names are "<pipeop id>.<parameter>", e.g. variance_filter.filter.frac = the
# fraction of taxa that filter keeps. p_dbl()/p_int() give the search range
# (paradox syntax). logscale = TRUE has the tuner work on log(value), spacing
# candidates evenly in ratio terms rather than equal steps (0.5, 0.59, 0.71,
# 0.84, 1 over 0.5-1); it matters more for the wider 0.2-1 infogain range.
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
  # Cap K (minority neighbours SMOTE interpolates between) to what any inner CV
  # training fold can supply. With folds = min_count each fold has min_count-1
  # minority samples and SMOTE needs K+1, so K <= min_count-2. The max(2L, ...)
  # floors K at 2: harmless at the default min_samples_per_class = 5, but lower
  # that and a rarest class of 3 gives K = 2 > min_count-2 = 1. That reasoning
  # holds for folds stratified by class only: folds that hold out whole groups
  # (dataset.group), and the outer folds, can keep fewer minority samples. In
  # such a fit PipeOpSmoteCapped and PipeOpADASCapped (above) lower K to what
  # the training part can supply, and a note says so.
  # Also tuned: dup_size = synthetic samples per real minority sample (1-5;
  # po("blsmote") calls it dupSize); blsmote.C = neighbours from BOTH classes
  # used to decide whether a minority sample sits on the class border (only
  # those are oversampled).
  smote_k_max <- max(2L, min(5L, as.integer(min(class_counts)) - 2L))
  if (smote == "smote") {
    preproc_params <- c(preproc_params, list(
      smote.K = p_int(2L, smote_k_max),
      smote.dup_size = p_int(1, 5)
    ))
  } else if (smote == "blsmote") {
    # Not reached while blsmote stops the run above; kept correct so that the
    # stop can be lifted. The new-sample count is dupSize. dup_size, the name
    # in the notebook, does not exist: set by hand it stops with "Parameter
    # 'blsmote.dup_size' not available", and the tuning ignored it without a
    # word. C starts at 2: with C = 1 smotefamily cannot count the neighbours
    # and always stops ("object 'knc' not found").
    preproc_params <- c(preproc_params, list(
      blsmote.K = p_int(2L, smote_k_max),
      blsmote.dupSize = p_int(1, 5),
      blsmote.C = p_int(2, 5)
    ))
  } else if (smote == "adasyn") {
    preproc_params <- c(preproc_params, list(
      adas.K = p_int(2L, smote_k_max)
    ))
  }
}

# The two objects the "Train models" chunk hands to train_methods().
training_preprocessing_pipe <- preprocessing_pipe
training_preproc_params <- preproc_params
# ---- End of step code ----
