# =============================================================================
# Step 12 of 19: Inspect Selected Taxa
# =============================================================================
# Why this step
#   Feature selection (step 11) keeps a small set of taxa for the models. This
#   step redraws the PCA and t-SNE maps of step 07 Inspect Data with only
#   those taxa (training samples), to compare with the maps of all taxa. The
#   maps ignore the class, which only colours the points: classes that overlap
#   here can still be told apart by a model. The taxa were picked with the
#   class labels of these same samples, so a clearer separation than in step
#   07 is expected; it does not show how well the models do on new samples.
#
# Takes in
#   - step 02: tidyverse, factoextra, Rtsne, zCompositions, compositions
#   - step 03: selecting, normalization, viz_* (config visualization.*)
#   - step 11: task_train (step 09's training task, cut to the selected taxa)
#   - files: none
# What it does (only when selecting is TRUE)
#   1. Splits the table into class labels and a numeric taxa matrix; above
#      viz_downsample_threshold samples keeps a random viz_downsample_size.
#   2. normalization "none": as in step 07, drops rare and constant taxa,
#      replaces zeros, takes the CLR (centred log-ratio). Other methods:
#      maps step 08's values.
#   3. PCA: scree plot, PC1 x PC2 by class, top-10 taxa of PC1-PC2, elbow plot;
#      prints how many PCs reach 90 % of the variance and each PC's top taxon.
#   4. t-SNE on the same matrix, by class.
# Produces
#   - nothing a later step reads, and no files. It reuses step 07's object
#     names (df, X, y, pca, ...), which no later step reads either.
#   - In the report: five figures (scree plot, PCA, contributions, elbow plot,
#     t-SNE) and two printed results; no output when selecting is off.
# Random numbers
#   No seed of its own: sample() (downsampling) and Rtsne() (the map's random
#   start) continue the stream that select_features() restarted in step 11
#   with set.seed(seed + 1000). They change only the pictures.
# Run by hand: run steps 01 to 11 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs all 19.
# Former notebook chunk: "final look" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# Everything below runs only with feature selection on (selecting, read from
# config preprocessing.selecting in step 03); with it off, this step prints
# and draws nothing.
if (selecting) {
  # The training samples with only the selected taxa (task_train: made in step
  # 09, reduced by step 11). data() gives the class column "target" and one
  # column per taxon; the group column (dataset.group, when set) is marked in
  # the task for building the folds, not as a taxon, so data() leaves it out.
  # as_tibble() comes from tibble, attached with the tidyverse in step 02.
  df <- as_tibble(task_train$data())

  # y = class labels (they colour the maps), X = the taxa as numbers. Of the
  # four names in metadata_cols, only "target" is in the task data; Sample,
  # group and pta (the protected attribute, for the fairness metrics) are
  # listed so that they would be left out as well. Factor columns go through
  # character, so level codes are never read as values; text that is not a
  # number becomes NA, which stops the step below.
  y  <- df$target
  metadata_cols <- c("target", "Sample", "group", "pta")
  X <- df[, !(names(df) %in% metadata_cols), drop = FALSE]
  X[] <- lapply(X, function(col) {
    if (is.factor(col)) col <- as.character(col)
    suppressWarnings(as.numeric(col))
  })
  
  # Downsample for speed (t-SNE is slow on thousands of samples): above
  # viz_downsample_threshold samples, keep a random viz_downsample_size of
  # them (config visualization.downsample_threshold and downsample_size, read
  # in step 03). y is cut with X, so each label stays with its sample.
  # sample() has no seed of its own: it continues the random-number stream
  # that step 11 left. The draw changes only which samples the maps show.
  if (nrow(X) > viz_downsample_threshold) {
    idx <- sample(seq_len(nrow(X)), viz_downsample_size)
    X <- X[idx, , drop = FALSE]
    y <- y[idx]
  }

  # Stop on missing values: the PCA and t-SNE cannot place a sample with one.
  if (any(vapply(X, anyNA, logical(1)))) {
    stop("Feature matrix contains non-numeric or missing values after preprocessing; check taxa columns for invalid entries.")
  }

  # The values to map depend on step 08's method (normalization, read from
  # config preprocessing.normalization in step 03). Step 07 always maps the
  # CLR of the values before normalization; here only the "none" route does:
  #   "none": raw counts (percentages for cFMD input), so take step 07's
  #     compositional route: prevalence filter, zero replacement, CLR.
  #   "tss", "tss_log", "tss_clr": the values are already corrected for depth
  #     (tss: shares of the sample's reads, zeros kept; tss_log:
  #     log10(share + pseudocount); tss_clr: ln(share + pseudocount) minus the
  #     sample's mean of those logs). They are mapped as they are, because the
  #     zero replacement below is made for counts. No prevalence filter
  #     either: only the selected taxa are left.
  # ordination_label names the mapped values in the plot titles.
  if (normalization == "none") {
    # Keep taxa present (count above zero) in at least viz_prevalence_threshold
    # of the samples (a fraction; config visualization.prevalence_threshold):
    # rarer taxa add noise to the CLR. Then drop constant taxa, which the PCA
    # cannot scale to unit variance.
    prev <- colMeans(X > 0)
    X <- X[, prev >= viz_prevalence_threshold, drop = FALSE]
    if (ncol(X) == 0)
      stop("All features filtered out; lower the prevalence threshold.")
    X <- X[, apply(X, 2, var) > 0, drop = FALSE]

    # Replace zeros, because the CLR takes logs: each zero gets a small value
    # that depends on the sample's total count ("count zero multiplicative"
    # method, CZM). z.warning = 1 and z.delete = FALSE: no taxon or sample is
    # flagged or dropped for its share of zeros (by default, taxa or samples
    # with more than 80 % zeros are dropped).
    X0 <- zCompositions::cmultRepl(
      as.matrix(X),
      label = 0,
      method = "CZM",
      z.warning = 1,
      z.delete  = FALSE
    )

    # CLR (centred log-ratio): the log of each value over its sample's
    # geometric mean. Sequencing gives relative amounts only; after the CLR,
    # distances between samples, and so the PCA, are meaningful.
    X_clr <- compositions::clr(X0)
    ordination_label <- "CLR-transformed abundances"
  } else {
    # Drop constant taxa, which the PCA cannot scale; stop if none is left.
    X <- X[, apply(X, 2, var) > 0, drop = FALSE]
    if (ncol(X) == 0)
      stop("All selected features have zero variance; cannot draw ordinations.")
    # The name X_clr lets one PCA and t-SNE code below serve both routes; on
    # this route it holds the normalized values.
    X_clr <- as.matrix(X)
    ordination_label <- paste0(normalization, "-normalized abundances")
  }
  
  # PCA on X_clr, each taxon centred and scaled to unit variance, so that no
  # taxon dominates the axes by its spread alone.
  pca <- prcomp(X_clr, scale. = TRUE)
  
  # Scree plot: the share of the variance on each of the first 10 components.
  # Every figure here is drawn with print(): inside an if-block R draws only
  # what it is told to print. fviz_eig() and fviz_contrib() come from
  # factoextra, the other figures from ggplot2 (tidyverse); both attached in
  # step 02.
  print(fviz_eig(pca, addlabels = TRUE))
  
  # The samples on PC1 and PC2, coloured by class; the axis titles give the
  # share of the variance on each component.
  scores <- data.frame(PC1 = pca$x[, 1],
                       PC2 = pca$x[, 2],
                       target = y)
  
  print(
    ggplot(scores, aes(PC1, PC2, fill = target)) +
      geom_point(
        shape = 21,
        size = 5,
        colour = "white",
        stroke = 0.8
      ) +
      scale_fill_viridis_d(option = "turbo", name = "target") +
      theme_bw() +
      labs(
        title = paste("PCA on", ordination_label),
        x = paste0("PC1 (", round(100 * summary(pca)$importance[2, 1], 1), "%)"),
        y = paste0("PC2 (", round(100 * summary(pca)$importance[2, 2], 1), "%)")
      )
  )
  
  # The 10 taxa contributing most to PC1 and PC2 together.
  print(fviz_contrib(
    pca,
    choice = "var",
    axes = 1:2,
    top = 10
  ))
  
  # How many components reach 90 % of the variance: a rough count of the
  # independent directions of variation the selected taxa carry. Printed,
  # then drawn as an elbow plot with a dashed line at that number.
  cumulative_prop_var <- cumsum(pca$sdev^2 / sum(pca$sdev^2))
  
  # The first number of components whose cumulative share reaches 0.9.
  num_components <- which(cumulative_prop_var >= 0.9)[1]
  
  cat("Number of components explaining 90% of variance:",
      num_components,
      "\n")
  
  # Elbow plot: the cumulative share of the variance against the number of
  # components (elbow_df: one row per component).
  elbow_df <-
    data.frame(
      Num_Components = 1:length(cumulative_prop_var),
      Cumulative_Proportion_Var_Explained = cumulative_prop_var
    )
  
  print(
    ggplot(
      elbow_df,
      aes(x = Num_Components, y = Cumulative_Proportion_Var_Explained)
    ) +
      geom_line() +
      geom_point() +
      geom_vline(
        xintercept = num_components,
        color = "dodgerblue3",
        linetype = "dashed"
      ) +
      scale_x_continuous(breaks = seq(1, length(
        cumulative_prop_var
      ), 1)) +
      theme_bw() +
      labs(
        title = "Elbow plot of PCA components",
        subtitle = "Reference line: components explaining up to 90% variance",
        x = "Number of components",
        y = "Cumulative proportion of variance explained"
      )
  )
  
  # For each component, the taxon with the largest loading (its weight in the
  # component, sign ignored), printed one line per component. pca$rotation
  # holds the loadings: one row per taxon, one column per component.
  loadings <- pca$rotation
  
  variables <- rownames(loadings)  # the taxon names
  max_loadings <-
    apply(abs(loadings), 2, function(x)
      variables[which.max(x)])
  
  for (i in 1:ncol(loadings)) {
    cat(paste0("Most important variable for PC", i, ": ", max_loadings[i]),
        "\n")
  }
  
  # t-SNE on the same matrix as the PCA: a non-linear map that keeps similar
  # samples close, so it can show classes that separate only locally.
  # Perplexity (roughly how many neighbours each sample considers) is 30,
  # Rtsne's default, lowered for small sample sets: Rtsne stops when
  # 3 x perplexity is above the number of samples minus 1.
  perplexity <- pmin(30, floor((nrow(X_clr) - 1) / 3))
  # pca = FALSE: no PCA inside Rtsne (by default it first reduces the data to
  # 50 components); check_duplicates = FALSE: samples with identical values,
  # possible when few taxa are left, are allowed (by default Rtsne stops on
  # them); theta = 0.5: Rtsne's default speed/accuracy trade-off (0 = exact).
  # Rtsne() starts from a random layout, not seeded here (it continues the
  # stream step 11 left): run alone a second time, this step draws a
  # different t-SNE map.
  ts <- Rtsne(
    X_clr,
    pca = FALSE,
    check_duplicates = FALSE,
    perplexity = perplexity,
    theta = 0.5
  )
  
  # The t-SNE map, coloured by class.
  ts_df <- data.frame(tSNE1 = ts$Y[, 1],
                      tSNE2 = ts$Y[, 2],
                      target = y)
  
  print(
    ggplot(ts_df, aes(tSNE1, tSNE2, fill = target)) +
      geom_point(
        shape = 21,
        size = 5,
        colour = "white",
        stroke = 0.8
      ) +
      scale_fill_viridis_d(option = "turbo", name = "target") +
      theme_bw() +
      labs(title = paste("t-SNE on", ordination_label))
  )
    }
# ---- End of step code ----
