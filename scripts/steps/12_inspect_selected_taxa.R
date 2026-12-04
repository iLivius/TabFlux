# =============================================================================
# Step 12 of 19: Visualize Model Results
# =============================================================================
# Report section "Visualize Model Results". This code was the chunk "final look"
# of the former notebook analysis/tabflux.qmd; it is copied below unchanged.
#
# What it is for
#   A visual check after feature selection, run only when selection was on: the
#   PCA and t-SNE of step 07 Inspect Data, repeated on the selected taxa alone,
#   to see whether the reduced set separates the classes better than the full
#   table did. Despite the report heading it shows no model results, and
#   nothing here feeds the models.
#
# Takes in
#   - task_train (made by step 09 Define Task, reduced to the selected taxa by
#     step 11): the training samples' classes and taxon values (normalized by step
#     08, or raw counts when normalization is "none").
#   - settings from step 03: selecting, normalization and the visualization.*
#     values viz_downsample_threshold, viz_downsample_size and
#     viz_prevalence_threshold.
#   - packages attached in step 02: tidyverse (ggplot2), factoextra, Rtsne,
#     zCompositions, compositions.
#   - files: none.
#
# What it does (only when selecting is TRUE)
#   1. Splits the training table into class labels and a numeric taxa matrix;
#      above viz_downsample_threshold samples it keeps a random
#      viz_downsample_size of them (t-SNE is slow); stops on missing values.
#   2. normalization "none" (raw counts): keeps taxa found (count above zero) in
#      at least a viz_prevalence_threshold share of the samples, drops constant
#      taxa, replaces zeros (zCompositions::cmultRepl) and takes the CLR (log of
#      each value over its sample's geometric mean). Otherwise it drops constant
#      taxa and uses the normalized values as they are. Stops if no taxa are left.
#   3. PCA on the scaled matrix: scree plot, PC1 x PC2 coloured by class, the
#      10 taxa contributing most to PC1-PC2, the number of components reaching
#      90 % of the variance (printed, with an elbow plot) and the taxon with the
#      highest loading on each component (printed).
#   4. t-SNE on the same matrix, coloured by class.
#
# Produces
#   - nothing a later step uses (it overwrites step 07's df, X, y, pca, ...).
#   - files in the run folder: none.
#   - in the report: five figures (scree, PCA scores, contributions, elbow,
#     t-SNE) and the two printed results; nothing when selecting is off.
#
# Random numbers
#   No seed of its own: both draws continue from where step 11 left the
#   generator, and both change only the pictures.
#   - sample() for the downsampling, only above viz_downsample_threshold samples.
#   - Rtsne(): the random starting layout of the t-SNE.
#
# To run it by hand: run steps 01 to 11 first in the same R session;
# normally scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md).
# =============================================================================

# ---- Step code (moved from the notebook chunk "final look") ----
if (selecting) {
  # Visual check after feature selection: repeat the PCA and t-SNE
  # ordinations from the "Inspect Data" section on the selected taxa only,
  # to see whether the reduced set separates the classes better than the
  # full table did. Input: task_train (already reduced). Nothing here feeds
  # the models.
  df <- as_tibble(task_train$data())

  # y = class labels, X = numeric taxa matrix. Only "target" is actually
  # present in task data; the other metadata names are listed defensively.
  y  <- df$target
  metadata_cols <- c("target", "Sample", "group", "pta")
  X <- df[, !(names(df) %in% metadata_cols), drop = FALSE]
  X[] <- lapply(X, function(col) {
    if (is.factor(col)) col <- as.character(col)
    suppressWarnings(as.numeric(col))
  })
  
  # Optional downsample for speed: t-SNE is slow on thousands of samples.
  # Both thresholds come from the visualization section of config.yaml
  # (settings chunk). y is subset with X so the labels stay aligned.
  if (nrow(X) > viz_downsample_threshold) {
    idx <- sample(seq_len(nrow(X)), viz_downsample_size)
    X <- X[idx, , drop = FALSE]
    y <- y[idx]
  }

  # 1) Stop on missing values (non-numeric cells were coerced to NA above).
  if (any(vapply(X, anyNA, logical(1)))) {
    stop("Feature matrix contains non-numeric or missing values after preprocessing; check taxa columns for invalid entries.")
  }

  # Two ordination paths, depending on what the normalization chunk produced:
  #   normalization == "none": the task still holds raw counts, so take the
  #     compositional route (prevalence filter -> zero replacement -> CLR), as
  #     in the pre-modeling ordination above.
  #   otherwise: the values are already depth-corrected and log-scaled
  #     (tss/tss_log/tss_clr). Zero replacement and CLR would be wrong —
  #     cmultRepl() expects counts and no true zeros are left — so ordinate the
  #     normalized values directly. No prevalence filter either: only the
  #     features that survived selection are present.
  if (normalization == "none") {
    prev <- colMeans(X > 0)
    X <- X[, prev >= viz_prevalence_threshold, drop = FALSE]
    if (ncol(X) == 0)
      stop("All features filtered out; lower the prevalence threshold.")
    X <- X[, apply(X, 2, var) > 0, drop = FALSE]

    # 2) Zero replacement WITHOUT deletions
    X0 <- zCompositions::cmultRepl(
      as.matrix(X),
      label = 0,
      method = "CZM",
      z.warning = 1,
      # silence high-zero warnings
      z.delete  = FALSE
    ) # do not drop rows/cols

    # 3) CLR transform
    X_clr <- compositions::clr(X0)
    ordination_label <- "CLR-transformed abundances"
  } else {
    X <- X[, apply(X, 2, var) > 0, drop = FALSE]
    if (ncol(X) == 0)
      stop("All selected features have zero variance; cannot draw ordinations.")
    X_clr <- as.matrix(X)   # name kept for the shared PCA/t-SNE code below
    ordination_label <- paste0(normalization, "-normalized abundances")
  }
  
  # PCA on X_clr. CLR-transformed only when normalization == "none"; with
  # tss / tss_log / tss_clr these are the normalized values as they are (see
  # ordination_label, which the plot titles use).
  pca <- prcomp(X_clr, scale. = TRUE)
  
  # Scree plot of PCA variance, as in Inspect Data. print() is needed inside
  # this if-block, where R shows nothing it is not told to print.
  print(fviz_eig(pca, addlabels = TRUE))
  
  # PCA plot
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
  
  # Loadings contributions (top 10)
  print(fviz_contrib(
    pca,
    choice = "var",
    axes = 1:2,
    top = 10
  ))
  
  # Elbow plot: how many PCs are needed to reach 90% cumulative variance — a
  # rough measure of how many independent axes of variation the selected
  # taxa carry.
  cumulative_prop_var <- cumsum(pca$sdev^2 / sum(pca$sdev^2))
  
  # Find number of components explaining 90% of variance
  num_components <- which(cumulative_prop_var >= 0.9)[1]
  
  # Print number of components
  cat("Number of components explaining 90% of variance:",
      num_components,
      "\n")
  
  # Create a data frame with the number of components and their cumulative proportion of variance explained
  elbow_df <-
    data.frame(
      Num_Components = 1:length(cumulative_prop_var),
      Cumulative_Proportion_Var_Explained = cumulative_prop_var
    )
  
  # Plot the elbow plot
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
  
  # Get the PCA loading matrix
  loadings <- pca$rotation
  
  # Find the variable with highest absolute loading for each principal component
  variables <- rownames(loadings)  # Get the variable names
  max_loadings <-
    apply(abs(loadings), 2, function(x)
      variables[which.max(x)])
  
  # Output the results
  for (i in 1:ncol(loadings)) {
    cat(paste0("Most important variable for PC", i, ": ", max_loadings[i]),
        "\n")
  }
  
  # t-SNE on the same X_clr matrix as the PCA (CLR only when
  # normalization == "none", see above).
  perplexity <- pmin(30, floor((nrow(X_clr) - 1) / 3))  # safe, within 5–30 typical
  ts <- Rtsne(
    X_clr,
    pca = FALSE,
    check_duplicates = FALSE,
    perplexity = perplexity,
    theta = 0.5
  )
  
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
