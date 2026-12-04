# =============================================================================
# Step 07 of 19: Inspect Data
# =============================================================================
# Report section "Inspect Data". This code was the chunk "inspecting data" of
# the former notebook analysis/tabflux.qmd; it is copied below unchanged.
#
# What it is for
#   A first look at the samples before any model: do the classes separate at
#   all, and in how many dimensions? Draws ordination plots (PCA and t-SNE) of
#   the communities, coloured by class. Diagnostic only: nothing here feeds the
#   models, which get their own depth normalization in step 08.
#
# Takes in
#   - tab (made by step 06 Preprocess Data): one row per sample; the taxa still
#     as raw counts, plus Sample, target and the group / pta columns when set
#   - settings from step 03 Set Parameters: viz_downsample_threshold,
#     viz_downsample_size, viz_prevalence_threshold (config visualization.*)
#   - packages attached in step 02: tidyverse (tibble, ggplot2), factoextra
#     (the PCA plots), Rtsne, zCompositions, compositions
#   - files: none
#
# What it does
#   1. Takes the class labels (y) and the taxa columns as numbers (X).
#   2. Above viz_downsample_threshold samples, keeps a random
#      viz_downsample_size of them (t-SNE is slow on thousands of samples).
#   3. Drops taxa present in fewer than viz_prevalence_threshold of the samples
#      and taxa that never vary; stops on missing values or if no taxon is left.
#   4. Replaces zeros (zCompositions::cmultRepl, "count zero multiplicative": a
#      small value that depends on the sample's depth), because the CLR in
#      point 5 takes logs. It needs raw counts, which is why this step comes
#      before step 08.
#   5. CLR (centred log-ratio: the log of each taxon's value divided by the
#      sample's geometric mean), so distances between samples make sense for
#      relative data.
#   6. PCA on the CLR values (each taxon scaled to unit variance): scree plot,
#      PC1 vs PC2 by class, the 10 taxa contributing most to PC1 and PC2.
#   7. Prints how many components reach 90% of the variance (elbow plot) and
#      the taxon with the largest loading on each component.
#   8. t-SNE (Rtsne: a map that keeps similar samples close) by class;
#      perplexity 30, lowered for small sample sets.
#
# Produces
#   - figures and printed lines only; nothing made here is read later. Step 12
#     (only with preprocessing.selecting) redraws these plots on the selected
#     taxa; it reuses the same object names (df, X, pca, ...) but makes each
#     one again first. y replaces step 05's y, which no later step reads.
#   - files in the run folder: none
#   - in the report: five figures (scree plot, PCA by class, top-10 taxa
#     contributions, elbow plot, t-SNE by class) and the printed lines
#
# Random numbers
#   - sample(): which samples are plotted, only above viz_downsample_threshold.
#   - Rtsne(): the random starting layout of the t-SNE map.
#   Both continue the stream after step 06's shuffles (set.seed(seed) in step
#   03, no new seed in between). They change only the pictures: step 08 draws
#   nothing and step 09 sets its own seeds before drawing.
#
# To run it by hand: run steps 01 to 06 first in the same R session;
# normally scripts/tabflux_run_level.R runs all 19 steps (see
# docs/getting-started/interactive.md). Run again on its own, it draws a
# different t-SNE map (the random stream has moved on); start again from
# step 03 to get the report's pictures. A plain source() skips the figures
# made by lines that only show a plot: run the file with
# source(<file>, print.eval = TRUE), or line by line, to see them.
# =============================================================================

# ---- Step code (moved from the notebook chunk "inspecting data") ----
# Ordination plots for a first look at the data.
# Input: `tab` (raw counts) from the pre-process chunk.
# Steps: drop rare and constant taxa, replace zeros, CLR-transform, then PCA
# and t-SNE coloured by class.
# Output: plots only. df, X, X_clr, pca and ts are used nowhere else; the
# feature-selection chunk repeats these plots on the training split after
# selection.
# `y` is reused here for the class labels and may be subsampled for the t-SNE,
# overwriting the import chunk's `y`. Harmless: those values already sit in
# tab_raw$target and nothing reads the import `y` again.
df <- as_tibble(tab)

# Split into the abundance matrix X (samples × taxa, numeric) and the class
# labels y for colouring. Factor columns go through character first so factor
# level codes are never mistaken for counts.
y  <- df$target
metadata_cols <- c("target", "Sample", "group", "pta")
X <- df[, !(names(df) %in% metadata_cols), drop = FALSE]
X[] <- lapply(X, function(col) {
  if (is.factor(col)) col <- as.character(col)
  suppressWarnings(as.numeric(col))
})

# Optional downsample for speed (t-SNE is slow on thousands of samples):
# above viz_downsample_threshold samples keep a random viz_downsample_size.
# Rows of X and entries of y are subset together so colours stay aligned.
if (nrow(X) > viz_downsample_threshold) {
  idx <- sample(seq_len(nrow(X)), viz_downsample_size)
  X <- X[idx, , drop = FALSE]
  y <- y[idx]
}

# 1) Remove taxa that are almost always zero or have no variation.
# prev = fraction of samples in which a taxon is present. Taxa seen in fewer
# than viz_prevalence_threshold (5%) of samples add noise to the CLR and can
# dominate a PCA; zero-variance columns cannot be scaled by prcomp().
if (any(vapply(X, anyNA, logical(1)))) {
  stop("Feature matrix contains non-numeric or missing values after preprocessing; check taxa columns for invalid entries.")
}
prev <- colMeans(X > 0)
X <- X[, prev >= viz_prevalence_threshold, drop = FALSE]
if (ncol(X) == 0) stop("All features filtered out; lower the prevalence threshold.")
X <- X[, apply(X, 2, var) > 0, drop = FALSE]

# 2) Zero replacement. The CLR below takes logs and log(0) is undefined, so each
# zero is replaced by a small value that depends on how deeply that sample was
# sequenced — a zero in a shallow sample says much less than a zero in a deep
# one (the "count zero multiplicative" method, CZM). It needs raw COUNTS as
# input, which is why the ordination runs here, before the normalization chunk
# transforms `tab`.
X0 <- zCompositions::cmultRepl(as.matrix(X),
                               label = 0,
                               method = "CZM",
                               z.warning = 1, # silence high-zero warnings
                               z.delete  = FALSE) # do not drop rows/cols

# 3) CLR (centred log-ratio): log of each taxon divided by the sample's
# geometric mean. Sequencing gives relative amounts only, so one taxon can look
# higher just because another dropped. After the CLR, ordinary Euclidean
# distances — and therefore PCA — are meaningful.
X_clr <- compositions::clr(X0)

# PCA on the CLR values, each taxon scaled to unit variance so abundant taxa
# do not dominate the axes. Plots: scree, PC1 vs PC2 by class, top loadings.
pca <- prcomp(X_clr, scale. = TRUE)

# Scree plot of PCA variance
fviz_eig(pca, addlabels = TRUE)

# PCA plot  
scores <- data.frame(PC1 = pca$x[,1], PC2 = pca$x[,2], target = y)

ggplot(scores, aes(PC1, PC2, fill = target)) +
  geom_point(shape = 21, size = 5, colour = "white", stroke = 0.8) +
  scale_fill_viridis_d(name = "target") +
  theme_bw() +
  labs(title = "PCA on CLR-transformed abundances",
       x = paste0("PC1 (", round(100*summary(pca)$importance[2,1], 1), "%)"),
       y = paste0("PC2 (", round(100*summary(pca)$importance[2,2], 1), "%)"))

# Loadings contributions (top 10)
fviz_contrib(pca, choice = "var", axes = 1:2, top = 10)

# Elbow plot: how many principal components are needed to reach 90% of the
# variance, i.e. roughly how many independent directions carry the signal.
# Printed and drawn as a diagnostic only — num_components is not used by
# anything downstream.
cumulative_prop_var <- cumsum(pca$sdev ^ 2 / sum(pca$sdev ^ 2))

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
ggplot(elbow_df,
       aes(x = Num_Components, y = Cumulative_Proportion_Var_Explained)) +
  geom_line() +
  geom_point() +
  geom_vline(
    xintercept = num_components,
    color = "dodgerblue3",
    linetype = "dashed"
  ) +
  scale_x_continuous(breaks = seq(1, length(cumulative_prop_var), 1)) +
  theme_bw() +
  labs(
    title = "Elbow plot of PCA components",
    subtitle = "Reference line: components explaining up to 90% variance",
    x = "Number of components",
    y = "Cumulative proportion of variance explained"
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

# t-SNE on the same CLR values: a non-linear map that keeps close neighbours
# close, useful when classes separate only locally. Perplexity ≈ how many
# neighbours each sample "considers"; Rtsne requires it below (n - 1) / 3, so
# it is capped for small sample sets.
perplexity <- pmin(30, floor((nrow(X_clr) - 1) / 3))  # safe, within 5–30 typical
ts <- Rtsne(X_clr,
            pca = FALSE,
            check_duplicates = FALSE,
            perplexity = perplexity,
            theta = 0.5)

ts_df <- data.frame(tSNE1 = ts$Y[,1], tSNE2 = ts$Y[,2], target = y)

ggplot(ts_df, aes(tSNE1, tSNE2, fill = target)) +
  geom_point(shape = 21, size = 5, colour = "white", stroke = 0.8) +
  scale_fill_viridis_d(name = "target") +
  theme_bw() +
  labs(title = "t-SNE on CLR-transformed abundances")
# ---- End of step code ----
