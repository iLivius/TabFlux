# =============================================================================
# Step 07 of 19: Inspect Data
# =============================================================================
# Why this step
#   A first look before any model: do the classes separate? Two ordinations
#   (maps placing samples with similar communities close together), coloured
#   by class: a PCA (main axes of variation) and a t-SNE (keeps each sample's
#   nearest neighbours close). Both ignore the class: classes overlapping here
#   may still be told apart by a model. Read totals come from the sequencing
#   run, not biology, so the taxa enter as log-ratios (CLR) after zero
#   replacement; that needs raw counts, so it precedes step 08's normalization.
#
# Takes in
#   - tab (step 06): one row per sample; Sample, target (the class), group /
#     pta (protected attribute, for the fairness metrics) when set, then the
#     taxa as raw counts (percentages for cFMD input).
#   - viz_downsample_threshold, viz_downsample_size, viz_prevalence_threshold
#     (step 03, from the config section visualization).
#   - packages attached in step 02: tidyverse (tibble, ggplot2), factoextra
#     (scree and contribution plots), Rtsne, zCompositions, compositions.
# What it does
#   1. Splits tab into class labels (y) and taxa (X); above
#      viz_downsample_threshold samples, plots a random subset of them.
#   2. Drops rare and constant taxa, replaces zeros, takes the CLR.
#   3. PCA (figures 1 to 4, both printed results), then t-SNE (figure 5).
# Produces
#   - Figures and printed lines only: no files, no objects for later steps.
#     With preprocessing.selecting, step 12 redraws them on the training
#     samples, using only the selected taxa.
#   - In the report: five figures (scree plot, PCA by class, top-10 taxa,
#     elbow plot, t-SNE by class) and two printed results (components needed
#     for 90% of the variance; the top taxon of each component).
# Random numbers
#   No seed of its own. sample() (which samples are plotted, only above
#   viz_downsample_threshold) and Rtsne() (the map's random start) continue
#   the stream of set.seed(seed) in step 03, after step 06's draws. They change
#   only this step's output: step 08 draws nothing, step 09 sets its own seeds.
# Run by hand: run steps 01 to 06 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs
#   all 19. The figures show only with source(<file>, print.eval = TRUE) or
#   line by line. A second run draws a different t-SNE map; to repeat the
#   report's map, start again from step 03.
# Former notebook chunk: "inspecting data" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# A tibble copy of step 06's table: tab itself stays unchanged for step 08.
df <- as_tibble(tab)

# Class labels y (to colour the samples) and the taxa table X (samples x
# taxa): every column that is not metadata is a taxon. Each is made numeric;
# a factor goes through its text first, so its level codes are never read as
# counts. Text that is not a number becomes NA, caught by the check below.
# y replaces step 05's y, which no later step reads; step 12 makes its own
# df, X, y, pca, ... before using them.
y  <- df$target
metadata_cols <- c("target", "Sample", "group", "pta")
X <- df[, !(names(df) %in% metadata_cols), drop = FALSE]
X[] <- lapply(X, function(col) {
  if (is.factor(col)) col <- as.character(col)
  suppressWarnings(as.numeric(col))
})

# Very large tables: above viz_downsample_threshold samples (default 10000),
# plot a random viz_downsample_size of them (default 1000), as t-SNE is slow
# on thousands of samples. X and y keep the same samples, so each sample keeps
# its class colour. sample() stops if viz_downsample_size is larger than the
# number of samples.
if (nrow(X) > viz_downsample_threshold) {
  idx <- sample(seq_len(nrow(X)), viz_downsample_size)
  X <- X[idx, , drop = FALSE]
  y <- y[idx]
}

# Stop on missing values (text that was not a number, or a value missing in
# the input): zero replacement, CLR and PCA cannot handle them.
if (any(vapply(X, anyNA, logical(1)))) {
  stop("Feature matrix contains non-numeric or missing values after preprocessing; check taxa columns for invalid entries.")
}

# Prevalence filter: prev = share of samples in which each taxon was seen
# (value above 0). Taxa seen in fewer than viz_prevalence_threshold of them
# (default 0.05 = 5%) are mostly zeros, so after zero replacement they hold
# mostly replacement values: noise that the PCA, which gives every taxon the
# same weight, would count fully.
prev <- colMeans(X > 0)
X <- X[, prev >= viz_prevalence_threshold, drop = FALSE]
if (ncol(X) == 0) stop("All features filtered out; lower the prevalence threshold.")
# Drop taxa with one value in every plotted sample (e.g. absent from all,
# possible with viz_prevalence_threshold 0): zero replacement and the CLR
# would give them artificial variation, weighed in the PCA like real taxa.
X <- X[, apply(X, 2, var) > 0, drop = FALSE]

# Zero replacement: the CLR below takes logs, and log(0) does not exist.
# CZM ("count zero multiplicative"; cmultRepl()'s defaults frac 0.65,
# threshold 0.5, adjust = TRUE) puts 0.65 x 0.5 / the sample's total over the
# plotted taxa in place of each zero: the fewer reads, the larger the value,
# as a zero there is less sure. A value above the taxon's smallest share where
# it was seen is cut to 0.65 x that share; "No. adjusted imputations: N" (the
# console and the step's output.txt, not the report) counts these cuts. cFMD
# input holds percentages (a sample's total is about 100, not its reads), so
# there the value is 0.003 or more and nearly every zero is cut. X0 holds
# shares: each sample sums to 1, except a sample with only zeros in the
# plotted taxa: it holds replacement values only, and all such samples fall
# on one point of the PCA map. z.warning = 1 and z.delete = FALSE turn off the
# default dropping of taxa and samples with over 80% zeros: such taxa are
# common in microbiome tables; a dropped sample would no longer match y.
X0 <- zCompositions::cmultRepl(as.matrix(X),
                               label = 0,
                               method = "CZM",
                               z.warning = 1, # no "too many zeros" check
                               z.delete  = FALSE) # keep all taxa and samples

# CLR (centred log-ratio): the log of each taxon's share divided by the
# geometric mean of all shares in that sample. Shares are relative (one taxon
# can look higher just because another dropped); after the CLR, ordinary
# distances between samples, and so the PCA, make sense.
X_clr <- compositions::clr(X0)

# PCA on the CLR values. prcomp() centres each taxon on its mean
# (center = TRUE, the default) and scale. = TRUE scales it to unit
# variance, so every taxon weighs the same however widely its values
# spread. pca feeds figures 1 to 4 and both printed results below.
pca <- prcomp(X_clr, scale. = TRUE)

# Figure 1, scree plot: the share of the variance on each of the first 10
# components (factoextra's default number), with the percentages on the bars.
fviz_eig(pca, addlabels = TRUE)

# Figure 2: the samples on PC1 and PC2, filled by class; each axis title gives
# that component's share of the variance. Separate clouds mean the classes
# differ along the main axes of variation.
scores <- data.frame(PC1 = pca$x[,1], PC2 = pca$x[,2], target = y)

ggplot(scores, aes(PC1, PC2, fill = target)) +
  geom_point(shape = 21, size = 5, colour = "white", stroke = 0.8) +
  scale_fill_viridis_d(name = "target") +
  theme_bw() +
  labs(title = "PCA on CLR-transformed abundances",
       x = paste0("PC1 (", round(100*summary(pca)$importance[2,1], 1), "%)"),
       y = paste0("PC2 (", round(100*summary(pca)$importance[2,2], 1), "%)"))

# Figure 3: the 10 taxa contributing most to PC1 and PC2 together (in % of
# the two axes); the dashed red line is what each taxon would contribute if
# all contributed equally.
fviz_contrib(pca, choice = "var", axes = 1:2, top = 10)

# How many components reach 90% of the variance, i.e. roughly how many
# independent directions carry the variation; printed, and drawn as figure 4.
# num_components is used nowhere else.
# cumulative_prop_var: each component's share of the variance (its sdev
# squared over the total), added up in order.
cumulative_prop_var <- cumsum(pca$sdev ^ 2 / sum(pca$sdev ^ 2))

# The first number of components whose cumulative share reaches 0.9.
num_components <- which(cumulative_prop_var >= 0.9)[1]

# Printed result 1: how many components reach 90% of the variance.
cat("Number of components explaining 90% of variance:",
    num_components,
    "\n")

# One row per number of components with its cumulative share, for figure 4.
elbow_df <-
  data.frame(
    Num_Components = 1:length(cumulative_prop_var),
    Cumulative_Proportion_Var_Explained = cumulative_prop_var
  )

# Figure 4, elbow plot: cumulative share against the number of components;
# the dashed blue line marks num_components.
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

# Printed result 2: for each component, the taxon with the largest absolute
# loading (its weight in that component). pca$rotation holds one row per
# taxon and one column per component. prcomp() makes as many components as
# there are samples or taxa, whichever is fewer, so the list can be long.
loadings <- pca$rotation

# The name of the taxon with the largest |loading| in each column.
variables <- rownames(loadings)
max_loadings <-
  apply(abs(loadings), 2, function(x)
    variables[which.max(x)])

# One printed line per component.
for (i in 1:ncol(loadings)) {
  cat(paste0("Most important variable for PC", i, ": ", max_loadings[i]),
      "\n")
}

# t-SNE on the same CLR values: a map that keeps each sample's nearest
# neighbours close, so it can show classes that separate only locally, which
# the PCA can miss. Distances between far-apart clusters on it mean little,
# and the map starts from random positions (see Random numbers above).
# Perplexity (roughly how many neighbours each sample takes into account):
# 30, Rtsne's default; with n plotted samples below 91, (n - 1) / 3 rounded
# down, because Rtsne stops on anything larger.
# pca = FALSE: no PCA reduction first (Rtsne makes one by default);
# check_duplicates = FALSE: identical samples do not stop it; theta = 0.5:
# Rtsne's default trade-off between speed and an exact map (0 = exact).
perplexity <- pmin(30, floor((nrow(X_clr) - 1) / 3))
ts <- Rtsne(X_clr,
            pca = FALSE,
            check_duplicates = FALSE,
            perplexity = perplexity,
            theta = 0.5)

# Figure 5: the t-SNE map, filled by class.
ts_df <- data.frame(tSNE1 = ts$Y[,1], tSNE2 = ts$Y[,2], target = y)

ggplot(ts_df, aes(tSNE1, tSNE2, fill = target)) +
  geom_point(shape = 21, size = 5, colour = "white", stroke = 0.8) +
  scale_fill_viridis_d(name = "target") +
  theme_bw() +
  labs(title = "t-SNE on CLR-transformed abundances")
# ---- End of step code ----
