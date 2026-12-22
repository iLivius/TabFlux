# tuning-pareto-one-se: how the default one_se rule picks one random-forest
# setting.
#
# What the drawing shows
#   Left: everything the random forest (ranger) tuning scored for the final
#   model of the amplicon demo, one point per evaluation: one setting
#   (mtry.ratio, sample.fraction) scored with one number of trees; 105
#   evaluations of 66 settings, the better ones scored again with more trees.
#   Each point is log-loss on the inner folds (x) against balanced accuracy
#   on the inner folds (y), shaded by its number of trees. The dark staircase
#   is the Pareto front: the evaluations that no other evaluation beats on
#   both measures at once, among the evaluations at the highest number of
#   trees the tuning reached (1,000 here). Points with fewer trees are cheap,
#   noisy previews: they are drawn, but the front and the rule leave them
#   out, so some of them sit above or left of the staircase (one 500-tree
#   point reaches 0.854). Code: tuning_front() in
#   R/tabflux_training_helpers.R. Two rings mark the evaluation with the best
#   balanced accuracy on the front (dark) and the one the one_se rule takes
#   (violet).
#   Right: the evaluations on the front, with the paired difference d to the
#   best one, and the fold-by-fold detail for the best and the chosen
#   evaluation. This is the rule in R/tabflux_training_helpers.R
#   (train_methods(), the block after "Pick one parameter set"):
#   d = best - candidate on the same inner folds; an evaluation counts as
#   tied with the best when mean(d) <= SD(d)/sqrt(n); among the tied, the one
#   with the lowest log-loss gives the setting that is refit on all training
#   samples. Violet marks the chosen evaluation because its setting becomes
#   the final model's setting (colour code in tf_style.py).
#   A word on "setting": the R code ("Pareto front: 3 setting(s)" in the run
#   log), the drawn text ("The 3 settings on the front") and the loop
#   variable `setting` below all use it for one point, that is, one
#   evaluation (one archive row). The same setting can appear as several
#   points, one per number of trees: in this run the chosen setting and the
#   best one were both also scored with 500 trees.
#
# Where it is used
#   docs/workflow/learners.md, section "Two measures and one rule".
#
# Where the data come from
#   The amplicon demo run (config_metaflux_demo.yaml: MetaFlux 16S run of
#   BioProject PRJNA562911, genus level), file
#     <date>_TabFlux_metaflux_demo_target_health_tax_genus_saved_learners/ranger_tuned_instance.rds
#   This is the tuning of the final model (on all training samples), not the
#   tuning inside an outer fold. Its archive holds one row per evaluation:
#   classif.logloss, classif.bacc and the tree budget classif.ranger.num.trees.
#   The demo has 144 samples from 9 fields; the tuning scores each evaluation
#   by leaving one field out at a time (9 inner folds of 16 samples each).
#   The numbers below are pasted from that run. They change when the demo is
#   run again; the drawing is then redrawn with the new values.
#
# How to get the values again after a re-run
#   Start R in the TabFlux folder (in the 1.7.0 container, the working folder
#   /work holds R/) with the run folder readable, and run:
#     library(mlr3tuning); library(mlr3pipelines); library(mlr3learners)
#     source("R/tabflux_training_helpers.R")
#     inst <- readRDS("<run folder>/ranger_tuned_instance.rds")
#     arch <- data.table::as.data.table(inst$archive)
#     arch <- arch[order(arch$classif.logloss), ]
#     cat(sprintf("    (%.4f, %.4f, %d),\n", arch$classif.logloss, arch$classif.bacc,
#                 as.integer(arch$classif.ranger.num.trees)), sep = "")
#     front <- tuning_front(inst)    # the front at the highest budget reached
#     bacc <- tuning_measures("classif.bacc", TRUE)[[1]]
#     for (i in seq_len(nrow(front))) {
#       rr <- inst$archive$benchmark_result$resample_result(uhash = front$uhash[i])
#       folds <- rr$score(bacc)$classif.bacc
#       cat(sprintf('    {"trees": %d, "bacc": %.7f, "logloss": %.7f,\n     "folds": [%s]},\n',
#                   as.integer(front$classif.ranger.num.trees[i]), front$classif.bacc[i],
#                   front$classif.logloss[i], paste(sprintf("%.4f", folds), collapse = ", ")))
#     }
#   The first cat() prints the lines of POINTS, the loop prints the entries of
#   FRONT: paste each over the old block below. TRUE in tuning_measures() is
#   the run's evaluation.prior_correction (true in the demo config).
#   The values below were read this way (R 4.4, mlr3tuning) from the amplicon
#   demo run of 2026-12-14; they agree with its step 13 log line "Pareto
#   front: 3 setting(s). One-SE rule (paired): best bacc 0.840 (at
#   classif.ranger.num.trees = 1000), 2 within one SE; refitting bacc 0.833 /
#   logloss 0.444 (at classif.ranger.num.trees = 1000)".
#   Then look at the preview: the two labels in the plot (LABEL_BEST_AT,
#   LABEL_CHOSEN_AT) must stay in the empty band above the highest points, and
#   the axis ranges (X_RANGE, Y_RANGE) must still hold every point.
#
# How to redraw
#   From the repository root:
#     python3 -I -B docs/assets/diagrams/src/tuning-pareto-one-se.py
#   It writes docs/assets/diagrams/tuning-pareto-one-se.svg and the PNG
#   previews in the system temp folder (see tf_style.py).

import sys
import math          # square root for the standard error
import statistics    # mean and standard deviation of the paired differences
from pathlib import Path

# tf_style.py sits in the same folder as this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tf_style import (canvas, title_block, label, text_width, save,
                      BODY, NOTE, INK, MUTED, LINE, VIOLET)


# ---------------------------------------------------------------------------
# Run data (amplicon demo, see the header for the file and how to read it)
# ---------------------------------------------------------------------------

# One point per evaluation: one setting (mtry.ratio, sample.fraction) scored
# with one number of trees; 105 evaluations of 66 settings, the better ones
# scored again with more trees. Each entry is (log-loss, balanced accuracy,
# number of trees), sorted by log-loss; both scores are means over the 9
# inner folds. The number of trees is Hyperband's budget: each setting starts
# at 125, 250, 500 or 1,000 trees (Hyperband splits the settings into groups
# with different starting budgets), and only the better ones are scored again
# with twice as many (code: get_tuner_for_method() and the ranger search
# space in R/tabflux_training_helpers.R; budget 100-1000 trees, eta 2, 3
# repetitions). The two counts follow from that budget, eta and number of
# repetitions, not from the data: each repetition scores 22 settings in 35
# evaluations, so a re-run of the same config gives 105 and 66 again (only
# the scores change).
POINTS = [
    (0.4372, 0.8194, 250),
    (0.4377, 0.8194, 250),
    (0.4380, 0.8194, 500),
    (0.4383, 0.8194, 1000),
    (0.4384, 0.8125, 250),
    (0.4393, 0.8194, 125),
    (0.4397, 0.8194, 500),
    (0.4399, 0.8194, 250),
    (0.4401, 0.8194, 1000),
    (0.4403, 0.8333, 500),
    (0.4412, 0.8194, 500),
    (0.4414, 0.7986, 250),
    (0.4415, 0.8333, 250),
    (0.4417, 0.8194, 1000),
    (0.4424, 0.7986, 500),
    (0.4425, 0.8194, 500),
    (0.4430, 0.8125, 1000),
    (0.4433, 0.8264, 500),
    (0.4434, 0.8125, 125),
    (0.4434, 0.8264, 250),
    (0.4436, 0.8056, 125),
    (0.4437, 0.8125, 250),
    (0.4440, 0.8194, 125),
    (0.4444, 0.7847, 250),
    (0.4444, 0.8125, 1000),
    (0.4444, 0.8264, 125),
    (0.4445, 0.8125, 500),
    (0.4445, 0.8333, 1000),
    (0.4446, 0.8403, 125),
    (0.4447, 0.8125, 500),
    (0.4450, 0.8264, 500),
    (0.4453, 0.8125, 250),
    (0.4454, 0.7917, 500),
    (0.4455, 0.7917, 500),
    (0.4462, 0.8333, 1000),
    (0.4463, 0.7778, 500),
    (0.4464, 0.7847, 500),
    (0.4464, 0.8194, 500),
    (0.4465, 0.8264, 1000),
    (0.4465, 0.7917, 125),
    (0.4467, 0.7986, 250),
    (0.4469, 0.8194, 1000),
    (0.4473, 0.8125, 250),
    (0.4475, 0.8264, 500),
    (0.4479, 0.8333, 500),
    (0.4492, 0.8056, 250),
    (0.4492, 0.8333, 500),
    (0.4501, 0.8403, 1000),
    (0.4502, 0.7778, 1000),
    (0.4503, 0.7708, 1000),
    (0.4504, 0.7708, 500),
    (0.4506, 0.8125, 125),
    (0.4507, 0.7917, 1000),
    (0.4509, 0.7847, 500),
    (0.4510, 0.8056, 500),
    (0.4512, 0.8542, 500),
    (0.4513, 0.8264, 125),
    (0.4517, 0.7917, 250),
    (0.4521, 0.8264, 1000),
    (0.4525, 0.8125, 1000),
    (0.4526, 0.8125, 125),
    (0.4527, 0.7986, 250),
    (0.4531, 0.7708, 125),
    (0.4532, 0.7917, 500),
    (0.4539, 0.7847, 250),
    (0.4540, 0.7917, 1000),
    (0.4543, 0.8194, 1000),
    (0.4544, 0.8194, 250),
    (0.4552, 0.8056, 125),
    (0.4554, 0.7917, 250),
    (0.4557, 0.8125, 125),
    (0.4558, 0.8056, 1000),
    (0.4571, 0.7778, 250),
    (0.4577, 0.7986, 250),
    (0.4585, 0.7847, 125),
    (0.4590, 0.8194, 250),
    (0.4591, 0.7778, 250),
    (0.4592, 0.7986, 250),
    (0.4594, 0.8333, 1000),
    (0.4609, 0.7708, 125),
    (0.4612, 0.8264, 250),
    (0.4618, 0.8125, 250),
    (0.4620, 0.8056, 500),
    (0.4626, 0.8333, 500),
    (0.4641, 0.7639, 250),
    (0.4654, 0.7986, 250),
    (0.4658, 0.7986, 125),
    (0.4686, 0.8125, 1000),
    (0.4722, 0.7986, 500),
    (0.4723, 0.8125, 1000),
    (0.4738, 0.8125, 125),
    (0.4744, 0.8194, 250),
    (0.4744, 0.7986, 1000),
    (0.4753, 0.7917, 125),
    (0.4760, 0.8056, 1000),
    (0.4763, 0.7917, 500),
    (0.4774, 0.8194, 1000),
    (0.4776, 0.8056, 125),
    (0.4783, 0.7986, 125),
    (0.4889, 0.8056, 125),
    (0.5039, 0.7708, 125),
    (0.5040, 0.8056, 250),
    (0.5095, 0.7778, 250),
    (0.5313, 0.7708, 125),
    (0.5459, 0.7639, 125),
]

# The evaluations on the Pareto front (tuning_front(inst) in R: the front of
# the evaluations at the highest number of trees reached, here 1,000), with
# the balanced accuracy of each of the 9 inner folds. Each fold holds 16
# samples, so fold scores are multiples of 1/16. The scores are given with
# more decimals than in POINTS so that the table rounds them correctly.
FRONT = [
    {"trees": 1000, "bacc": 0.8194444, "logloss": 0.4382650,
     "folds": [1.0000, 0.8125, 0.9375, 0.6875, 0.9375, 0.7500, 0.6250, 0.6250, 1.0000]},
    {"trees": 1000, "bacc": 0.8333333, "logloss": 0.4444954,
     "folds": [1.0000, 0.8125, 0.9375, 0.6875, 1.0000, 0.8125, 0.6250, 0.6250, 1.0000]},
    {"trees": 1000, "bacc": 0.8402778, "logloss": 0.4500950,
     "folds": [1.0000, 0.8125, 0.9375, 0.8125, 1.0000, 0.8125, 0.6250, 0.5625, 1.0000]},
]

# The front is built only from the evaluations at the highest number of trees
# the tuning reached (see the header). It is the largest number of trees in
# POINTS, and the drawing counts how many evaluations used it.
# The final model is then refit with the top of the tree budget (the search
# space allows 100-1000 trees; R/tabflux_training_helpers.R, "Refit at the top
# budget"). For the random forest the highest number reached is that top,
# 1,000 trees, so the chosen evaluation and the final model use the same
# number of trees.
TOP_TREES = max(p[2] for p in POINTS)
N_AT_TOP_TREES = sum(1 for p in POINTS if p[2] == TOP_TREES)
# Every evaluation on the front must have been scored with that number of
# trees, or a value was pasted from the wrong front (inst$archive$best()
# instead of tuning_front()).
for entry in FRONT:
    assert entry["trees"] == TOP_TREES, "FRONT holds an evaluation below the highest number of trees"


# ---------------------------------------------------------------------------
# Layout (inches on the 12 x 6.6 canvas, origin lower left) and shades
# ---------------------------------------------------------------------------

WIDTH, HEIGHT = 12.0, 6.6

# The scatter plot sits in its own drawing area (axes) on the left. Its left
# edge is at 1.25 in so that the tick labels and the rotated axis title to its
# left stay inside the 0.45 in page margin.
AX_LEFT, AX_RIGHT = 1.25, 6.6
AX_BOTTOM, AX_TOP = 0.95, 5.3
# Ranges that hold every point (log-loss 0.437-0.546, balanced accuracy
# 0.764-0.854 in this run) and leave an empty band above the highest point
# for the labels of part C4.
X_RANGE = (0.430, 0.550)                       # log-loss
X_TICKS = [0.43, 0.45, 0.47, 0.49, 0.51, 0.53, 0.55]
Y_RANGE = (0.755, 0.885)                       # balanced accuracy
Y_TICKS = [0.76, 0.78, 0.80, 0.82, 0.84, 0.86, 0.88]

# Grey ramp for ordered values, light to dark (tf_style.py colour code): more
# trees, darker point.
TREE_SHADE = {125: "#C5CED5", 250: "#8D9BA7", 500: MUTED, 1000: INK}

POINT_SIZE = 30      # marker area in points squared (about 0.08 in across)
LEGEND_SIZE = 40     # a little larger in the legend row, so the shade reads
RING_SIZE = 110      # rings around the best and the chosen evaluation

# The legend row starts at x 1.0, a little left of the plot's y axis, and
# ends before x 6.6, the right end of the plot.
LEGEND_X, LEGEND_Y = 1.0, 5.5

# Where the labels in the plot start (data units: log-loss, balanced
# accuracy). The chosen evaluation lies left of and below the best one.
# - The label for the chosen evaluation sits in the empty band above all
#   points, at the left; its leader comes in from the upper left.
# - The 500-tree point straight above the best evaluation (part C4) gets its
#   label on its own right, at its own height: it is the highest point, so
#   nothing lies to its right.
# - The label for the best evaluation therefore goes to its right, a little
#   higher than the ring and well below the 500-tree label; its leader comes
#   in from the right, so it crosses neither the other leader nor a label.
LABEL_CHOSEN_AT = (0.4325, 0.8680)
LABEL_BEST_AT = (0.4600, 0.8440)
# Where each leader meets its ring: the direction from the ring's centre, in
# degrees (0 = right, 90 = up). The best evaluation is reached from the
# right, the chosen one from the upper left.
LEADER_BEST_ANGLE = 15
LEADER_CHOSEN_ANGLE = 135
# The label of the highest point scored with fewer trees starts this far
# right of the point, in log-loss units (0.0033 = about 0.15 in).
PREVIEW_LABEL_GAP = 0.0033

# Right panel: left edge, and the right edge of each table column (every
# column is right-aligned, so the digits line up).
PANEL_X = 7.0
TABLE_COLUMNS = [7.75, 8.65, 9.55, 10.4, 11.5]
TABLE_HEADERS = ["trees", "bal. acc.", "log-loss", "mean d", "SE of d"]
TABLE_HEADER_Y = 4.9
TABLE_ROW_Y = [4.62, 4.36, 4.10]
# Between the mean d and SE of d columns, each row (except the best one)
# gets a sign that says how the rule reads it: "≤" tied with the best, ">"
# not tied. The sign is centred here; the columns above leave room for it:
# it keeps about 0.17 in to the values on both sides, and the headers keep
# at least 0.118 in between each other (measured with text_width()).
SIGN_X = 10.65

# Fold-by-fold detail: the centre of each of the 9 fold columns, 0.45 in
# apart. In the d row this leaves 0.121 in between ".06" and "-.06" (regular
# weight, measured with text_width()); the drawings keep at least 0.08 in
# between texts. The last column ends at the right margin.
FOLD_COLUMN_X = [7.88 + 0.45 * i for i in range(9)]


# ---------------------------------------------------------------------------
# Small helpers: writing numbers, and where a leader line meets its ring
# ---------------------------------------------------------------------------

def as_r_prints(value, decimals):
    """Round to the given number of decimals, as R and the report print it.

    An exact half goes to the even digit: 0.8125 -> "0.812", 0.625 -> "0.62",
    0.125 -> "0.12". Fold scores here are multiples of 1/16 and often end in
    such a half. The docs write numbers the way R and the report print them,
    so the drawing does the same. Python's text formatting ("{:.3f}") rounds
    the stored number exactly as R's sprintf() does, so it is used as is.
    Returns the rounded number as text, e.g. "0.812".
    """
    return f"{value:.{decimals}f}"


def fold_text(value):
    """A fold score or difference in the short form of the fold detail.

    Two decimals without the leading zero (.81), so nine columns fit next to
    each other; exactly 1 and 0 stay "1" and "0". A negative difference keeps
    the hyphen-minus ("-.06"): with the wider minus sign (U+2212) the text
    would come within 0.075 in of its neighbour (0.121 in with the
    hyphen-minus), and the drawings keep at least 0.08 in between texts.
    """
    text = as_r_prints(value, 2)
    if text == "1.00":
        return "1"
    if text in ("0.00", "-0.00"):
        return "0"
    return text.replace("0.", ".", 1)          # "0.81" -> ".81", "-0.06" -> "-.06"


def ring_edge(setting, angle_deg):
    """The point where a leader line meets a ring, in data units.

    Takes a FRONT entry (the ring sits on its log-loss and balanced accuracy)
    and a direction from the ring's centre in degrees (0 = right, 90 = up).
    Returns the point that lies the ring's radius plus a small gap (together
    0.10 in) away from the centre in that direction. The two axes have
    different scales, so the distance is set in inches and then turned into
    log-loss and balanced-accuracy units.
    """
    distance_in = 0.10
    x_inch_per_unit = (AX_RIGHT - AX_LEFT) / (X_RANGE[1] - X_RANGE[0])
    y_inch_per_unit = (AX_TOP - AX_BOTTOM) / (Y_RANGE[1] - Y_RANGE[0])
    angle = math.radians(angle_deg)
    x = setting["logloss"] + distance_in * math.cos(angle) / x_inch_per_unit
    y = setting["bacc"] + distance_in * math.sin(angle) / y_inch_per_unit
    return (x, y)


# ---------------------------------------------------------------------------
# The one_se rule, as in R/tabflux_training_helpers.R
# ---------------------------------------------------------------------------
# Input: FRONT (the Pareto front with fold scores).
# For every evaluation on the front: d = best - candidate, fold by fold, on
# the same 9 inner folds ("paired"); mean d and its standard error
# SD(d) / sqrt(9). An evaluation is tied with the best when mean d <= SE. The
# best evaluation itself is always tied. Among the tied evaluations the one
# with the lowest log-loss is chosen; its setting is the one the final model
# is refit with.
# Output: "mean_d", "se_d" and "tied" added to each FRONT entry, plus `best`
# and `chosen`, used by every part of the drawing below.

# The evaluation with the highest balanced accuracy.
best = FRONT[0]
for setting in FRONT:
    if setting["bacc"] > best["bacc"]:
        best = setting

n_folds = len(best["folds"])

for setting in FRONT:
    d = [b - c for b, c in zip(best["folds"], setting["folds"])]
    setting["d"] = d
    setting["mean_d"] = statistics.mean(d)
    setting["se_d"] = statistics.stdev(d) / math.sqrt(n_folds)   # stdev = SD with n - 1, like R's sd()
    setting["tied"] = setting is best or setting["mean_d"] <= setting["se_d"]

# Lowest log-loss among the tied evaluations.
chosen = None
for setting in FRONT:
    if setting["tied"] and (chosen is None or setting["logloss"] < chosen["logloss"]):
        chosen = setting


# ---------------------------------------------------------------------------
# Drawing
# ---------------------------------------------------------------------------

fig, ax = canvas(WIDTH, HEIGHT)

# --- A. Title and subtitle --------------------------------------------------
# Counts come from the data: the number of evaluations and of inner folds.
title_block(ax, HEIGHT, "Choosing one random-forest setting",
            f"Final model, amplicon demo (PRJNA562911, genus), TabFlux 1.7.0: "
            f"{len(POINTS)} evaluations, each on {n_folds} inner folds")

# --- B. Legend row above the plot ------------------------------------------
# A hand-made legend instead of matplotlib's: inside the plot it would cover
# points. "trees:", then one circle and label per number of trees, then a
# short dark line for the Pareto front. Each piece starts where the one before
# ends (text_width() measures the drawn text), with fixed gaps in inches.
label(ax, LEGEND_X, LEGEND_Y, "trees:", size=NOTE, color=MUTED)
x = LEGEND_X + text_width(fig, "trees:", NOTE) + 0.2
for trees, shade in TREE_SHADE.items():
    ax.scatter([x + 0.05], [LEGEND_Y], s=LEGEND_SIZE, color=shade,
               edgecolors="white", linewidths=0.5)
    tree_text = f"{trees:,}"                   # 1000 -> "1,000"
    label(ax, x + 0.16, LEGEND_Y, tree_text, size=NOTE, color=MUTED)
    x = x + 0.16 + text_width(fig, tree_text, NOTE) + 0.24
x = x + 0.06
ax.plot([x, x + 0.3], [LEGEND_Y, LEGEND_Y], color=INK, lw=1.6)
label(ax, x + 0.4, LEGEND_Y, "Pareto front", size=NOTE, color=MUTED)

# --- C. Scatter: every evaluation, the front and the two rings -------------
# A second drawing area (axes) on top of the canvas, placed in inches, with
# real axes: x = log-loss, y = balanced accuracy, both on the inner folds.
plot = fig.add_axes([AX_LEFT / WIDTH, AX_BOTTOM / HEIGHT,
                     (AX_RIGHT - AX_LEFT) / WIDTH, (AX_TOP - AX_BOTTOM) / HEIGHT])
plot.set_xlim(*X_RANGE)
plot.set_ylim(*Y_RANGE)
plot.set_xticks(X_TICKS)
plot.set_xticklabels([f"{t:.2f}" for t in X_TICKS])
plot.set_yticks(Y_TICKS)
plot.set_yticklabels([f"{t:.2f}" for t in Y_TICKS])
plot.set_xlabel("log-loss on the inner folds (lower is better)", fontsize=NOTE, color=MUTED)
# labelpad (points) keeps the rotated title 0.08 in away from the tick labels.
plot.set_ylabel("balanced accuracy (higher is better)", fontsize=NOTE, color=MUTED, labelpad=6)
# Axes, ticks and tick labels in grey; only the left and bottom axis lines.
plot.tick_params(colors=MUTED, labelsize=NOTE)
for side in ("left", "bottom"):
    plot.spines[side].set_color(MUTED)
for side in ("top", "right"):
    plot.spines[side].set_visible(False)
# Light horizontal grid lines, behind everything else.
plot.yaxis.grid(True, color=LINE, lw=0.8)
plot.set_axisbelow(True)

# C1. One point per evaluation, shaded by its number of trees; a thin white
# edge keeps overlapping points apart.
plot.scatter([p[0] for p in POINTS], [p[1] for p in POINTS], s=POINT_SIZE,
             color=[TREE_SHADE[p[2]] for p in POINTS],
             edgecolors="white", linewidths=0.5, zorder=3)

# C2. The Pareto front as a staircase, drawn under the points. Sorted by
# log-loss, each step holds the balanced accuracy until the next evaluation
# on the front ("steps-post"). Every other evaluation at the highest number
# of trees (the darkest points) lies below and to the right of the line: some
# evaluation on the front has a lower (or equal) log-loss and a higher (or
# equal) balanced accuracy. Points with fewer trees can lie above or left of
# it: the front leaves them out (see the header and part G).
front_by_logloss = sorted(FRONT, key=lambda s: s["logloss"])
plot.plot([s["logloss"] for s in front_by_logloss],
          [s["bacc"] for s in front_by_logloss],
          drawstyle="steps-post", color=INK, lw=1.6, zorder=2)

# C3. Rings: dark around the best balanced accuracy, violet around the
# evaluation one_se takes.
plot.scatter([best["logloss"]], [best["bacc"]], s=RING_SIZE, facecolors="none",
             edgecolors=INK, linewidths=1.5, zorder=4)
plot.scatter([chosen["logloss"]], [chosen["bacc"]], s=RING_SIZE, facecolors="none",
             edgecolors=VIOLET, linewidths=2.4, zorder=4)

# C4. The two labels, each with a short leader line to its ring (positions and
# angles: see LABEL_CHOSEN_AT above). Each line ends just outside its ring
# (ring_edge()). relpos picks where on the label the line starts, as a
# fraction of the label's width and height: the chosen evaluation's line
# leaves from the bottom of the label near its left end, the best one's line
# from the middle of the label's left end. shrinkA leaves a small gap (in
# points) between label and line. A white background keeps the grid lines
# from running through the text.
plot.annotate("one_se takes this one", xy=ring_edge(chosen, LEADER_CHOSEN_ANGLE),
              xytext=LABEL_CHOSEN_AT, fontsize=NOTE, color=VIOLET, fontweight="bold",
              ha="left", va="center", bbox=dict(fc="white", ec="none", pad=1.5), zorder=5,
              arrowprops=dict(arrowstyle="-", color=VIOLET, lw=1.0, relpos=(0.02, 0),
                              shrinkA=2, shrinkB=0))
plot.annotate("max_bacc takes this one", xy=ring_edge(best, LEADER_BEST_ANGLE),
              xytext=LABEL_BEST_AT, fontsize=NOTE, color=INK, ha="left", va="center",
              bbox=dict(fc="white", ec="none", pad=1.5), zorder=5,
              arrowprops=dict(arrowstyle="-", color=INK, lw=1.0, relpos=(0, 0.5),
                              shrinkA=3, shrinkB=0))

# C5. The highest point scored with fewer trees, when it lies above the best
# evaluation on the front. Without a label a reader would take it for the
# best setting; the label says that the front leaves it out (grey, as a
# side remark). In this run it is a 500-tree evaluation at 0.854. The label
# sits on the point's right, at its height (PREVIEW_LABEL_GAP).
fewer_trees = [p for p in POINTS if p[2] < TOP_TREES]
highest_preview = max(fewer_trees, key=lambda p: p[1])
if highest_preview[1] > best["bacc"]:
    preview_text = f"{highest_preview[2]:,} trees: left out of the front"
    plot.text(highest_preview[0] + PREVIEW_LABEL_GAP, highest_preview[1], preview_text,
              fontsize=NOTE, color=MUTED, ha="left", va="center", zorder=5,
              bbox=dict(fc="white", ec="none", pad=1.5))

# --- D. Right panel: the evaluations on the front --------------------------
# One row per evaluation on the front, highest balanced accuracy first. Dark:
# the best evaluation; violet bold: the chosen one; grey: the others. The best
# evaluation has no difference to itself, so its row reads "best" and a dash.
# Every other row gets "≤" or ">" between mean d and SE of d, so the reader
# sees which rows the rule counts as tied without comparing the two numbers.
label(ax, PANEL_X, 5.2, f"The {len(FRONT)} settings on the front", size=BODY, weight="bold")
for x_right, header in zip(TABLE_COLUMNS, TABLE_HEADERS):
    label(ax, x_right, TABLE_HEADER_Y, header, size=NOTE, color=MUTED, ha="right")

# The table has room for exactly one row per entry of TABLE_ROW_Y. If a re-run
# gives a front of another size, stop here rather than drop a row unseen: add
# or remove row positions (0.26 in apart), and move parts E-G if needed.
if len(FRONT) != len(TABLE_ROW_Y):
    sys.exit(f"FRONT has {len(FRONT)} evaluations but TABLE_ROW_Y has "
             f"{len(TABLE_ROW_Y)} row positions: adjust TABLE_ROW_Y.")
front_by_bacc = sorted(FRONT, key=lambda s: s["bacc"], reverse=True)
for y, setting in zip(TABLE_ROW_Y, front_by_bacc):
    if setting is best:
        colour, weight = INK, "regular"
        mean_d_text, se_text = "best", "–"
    else:
        colour = VIOLET if setting is chosen else MUTED
        weight = "bold" if setting is chosen else "regular"
        mean_d_text, se_text = as_r_prints(setting["mean_d"], 3), as_r_prints(setting["se_d"], 3)
    cells = [f"{setting['trees']:,}", as_r_prints(setting["bacc"], 3),
             as_r_prints(setting["logloss"], 3), mean_d_text, se_text]
    for x_right, cell in zip(TABLE_COLUMNS, cells):
        label(ax, x_right, y, cell, size=NOTE, color=colour, weight=weight, ha="right")
    # The sign comes from the rule's own result ("tied", computed in the
    # one_se block above), not from comparing the rounded numbers, so it
    # always agrees with what the rule did. Same colour and weight as the row.
    if setting is not best:
        sign = "≤" if setting["tied"] else ">"
        label(ax, SIGN_X, y, sign, size=NOTE, color=colour, weight=weight, ha="center")

# --- E. What d is, then the rule in two lines -------------------------------
# The definition of d comes first, directly under the table, because the
# table headers and the rule below both use d.
# Parts E to G start 0.34 in under the last table row (4.10).
label(ax, PANEL_X, 3.76, "d = best − candidate, fold by fold (paired)", size=NOTE, color=MUTED)
label(ax, PANEL_X, 3.51, "tied with the best when mean d ≤ SE of d", size=NOTE, color=INK)
label(ax, PANEL_X, 3.26, "one_se: lowest log-loss among the tied", size=NOTE, color=VIOLET)

# --- F. Paired detail: best and chosen, fold by fold ------------------------
# Row labels at the panel's left edge; nine centred columns, one per inner
# fold (one field left out each). In the d row, the folds where the two
# evaluations differ are dark and the zeros grey. Both are regular weight:
# in bold, ".06" and "-.06" come within 0.081 in of each other and read as one
# string at the page width of 720 px (0.121 in at regular weight).
FOLD_ROW_Y = {"fold": 2.86, "best": 2.61, "chosen": 2.36, "d": 2.11}
label(ax, PANEL_X, FOLD_ROW_Y["fold"], "fold", size=NOTE, color=MUTED)
label(ax, PANEL_X, FOLD_ROW_Y["best"], "best", size=NOTE, color=INK)
label(ax, PANEL_X, FOLD_ROW_Y["chosen"], "chosen", size=NOTE, color=VIOLET)
label(ax, PANEL_X, FOLD_ROW_Y["d"], "d", size=NOTE, color=INK)
for i, x_centre in enumerate(FOLD_COLUMN_X):
    label(ax, x_centre, FOLD_ROW_Y["fold"], str(i + 1), size=NOTE, color=MUTED, ha="center")
    label(ax, x_centre, FOLD_ROW_Y["best"], fold_text(best["folds"][i]),
          size=NOTE, color=INK, ha="center")
    label(ax, x_centre, FOLD_ROW_Y["chosen"], fold_text(chosen["folds"][i]),
          size=NOTE, color=VIOLET, ha="center")
    d_value = chosen["d"][i]
    if d_value == 0:
        label(ax, x_centre, FOLD_ROW_Y["d"], "0", size=NOTE, color=MUTED, ha="center")
    else:
        label(ax, x_centre, FOLD_ROW_Y["d"], fold_text(d_value), size=NOTE, color=INK, ha="center")

# --- G. The chosen row's mean d and SE, and which evaluations take part -----
# First line: the numbers behind the "≤" of the chosen row.
# Then three lines on the tree counts: the front and the rule use only the
# evaluations at the highest number of trees the tuning reached (counted
# from POINTS), so every score compared was measured with the same number
# of trees; fewer trees are previews (the grey label in the plot). The final
# model is refit with that same number (see TOP_TREES above), so no line is
# needed for the refit.
label(ax, PANEL_X, 1.76,
      f"mean d = {as_r_prints(chosen['mean_d'], 3)}; SE = SD(d) ÷ √{n_folds} = "
      f"{as_r_prints(chosen['se_d'], 3)}", size=NOTE, color=MUTED)
label(ax, PANEL_X, 1.31, f"front and rule use only the {N_AT_TOP_TREES} evaluations",
      size=NOTE, color=INK)
label(ax, PANEL_X, 1.06, f"at {TOP_TREES:,} trees, the highest number reached;",
      size=NOTE, color=INK)
label(ax, PANEL_X, 0.81, "fewer trees are previews and are left out",
      size=NOTE, color=MUTED)

save(fig, "tuning-pareto-one-se")
