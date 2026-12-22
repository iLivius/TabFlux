"""Diagram whatsnew-cfmd-fold-scores: the cFMD case study's fold scores in 1.6.0 and 1.7.0.

What the drawing shows
    A dot plot of balanced accuracy for the three learners of the cFMD case
    study (TabPFN, random forest, XGBoost). Each dot is one outer fold: the
    score of the model trained without that fold's datasets, measured on
    those held-out datasets. There are five dots per learner and version,
    grey for TabFlux 1.6.0 and teal for TabFlux 1.7.0, and a short line of
    the same colour marks the mean of the five folds. Under each column its
    version is written out ("1.6.0", "1.7.0"), so the two versions can be
    told apart without the colours; the learner's name sits below that. A
    dashed line marks chance level for 7 categories (1/7 = 0.143).
    The two versions split the datasets into folds differently, so fold 1
    of 1.6.0 and fold 1 of 1.7.0 hold out different datasets: the dots are
    not paired and no line joins them. What the reader should see is that
    the spread of the folds inside one version is much larger than the
    shift of the mean between the versions.

Where it is used
    docs/about/whats-new.md, section "The case study" (Figure 2).

Where the numbers come from
    TabFlux 1.7.0: the cFMD case-study run (config_cfmd_category.yaml),
        file <run folder>/metrics/fold_metrics.csv, column
        "balanced accuracy", one row per learner ("method") and fold
        ("iteration" 1-5). Step 14_benchmark.R writes this file.
        The run folder is <date>_TabFlux_category_target_category_tax_sgb_saved_learners/.
        These values change when the run is repeated with changed code, so
        the drawing is redrawn after each such re-run (recipe in part A).
    TabFlux 1.6.0: the per-fold table of docs/cfmd/results.md in the
        released 1.6.0 documentation (tag v1.6.0). These are fixed.
    The mean line is the plain mean of the five fold values, the same
    average TabFlux writes to metrics/benchmark_metrics.csv.

How to redraw it
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/whatsnew-cfmd-fold-scores.py
    This writes docs/assets/diagrams/whatsnew-cfmd-fold-scores.svg and a PNG
    preview in the system temp folder (see tf_style.py).

Layout
    Canvas 12 x 5.6 inches. Positions are in inches from the lower-left
    corner. The plot area sits at x 1.15-9.2, y 0.95-4.4. Under it are two
    rows of labels (the version of each column, then the learner names);
    the legend sits to its right.
"""

import sys
from pathlib import Path

# Make tf_style.py (in the same folder as this script) importable.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tf_style import (canvas, title_block, label, save, text_width,
                      INK, MUTED, TEAL, LINE, BODY, NOTE)


# ── Part A: run data (hard-coded) ──────────────────────────────────────────────
# The three learners, in the order they appear left to right on the x axis.
# The first name is the label drawn under the axis; the second is how the
# learner is named in the "method" column of fold_metrics.csv.
LEARNERS = [
    ("TabPFN", "TabPFN"),
    ("random forest", "Random Forest"),
    ("XGBoost", "XGBoost"),
]

# TabFlux 1.6.0: balanced accuracy of folds 1 to 5, copied from the per-fold
# table of docs/cfmd/results.md in the 1.6.0 documentation (3 decimals there).
# Test samples per fold in 1.6.0: 1,433 / 487 / 608 / 552 / 600.
SCORES_160 = {
    "TabPFN":        [0.682, 0.788, 0.739, 0.626, 0.475],
    "random forest": [0.630, 0.805, 0.737, 0.550, 0.406],
    "XGBoost":       [0.694, 0.728, 0.701, 0.549, 0.498],
}

# TabFlux 1.7.0: balanced accuracy of folds 1 to 5 from the cFMD case-study
# run, metrics/fold_metrics.csv, column "balanced accuracy" (4 decimals, as
# the file writes them). Test samples per fold: 550 / 1,280 / 741 / 762 / 347.
# To refresh after a re-run, print the column per learner and fold from
# inside the new run folder and paste the five values of each learner here,
# in fold order (iteration 1 to 5):
#     python3 -c "
#     import csv
#     for row in csv.DictReader(open('metrics/fold_metrics.csv')):
#         print(row['method'], row['iteration'], row['balanced accuracy'])
#     "
# Cross-check: the mean of each learner's five values must agree with its
# "balanced accuracy" in metrics/benchmark_metrics.csv within 0.0001. They
# can differ by that much because fold_metrics.csv rounds each fold value
# to 4 decimals before writing it, while benchmark_metrics.csv averages the
# unrounded fold values and rounds the mean afterwards. A larger difference
# means a value was pasted wrongly.
SCORES_170 = {
    "TabPFN":        [0.8481, 0.5664, 0.8333, 0.6728, 0.6066],
    "random forest": [0.7740, 0.5226, 0.8324, 0.5958, 0.5585],
    "XGBoost":       [0.8081, 0.4863, 0.8432, 0.6199, 0.6482],
}

# The two versions as columns inside each learner's group: the name used in
# the legend, the short label written under each column, which scores,
# which colour, and how far left (-) or right (+) of the group centre the
# column sits, in x-axis units (the groups are 1 unit apart).
VERSIONS = [
    {"name": "TabFlux 1.6.0", "column_label": "1.6.0", "scores": SCORES_160,
     "color": MUTED, "shift": -0.17},
    {"name": "TabFlux 1.7.0", "column_label": "1.7.0", "scores": SCORES_170,
     "color": TEAL, "shift": +0.17},
]

# Inside a column the five folds sit side by side at these small offsets,
# fold 1 leftmost, so dots with similar scores do not hide each other.
FOLD_OFFSETS = [-0.06, -0.03, 0.0, +0.03, +0.06]

# Half the width of the mean line, in x-axis units: wide enough to span the
# five dots of its column (which reach +-0.06) with a little room to spare.
MEAN_HALF_WIDTH = 0.11

# Chance level: with 7 food categories, guessing a category at random gives
# a balanced accuracy of 1/7 on average.
N_CATEGORIES = 7
CHANCE = 1 / N_CATEGORIES

# Dot size in points squared (matplotlib's unit for scatter dots) and the
# width of the white ring around each dot, which keeps touching dots apart.
DOT_SIZE = 42
DOT_EDGE = 0.6


# ── Part B: canvas, title and subtitle ─────────────────────────────────────────
# canvas() gives a 12 x 5.6 inch drawing area whose coordinates are inches.
# title_block() puts the title 0.35 in and the subtitle 0.72 in below the top
# edge, at the left margin, the same as on every other diagram.
WIDTH = 12.0
HEIGHT = 5.6
fig, ax = canvas(WIDTH, HEIGHT)
title_block(
    ax, HEIGHT,
    "The case study’s folds in two versions",
    "cFMD case study (cFMD v1.3.2, SGB): balanced accuracy of each outer fold, "
    "TabFlux 1.6.0 and 1.7.0",
)


# ── Part C: the plot area (axes) ───────────────────────────────────────────────
# C1. A real matplotlib plot area is placed on top of the inch canvas. Its
# position is given to matplotlib as fractions of the figure, so the inch
# positions are divided by the canvas size.
# The left edge at 1.15 in leaves 0.08 in (or a little more) between the
# y-axis label and the tick numbers while the label stays inside the
# 0.45 in left margin. (The gap itself is set by labelpad, below.)
# The bottom edge at 0.95 in leaves room under the plot for two rows of
# labels: the version under each column, then the learner names (C3).
PLOT_LEFT = 1.15     # inches
PLOT_RIGHT = 9.2
PLOT_BOTTOM = 0.95
PLOT_TOP = 4.4
plot = fig.add_axes([
    PLOT_LEFT / WIDTH,
    PLOT_BOTTOM / HEIGHT,
    (PLOT_RIGHT - PLOT_LEFT) / WIDTH,
    (PLOT_TOP - PLOT_BOTTOM) / HEIGHT,
])

# y axis: balanced accuracy from 0.1 to 0.9. The range starts at 0.1 (not
# higher) so the chance line at 0.143 stays inside the plot.
plot.set_ylim(0.1, 0.9)
plot.set_yticks([0.1, 0.3, 0.5, 0.7, 0.9])
# labelpad is the gap between the tick numbers and the axis label, in points
# (7 pt = 0.097 in; matplotlib's default of 4 pt would leave less than 0.08 in).
plot.set_ylabel("balanced accuracy", fontsize=NOTE, color=MUTED, labelpad=7)
plot.tick_params(axis="y", labelsize=NOTE, labelcolor=MUTED, color=MUTED)

# Light horizontal grid lines at the y ticks, drawn behind everything else.
plot.yaxis.grid(True, color=LINE, linewidth=0.8)
plot.set_axisbelow(True)

# x axis: one group per learner at x = 1, 2, 3, with a tick mark at each
# group centre. matplotlib's own tick labels are switched off: the labels
# under the axis are drawn by hand in C3, in two rows.
group_centres = [1, 2, 3]
X_MIN = 0.4
X_MAX = 3.6
plot.set_xlim(X_MIN, X_MAX)
plot.set_xticks(group_centres)
plot.tick_params(axis="x", labelbottom=False, color=MUTED)

# Axis lines: keep the left and bottom ones in MUTED, hide the top and right.
plot.spines["left"].set_color(MUTED)
plot.spines["bottom"].set_color(MUTED)
plot.spines["top"].set_visible(False)
plot.spines["right"].set_visible(False)


# C2. From a position on the x axis to a position on the inch canvas.
# The labels of C3 and the legend of part E are drawn on the inch canvas,
# not inside the plot. To put a label exactly under a column of dots, its
# x position on the axis (for example group 2 + 0.17) is turned into
# inches with this function.
def canvas_x(axis_x):
    """Inch position on the canvas of a position on the plot's x axis.

    Takes an x value in x-axis units (a group centre 1, 2 or 3, or a column
    centre at group -0.17 or +0.17). Returns its distance in inches from the
    left edge of the canvas. Used by C3 to place the labels under the axis.
    """
    share_of_axis = (axis_x - X_MIN) / (X_MAX - X_MIN)
    return PLOT_LEFT + share_of_axis * (PLOT_RIGHT - PLOT_LEFT)


# C3. Labels under the x axis, in two rows.
# Row 1, just under the axis: the version of each column, "1.6.0" in grey
# and "1.7.0" in teal. It names the columns in words, so a reader who
# cannot tell the grey from the teal (colour-blind, or a grey-scale print)
# still knows which column is which version.
# Row 2, below it: the learner's name, centred under its group.
VERSION_ROW_Y = PLOT_BOTTOM - 0.2    # inches, vertical centre of row 1
LEARNER_ROW_Y = PLOT_BOTTOM - 0.5    # inches, vertical centre of row 2
for group_centre, (shown_name, _) in zip(group_centres, LEARNERS):
    for version in VERSIONS:
        column_x = canvas_x(group_centre + version["shift"])
        label(ax, column_x, VERSION_ROW_Y, version["column_label"],
              size=NOTE, color=version["color"], ha="center")
    label(ax, canvas_x(group_centre), LEARNER_ROW_Y, shown_name,
          size=BODY, color=INK, ha="center")

# Width check: inside one group, "1.6.0" and "1.7.0" must keep at least
# 0.08 in between them. Both labels have the same width, so the gap is the
# distance between the column centres minus one label width.
column_distance = canvas_x(1 + 0.17) - canvas_x(1 - 0.17)
version_label_gap = column_distance - text_width(fig, "1.6.0", NOTE)
if version_label_gap < 0.08:
    print(f"warning: the version labels under one group are only "
          f"{version_label_gap:.2f} in apart (0.08 in needed)")


# ── Part D: chance line, fold dots and mean lines ──────────────────────────────
# D1. Chance line: dashed, across the whole width of the plot.
plot.axhline(CHANCE, color=MUTED, linewidth=1.2, linestyle="--", zorder=1)

# D2. For each learner and each version: five dots (one per fold) and one
# mean line. The mean line is drawn under the dots (lower zorder), so every
# dot stays whole and the five folds can be counted.
for group_centre, (shown_name, _) in zip(group_centres, LEARNERS):
    for version in VERSIONS:
        fold_scores = version["scores"][shown_name]
        column_centre = group_centre + version["shift"]

        # Dots: fold 1 at the leftmost offset, fold 5 at the rightmost.
        dot_x = [column_centre + offset for offset in FOLD_OFFSETS]
        plot.scatter(dot_x, fold_scores, s=DOT_SIZE, color=version["color"],
                     edgecolors="white", linewidths=DOT_EDGE, zorder=3)

        # Mean of the five folds, drawn as a short horizontal line.
        mean_score = sum(fold_scores) / len(fold_scores)
        plot.hlines(mean_score,
                    column_centre - MEAN_HALF_WIDTH,
                    column_centre + MEAN_HALF_WIDTH,
                    color=version["color"], linewidth=2.6, zorder=2)


# ── Part E: legend (drawn by hand, in inches, right of the plot) ───────────────
# Each row: a marker centred at x 9.4, its text starting at x 9.62, so the
# longest legend text, "chance: 1/7 = 0.143", ends inside the 11.55 in
# right margin (checked at the end of this part).
LEGEND_MARK_X = 9.4
LEGEND_TEXT_X = 9.62
SEGMENT_HALF = 0.12   # half the length of the line samples, in inches

# E1. One dot per version: the colour code of the dots.
for row_y, version in zip([4.0, 3.7], VERSIONS):
    ax.scatter([LEGEND_MARK_X], [row_y], s=DOT_SIZE, color=version["color"],
               edgecolors="white", linewidths=DOT_EDGE)
    label(ax, LEGEND_TEXT_X, row_y, version["name"], size=NOTE, color=INK)

# E2. The mean line. The plot draws each mean line in its column's colour,
# grey for 1.6.0 and teal for 1.7.0, so the sample is two short pieces side
# by side in the same two colours (grey x 9.28-9.39, teal x 9.41-9.52),
# with the same width as in the plot. A single dark sample would match
# neither: at a glance it would read as the grey 1.6.0 lines only.
# solid_capstyle="butt" ends each piece exactly at its end point, as the
# mean lines in the plot do; matplotlib's default would add half the line
# width at each end and close the small gap between the two pieces.
MEAN_ROW_Y = 3.35
ax.plot([9.28, 9.39], [MEAN_ROW_Y, MEAN_ROW_Y], color=MUTED, linewidth=2.6,
        solid_capstyle="butt")
ax.plot([9.41, 9.52], [MEAN_ROW_Y, MEAN_ROW_Y], color=TEAL, linewidth=2.6,
        solid_capstyle="butt")
label(ax, LEGEND_TEXT_X, MEAN_ROW_Y, "mean of the 5 folds", size=NOTE, color=INK)

# E3. A short dashed line: chance level.
CHANCE_ROW_Y = 3.0
ax.plot([LEGEND_MARK_X - SEGMENT_HALF, LEGEND_MARK_X + SEGMENT_HALF],
        [CHANCE_ROW_Y, CHANCE_ROW_Y], color=MUTED, linewidth=1.2, linestyle="--")
chance_text = f"chance: 1/{N_CATEGORIES} = {CHANCE:.3f}"
label(ax, LEGEND_TEXT_X, CHANCE_ROW_Y, chance_text, size=NOTE, color=INK)

# Width check: the longest legend text must end inside the right margin.
RIGHT_MARGIN = WIDTH - 0.45
chance_text_end = LEGEND_TEXT_X + text_width(fig, chance_text, NOTE)
if chance_text_end > RIGHT_MARGIN:
    print(f"warning: '{chance_text}' ends at {chance_text_end:.2f} in, "
          f"past the right margin at {RIGHT_MARGIN:.2f} in")


# ── Write the SVG (and the preview PNGs) ───────────────────────────────────────
save(fig, "whatsnew-cfmd-fold-scores")
