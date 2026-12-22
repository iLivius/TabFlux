"""Diagram: balancing-vs-prior-correction (class balancing in step 10).

What the drawing shows
    Top: the two ways TabFlux can deal with uneven class sizes.
      - Rebalance the training rows (preprocessing.smote): extra rows are made
        up (smote, adasyn) or copied (balance) for the smaller classes, inside
        the learner graph, so only the training part of each fold gets them.
      - Correct the decision (evaluation.prior_correction, the default): each
        class probability is divided by that class's share of the training
        samples, and the largest result is the predicted class.
      TabFlux uses at most one of the two, never both. It uses neither when
      evaluation.prior_correction is false and no balancing method runs
      (smote "none", or classes too even to pass the gate).
    Below: a decision chart of how step 10 (scripts/steps/10_prepare_modeling_inputs.R)
      turns the value of preprocessing.smote into the method that runs. One
      column per value: "" (the default, column A), an explicit method (B)
      and "none" (C). The thick dark path is what the default settings do
      when the classes are uneven enough to pass the gate. With even classes
      the default ends at column A's grey "none" pill instead; no rows are
      added either way. Red boxes are the settings that stop the run.

Where it is used
    docs/workflow/data-preparation.md, top of the section "Class balancing".

Where the numbers come from
    Only the four recall values in the top-right box come from a run (see
    "Run data" below). Everything else is fixed by the code and the config
    defaults: the gate threshold 1.5, the minimum class size 5, and the method
    names.

How to redraw
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/balancing-vs-prior-correction.py
    Writes docs/assets/diagrams/balancing-vs-prior-correction.svg and a PNG
    preview in the system temp folder (see tf_style.py).
"""

import sys
from pathlib import Path

# The shared style module sits in the same folder as this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tf_style import (canvas, title_block, box, label, arrow, pill, text_width, save,
                      Rectangle,
                      INK, MUTED, PALE, LINE, RED, SUBTITLE, BODY, NOTE)


# ---------------------------------------------------------------------------
# Run data
# ---------------------------------------------------------------------------
# Recall of TabPFN (learner "tabpfn"), the best learner of the cFMD case study
# (config_cfmd_category.yaml, SGB level), for two categories, read in two ways:
#   without = the category with the largest predicted probability
#             (rule "largest": no prior correction);
#   with    = the category TabFlux predicts by default
#             (rule "default": evaluation.prior_correction: true).
# Recall of a category = share of its samples that are predicted as it,
# pooled over the out-of-fold predictions of all outer folds.
#
# Source: the run folder's metrics/oof_predictions.csv (rows with
# method == "tabpfn"; "without" = the prob.* column with the largest value,
# "with" = column response). scripts/make_cfmd_comparison.R writes the same
# values to its per_class.csv (learner "TabPFN", rules "largest" and
# "default"). The "with" values are also the TabPFN column of the run's
# metrics/per_class_recall_oof.csv. The values below are from the
# TabFlux 1.7.0 run of 2026-12-14 (fermented_grains: 0 and 40 of 75 samples;
# dairy: 2,441 and 2,325 of 2,467); after a new run, read them again, type
# them in below and redraw.
recall_tabpfn = {
    #                   (without, with) prior correction
    "fermented_grains": (0.000, 0.533),
    "dairy":            (0.989, 0.942),
}


# ---------------------------------------------------------------------------
# Small drawing helpers used only in this script
# ---------------------------------------------------------------------------
# White background behind a text that sits on a line, so the line does not
# run through the letters.
ON_LINE = dict(fc="white", ec="none", pad=1.5)


def decision_box(ax, x, y, w, h, text, border, bold, lw=1.2):
    """A white box with one centred NOTE-size text: a question or a result.

    (x, y) is the lower-left corner, w and h the size in inches. border is
    the border colour (INK on the default path, LINE elsewhere); bold makes
    the text bold (used on the default path).
    """
    box(ax, x, y, w, h, fill="white", border=border, lw=lw)
    weight = "bold" if bold else "regular"
    label(ax, x + w / 2, y + h / 2, text, size=NOTE, weight=weight, ha="center")


def down_line(ax, x, y_top, y_bottom, color, lw):
    """A vertical arrow from y_top down to y_bottom that joins a line at its top.

    matplotlib's arrows start 2 points (2/72 in) after their start point,
    which leaves a visible gap where a drop meets the horizontal line of the
    chart. Starting the arrow 2 points higher closes that gap exactly.
    """
    start_gap = 2 / 72
    arrow(ax, (x, y_top + start_gap), (x, y_bottom), color=color, lw=lw)


# Shared vertical positions of the chart rows (inches from the bottom edge).
# Row 1 holds the "gate passed?" boxes; the drops from the horizontal line end
# on their top edge.
ROW1_Y, ROW1_H = 3.45, 0.42
ROW1_MID = ROW1_Y + ROW1_H / 2            # 3.66: height of the row-1 side arrows
# Distance of a label above a horizontal side arrow.
ABOVE_ARROW = 0.16

# Column centres of the chart: A = "" (default), B = an explicit method,
# C = "none". Column B sits right of the canvas centre so that the two
# explanation lines next to column A's last pill have room.
A_X = 1.5
B_X = 6.6
C_X = 10.75


fig, ax = canvas(12.0, 9.0)

# ---------------------------------------------------------------------------
# Title
# ---------------------------------------------------------------------------
# "At most one": with evaluation.prior_correction: false and no balancing
# method running, TabFlux uses neither. The subtitle is 10.75 in wide and
# ends at x 11.20, inside the right margin (11.55).
subtitle = ("TabFlux uses at most one of them, never both; step 10 decides from the "
            "settings and the training class counts")
title_block(ax, 9.0, "Two answers to class imbalance", subtitle)

# ---------------------------------------------------------------------------
# Top panel, left: rebalance the training rows (preprocessing.smote)
# ---------------------------------------------------------------------------
# Neutral box: this answer is off by default.
box(ax, 0.45, 5.95, 5.4, 2.0, PALE, LINE)
label(ax, 0.65, 7.68, "Rebalance the training rows", size=BODY, weight="bold")
left_lines = [
    "preprocessing.smote: smote, adasyn or balance",
    "adds made-up (smote, adasyn) or copied (balance)",
    "rows to the smaller classes, inside the learner",
    "graph, so only in training parts",
]
for line_y, line_text in zip([7.38, 7.13, 6.88, 6.63], left_lines):
    label(ax, 0.65, line_y, line_text, size=NOTE)
# What the learner gets. Not "even classes": only balance (classbalancing,
# reference "major") always brings every class up to the largest one. smote
# adds dup_size new rows per row of the smaller class, and step 10 tunes
# dup_size from 1 to 5, so the classes can end up closer, even or reversed
# (30/10 rows: dup_size 1 gives 30/20, dup_size 5 gives 30/60). adasyn
# makes them about even. "More rows of smaller classes" holds for all three.
label(ax, 0.65, 6.25, "the learner then sees more rows of smaller classes",
      size=NOTE, color=MUTED)

# ---------------------------------------------------------------------------
# Top panel, right: correct the decision (evaluation.prior_correction)
# ---------------------------------------------------------------------------
# The thick dark border marks the default, like the thick dark path below.
box(ax, 6.15, 5.95, 5.4, 2.0, PALE, INK, lw=2.4)
label(ax, 6.35, 7.68, "Correct the decision (default)", size=BODY, weight="bold")
# The order matters: every class probability is divided first, and only then
# is the largest one taken (class_prior_threshold() and
# apply_prior_correction() in R/tabflux_training_helpers.R).
right_lines = [
    "evaluation.prior_correction: true",
    "each class probability ÷ that class’s share of the",
    "training samples; the largest is the predicted class",
]
for line_y, line_text in zip([7.38, 7.13, 6.88], right_lines):
    label(ax, 6.35, line_y, line_text, size=NOTE)
# One example of what the correction does, with the run values from above.
# Line 1 says what the arrow means (without → with the correction); line 2
# starts with a whole category name. Which run the values come from (the
# cFMD case study) does not fit on line 1 (5.11 in, room 5.05 in), so the
# figure caption names it.
grains_without, grains_with = recall_tabpfn["fermented_grains"]
dairy_without, dairy_with = recall_tabpfn["dairy"]
recall_heading = "TabPFN recall, without → with the correction:"
label(ax, 6.35, 6.53, recall_heading, size=NOTE, color=MUTED)
# Scores with 3 decimals. "fermented grains" is written with a space: with
# the underscore of the category name (fermented_grains) the line is 5.06 in
# and no longer fits.
recall_line = (f"fermented grains {grains_without:.3f} → {grains_with:.3f}, "
               f"dairy {dairy_without:.3f} → {dairy_with:.3f}")
label(ax, 6.35, 6.28, recall_line, size=NOTE, color=MUTED)

# ---------------------------------------------------------------------------
# Chart, S and the bus: the setting and its three values
# ---------------------------------------------------------------------------
# S: the setting the chart is about.
box(ax, 4.7, 5.15, 2.6, 0.45, PALE, INK)
label(ax, 6.0, 5.375, "preprocessing.smote", size=NOTE, weight="bold", ha="center")
# A short line down from S to a horizontal line (the "bus"), from which one
# drop per value goes down to its column.
# The default path is thick and dark from S onwards: the line down from S and
# the left part of the bus (S to column A) are INK at lw 2.4, so the eye can
# follow the default from the setting box into column A. The right part of
# the bus (to columns B and C) stays thin and grey. The grey part is drawn
# first, so the dark part lies on top where the two meet under S.
BUS_Y = 4.95
S_X = 6.0
ax.plot([S_X, C_X], [BUS_Y, BUS_Y], color=MUTED, lw=1.7)
ax.plot([A_X, S_X], [BUS_Y, BUS_Y], color=INK, lw=2.4)
ax.plot([S_X, S_X], [5.15, BUS_Y], color=INK, lw=2.4)
# The drops. Column A is the default: thick and dark.
down_line(ax, A_X, BUS_Y, ROW1_Y + ROW1_H, INK, 2.4)
down_line(ax, B_X, BUS_Y, ROW1_Y + ROW1_H, MUTED, 1.7)
down_line(ax, C_X, BUS_Y, ROW1_Y + ROW1_H, MUTED, 1.7)
# The value each drop stands for, written on the drop.
label(ax, A_X, 4.68, "“” (default)", size=NOTE, weight="bold", ha="center", bbox=ON_LINE)
label(ax, B_X, 4.68, "smote, adasyn, blsmote, balance", size=NOTE, ha="center", bbox=ON_LINE)
label(ax, C_X, 4.68, "none", size=NOTE, ha="center", bbox=ON_LINE)
# Step 10 first turns the three SMOTE-type methods into "balance" when the
# target has more than two classes (they balance towards one class only).
# The note names them, so the reader need not count back through the label
# above it.
# One white panel behind the three lines of column B hides the drop line in
# the small gaps between the lines (the white backgrounds of the single
# labels do not quite meet). It is 4.3 in wide (x 4.45 to 8.75): nothing
# else is drawn at this height between column A's label and column C's drop.
B_NOTE_W = 4.3
ax.add_patch(Rectangle((B_X - B_NOTE_W / 2, 4.06), B_NOTE_W, 0.74, facecolor="white",
                       edgecolor="none", zorder=2.5))
label(ax, B_X, 4.43, "with more than 2 classes, smote, adasyn", size=NOTE, color=MUTED,
      ha="center", bbox=ON_LINE)
label(ax, B_X, 4.18, "and blsmote become balance (with a note)", size=NOTE, color=MUTED,
      ha="center", bbox=ON_LINE)

# ---------------------------------------------------------------------------
# Column A: preprocessing.smote = "" (the default path, thick and dark)
# ---------------------------------------------------------------------------
# A1: is the gate passed (uneven enough classes, none too small)?
decision_box(ax, 0.5, ROW1_Y, 2.0, ROW1_H, "gate passed?", INK, bold=True)
# no -> nothing is balanced.
arrow(ax, (2.5, ROW1_MID), (3.1, ROW1_MID))
label(ax, 2.8, ROW1_MID + ABOVE_ARROW, "no", size=NOTE, color=MUTED, ha="center")
pill(ax, 3.1, ROW1_Y, 1.0, "none", PALE, MUTED)
# yes -> A2: the automatic choice of method depends on the number of classes.
arrow(ax, (A_X, ROW1_Y), (A_X, 3.00), color=INK, lw=2.4)
label(ax, A_X + 0.12, 3.225, "yes", size=NOTE, weight="bold", ha="left")
box(ax, 0.5, 2.32, 2.0, 0.68, fill="white", border=LINE)
label(ax, A_X, 2.785, "binary: smote", size=NOTE, ha="center")
label(ax, A_X, 2.535, "else: balance", size=NOTE, ha="center")
# A3: is the decision corrected for class frequencies?
arrow(ax, (A_X, 2.32), (A_X, 2.07), color=INK, lw=2.4)
decision_box(ax, 0.4, 1.65, 2.2, 0.42, "prior_correction?", INK, bold=True)
# false -> the method chosen in A2 runs.
arrow(ax, (2.6, 1.86), (3.3, 1.86))
label(ax, 2.95, 1.86 + ABOVE_ARROW, "false", size=NOTE, color=MUTED, ha="center")
pill(ax, 3.3, 1.65, 1.75, "that method", PALE, INK)
# true (default) -> no rows are added; the correction does the work.
# "default settings end here" is the end with uneven classes (gate passed).
# With even classes (e.g. the amplicon demo's 72/72) the default stops at
# A1's grey "none" pill instead; no rows are added there either. The figure
# caption says this; the label is kept short.
arrow(ax, (A_X, 1.65), (A_X, 1.17), color=INK, lw=2.4)
label(ax, A_X + 0.12, 1.41, "true (default)", size=NOTE, weight="bold", ha="left")
pill(ax, 0.5, 0.75, 2.0, "none", INK, "white")
label(ax, 2.65, 1.085, "default settings end here", size=NOTE, weight="bold")
label(ax, 2.65, 0.835, "a note in the report says why", size=NOTE, color=MUTED)

# ---------------------------------------------------------------------------
# Column B: an explicit method (smote, adasyn, blsmote or balance)
# ---------------------------------------------------------------------------
# B1: the same gate as in column A.
decision_box(ax, B_X - 1.0, ROW1_Y, 2.0, ROW1_H, "gate passed?", LINE, bold=False)
# no -> the method is switched off; neither stop below is reached.
arrow(ax, (B_X + 1.0, ROW1_MID), (B_X + 1.6, ROW1_MID))
label(ax, B_X + 1.3, ROW1_MID + ABOVE_ARROW, "no", size=NOTE, color=MUTED, ha="center")
pill(ax, B_X + 1.6, ROW1_Y, 1.0, "none", PALE, MUTED)
# yes -> B2: prior correction on as well?
arrow(ax, (B_X, ROW1_Y), (B_X, 2.97))
label(ax, B_X + 0.12, 3.21, "yes", size=NOTE, color=MUTED, ha="left")
decision_box(ax, B_X - 1.1, 2.55, 2.2, 0.42, "prior_correction?", LINE, bold=False)
# true -> stop: both answers at once would correct the imbalance twice.
arrow(ax, (B_X + 1.1, 2.76), (B_X + 1.7, 2.76))
label(ax, B_X + 1.4, 2.76 + ABOVE_ARROW, "true", size=NOTE, color=MUTED, ha="center")
box(ax, B_X + 1.7, 2.25, 2.75, 1.0, fill="white", border=RED, lw=1.6)
label(ax, B_X + 1.87, 3.0, "stop:", size=NOTE, weight="bold", color=RED)
label(ax, B_X + 1.87, 2.75, "both correct the", size=NOTE)
label(ax, B_X + 1.87, 2.5, "imbalance; set one off", size=NOTE)
# false -> B3: is the method blsmote?
arrow(ax, (B_X, 2.55), (B_X, 2.07))
label(ax, B_X + 0.12, 2.31, "false", size=NOTE, color=MUTED, ha="left")
decision_box(ax, B_X - 1.0, 1.65, 2.0, 0.42, "blsmote?", LINE, bold=False)
# yes -> stop: blsmote stops the run on some training parts, which cannot
# be checked before the tuning, so step 10 refuses it up front.
arrow(ax, (B_X + 1.0, 1.86), (B_X + 1.7, 1.86))
label(ax, B_X + 1.35, 1.86 + ABOVE_ARROW, "yes", size=NOTE, color=MUTED, ha="center")
box(ax, B_X + 1.7, 0.8, 2.75, 1.25, fill="white", border=RED, lw=1.6)
label(ax, B_X + 1.87, 1.8, "stop:", size=NOTE, weight="bold", color=RED)
label(ax, B_X + 1.87, 1.55, "blsmote cannot be used;", size=NOTE)
label(ax, B_X + 1.87, 1.3, "use smote, adasyn", size=NOTE)
label(ax, B_X + 1.87, 1.05, "or balance", size=NOTE)
# no -> the method asked for runs.
arrow(ax, (B_X, 1.65), (B_X, 1.17))
label(ax, B_X + 0.12, 1.41, "no", size=NOTE, color=MUTED, ha="left")
pill(ax, B_X - 1.0, 0.75, 2.0, "that method", PALE, INK)

# ---------------------------------------------------------------------------
# Column C: preprocessing.smote = "none"
# ---------------------------------------------------------------------------
pill(ax, C_X - 0.5, ROW1_Y, 1.0, "none", PALE, MUTED)

# ---------------------------------------------------------------------------
# Footnote: what "gate" means (step 10, the test that sets apply_smote)
# ---------------------------------------------------------------------------
label(ax, 0.45, 0.5, "gate: largest ÷ smallest training class > "
      "preprocessing.smote_imbalance_threshold (default 1.5)", size=NOTE, color=MUTED)
label(ax, 0.45, 0.25, "and every training class ≥ preprocessing.min_samples_per_class "
      "(default 5)", size=NOTE, color=MUTED)

# ---------------------------------------------------------------------------
# Width check of the tightest texts
# ---------------------------------------------------------------------------
# Each entry: the text, its size and weight, and the width it may take in
# inches (its box or pill minus about 0.15 in of padding on each side, or the
# room up to the next shape). A redraw prints a line for every text that has
# grown too wide, for example after new run values are typed in above.
tight_texts = [
    # subtitle: from the left margin (x 0.45) to the right margin (x 11.55)
    (subtitle, SUBTITLE, "regular", 11.55 - 0.45),
    # top panels: from x 0.65 or 6.35 to 0.15 in before the box's right edge
    ("adds made-up (smote, adasyn) or copied (balance)", NOTE, "regular", 5.05),
    ("the learner then sees more rows of smaller classes", NOTE, "regular", 5.05),
    ("each class probability ÷ that class’s share of the", NOTE, "regular", 5.05),
    ("training samples; the largest is the predicted class", NOTE, "regular", 5.05),
    (recall_heading, NOTE, "regular", 5.05),
    (recall_line, NOTE, "regular", 5.05),
    # S box, 2.6 in wide
    ("preprocessing.smote", NOTE, "bold", 2.3),
    # column B's label stack, on its white panel minus 0.1 in on each side
    ("with more than 2 classes, smote, adasyn", NOTE, "regular", B_NOTE_W - 0.2),
    ("and blsmote become balance (with a note)", NOTE, "regular", B_NOTE_W - 0.2),
    # A3 box, 2.2 in wide; column A's "that method" pill, 1.75 in wide
    ("prior_correction?", NOTE, "bold", 1.9),
    ("that method", BODY, "bold", 1.45),
    # next to column A's last pill: from x 2.65 to 0.15 in before column B's pill
    ("a note in the report says why", NOTE, "regular", (B_X - 1.0) - 0.15 - 2.65),
    # stop boxes: from 0.17 in inside the left edge to 0.15 in before the right edge
    ("blsmote cannot be used;", NOTE, "regular", 2.75 - 0.17 - 0.15),
]
for text, size, weight, room in tight_texts:
    width = text_width(fig, text, size, weight=weight)
    if width > room:
        print(f"too wide: '{text}' is {width:.2f} in, room {room:.2f} in")

save(fig, "balancing-vs-prior-correction")
