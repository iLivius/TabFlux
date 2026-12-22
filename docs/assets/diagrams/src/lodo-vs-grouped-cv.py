"""Diagram: what a test fold holds under leave-one-dataset-out and under five grouped folds.

What the drawing shows
    The cFMD case study (config_cfmd_category.yaml) classifies 3,680 food
    metagenomes from 57 datasets into 7 food categories. The outer evaluation
    keeps every dataset whole: a dataset is either in the test part of a fold
    or in its training part, never split. The drawing compares two ways of
    doing that.
    - Left, "outer: lodo" (leave one dataset out): every dataset is its own
      test fold, 57 folds. One square per fold. 46 of the 57 datasets hold
      a single food category, so their test fold tests one category only:
      balanced accuracy then reduces to that category's recall. Red border =
      such a fold. The drawing names no AUC: with more than two categories
      TabFlux scores only accuracy, balanced accuracy and log loss
      (scripts/steps/06_preprocess_data.R), so this run has no AUC at all.
    - Right, "outer: cv, outer_folds: 5" (the case study's setting): the 57
      datasets are spread over 5 folds. Each cell gives the number of test
      samples of one category in one fold; "–" means none. Green cells are
      the counts of folds that test several categories.

Where it is used
    docs/workflow/grouping.md, section "When it does not work, and what to do
    instead".

Where the numbers come from
    The cFMD case-study run (config_cfmd_category.yaml, SGB level), files in
    its run folder (<date>_TabFlux_category_target_category_tax_sgb_saved_learners/):
    - metrics/fold_metrics.csv: the five grouped folds (the grid on the right);
    - metrics/oof_predictions.csv: which categories each dataset holds (the
      46 / 11 split on the left, and the number of fermented-grains datasets
      in the last note on the right).
    The block "Run data" below says how to read each value again after a
    re-run.

How to redraw it
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/lodo-vs-grouped-cv.py
    It writes docs/assets/diagrams/lodo-vs-grouped-cv.svg and PNG previews in
    the system temp folder (see tf_style.py).
"""

import sys
from pathlib import Path

# Let Python find tf_style.py, which sits in the same folder as this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tf_style import (canvas, title_block, box, label, save,
                      MUTED, LINE, RED, GREEN, LIGHT_GREEN,
                      HEADING, NOTE)


# ---------------------------------------------------------------------------
# Run data
# ---------------------------------------------------------------------------

# Input data of the case study, after the config's filters (for example
# min_samples_per_class: 50). These do not depend on the fold draw.
N_SAMPLES = 3680
N_DATASETS = 57
N_CATEGORIES = 7

# How many of the 57 datasets hold one food category, and how many hold
# several (6 hold two, 5 hold three).
# To read again: metrics/oof_predictions.csv, rows of one learner (column
# method); for each dataset (column group) count the different categories
# in column truth.
N_ONE_CATEGORY = 46
N_SEVERAL_CATEGORIES = 11

# How many datasets hold fermented-grains samples (quoted in the last note
# under the grid).
# To read again: metrics/oof_predictions.csv, rows of one learner (column
# method); keep the rows where column truth is "fermented_grains" and count
# the different values in column group.
N_GRAINS_DATASETS = 3

# The five grouped folds of the run (outer: cv, outer_folds: 5).
# To read again: metrics/fold_metrics.csv. It has one row per learner and
# outer fold; all learners share the same folds, so take the rows of one
# learner (column method), in the order of column iteration (fold 1 to 5).
# - Column class_counts lists the test samples per category of that fold,
#   for example "dairy=356; fermented_beverages=0; fermented_grains=0; ...".
#   The categories come in alphabetical order, the same order as CATEGORIES
#   below, so each fold's numbers copy straight into TEST_SAMPLES.
# - Column heldout_group lists the test datasets of that fold, separated by
#   ";". Count them for DATASETS_PER_FOLD.
#   (metrics/lodo_metrics.csv, column heldout_dataset, holds the same lists.)
# The fold draw changes only if the seed or the way folds are assigned
# changes; after a re-run, compare and redraw only if a number differs.
CATEGORIES = ["dairy", "fermented_beverages", "fermented_grains",
              "fermented_meat", "fish", "fruits_and_vegetables", "meat"]
TEST_SAMPLES = [
    # dairy, ferm. bev., ferm. grains, ferm. meat, fish, fruit/veg., meat
    [356, 0, 0, 31, 79, 18, 66],        # fold 1
    [1115, 21, 30, 57, 0, 0, 57],       # fold 2
    [520, 0, 0, 16, 57, 89, 59],        # fold 3
    [250, 387, 0, 50, 5, 55, 15],       # fold 4
    [226, 14, 45, 0, 0, 62, 0],         # fold 5
]
DATASETS_PER_FOLD = [12, 12, 11, 11, 11]


# ---------------------------------------------------------------------------
# Numbers worked out from the run data
# ---------------------------------------------------------------------------

# Total test samples per category over the five folds (the bold row under
# the grid). Every sample is tested in exactly one fold, so these are the
# category sizes of the whole case study.
category_totals = []
for col in range(N_CATEGORIES):
    total = 0
    for fold_counts in TEST_SAMPLES:
        total = total + fold_counts[col]
    category_totals.append(total)

# For each fold: how many categories its test part holds (the "tested"
# column, e.g. "5 of 7").
categories_tested = []
for fold_counts in TEST_SAMPLES:
    n_tested = 0
    for count in fold_counts:
        if count > 0:
            n_tested = n_tested + 1
    categories_tested.append(n_tested)

# For each category: in how many folds it is tested. The note under the grid
# quotes the smallest of these ("tested in 2 or more folds").
folds_per_category = []
for col in range(N_CATEGORIES):
    n_folds = 0
    for fold_counts in TEST_SAMPLES:
        if fold_counts[col] > 0:
            n_folds = n_folds + 1
    folds_per_category.append(n_folds)

# The folds that test fermented grains (quoted in the last note).
grains_col = CATEGORIES.index("fermented_grains")
grains_folds = []
for fold_number, fold_counts in enumerate(TEST_SAMPLES, start=1):
    if fold_counts[grains_col] > 0:
        grains_folds.append(fold_number)

# The same fold numbers as words for the note: "fold 2" for one fold,
# "folds 2 and 5" for two, "folds 1, 2 and 5" for three.
grains_fold_words = []
for fold_number in grains_folds:
    grains_fold_words.append(str(fold_number))
if len(grains_fold_words) == 1:
    grains_folds_text = "fold " + grains_fold_words[0]
else:
    all_but_last = ", ".join(grains_fold_words[:-1])
    grains_folds_text = "folds " + all_but_last + " and " + grains_fold_words[-1]

# Consistency checks. "assert" stops the script with the message shown if
# the condition is false, so a redraw with new numbers cannot silently draw
# a figure that does not match its own data.
assert sum(category_totals) == N_SAMPLES, "the grid does not add up to all samples"
assert sum(DATASETS_PER_FOLD) == N_DATASETS, "datasets per fold do not add up to 57"
assert N_ONE_CATEGORY + N_SEVERAL_CATEGORIES == N_DATASETS, "46 + 11 must be 57"
# The note "every category is tested in N or more folds, so every training
# part holds all categories" is true only if N is at least 2: a category
# tested in a single fold has all its samples in that fold's test part, so
# that fold's training part lacks it. The note's text follows the data; this
# check stops a redraw where its reasoning would no longer hold.
assert min(folds_per_category) >= 2, "a category is tested in one fold only: rewrite the note"


# ---------------------------------------------------------------------------
# Canvas, title and subtitle
# ---------------------------------------------------------------------------

HEIGHT = 6.4
fig, ax = canvas(12.0, HEIGHT)
title_block(ax, HEIGHT,
            "Leave-one-dataset-out or five grouped folds",
            f"cFMD v1.3.2 food categories, TabFlux 1.7.0: the case study’s "
            f"{N_SAMPLES:,} samples in {N_DATASETS} datasets, {N_CATEGORIES} categories")


# ---------------------------------------------------------------------------
# Left panel: outer: lodo, one square per test fold (x 0.45 to 4.55)
# ---------------------------------------------------------------------------

label(ax, 0.45, 5.2, "outer: lodo", size=HEADING, weight="bold")
label(ax, 0.45, 4.92, f"{N_DATASETS} folds, one dataset each", size=NOTE, color=MUTED)

# Waffle: 57 squares, 10 per row, filled row by row from the top left.
# The first 46 are the folds that test one category (white, red border);
# the last 11 test 2 or 3 categories (light green, green border).
# Which dataset sits in which square does not matter: only the counts do.
SQUARE = 0.24              # side of one square, inches
STEP = SQUARE + 0.06       # square plus the gap to the next one
PER_ROW = 10
FIRST_ROW_TOP = 4.45       # top edge of the first row
for i in range(N_DATASETS):
    row = i // PER_ROW     # 0 for the first row, 1 for the second ...
    col = i % PER_ROW      # 0 for the first square of a row ...
    x = 0.45 + col * STEP
    y = FIRST_ROW_TOP - row * STEP - SQUARE    # box() wants the lower edge
    if i < N_ONE_CATEGORY:
        box(ax, x, y, SQUARE, SQUARE, fill="white", border=RED, radius=0.03, lw=1.5)
    else:
        box(ax, x, y, SQUARE, SQUARE, fill=LIGHT_GREEN, border=GREEN, radius=0.03, lw=1.5)

# Legend under the waffle: a sample square, then its text.
# The first line sits at y 2.30, so the top of the red sample square (2.42)
# is 0.29 in below the last waffle row (2.71): far enough that it reads as
# a key, not as a seventh row of squares.
# Line 2 continues the red entry, so it starts where its text starts.
# No AUC line: this 7-category run computes no AUC (see the header).
LEGEND_TEXT_X = 0.45 + SQUARE + 0.14
box(ax, 0.45, 2.30 - SQUARE / 2, SQUARE, SQUARE, fill="white", border=RED, radius=0.03, lw=1.5)
label(ax, LEGEND_TEXT_X, 2.30, f"{N_ONE_CATEGORY} folds test one category:", size=NOTE)
label(ax, LEGEND_TEXT_X, 2.03, "balanced accuracy = its recall", size=NOTE)
box(ax, 0.45, 1.76 - SQUARE / 2, SQUARE, SQUARE, fill=LIGHT_GREEN, border=GREEN, radius=0.03, lw=1.5)
label(ax, LEGEND_TEXT_X, 1.76, f"{N_SEVERAL_CATEGORIES} folds test 2 or 3 categories", size=NOTE)


# ---------------------------------------------------------------------------
# Right panel: outer: cv, outer_folds: 5, test samples per fold and category
# (x 4.95 to 11.55)
# ---------------------------------------------------------------------------

label(ax, 4.95, 5.2, "outer: cv, outer_folds: 5", size=HEADING, weight="bold")
label(ax, 4.95, 4.92, "whole datasets in each fold; the case study’s setting",
      size=NOTE, color=MUTED)

# Grid geometry. Column centres are 0.68 in apart; a cell is 0.64 wide, so
# 0.04 in of white separates two cells. The seven category columns sit
# between the row labels and the "tested" column. Their centres are placed
# so that:
# - the row labels end at x 6.06 ("12 datasets") and the first cell starts
#   at 6.17;
# - "5 of 7" keeps 0.09 in from the last cell, which ends at 10.89;
# - the "tested" header keeps 0.14 in clear of the "meat" header and ends at
#   11.55, the right margin.
CELL_W = 0.64
CELL_H = 0.44
COL_X = [6.49, 7.17, 7.85, 8.53, 9.21, 9.89, 10.57]
TESTED_X = 11.25
ROW_Y = [3.95, 3.45, 2.95, 2.45, 1.95]      # centre of each fold's row

# Column headers, short forms of the category names. A two-line header has
# its first line at y 4.6 and its second at 4.37; a one-line header sits on
# the lower line, next to the cells.
HEADERS = [("dairy",), ("ferm.", "bev."), ("ferm.", "grains"), ("ferm.", "meat"),
           ("fish",), ("fruit,", "veg."), ("meat",)]
for x, header in zip(COL_X, HEADERS):
    if len(header) == 2:
        label(ax, x, 4.6, header[0], size=NOTE, ha="center")
        label(ax, x, 4.37, header[1], size=NOTE, ha="center")
    else:
        label(ax, x, 4.37, header[0], size=NOTE, ha="center")
label(ax, TESTED_X, 4.37, "tested", size=NOTE, ha="center")

# One row per fold: the row label ("fold 1" and "12 datasets"), one cell per
# category and the number of categories the fold tests.
# The two lines of a row label sit closer to each other (centres 0.23 in
# apart) than to the next row's label (0.27 in), so each "N datasets" reads
# with its own "fold k". Both lines stay within the cell height (row centre
# ± 0.22).
for fold_index in range(len(TEST_SAMPLES)):
    y = ROW_Y[fold_index]
    label(ax, 4.95, y + 0.12, f"fold {fold_index + 1}", size=NOTE)
    label(ax, 4.95, y - 0.11, f"{DATASETS_PER_FOLD[fold_index]} datasets",
          size=NOTE, color=MUTED)
    for x, count in zip(COL_X, TEST_SAMPLES[fold_index]):
        cell_left = x - CELL_W / 2
        cell_bottom = y - CELL_H / 2
        if count > 0:
            # Test samples of this category in this fold, e.g. "1,115".
            box(ax, cell_left, cell_bottom, CELL_W, CELL_H,
                fill=LIGHT_GREEN, border=GREEN, radius=0.06)
            label(ax, x, y, f"{count:,}", size=NOTE, ha="center")
        else:
            # This fold tests no sample of this category.
            box(ax, cell_left, cell_bottom, CELL_W, CELL_H,
                fill="white", border=LINE, radius=0.06)
            label(ax, x, y, "–", size=NOTE, color=MUTED, ha="center")
    label(ax, TESTED_X, y, f"{categories_tested[fold_index]} of {N_CATEGORIES}",
          size=NOTE, ha="center")

# Total row: test samples per category over all five folds (no cells).
# The word "total" in the row-label column says what the bold numbers are;
# it ends at x 5.45, the first number starts at 6.20.
label(ax, 4.95, 1.5, "total", size=NOTE, weight="bold")
for x, total in zip(COL_X, category_totals):
    label(ax, x, 1.5, f"{total:,}", size=NOTE, weight="bold", ha="center")

# Notes under the grid: why five grouped folds work here.
# Line spacing 0.26 in (0.08 in of white between the lines). About 0.2 in
# of white separates the block from the totals above and from the bottom
# line below, so the notes read as part of the right panel and the bottom
# line stands apart as the summary of the whole figure.
label(ax, 4.95, 1.14,
      f"every category is tested in {min(folds_per_category)} or more folds,",
      size=NOTE)
label(ax, 4.95, 0.88,
      f"so every training part holds all {N_CATEGORIES} categories", size=NOTE)
label(ax, 4.95, 0.62,
      f"fermented grains: {N_GRAINS_DATASETS} datasets, tested in {grains_folds_text}",
      size=NOTE, color=MUTED)


# ---------------------------------------------------------------------------
# Bottom line: what the two designs share and where they differ
# ---------------------------------------------------------------------------

label(ax, 0.45, 0.25, "Both designs keep each dataset whole; they differ in how "
      "many datasets a test fold holds.", size=NOTE, color=MUTED)

save(fig, "lodo-vs-grouped-cv")
