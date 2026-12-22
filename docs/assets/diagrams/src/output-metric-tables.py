"""Diagram: where the score tables in metrics/ come from.

What the drawing shows
    Every learner is scored on the outer folds: in each fold a model that never
    saw the fold's test samples predicts them, and step 14 saves those
    predictions per fold (outer_fold_NN/predictions_<learner>.rds, green box at
    the top). Two routes lead from these saved predictions to the score tables:
      A  score each fold on its own, then average the fold scores per learner
         (fold_metrics.csv -> benchmark_metrics.csv, its spread, lodo_metrics.csv).
         The mean over the outer folds in benchmark_metrics.csv is the
         headline score; it picks the best learner;
      B  pool the folds' predictions, so every training sample has one
         prediction, and score that pooled set once (oof_predictions.csv ->
         oof_metrics.csv, the pooled out-of-fold scores in a table of their
         own, and per_class_recall_oof.csv; predictions.csv, the best
         learner's pooled predictions -> calibration.json).
    The two routes can give different numbers: a fold mean weighs every fold
    the same, the pooled score weighs every sample the same. Step 14 warns, or
    adds a note, when the folds make the fold means mislead (folds that test a
    single sample or a single class, metrics missing in some folds, or a
    multi-class target whose folds test only some of the classes), and points
    to the pooled scores.
    Below the two routes: step 17 joins the fold means and SDs of route A (and,
    when an internal test set was reserved, its scores) into the
    performance_metrics tables, and the wrapper (blue) stacks the tables of
    every taxonomic level in its multi-level folder. Neither reads
    oof_metrics.csv or per_class_recall_oof.csv, so no arrow leads from
    route B to the bottom row. One exception, not drawn: with dataset.pta on
    a binary target, the fairness-gap columns of benchmark_metrics.csv (and so
    of the performance_metrics tables) are computed on the pooled predictions.
    Dashed boxes are files written only in some runs.

Where it is used
    docs/reference/output.md, top of the section "Metrics".
    docs/workflow/evaluation.md ("What gets reported") links to it.

Where the content comes from
    No run numbers: the drawing shows file names and what each file holds,
    as the code writes them.
      - scripts/steps/14_benchmark.R: fold_metrics.csv,
        benchmark_metrics_spread.csv, lodo_metrics.csv (any grouped design),
        predictions.csv (best learner), oof_predictions.csv and
        oof_metrics.csv (both from the pooled out-of-fold summary,
        summarise_prediction_set() in R/tabflux_prediction_helpers.R),
        per_class_recall_oof.csv, calibration.json (binary target with
        preprocessing.calibration: "platt").
      - Not drawn, because they hold no scores: the other files step 14
        writes to metrics/ (final_features.csv, timings.csv,
        stand_in_log.csv), and those of other steps (selected_features.csv,
        the shap_*.csv files).
      - scripts/steps/17_save_metrics.R: benchmark_metrics.csv (with the
        column stand_in_folds), performance_metrics_wide.csv,
        performance_metrics_long.csv, performance_metrics.rds. Its
        test_metrics.csv (only with an internal test set) is not drawn as a
        box: its scores are the rows with data_split "test_prediction"
        in the performance_metrics tables.
      - scripts/run_multi_tax_levels.R: the stacked tables in
        <date>_<id>_<version>_multi_tax_results/.
    If a code change renames or moves one of these files, change the matching
    text below and redraw.

How to redraw
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/output-metric-tables.py
    Writes docs/assets/diagrams/output-metric-tables.svg and PNG previews in
    the system temp folder (see tf_style.py).
"""

import sys
from pathlib import Path

# Let Python find tf_style.py, which sits in the same folder as this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))

# FancyArrowPatch is matplotlib's arrow shape. It is used directly for the
# arrows that leave the route A trunk line (see trunk_arrow() below).
from matplotlib.patches import FancyArrowPatch

# text_width() measures a drawn text in inches; file_box() uses it to place a
# grey note right after a bold file name.
from tf_style import (canvas, title_block, box, label, arrow, save, text_width,
                      INK, MUTED, PALE, LINE, GREEN, LIGHT_GREEN, BLUE, LIGHT_BLUE,
                      HEADING, NOTE)

# ── Canvas ────────────────────────────────────────────────────────────────────
# 12 in wide like every documentation diagram; 8.8 in tall (route B has five
# boxes, route A four). Coordinates below are inches from the lower-left
# corner.
HEIGHT = 8.8
fig, ax = canvas(12.0, HEIGHT)

# Height of every file box in the two routes and in the bottom row.
BOX_H = 0.68


def file_box(x, top, w, file_name, what, note=None, fill=PALE, border=LINE, ls="-"):
    """One file of a route: a box with the file name and one line on its content.

    x is the box's left edge and top its upper edge, in inches; w its width.
    file_name goes on the first line (bold), what on the second (regular),
    both starting 0.2 in inside the left edge. The default box is neutral
    (pale fill, light border). Files written only in some runs get a white
    fill with a dashed grey border (fill="white", border=MUTED, ls="--").

    note (optional) is a short remark drawn right after the file name in
    regular grey, e.g. "(step 17)". It is a separate text piece, so a reader
    does not take it for part of the file name.
    """
    box(ax, x, top - BOX_H, w, BOX_H, fill, border, ls=ls)
    label(ax, x + 0.2, top - 0.22, file_name, size=NOTE, weight="bold")
    label(ax, x + 0.2, top - 0.48, what, size=NOTE)
    if note is not None:
        # The note starts where the bold file name ends (its width measured
        # with text_width()). The gap before it is a no-break space, written
        # as the escape "\u00a0" so it stays visible here: a browser drops an
        # ordinary space at the start of an SVG text, a no-break space it keeps.
        note_x = x + 0.2 + text_width(fig, file_name, NOTE, weight="bold")
        label(ax, note_x, top - 0.22, "\u00a0" + note, size=NOTE, color=MUTED)


def trunk_arrow(start, end):
    """Short arrow that leaves a trunk line, from start to end (x, y).

    Used for the branches off the two trunks (route A: to A2, A3 and A4;
    route B: to B2 and B3) and for the route A trunk's last piece down
    to the step 17 box. Drawn like arrow() in tf_style.py (grey,
    1.7 pt, filled head), with one difference: the line starts exactly on the
    trunk (shrinkA=0). arrow() leaves a 2 pt gap at the start, which would
    show as a break between the trunk and the arrow.
    """
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>",
                                 mutation_scale=17, lw=1.7, color=MUTED,
                                 shrinkA=0))


# ── Title ─────────────────────────────────────────────────────────────────────
# Same place on every diagram (title_block in tf_style.py).
title_block(ax, HEIGHT,
            "Where the score tables come from",
            "Step 14 writes them to metrics/ in the run folder; "
            "step 17 and the wrapper combine them")

# ── Source: the saved fold predictions ────────────────────────────────────────
# Green = repeated in every outer fold. Step 14 saves, in each outer fold's
# folder, one file per learner with that fold's predictions on its test
# samples. Both routes start from these files.
box(ax, 3.3, 7.2, 5.4, 0.5, LIGHT_GREEN, GREEN)
label(ax, 6.0, 7.45, "outer_fold_NN/predictions_<learner>.rds",
      size=NOTE, weight="bold", ha="center")

# One arrow down to each route heading.
arrow(ax, (4.6, 7.2), (2.6, 6.97))
arrow(ax, (7.4, 7.2), (8.85, 6.97))

# Route headings: A on the left half, B on the right half.
# The gap after the letter is two no-break spaces, written \u00a0\u00a0 in the
# strings below so they can be seen: a browser shows two ordinary spaces in
# an SVG text as one, a no-break space is kept.
label(ax, 0.45, 6.75, "A\u00a0\u00a0Score each fold, then average",
      size=HEADING, weight="bold", color=INK)
label(ax, 6.15, 6.75, "B\u00a0\u00a0Pool the folds, then score once",
      size=HEADING, weight="bold", color=INK)

# ── Route A: score each fold, then average ────────────────────────────────────
# A1: one score per learner and outer fold, with the fold's test size and class
# counts. The three tables below it are all read from these fold scores.
file_box(0.45, 6.45, 5.15, "fold_metrics.csv",
         "scores of each learner in each outer fold")

# Trunk: a grey line down the left side of route A, from A1's lower edge to
# the middle of A4. A short arrow branches off it to each of A2, A3 and A4,
# at the middle height of each box (top − 0.34).
ax.plot([0.7, 0.7], [5.77, 3.41], color=MUTED, lw=1.7)
for branch_y in (5.21, 4.31, 3.41):
    trunk_arrow((0.7, branch_y), (0.9, branch_y))

# The trunk then runs on past A4, left of its box, down to the top of the
# step 17 box: route A's fold scores feed step 17. Step 17 reads the fold
# means and SDs (A2, A3) and the stand_in column of fold_metrics (A1); it
# does not read lodo_metrics.csv (A4), so no arrow leaves A4 itself.
# x 0.7 meets the flat part of the box's top edge (its rounded corner ends
# at x 0.59); the arrowhead stops about 0.13 in above the file-name text.
trunk_arrow((0.7, 3.41), (0.7, 1.8))

# A2: the fold scores averaged per learner: the headline table. The best
# learner is the one with the highest mean balanced accuracy over the outer
# folds (ties: the lower mean log-loss). Step 17 writes the file and adds the
# column stand_in_folds: in how many outer folds the majority-class stand-in
# answered for that learner (left out of the drawing for lack of room).
# "(step 17)" is a grey note after the file name, not part of it.
file_box(0.9, 5.55, 4.7, "benchmark_metrics.csv",
         "headline: mean over the outer folds", note="(step 17)")

# A3: the same fold scores summarised as mean, SD and number of folds, i.e.
# how much the score moves from fold to fold.
file_box(0.9, 4.65, 4.7, "benchmark_metrics_spread.csv",
         "mean, SD and number of folds")

# A4 (dashed: only when dataset.group is set, that is under LODO, leave one
# dataset out, or under grouped cross-validation): the rows of
# fold_metrics.csv, each named by the group or groups its fold held out.
# Tightest text of the drawing: 4.26 in wide, 4.3 in available.
file_box(0.9, 3.75, 4.7, "lodo_metrics.csv",
         "grouped runs: rows named by held-out group",
         fill="white", border=MUTED, ls="--")

# ── Route B: pool the folds, then score once ──────────────────────────────────
# B1: the folds' predictions put together. Every training sample is predicted
# by a model that never saw it, for every learner. Step 14 writes this file
# and the two score tables below (B2, B3) from one summary of the pooled
# predictions (summarise_prediction_set(), R/tabflux_prediction_helpers.R).
file_box(6.15, 6.45, 5.4, "oof_predictions.csv",
         "one row per sample and learner, all folds pooled")

# Trunk of route B, drawn like the one of route A: a grey line from B1's lower
# edge down to the middle of B3, with a short arrow to the middle height of
# B2 and of B3 (top − 0.34). B2 and B3 are scored from the pooled predictions.
ax.plot([6.4, 6.4], [5.77, 4.31], color=MUTED, lw=1.7)
for branch_y in (5.21, 4.31):
    trunk_arrow((6.4, branch_y), (6.6, branch_y))

# B2: the pooled out-of-fold scores, one row per learner, with the same
# metrics as benchmark_metrics.csv (balanced accuracy, AUC, log-loss, ...),
# each computed once on all pooled predictions instead of per fold, plus n,
# the number of pooled predictions. Printed under the table of fold means in
# the step 14 output ("Pooled out-of-fold metrics"). The fold means (A2) stay
# the headline and pick the best learner; this table is the second view.
file_box(6.6, 5.55, 4.95, "oof_metrics.csv",
         "pooled out-of-fold scores, one row per learner")

# B3: which classes each learner gets right: one row per true class with each
# learner's recall on the pooled predictions. The last row, named
# "mean (pooled balanced accuracy)", averages the recalls: the balanced
# accuracy of the pooled predictions, the same number as in B2.
file_box(6.6, 4.65, 4.95, "per_class_recall_oof.csv",
         "recall per class; last row = their mean")

# B4: the best learner's out-of-fold predictions, one row per training sample
# (probabilities averaged per sample when a sample was tested more than once).
# Step 14 builds it from the same saved fold predictions, not from B1, hence
# no arrow from the trunk.
file_box(6.15, 3.75, 5.4, "predictions.csv",
         "best learner only: one row per sample")

# B4 -> B5: the Platt calibration is fitted on these per-sample predictions.
arrow(ax, (6.45, 3.07), (6.45, 2.85))

# B5 (dashed: only for a binary target with preprocessing.calibration "platt";
# the file goes to the run folder itself, not to metrics/, hence the grey note
# "(run folder)" after the file name). It holds the two calibration
# parameters later applied to the external test set.
file_box(6.15, 2.85, 5.4, "calibration.json",
         "binary target with calibration: platt only", note="(run folder)",
         fill="white", border=MUTED, ls="--")

# ── Bottom: step 17 and the wrapper ───────────────────────────────────────────
# Route A feeds step 17: the arrow is the end of the route A trunk (see the
# trunk block above), so it lands at the left end of the step 17 box. Route B
# has no arrow here: step 17 does not read its pooled scores.

# Step 17 (neutral box): joins the fold means and SDs and, when an internal
# test set was reserved, its scores with bootstrap 95 % intervals, into one
# wide table, one long table and one .rds bundle. By default there is no
# internal test set (evaluation.test_split: 0 in all shipped configs), hence
# "(if any)". The three file names are written in full, as step 17 writes
# them: 9.35 in wide, ending at x 10.0; "step 17" (0.70 in) starts at x 10.65.
box(ax, 0.45, 1.12, 11.1, BOX_H, PALE, LINE)
label(ax, 0.65, 1.58,
      "performance_metrics_wide.csv, performance_metrics_long.csv, performance_metrics.rds",
      size=NOTE, weight="bold")
label(ax, 11.35, 1.58, "step 17", size=NOTE, color=MUTED, ha="right")
label(ax, 0.65, 1.32,
      "means ± SD over the outer folds; internal test set (if any) with 95 % intervals",
      size=NOTE)

# Step 17 -> wrapper (blue: the wrapper's part).
arrow(ax, (6.0, 1.12), (6.0, 0.8), color=BLUE)

# Wrapper (blue box): after the last taxonomic level has run, it reads each
# level's performance_metrics_long.csv, fold_metrics.csv and lodo_metrics.csv
# and stacks them, with a tax_level column, in one folder next to the run
# folders.
box(ax, 0.45, 0.12, 11.1, BOX_H, LIGHT_BLUE, BLUE)
label(ax, 0.65, 0.58, "<date>_<id>_<version>_multi_tax_results/",
      size=NOTE, weight="bold", color=BLUE)
label(ax, 11.35, 0.58, "wrapper, after the last level", size=NOTE, color=MUTED, ha="right")
label(ax, 0.65, 0.32,
      "all levels stacked: performance_metrics, fold_metrics and lodo_metrics tables",
      size=NOTE)

save(fig, "output-metric-tables")
