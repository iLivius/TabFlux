"""Diagram "nested-grouped-evaluation": what TabFlux repeats in every outer
fold, and what it does once on all training samples.

What the drawing shows
    The evaluation design of the amplicon demo (BioProject PRJNA562911, field
    pea root rot, genus level): 144 samples from 9 fields, outer: lodo (each
    field held out once), nested: true.
    - Green (repeated in every outer fold, step 14): taxon selection, tuning
      and refitting run again on the 8 training fields only; the refitted
      model then scores the held-out field. The mean over the 9 fold scores
      is the estimate. Fold 1 is shown with its own numbers.
    - Violet (once, steps 11 and 13, before the outer folds): the final model,
      selected and tuned on all 144 samples. It predicts the test sets (the
      demo has none), and the best learner's final model is explained with
      SHAP (step 19).
    - Dashed grey box: what changes with nested: false (an optional setting).

Where it is used
    docs/workflow/evaluation.md, directly after the opening paragraphs.
    Linked from: rationale ("The honest estimate is the default"), learners
    ("The resampling inside the tuning"), cfmd/results ("Which taxa").

Where the numbers come from
    The amplicon demo run (config_metaflux_demo.yaml), run folder
    <date>_TabFlux_metaflux_demo_target_health_tax_genus_saved_learners/.
    Numbers that a learner, the taxon selection or the fold draw produce are
    kept in the "Run numbers" block below, each with the file it is read
    from. After a re-run of the demo, type the new values into that block
    and redraw.
    Numbers fixed by the input data or the settings (144 samples, 9 fields,
    16 per field, 128 training samples, 906 genera, the information-gain
    budgets 720 and 640, 105 tuning evaluations, 1,000 refit trees) are
    written straight into the labels; they do not change between re-runs.

How to redraw it
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/nested-grouped-evaluation.py
    It writes docs/assets/diagrams/nested-grouped-evaluation.svg and PNG
    previews in the system temp folder (tabflux_diagrams/). Look at the
    previews before keeping the SVG: no text may touch another text, a
    border or an arrow.
"""

import sys
from pathlib import Path

# Let Python find tf_style.py, which sits in the same folder as this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))
# label() writes in INK (the main text colour) unless another colour is given.
from tf_style import (canvas, title_block, box, label, arrow, pill, save, text_width, Circle,
                      MUTED, PALE, LINE, GREEN, LIGHT_GREEN, VIOLET, LIGHT_VIOLET,
                      HEADING, BODY, NOTE)


# ---------------------------------------------------------------------------
# Run numbers (amplicon demo run; type the new values in after a re-run)
# ---------------------------------------------------------------------------

# Field held out in outer fold 1.
# File: metrics/fold_metrics.csv, column "heldout_group" of the rows with
# iteration 1. report_parts/09_define_task/output.txt prints the same fold
# table (columns iteration, n_train, n_test, heldout_group).
FOLD1_HELD_OUT_FIELD = 5

# Number of taxa selected in each outer fold, folds 1 to 9 in order.
# Files: outer_fold_01/selected_features.csv ... outer_fold_09/selected_features.csv,
# one taxon per row under the header "feature" (count the rows, header not
# included). Fold 1 is the first value; the "other folds" range is the
# smallest and the largest of folds 2 to 9.
TAXA_PER_FOLD = [12, 25, 15, 20, 10, 30, 141, 150, 80]

# Number of taxa the final model uses (selected once, on all 144 samples).
# File: metrics/selected_features.csv, rows under the header "feature".
FINAL_TAXA = 100

# Balanced accuracy of each learner on the held-out field of outer fold 1.
# File: metrics/fold_metrics.csv, column "balanced accuracy" of the rows with
# iteration 1 (method "TabPFN" and "Random Forest").
FOLD1_BALANCED_ACCURACY = {"TabPFN": 0.8125, "random forest": 0.8125}

# Balanced accuracy over the 9 outer folds: mean and standard deviation.
# File: metrics/benchmark_metrics_spread.csv, rows with metric
# "balanced accuracy", columns "mean" and "sd".
MEAN_BALANCED_ACCURACY = {"TabPFN": 0.7986111111111112, "random forest": 0.7986111111111112}
SD_BALANCED_ACCURACY = {"TabPFN": 0.14583333333333334, "random forest": 0.17052818274734272}

# The learner with the best mean balanced accuracy (ties broken by log-loss).
# Its final model is the one the report explains.
# File: report_parts/14_benchmark/output.txt, the line
# ">>> Best model by balanced accuracy: ...". Or metrics/benchmark_metrics.csv:
# sort by "balanced accuracy" (high to low), then by "logloss" (low to high);
# the first row's "method" is the best learner.
BEST_LEARNER = "TabPFN"
# True when the mean balanced accuracies tie, so that log-loss picked the best
# learner; the label then says "(by log-loss)". In the run of 2026-12-14 both
# learners have 0.7986 in metrics/benchmark_metrics.csv, and TabPFN has the
# lower "logloss" there (0.4323 against 0.4614 for the random forest).
BEST_PICKED_BY_LOGLOSS = True


def three_decimals(value):
    """A score written with 3 decimals (0.8125 -> "0.812", 0.75 -> "0.750").

    This is the rounding R uses when the report prints a score: an exact
    half, as 0.8125 is, goes to the even last digit. The report
    (report_parts/14_benchmark/output.txt) and the tables of the docs pages
    therefore write 0.812 for this score, and the drawing writes the same.
    """
    return f"{value:.3f}"


# Values used in several labels below, worked out once here.
# The "other folds" range leaves fold 1 out, because fold 1 has its own
# number in the same card.
fold1_taxa = TAXA_PER_FOLD[0]
other_folds = TAXA_PER_FOLD[1:]
fewest_taxa = min(other_folds)
most_taxa = max(other_folds)
held_out = FOLD1_HELD_OUT_FIELD


# ---------------------------------------------------------------------------
# Canvas, title and subtitle
# ---------------------------------------------------------------------------
# 12 x 8.4 inches, like every documentation diagram 12 inches wide. The
# coordinates below are inches from the lower-left corner.
HEIGHT = 8.4
fig, ax = canvas(12.0, HEIGHT)
title_block(ax, HEIGHT, "Nested, grouped evaluation",
            "Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0: 144 samples from 9 fields; "
            "outer: lodo, nested: true")


# ---------------------------------------------------------------------------
# A. Fields strip: the 9 fields of the demo, the groups that lodo holds out
# ---------------------------------------------------------------------------
# The grouping column of the demo is "field" (dataset.group in
# config_metaflux_demo.yaml). Each field has 16 samples, 8 diseased and 8
# healthy. test_split is 0, so all 144 samples are training samples and the
# outer folds are the only estimate.
# Box width 1.09 (not 1.1) keeps the ninth box inside the 0.45 in right
# margin: 1.15 + 9 x 1.09 + 8 x 0.07 = 11.52.
label(ax, 0.45, 7.0, "fields", size=NOTE, color=MUTED)
FIELD_W = 1.09
FIELD_GAP = 0.07
for field in range(1, 10):
    x = 1.15 + (field - 1) * (FIELD_W + FIELD_GAP)
    box(ax, x, 6.75, FIELD_W, 0.5, PALE, LINE)
    label(ax, x + FIELD_W / 2, 7.0, str(field), size=BODY, ha="center")
label(ax, 1.15, 6.5,
      "16 samples per field: 8 Diseased, 8 Healthy; no internal test set (test_split: 0)",
      size=NOTE, color=MUTED)


# ---------------------------------------------------------------------------
# B. Green panel: one outer fold (step 14); the same work runs in all 9
# ---------------------------------------------------------------------------
box(ax, 0.45, 2.0, 7.0, 4.25, LIGHT_GREEN, GREEN, radius=0.2)
label(ax, 0.65, 6.0, "Outer fold k of 9 (step 14), shown: fold 1",
      size=HEADING, weight="bold", color=GREEN)
# Pill 0.36 in high (5.80-6.16), level with the heading, so it keeps 0.09 in
# clear of the panel's top border (6.25).
pill(ax, 6.05, 5.8, 1.2, "× 9 folds", GREEN, "white", h=0.36, size=NOTE)

# B0. Mini strip: the 9 fields in this fold, in the same order (1-9) as the
# strip above. The held-out field is white with a dashed border (it is
# absent from training); the 8 training fields are filled green.
MINI_W = 0.4
MINI_GAP = 0.04
for field in range(1, 10):
    x = 0.65 + (field - 1) * (MINI_W + MINI_GAP)
    if field == held_out:
        box(ax, x, 5.3, MINI_W, 0.35, "white", GREEN, ls="--")
    else:
        box(ax, x, 5.3, MINI_W, 0.35, "#C9E8C0", GREEN)
    label(ax, x + MINI_W / 2, 5.475, str(field), size=NOTE, ha="center")
# 128 = 8 fields x 16 samples; 16 = one field (columns n_train and n_test of
# the fold table in report_parts/09_define_task/output.txt).
# The two lines sit 0.27 in apart, centred on the mini strip (5.475), so the
# brackets of the two lines do not come close.
label(ax, 4.75, 5.61, "8 fields train (128)", size=NOTE)
label(ax, 4.75, 5.34, f"field {held_out} held out (16)", size=NOTE)


def card(y_bottom, height, number):
    """One white step card inside the green panel, with its number circle.

    y_bottom and height place the card (x and width are the same for all
    three). The green circle with the white digit sits level with the card's
    first text line, 0.23 in below the card's top edge. Returns the y of that
    first line, so the text lines can be placed from it.
    """
    box(ax, 0.65, y_bottom, 6.6, height, "white", LINE)
    first_line_y = y_bottom + height - 0.23
    ax.add_patch(Circle((0.9, first_line_y), 0.15, facecolor=GREEN, edgecolor=GREEN))
    label(ax, 0.9, first_line_y, str(number), size=NOTE, weight="bold", color="white",
          ha="center")
    return first_line_y


# Text in the cards starts at x 1.15, right of the number circle (0.75-1.05).
TEXT_X = 1.15

# B1. Taxon selection on the 128 training samples of the fold.
# The information-gain prefilter first leaves out the taxa that are constant
# in the fold's training samples (one value in all of them; 16 in fold 1),
# ranks the rest by information gain (equal gains by variance, then by name)
# and keeps a budget that depends on the number of samples (640 for 128
# samples, 720 for all 144: make_fs_prefilter_budget() and
# rank_prefilter_taxa() in R/tabflux_selection_helpers.R). The random-forest
# elimination then picks the final subset with the one-SE rule.
# Source of 640 and the constant count: report_parts/14_benchmark/output.txt,
# the line "Applied information-gain prefilter before RFE: ..." of each fold.
y = card(4.15, 0.95, 1)
label(ax, TEXT_X, y, "Select taxa on the 128", size=BODY, weight="bold")
label(ax, TEXT_X, y - 0.25,
      f"information gain 906 → 640; random-forest elimination → {fold1_taxa}", size=NOTE)
label(ax, TEXT_X, y - 0.5, f"other folds: {fewest_taxa} to {most_taxa} taxa",
      size=NOTE, color=MUTED)

# B2. Tuning on the same 128 samples. The inner folds are grouped too: with
# 8 training fields, "auto" gives leave-one-field-out. The random forest is
# tuned by Hyperband (105 evaluations); TabPFN has nothing to tune.
y = card(3.05, 0.95, 2)
label(ax, TEXT_X, y, "Tune each learner on the 128", size=BODY, weight="bold")
label(ax, TEXT_X, y - 0.25, "inner folds: each leaves out one of the 8 training fields",
      size=NOTE)
label(ax, TEXT_X, y - 0.5, "random forest: 105 evaluations; TabPFN: one fixed setting",
      size=NOTE, color=MUTED)

# B3. Refit the chosen setting on the 128, predict the held-out field, score.
y = card(2.15, 0.75, 3)
label(ax, TEXT_X, y, f"Refit, predict field {held_out}, score", size=BODY, weight="bold")
fold1_tabpfn = three_decimals(FOLD1_BALANCED_ACCURACY["TabPFN"])
fold1_forest = three_decimals(FOLD1_BALANCED_ACCURACY["random forest"])
label(ax, TEXT_X, y - 0.27,
      f"balanced accuracy: TabPFN {fold1_tabpfn}, random forest {fold1_forest}", size=NOTE)

# Note between the green and the violet panel: how inner: auto chooses the
# inner folds (training helpers, choose_tuning_resampling()). The demo has 8
# training fields, so leave-one-group-out; the cFMD case study has more
# groups, so 5 grouped folds. The note is 9.8 in wide and ends at x 10.25,
# inside the right margin (11.55).
label(ax, 0.45, 1.8,
      "inner: auto → leave one group out with up to 10 groups, else 5 grouped folds, "
      "as in the cFMD case study",
      size=NOTE, color=MUTED)


# ---------------------------------------------------------------------------
# C. Across the 9 folds: the fold scores summarised (the estimate)
# ---------------------------------------------------------------------------
# Mean and SD of balanced accuracy over the 9 outer folds, for each learner.
# The learner with the best mean is the one whose final model is explained.
box(ax, 7.75, 4.1, 3.8, 2.15, "white", GREEN)
arrow(ax, (7.45, 5.1), (7.75, 5.1), color=GREEN)
label(ax, 7.95, 6.0, "Across the 9 folds", size=BODY, weight="bold", color=GREEN)
label(ax, 7.95, 5.7, "balanced accuracy, mean ± SD", size=NOTE, color=MUTED)
# The two score lines as a small table: learner names at x 7.95, the scores
# in one column 0.2 in right of the longer name, so the numbers line up.
score_x = 7.95 + text_width(fig, "random forest", NOTE) + 0.2
for row_y, learner in [(5.43, "TabPFN"), (5.16, "random forest")]:
    mean_text = three_decimals(MEAN_BALANCED_ACCURACY[learner])
    sd_text = three_decimals(SD_BALANCED_ACCURACY[learner])
    label(ax, 7.95, row_y, learner, size=NOTE)
    label(ax, score_x, row_y, f"{mean_text} ± {sd_text}", size=NOTE)
label(ax, 7.95, 4.85, f"best learner: {BEST_LEARNER}", size=NOTE, weight="bold")
# With equal means, a grey "(by log-loss)" follows on the same line: step 14
# breaks the tie by the lower log-loss. It is a separate text piece, placed
# after the measured width of the bold part plus one space (a browser drops
# a space at the start of an SVG text, so the space is measured, not typed).
# The line then ends at x 11.39, 0.16 in inside the box border.
if BEST_PICKED_BY_LOGLOSS:
    tie_x = 7.95 + text_width(fig, f"best learner: {BEST_LEARNER} ", NOTE, weight="bold")
    label(ax, tie_x, 4.85, "(by log-loss)", size=NOTE, color=MUTED)
label(ax, 7.95, 4.58, "→ its final model is explained", size=NOTE, color=VIOLET)
label(ax, 7.95, 4.3, "fold models only score their fold", size=NOTE, color=MUTED)


# ---------------------------------------------------------------------------
# D. Inset: what changes with nested: false (dashed = optional setting)
# ---------------------------------------------------------------------------
# With nested: false the outer folds do not select or tune again: each fold
# refits the final model's taxa and setting on its training part
# (evaluation helpers, run_outer_evaluation()). Faster, but the held-out
# field took part in choosing those taxa and that setting, so the fold
# scores are optimistic (the same word evaluation.md and the shipped configs
# use; the size of that bias depends on the data, so the label gives no size).
# Dashed MUTED border: the colour code's mark for an optional setting
# (a dashed LINE border is too light to see at page width).
box(ax, 7.75, 2.0, 3.8, 1.9, PALE, MUTED, ls="--")
label(ax, 7.95, 3.65, "With nested: false", size=BODY, weight="bold", color=MUTED)
label(ax, 7.95, 3.35, "each fold only refits the final", size=NOTE)
label(ax, 7.95, 3.1, f"model’s {FINAL_TAXA} taxa and setting on", size=NOTE)
label(ax, 7.95, 2.85, "its 128 samples: faster, but the", size=NOTE)
label(ax, 7.95, 2.6, "held-out field shaped them", size=NOTE)
label(ax, 7.95, 2.3, "optimistic estimate", size=NOTE, color=MUTED)


# ---------------------------------------------------------------------------
# E. Violet panel: the final model, once on all 144 samples
# ---------------------------------------------------------------------------
# Step 11 selects the taxa and step 13 tunes and refits every learner on all
# training samples, before the outer folds of step 14. These final models
# are saved as <learner>_tuned_learner.rds, predict the internal (step 15)
# and external (step 18) test sets, and the best learner's final model is
# explained with SHAP (step 19). The amplicon demo has neither test set
# (test_split: 0 and no external table), so steps 15 and 18 skip; the last
# line says so, matching "no internal test set" in the strip at the top.
# Panel 1.4 in high (0.2-1.6), so the note above it has room between the
# two panels. The four texts sit so that the heading has about 0.17 in
# above it and the last line about 0.18 in below it.
box(ax, 0.45, 0.2, 11.1, 1.4, LIGHT_VIOLET, VIOLET, radius=0.2)
label(ax, 0.65, 1.31,
      "Final model: once, on all 144 samples (steps 11 and 13, before the outer folds)",
      size=HEADING, weight="bold", color=VIOLET)
label(ax, 0.65, 1.02,
      f"select 906 → 720 → {FINAL_TAXA} taxa · tune on inner folds that each leave out "
      "one of the 9 fields",
      size=NOTE)
label(ax, 0.65, 0.75,
      "refit (random forest: 1,000 trees), saved as <learner>_tuned_learner.rds, "
      "predicts the test sets (steps 15, 18)",
      size=NOTE)
label(ax, 0.65, 0.48,
      "the best learner’s final model is explained with SHAP (step 19) · this demo has no test set",
      size=NOTE)


save(fig, "nested-grouped-evaluation")
