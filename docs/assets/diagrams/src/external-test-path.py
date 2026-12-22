"""Diagram "external-test-path": how step 18 scores an external test set.

What the drawing shows
    Six steps in two rows, read left to right and then from the end of the
    first row down to the start of the second. They follow the samples of an
    external test set (samples from another study, set with input.test_* in
    the config) through step 18, scripts/steps/18_external_test.R:
      1  the counts are summed to the rank the models were trained on
         (red: SGB level is not supported; step 03 stops such a run before
         any training, so it never reaches step 18);
      2  the taxa are matched to the training taxa (reference_features.csv);
      3  each sample's depth is checked against the training samples;
      4  each sample is normalised with the training settings;
      5  the table is cut to the selected taxa and every final model predicts
         (violet: the final models, fitted once on all training samples);
      6  the prior correction picks the label, and labelled samples are scored.
    A note under the rows says why step 18 normalises (box 4) before it cuts
    to the selected taxa (box 5), and a strip at the bottom lists the files it
    writes to metrics/. Nothing is fitted again: every value comes from
    training.

Where it is used
    docs/getting-started/your-data.md, section "The external test set",
    before the table of the quality-control columns. Linked from
    docs/reference/output.md ("Metrics") and docs/workflow/data-preparation.md.

Where the content comes from
    No run numbers: none of the shipped configs sets an external test set, so
    the drawing shows only how the code works. Every text was checked against
    scripts/steps/18_external_test.R, in its header and in the code blocks
    "1. Read and aggregate", "2. Align to the training feature space",
    "3. QC per sample, then normalize", "5. Predict with every tuned model"
    and "6. Exports" (the files listed in the bottom strip). The SGB stop of
    box 1 is in scripts/steps/03_set_parameters.R (the block after "An
    external test set cannot be used with SGB features").
    If either step file changes, check the texts in the boxes again.

How to redraw it
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/external-test-path.py
    It writes docs/assets/diagrams/external-test-path.svg and PNG previews in
    the system temp folder (tabflux_diagrams/). It also prints a line for any
    text that is too wide for its box (block G). save() in tf_style.py adds
    the sans-serif fallback font to the SVG.
"""

import sys
from pathlib import Path

# tf_style.py sits in the same folder as this script: put that folder on
# Python's search path so the import below finds it.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tf_style import (canvas, title_block, box, label, arrow, save, text_width,
                      BODY, NOTE, INK, MUTED, PALE, LINE, RED, VIOLET, LIGHT_VIOLET)


# ---- Canvas -----------------------------------------------------------------
# 12 in wide like every documentation diagram; 6.9 in high. All positions
# below are in inches from the lower-left corner.
HEIGHT = 6.9
fig, ax = canvas(12.0, HEIGHT)


# ---- A. Title and subtitle --------------------------------------------------
# Same place on every diagram: title 0.35 in and subtitle 0.72 in below the top.
title_block(ax, HEIGHT,
            "Scoring an external test set",
            "Step 18: samples from another study, predicted by the final models; "
            "nothing is fitted again")


# ---- Layout of the six step boxes -------------------------------------------
# Two rows of three boxes, each 3.5 in wide and 1.75 in high, with 0.3 in
# between neighbouring boxes for the arrows.
BOX_W = 3.5
BOX_H = 1.75
COLUMN_X = [0.45, 4.25, 8.05]   # left edge of the left, middle and right box
ROW1_Y = 3.95                   # bottom edge of row 1 (its top is at 5.7)
ROW2_Y = 1.65                   # bottom edge of row 2 (its top is at 3.4)

# Text inside a box, measured from the box's left edge and top edge:
# the heading 0.2 in in and 0.3 in down, then up to four note lines.
TEXT_INDENT = 0.2
HEADING_DOWN = 0.3
LINE_DOWN = [0.62, 0.9, 1.18, 1.46]

# Gap between the step number and the step name in a heading ("1  Same rank").
# A browser shows two plain spaces in SVG text as one, so the first of the two
# is a no-break space (written \u00a0 below), which a browser keeps. It is as
# wide as a plain space, so the heading looks the same in the matplotlib
# preview.
GAP = "\u00a0 "
HEADINGS = [f"1{GAP}Same rank",
            f"2{GAP}Match the training taxa",
            f"3{GAP}Check each sample",
            f"4{GAP}Normalise each sample",
            f"5{GAP}Cut, then predict",
            f"6{GAP}Decide and score"]


def step_box(x, y, heading, lines, fill=PALE, border=LINE, heading_color=INK):
    """Draw one step: a box, its bold heading and its note lines.

    x, y      lower-left corner of the box (inches)
    heading   the step number and name, e.g. "1  Same rank"
    lines     up to four (text, colour) pairs, drawn from top to bottom;
              INK for what happens, MUTED for side information, RED for
              the one case that stops the run (box 1)
    fill, border, heading_color
              PALE / LINE / INK by default (a neutral step); box 5 passes
              the violet colours of the final models
    """
    box(ax, x, y, BOX_W, BOX_H, fill, border)
    top = y + BOX_H
    label(ax, x + TEXT_INDENT, top - HEADING_DOWN, heading,
          size=BODY, weight="bold", color=heading_color)
    for down, (text, colour) in zip(LINE_DOWN, lines):
        label(ax, x + TEXT_INDENT, top - down, text, size=NOTE, color=colour)


# ---- B. Row 1: boxes 1 to 3 --------------------------------------------------
# Box 1. build_feature_matrix(), the same code that built the training table,
# sums the external counts to the modelled rank. Without aggregation the IDs
# must match across datasets: at ASV level that works only when the training
# IDs come from sequences and the external taxonomy has a 'sequence' column
# ("needs sequence IDs"). SGB IDs never come from sequences, so an external
# test set at SGB level is not supported. Step 03 knows this from the config
# alone (dataset.tax_level SGB, or cFMD input left at "" or ASV, which also
# has SGB features) and stops the run right away, before any training; step
# 18 keeps the same stop only as a second check. The two red lines say this:
# red is the colour for a stop; the box itself stays neutral, because at
# every other level the step carries on. Both shipped cFMD configs model the
# SGB level, so with them a configured external test set stops the run in
# step 03.
box1_lines = [
    ("summed to the modelled rank", INK),
    ("ASV level: needs sequence IDs", INK),
    ("SGB level: the run stops early,", RED),
    ("in step 03, before any training", RED),
]
step_box(COLUMN_X[0], ROW1_Y, HEADINGS[0], box1_lines)

# Box 2. align_features_to_reference() lines the external table up with the
# taxa the training table had before feature selection (also written to
# reference_features.csv in the run folder). Taxa the models know but this
# dataset lacks become zero columns; taxa the models never saw are dropped,
# and their number is reported.
box2_lines = [
    ("shared: kept", INK),
    ("missing here: set to 0", MUTED),
    ("never seen: dropped, counted", MUTED),
    ("list: reference_features.csv", MUTED),
]
step_box(COLUMN_X[1], ROW1_Y, HEADINGS[1], box2_lines)

# Box 3. Quality control per sample, one rule per line:
# - it counts the sample's reads that fall in the training taxa;
# - it flags the sample when those reads are fewer than in the shallowest
#   training sample. The training side is counted the same way:
#   level_read_totals (step 08) are each training sample's reads in the same
#   training taxa, and the flag is reads_in_reference < min(level_read_totals);
# - a sample with 0 reads in the training taxa gets no prediction (it stays
#   in external_predictions.csv with empty prediction columns).
box3_lines = [
    ("reads in the training taxa", INK),
    ("flag: below the shallowest", INK),
    ("training sample", INK),
    ("0 reads: no prediction", INK),
]
step_box(COLUMN_X[2], ROW1_Y, HEADINGS[2], box3_lines)

# Arrows between the boxes of row 1, at the height of the step headings, so
# each arrow leads from one step name to the next. (At the boxes' centre,
# y 4.82, an arrow sat level with the second note line and read as part of
# it, e.g. "sequence IDs -> missing here: set to 0".)
ROW1_ARROW_Y = ROW1_Y + BOX_H - HEADING_DOWN    # 5.40
arrow(ax, (COLUMN_X[0] + BOX_W, ROW1_ARROW_Y), (COLUMN_X[1], ROW1_ARROW_Y))
arrow(ax, (COLUMN_X[1] + BOX_W, ROW1_ARROW_Y), (COLUMN_X[2], ROW1_ARROW_Y))


# ---- C. Connector from box 3 down to box 4 -----------------------------------
# The path continues from the bottom of box 3 (right column) to the top of
# box 4 (left column): down a little, left along the gap between the rows,
# then an arrow down into box 4.
# The line is drawn a little past its last corner (to y 3.60) so that it
# overlaps the start of the arrow and the corner shows no gap: arrow() leaves
# 2 pt free at both ends.
CONNECTOR_Y = 3.68
box3_centre_x = COLUMN_X[2] + BOX_W / 2   # 9.8
box4_centre_x = COLUMN_X[0] + BOX_W / 2   # 2.2
ax.plot([box3_centre_x, box3_centre_x, box4_centre_x, box4_centre_x],
        [ROW1_Y, CONNECTOR_Y, CONNECTOR_Y, 3.60],
        color=MUTED, lw=1.7, solid_capstyle="butt")
arrow(ax, (box4_centre_x, CONNECTOR_Y), (box4_centre_x, ROW2_Y + BOX_H + 0.02))


# ---- D. Row 2: boxes 4 to 6 --------------------------------------------------
# Box 4. normalize_abundance() with the training method and pseudocount, one
# sample at a time (no value is learned from the external set). The total it
# divides by follows preprocessing.relative_to: the reads in the training
# taxa ("level", the default) or every read of the sample ("all_reads").
# The two totals are named in plain words (INK); the last line (MUTED) gives
# the setting and its two values in the same order, so a reader can find it
# in the config and in the page section "Which total:
# preprocessing.relative_to" (the full name does not fit the box).
box4_lines = [
    ("same method and pseudocount;", INK),
    ("total: reads in the training taxa", INK),
    ("or all reads of the sample", INK),
    ("relative_to: level / all_reads", MUTED),
]
step_box(COLUMN_X[0], ROW2_Y, HEADINGS[3], box4_lines)

# Box 5 (violet: the final models, fitted once on all training samples).
# Only now is the table cut to the taxa the models use (the selected taxa).
# Then, for each final model, its own pipeline first scales those taxa
# (z-score) with the means and standard deviations it learned on the training
# samples, and only then predicts; nothing is refitted. The lines follow that
# order: cut, scale, predict. (That scaling step is in every learner's graph
# unless preprocessing.filtering is false; the shipped configs and the
# template keep it on.)
box5_lines = [
    ("keep the selected taxa;", INK),
    ("each final model z-scores them", INK),
    ("with its training means and SDs,", INK),
    ("then predicts; nothing refitted", INK),
]
step_box(COLUMN_X[1], ROW2_Y, HEADINGS[4], box5_lines,
         fill=LIGHT_VIOLET, border=VIOLET, heading_color=VIOLET)

# Box 6. With evaluation.prior_correction on (the default), each probability
# is divided by its class's share of the training samples before the label
# is picked. Scores use only samples labelled with a training class, and only
# when there are 2 or more of them; each score gets a bootstrap 95 % interval
# from 1,000 resamples of those samples.
box6_lines = [
    ("prior correction: training shares", INK),
    ("scored: labelled with a training", INK),
    ("class, 2 or more samples;", INK),
    ("95 % bootstrap interval (1,000)", INK),
]
step_box(COLUMN_X[2], ROW2_Y, HEADINGS[5], box6_lines)

# Arrows between the boxes of row 2, at heading height as in row 1.
ROW2_ARROW_Y = ROW2_Y + BOX_H - HEADING_DOWN    # 3.10
arrow(ax, (COLUMN_X[0] + BOX_W, ROW2_ARROW_Y), (COLUMN_X[1], ROW2_ARROW_Y))
arrow(ax, (COLUMN_X[1] + BOX_W, ROW2_ARROW_Y), (COLUMN_X[2], ROW2_ARROW_Y))


# ---- E. Order note ------------------------------------------------------------
# Why box 4 comes before box 5. Normalising divides each count by a total
# taken over all training taxa, as in training. Cutting to the selected taxa
# first would leave a smaller total, so every share would come out larger than
# the models saw in training.
# - The note names the two boxes ("4 before 5"), so it cannot be read as the
#   order inside box 5 ("Cut, then predict").
# - "by default": this holds for relative_to: level. With all_reads the total
#   is every read of the sample (ext_totals in step 18), which does not
#   depend on the taxa, as box 4 says.
# - Placed just under row 2 (about 0.15 in below the boxes, 0.19 in above
#   the file strip), so it reads with boxes 4 and 5, not with the strip.
#   The two lines are 0.28 in apart, the same spacing as the box lines.
order_note = [
    "Why 4 before 5: by default, shares are taken over all training taxa, "
    "as in training;",
    "cutting to the selected taxa first would make every share larger.",
]
label(ax, 0.45, 1.40, order_note[0], size=NOTE, color=INK)
label(ax, 0.45, 1.12, order_note[1], size=NOTE, color=INK)


# ---- F. Bottom strip: the files step 18 writes --------------------------------
# All in the run folder's metrics/ folder. external_predictions.csv is always
# written: a row per predicted sample and model, plus each sample without a
# prediction once. The metric tables need 2 or more scored samples;
# _by_group.csv needs a group (input.test_group) with 2 or more of them.
box(ax, 0.45, 0.12, 11.1, 0.72, PALE, LINE)
strip_lines = [
    "metrics/: external_predictions.csv (a row per sample and model; "
    "samples without a prediction once),",
    "external_test_metrics.csv and _ci.csv, _by_group.csv (test_group), "
    "per_class_recall_external.csv",
]
label(ax, 0.65, 0.6, strip_lines[0], size=NOTE, color=INK)
label(ax, 0.65, 0.33, strip_lines[1], size=NOTE, color=INK)


# ---- G. Check that every text fits its space ------------------------------------
# text_width() measures how wide a text is drawn. A text inside a box must
# end at least 0.15 in before the box's right border: the smallest inner
# padding the style rules allow. The order note under the rows must end
# before the right margin (x 11.55). Prints one line per text that is too
# wide; prints nothing more when all fit. The drawing is saved either way.
BOX_PADDING = 0.15
box_space = BOX_W - TEXT_INDENT - BOX_PADDING    # 3.15 in, room in a step box
strip_space = 11.1 - 0.2 - BOX_PADDING           # 10.75 in, room in the strip
note_space = 11.55 - 0.45                        # room between the margins

texts_to_check = []                              # (text, size, weight, room)
all_box_lines = (box1_lines + box2_lines + box3_lines
                 + box4_lines + box5_lines + box6_lines)
for text, colour in all_box_lines:
    texts_to_check.append((text, NOTE, "regular", box_space))
for heading in HEADINGS:
    texts_to_check.append((heading, BODY, "bold", box_space))
for text in strip_lines:
    texts_to_check.append((text, NOTE, "regular", strip_space))
for text in order_note:
    texts_to_check.append((text, NOTE, "regular", note_space))

for text, size, weight, room in texts_to_check:
    width = text_width(fig, text, size, weight=weight)
    if width > room:
        print(f"too wide: {width:.2f} in for {room:.2f} in of room: {text}")


# ---- Write the SVG and the previews ---------------------------------------------
save(fig, "external-test-path")
