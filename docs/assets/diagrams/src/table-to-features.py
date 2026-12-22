"""Diagram "table-to-features": from count table to model input.

What the drawing shows
    Two panels side by side, with the amplicon demo as the example.
    Left (grey): what TabFlux does once, before any split into folds, one
    sample at a time: read the taxonomy, sum the reads per genus, correct for
    sequencing depth. Nothing is learned from other samples, so these steps
    can run before the outer folds are drawn, and external samples go through
    the same steps.
    Right (green): what is learned from training samples, so it is redone
    inside every outer fold, and once more for the final model (violet):
    taxon selection, and the learner graph (robustify, optional filter,
    z-score, optional balancing, learner). In the selection card the number
    of taxa kept for the final model is violet too.
    A solid grey line between the panels marks where step 09 draws the outer
    folds. It is solid on purpose: in these diagrams a dashed grey line or
    border means "optional", as on the two dashed boxes of the right panel.

Where it is used
    docs/workflow/data-preparation.md, directly under the opening paragraph.
    The caption and alt text are written in that page.

Where the numbers come from
    The amplicon demo run (config_metaflux_demo.yaml, genus level), run folder
    <date>_TabFlux_metaflux_demo_target_health_tax_genus_saved_learners/.
    Two numbers depend on taxon selection and the fold draw and are read
    again after every re-run (block "Run data" below). All other numbers are
    input data or follow from the sample count; each block names its source.

How to redraw
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/table-to-features.py
    This writes docs/assets/diagrams/table-to-features.svg and the PNG
    previews in the system temp folder (see tf_style.py).
"""

import sys
from pathlib import Path

# Make the shared style module (tf_style.py, in this same folder) importable.
# Besides the drawing helpers, colours and font sizes: Circle draws the number
# circles.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tf_style import (canvas, title_block, box, label, arrow, pill, text_width, save,
                      Circle,
                      INK, MUTED, PALE, LINE, GREEN, LIGHT_GREEN, VIOLET,
                      HEADING, BODY, NOTE)


# ---------------------------------------------------------------------------
# Run data: numbers that taxon selection and the fold draw produce
# ---------------------------------------------------------------------------
# These two can change when the code, a seed or the data change. After a
# re-run of the amplicon demo, read them again from the run folder and redraw.

# Taxa kept for the final model by step 11 (feature selection on all 144
# training samples). Source: metrics/selected_features.csv, one taxon per row
# under the header "feature"; count the rows without the header. The same
# number is in report_parts/11_feature_selection/output.txt, in the line
# "One-SE rule selected 100 features ...".
taxa_final_model = 100

# Taxa kept in each of the 9 outer folds (step 14 repeats the selection on
# the training part of every fold). Source: outer_fold_01/selected_features.csv
# ... outer_fold_09/selected_features.csv, rows without the header, in fold
# order. The drawing shows the smallest and the largest of them.
taxa_per_outer_fold = [12, 25, 15, 20, 10, 30, 141, 150, 80]
fewest_taxa_in_a_fold = min(taxa_per_outer_fold)
most_taxa_in_a_fold = max(taxa_per_outer_fold)


# ---------------------------------------------------------------------------
# Small drawing helpers used by several cards below
# ---------------------------------------------------------------------------

def number_circle(ax, x, y, digit, colour):
    """A filled circle (radius 0.15 in) with a white bold digit at its centre.

    It numbers the cards 1 to 5 in reading order. colour is the card's role
    colour: INK on the neutral left cards, GREEN on the right ones.
    """
    ax.add_patch(Circle((x, y), 0.15, facecolor=colour, edgecolor="none"))
    label(ax, x, y, digit, size=NOTE, weight="bold", color="white", ha="center")


def card_heading(ax, card_x, card_top, digit, heading, tag, colour):
    """The top line of a card: number circle, bold heading and step tag.

    card_x is the card's left edge and card_top its top edge (inches). Every
    card is 5.0 in wide, so the same offsets fit all five: the circle 0.2 in
    in from the left edge, the heading from 0.45 in, and the step tag (which
    step file does this) right-aligned 0.15 in in from the right edge. All
    three sit 0.27 in below the card top.
    """
    y = card_top - 0.27
    number_circle(ax, card_x + 0.2, y, digit, colour)
    label(ax, card_x + 0.45, y, heading, size=BODY, weight="bold", color=INK)
    label(ax, card_x + 4.85, y, tag, size=NOTE, color=MUTED, ha="right")


def text_pieces(ax, fig, x, y, pieces):
    """Draw several NOTE-size text pieces one after another on one line.

    Used where one word of a line needs its own look: an italic genus name,
    or the bold violet "final model" and taxon count. pieces is a list of
    (text, colour, weight, style). Each piece starts where the previous one
    ends; text_width() (tf_style.py) measures how far that is.
    """
    for text, colour, weight, style in pieces:
        label(ax, x, y, text, size=NOTE, color=colour, weight=weight, style=style)
        x += text_width(fig, text, NOTE, weight=weight, style=style)


# ---------------------------------------------------------------------------
# Canvas, title and subtitle
# ---------------------------------------------------------------------------
# 12 x 7.4 inches; coordinates below are inches from the lower-left corner.
# title_block() puts the title at y 7.05 and the subtitle at y 6.68.
fig, ax = canvas(12.0, 7.4)
title_block(ax, 7.4,
            "From count table to model input",
            "Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0: "
            "done per sample, or learned from training samples")


# ---------------------------------------------------------------------------
# Left band: done once, before any split, each sample on its own
# ---------------------------------------------------------------------------
# Neutral colours (pale fill, grey border, dark number circles): nothing here
# is learned from the data, so it has no role colour.
# The band runs from x 0.45 to 5.8: 0.15 in of padding right of the cards
# (which end at 5.65), and 0.2 in of free space left of the divider at x 6.0,
# so the divider's turned label does not crowd the band border.
box(ax, 0.45, 0.5, 5.35, 5.85, fill=PALE, border=MUTED, radius=0.2)
label(ax, 0.65, 6.08, "Once, before any split", size=HEADING, weight="bold", color=INK)
label(ax, 0.65, 5.8, "each sample on its own: nothing is learned", size=NOTE, color=MUTED)

# Three white cards, one per operation, stacked from top to bottom.
# Each is 5.0 x 1.3 in; their lower edges are at y 4.2, 2.45 and 0.7.
left_card_x = 0.65
left_card_bottoms = [4.2, 2.45, 0.7]
for card_bottom in left_card_bottoms:
    box(ax, left_card_x, card_bottom, 5.0, 1.3, fill="white", border=LINE)

# Arrows between the cards (reading order 1 -> 2 -> 3), at x 0.95, from the
# bottom edge of one card to the top edge of the next.
arrow(ax, (0.95, 4.2), (0.95, 3.75))
arrow(ax, (0.95, 2.45), (0.95, 2.0))

# Text lines inside a left card sit 0.55, 0.8 and 1.05 in below its top,
# starting at x 1.1 (under the heading).
line_x = 1.1
line_offsets = [0.55, 0.8, 1.05]

# --- L1: read the taxonomy (step 05) ---------------------------------------
# Two real taxonomy strings of the demo input
# (tests/data/metaflux_PRJNA562911/asv_table_seqs.txt.gz): one with a g__
# field, which gives the genus name, and one that ends at the family, which
# has no genus. TabFlux reads the ranks by their prefix (d__, p__ ... g__);
# only strings with no prefixes at all are read by position.
# Code: taxonomy_field() and clean_taxon_labels() in R/tabflux_data_helpers.R.
card_top = left_card_bottoms[0] + 1.3
card_heading(ax, left_card_x, card_top, "1", "Read the taxonomy", "step 05", INK)
# A wider gap on each side of the arrow, to set the long taxonomy string apart
# from the result: two spaces, written as a plain space plus a no-break space
# (U+00A0). A browser merges several plain spaces in SVG text into one, but
# keeps a no-break space, so the page shows the same gap as the PNG preview.
wide_arrow = "  →  "
# The genus name after the arrow is a separate italic piece (genus names are
# set in italics); the raw taxonomy string before it stays upright.
text_pieces(ax, fig, line_x, card_top - line_offsets[0], [
    ("…;g__Flavobacterium" + wide_arrow, INK, "regular", "normal"),
    ("Flavobacterium", INK, "regular", "italic"),
])
label(ax, line_x, card_top - line_offsets[1],
      "…;f__Rhizobiaceae (no g__)" + wide_arrow + "no genus", size=NOTE, color=INK)
label(ax, line_x, card_top - line_offsets[2],
      "by rank prefix; no prefixes: by position", size=NOTE, color=MUTED)

# --- L2: sum the reads per taxon (step 05) ---------------------------------
# The ASV counts are summed per genus. ASVs with no genus name are dropped
# together with their reads (aggregate_counts_by_taxon() in
# R/tabflux_data_helpers.R).
# Numbers: input data, expected to stay the same after a re-run (check once).
# Source: report_parts/05_import_data/output.txt of the run,
#   "13457 of 26835 features assigned; 60.7% of reads retained."
#   "Share of reads kept, per sample: lowest 0.5%, median 65.1%, highest 92.6%."
#   "Samples: 144, features: 906"
card_top = left_card_bottoms[1] + 1.3
card_heading(ax, left_card_x, card_top, "2", "Sum the reads per taxon", "step 05", INK)
label(ax, line_x, card_top - line_offsets[0],
      "26,835 ASVs → 906 genera", size=NOTE, color=INK)
label(ax, line_x, card_top - line_offsets[1],
      "ASVs with no genus name are dropped:", size=NOTE, color=INK)
label(ax, line_x, card_top - line_offsets[2],
      "60.7 % of reads kept; 0.5–92.6 % per sample", size=NOTE, color=INK)

# --- L3: correct for sequencing depth (step 08) ----------------------------
# Default normalisation "tss_log" with pseudocount 1e-6 and relative_to
# "level" (R/tabflux_config_helpers.R; run's normalization.json):
# each count is divided by the sample's total reads at genus level, then
# log10 is taken. One sample, one genus as a worked example.
# Numbers: input data. Source: metrics/shap_values.csv, rows with Sample
# SRR10043900 and feature Variovorax: raw_count 37, proportion 0.080963
# (= 37 / 457), value_model -1.092 (= log10(37 / 457 + 1e-6)).
card_top = left_card_bottoms[2] + 1.3
card_heading(ax, left_card_x, card_top, "3", "Correct for sequencing depth", "step 08", INK)
label(ax, line_x, card_top - line_offsets[0],
      "tss_log: log10(reads ÷ total + 10⁻⁶)", size=NOTE, color=INK)
label(ax, line_x, card_top - line_offsets[1],
      "total: the sample’s reads at genus", size=NOTE, color=INK)
# The genus name is its own italic piece inside the grey line.
text_pieces(ax, fig, line_x, card_top - line_offsets[2], [
    ("SRR10043900, ", MUTED, "regular", "normal"),
    ("Variovorax", MUTED, "regular", "italic"),
    (": 37 ÷ 457 → −1.09", MUTED, "regular", "normal"),
])


# ---------------------------------------------------------------------------
# Divider: where the outer folds are drawn
# ---------------------------------------------------------------------------
# A solid grey line in the middle of the 0.4 in gap between the two bands
# (x 5.8 to 6.2). Step 09 draws the outer folds (build_outer_resampling() in
# R/tabflux_evaluation_helpers.R): everything left of the line runs before
# that, everything right of it after.
# Solid, not dashed: a dashed grey line means "removed, absent or optional"
# in every diagram (tf_style.py), and the dashed boxes on the right use it
# that way. The divider is a boundary, so it must not look optional.
# The label sits on the line with a white background, turned 90 degrees.
ax.plot([6.0, 6.0], [0.5, 6.35], color=MUTED, lw=1.0)
label(ax, 6.0, 3.4, "outer folds drawn here (step 09)", size=NOTE, color=MUTED,
      ha="center", rotation=90, bbox=dict(fc="white", ec="none", pad=1.5))


# ---------------------------------------------------------------------------
# Right band: learned from training samples only
# ---------------------------------------------------------------------------
# Green = repeated in every outer fold (the estimate). The same steps run once
# more on all training samples for the final model, shown in violet.
# The band runs from x 6.2 to 11.55 (the right margin): 0.15 in of padding
# left of the cards (which start at 6.35), mirroring the left band.
box(ax, 6.2, 0.5, 5.35, 5.85, fill=LIGHT_GREEN, border=GREEN, radius=0.2)
label(ax, 6.35, 6.08, "Learned from training samples only",
      size=HEADING, weight="bold", color=GREEN)
label(ax, 6.35, 5.8, "redone inside every outer fold,", size=NOTE, color=MUTED)
text_pieces(ax, fig, 6.35, 5.55, [
    ("and once more for the ", MUTED, "regular", "normal"),
    ("final model", VIOLET, "bold", "normal"),
])

right_card_x = 6.35
right_line_x = 6.8   # text lines start under the card heading

# --- R1: select taxa (step 11; again in step 14 for every outer fold) ------
# Selection: an information-gain prefilter, then random-forest elimination.
# The prefilter leaves out taxa that are constant in the training samples,
# ranks the rest by information gain (equal gains by variance, highest
# first, then by name: rank_prefilter_taxa() in
# R/tabflux_selection_helpers.R) and keeps the top of that ranking, up to a
# budget set by the sample count (make_fs_prefilter_budget(), same file: 720
# for 144 samples, 640 for the 128 training samples of a fold). Few taxa have
# an information gain above 0 (59 of the 906 in step 11); the rest of the
# budget is filled in the order of the ranking, hence "ranking keeps" in the
# drawing. Random-forest elimination then picks the number of taxa, scored
# on up to 5 folds of whole fields, and the one-SE rule takes the smallest
# set within one standard error of the best score.
# Sources: report_parts/11_feature_selection/output.txt ("Applied
# information-gain prefilter before RFE: 906 candidate features; 0 constant
# ...; 59 with information gain above 0; 720 passed to RFE") and
# report_parts/14_benchmark/output.txt (the same line once per fold, with
# "640 passed to RFE"). The 100 and the per-fold range come from the
# "Run data" block at the top.
# The card shows two runs of the same selection. Lines 1-3 are step 11, on
# all 144 samples: the taxa of the final model. Line 4 (grey) is the repeat
# inside each outer fold (step 14), on 128 training samples. The final
# model's taxon count is drawn bold violet, the colour of "final model" in
# the band subtitle, so the reader can tell the two runs apart.
box(ax, right_card_x, 3.75, 5.0, 1.55, fill="white", border=LINE)
card_top = 3.75 + 1.55
card_heading(ax, right_card_x, card_top, "4", "Select taxa", "step 11; again in 14", GREEN)
# Line 1 is 4.0 in wide and ends at x 10.8, inside the card (right edge 11.35).
label(ax, right_line_x, 4.76, "information-gain ranking keeps 720 of 906", size=NOTE, color=INK)
label(ax, right_line_x, 4.51, "random-forest elimination, scored on", size=NOTE, color=INK)
text_pieces(ax, fig, right_line_x, 4.26, [
    ("5 folds of whole fields; one-SE → ", INK, "regular", "normal"),
    (str(taxa_final_model), VIOLET, "bold", "normal"),
])
label(ax, right_line_x, 4.01,
      f"per outer fold: 640 → {fewest_taxa_in_a_fold} to {most_taxa_in_a_fold} taxa",
      size=NOTE, color=MUTED)

# --- R2: the learner graph, refitted per fold (step 10) --------------------
# Step 10 builds one chain of operations in front of every learner (mlr3
# "graph"). It is fitted on the training samples of each fold, so even the
# z-score's mean and standard deviation come from training samples only.
# Code: scripts/steps/10_prepare_modeling_inputs.R (preprocessing graph,
# scaling, balancing switch).
box(ax, right_card_x, 0.65, 5.0, 2.95, fill="white", border=LINE)
card_top = 0.65 + 2.95
card_heading(ax, right_card_x, card_top, "5", "Learner graph, refitted per fold", "step 10", GREEN)

# Pill row 1: robustify -> filter* -> z-score. Pills are 0.36 in high, their
# lower edge at y 2.62, so the row's centre line (for the arrows) is y 2.80.
# Neutral pills get a pale fill with the light border of neutral boxes, so
# they stand out from the white card. Dashed open pills (white fill, dashed
# grey border, grey text) are the optional steps of the footnote.
row1_y = 2.62
row1_mid = row1_y + 0.36 / 2
pill(ax, 6.6, row1_y, 1.3, "robustify", PALE, INK, h=0.36, size=NOTE, border=LINE)
arrow(ax, (7.9, row1_mid), (8.15, row1_mid))
pill(ax, 8.15, row1_y, 1.0, "filter*", "white", MUTED, h=0.36, size=NOTE,
     border=MUTED, ls="--")
arrow(ax, (9.15, row1_mid), (9.4, row1_mid))
pill(ax, 9.4, row1_y, 1.0, "z-score", PALE, INK, h=0.36, size=NOTE, border=LINE)

# Elbow from the bottom of "z-score" back to the start of row 2: down,
# left, then an arrow down onto "balancing*". The line runs 0.06 in past the
# corner so it meets the arrow, which starts a little below its start point.
ax.plot([9.9, 9.9, 7.25, 7.25], [2.62, 2.42, 2.42, 2.36], color=MUTED, lw=1.7)
arrow(ax, (7.25, 2.42), (7.25, 2.23))

# Pill row 2: balancing* -> learner, lower edge at y 1.87 (centre y 2.05).
# The learner pill is the one filled green: the model refitted per fold.
row2_y = 1.87
row2_mid = row2_y + 0.36 / 2
pill(ax, 6.6, row2_y, 1.3, "balancing*", "white", MUTED, h=0.36, size=NOTE,
     border=MUTED, ls="--")
arrow(ax, (7.9, row2_mid), (8.15, row2_mid))
pill(ax, 8.15, row2_y, 1.1, "learner", GREEN, "white", h=0.36, size=NOTE)

# Footnote for the two dashed pills, four grey lines from x 6.6.
# The filter note starts with its condition, because the condition holds for
# everything after it: the config setting "filtering" is read only when
# "selecting" is false. With selecting true (the default), step 10 sets
# filtering to "minimal" whatever the config says
# (scripts/steps/10_prepare_modeling_inputs.R, "if (selecting) filtering <-
# 'minimal'"), so robustify and z-score always stay. Only with selecting
# false do "varcor" and "infogain" add a filter, and "false" drops robustify
# and z-score too (the graph becomes a pass-through, po("nop")).
# In the default settings neither filter nor balancing is added; the run's
# step 10 log reads "Final SMOTE decision: none". Continuation lines are
# indented by the width of "* " so they line up under the first word. The
# indent is drawn as an x offset because a browser drops leading spaces in
# SVG text. The longest line is 4.24 in wide; the card leaves 4.6 in (x 6.6
# to 11.2).
footnote_x = 6.6
indent = text_width(fig, "* ", NOTE)
label(ax, footnote_x, 1.6, "* only when selecting is false: filtering varcor",
      size=NOTE, color=MUTED)
label(ax, footnote_x + indent, 1.35, "or infogain adds the filter; filtering: false",
      size=NOTE, color=MUTED)
label(ax, footnote_x + indent, 1.1, "also skips robustify and z-score",
      size=NOTE, color=MUTED)
label(ax, footnote_x, 0.85, "* balancing: only when step 10 turns it on",
      size=NOTE, color=MUTED)


# ---------------------------------------------------------------------------
# Footers: one note under each band
# ---------------------------------------------------------------------------
# Left: external test samples (step 18) go through the same per-sample steps.
# Right: what the green steps never see. "none of this" = cards 4 and 5; the
# footer sits under the band, so it names its subject. Each footer starts at
# the left edge of its band (x 0.45 and 6.2).
label(ax, 0.45, 0.25, "external samples take the same path (step 18)", size=NOTE, color=MUTED)
label(ax, 6.2, 0.25, "none of this sees the held-out samples of its fold", size=NOTE, color=MUTED)


# Write docs/assets/diagrams/table-to-features.svg and the previews.
save(fig, "table-to-features")
