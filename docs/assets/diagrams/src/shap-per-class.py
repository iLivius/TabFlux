# shap-per-class: what the two SHAP figures of the report summarise.
#
# What the drawing shows
#   Top: the four things that happen when the importance step (step 19)
#   explains the final model with SHAP: the final model of the best learner,
#   the samples it explains, the iml Shapley calculation for one sample, and
#   the table this writes (metrics/shap_values.csv: one phi per sample, taxon
#   and class). phi is the SHAP value: how far a taxon moved this sample's
#   probability of a class from the model's average prediction. The report's
#   axis labels call it "Shapley value" (importance_shap) and "SHAP value"
#   (importance_by_class); the definition line says "phi (SHAP value)", so a
#   reader can match the drawing to the report.
#   Bottom left: the global ranking (mean |phi|), as in the report's figure
#   importance_shap (named in the panel).
#   Bottom right: one taxon and one class, one point per explained sample,
#   and the two numbers the report's figure importance_by_class draws from
#   them: strength (mean |phi|, the bar length) and direction (Spearman
#   correlation of the taxon's value and phi, the bar colour). Under the
#   numbers, one bar drawn the way that figure draws this taxon: same length
#   scale as the global bars, in the report's own colour for its direction.
#
# Where it is used
#   docs/workflow/importance.md, section "SHAP", after the paragraph that
#   defines a SHAP value.
#
# Where the numbers come from
#   The amplicon demo (MetaFlux 16S run of BioProject PRJNA562911, genus
#   level), run with config_metaflux_demo.yaml. Its run folder is
#   <date>_TabFlux_metaflux_demo_target_health_tax_genus_saved_learners/.
#   - best learner and its score: the step 14 log line ">>> Best model by
#     balanced accuracy: ..." (also metrics/benchmark_metrics.csv, column
#     "balanced accuracy");
#   - number of taxa: the rows of metrics/shap_importance.csv;
#   - bar values: metrics/shap_importance.csv;
#   - scatter points: metrics/shap_values.csv;
#   - strength, signed mean and direction: metrics/shap_class_contributions.csv.
#   The values are typed in below as plain Python numbers (blocks "Run
#   values"), each with the file and the rows they were read from, so they
#   can be read again and typed in after a new run.
#   Plain settings (not results): 30 explained samples (shap_max_rows and
#   tabpfn_shap_max_rows, both 30 in this config; for TabPFN the smaller one
#   applies), 25 draws per taxon (tabpfn_shap_sample_size), 144 training
#   samples (the demo's input table), 2 classes, and the log10 scale of the
#   scatter (preprocessing.normalization "tss_log", pseudocount 1e-6).
#
# How to redraw
#   From the repository root:
#       python3 -I -B docs/assets/diagrams/src/shap-per-class.py
#   This writes docs/assets/diagrams/shap-per-class.svg and PNG previews in
#   the system temp folder (see tf_style.py). Look at the previews before
#   keeping the drawing: after a new run, taxon names and numbers change
#   length, and no text may touch another text, a border or an arrow.
#   The script stops with an error message (assert) if the typed-in run
#   values disagree with each other or a point falls outside the scatter.

import sys
from pathlib import Path

# Make the shared style module (tf_style.py, in this folder) importable.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tf_style import (canvas, title_block, box, label, arrow, text_width, save,
                      Rectangle,
                      INK, MUTED, PALE, LINE, VIOLET, LIGHT_VIOLET,
                      BODY, NOTE)


# ---------------------------------------------------------------------------
# Settings (plain numbers, not run results)
# ---------------------------------------------------------------------------
# These come from config_metaflux_demo.yaml and the demo's input table; they
# stay the same from run to run.
N_TRAINING = 144     # training samples in the amplicon demo
# Samples explained. Step 19 first draws at most importance.shap_max_rows
# training samples (for any learner), then, for TabPFN only, at most
# importance.tabpfn_shap_max_rows of those: both are 30 in this config, and
# for TabPFN the smaller one applies.
N_EXPLAINED = 30
N_DRAWS = 25         # draws per taxon and sample: tabpfn_shap_sample_size
N_CLASSES = 2        # the target "health" has two classes: Diseased, Healthy
# The value the model saw for a taxon is log10(relative abundance + 1e-6)
# (config_metaflux_demo.yaml: preprocessing.normalization "tss_log",
# preprocessing.pseudocount 1e-6). A taxon with no reads in a sample
# therefore shows as log10(0 + 1e-6) = -6 in the scatter.
ABSENT_VALUE = -6.0


# ---------------------------------------------------------------------------
# Run values: the final model and its taxa
# ---------------------------------------------------------------------------
# Best learner and its balanced accuracy over the outer folds.
# Read from: the step 14 log line ">>> Best model by balanced accuracy:
# TabPFN (0.799)", or metrics/benchmark_metrics.csv: the learner with the
# highest "balanced accuracy", and with equal values the lower "logloss".
# In the run of 2026-12-14 TabPFN and the random forest both have 0.7986;
# TabPFN has the lower log-loss (0.4323 against 0.4614), so it is the best
# learner, and its final model is the one step 19 explains.
BEST_LEARNER = "TabPFN"
BEST_SCORE = 0.7986
# Number of taxa the final model uses.
# Read from: metrics/shap_importance.csv, number of rows (one per taxon).
N_TAXA = 100

# Numbers that follow from the ones above, so they never disagree with them.
# iml builds 2 made-up rows per draw and taxon (one with the taxon's true
# value, one with a value from another sample) and predicts them all at once.
N_MADE_UP_ROWS = 2 * N_DRAWS * N_TAXA                 # 2 x 25 x 100 = 5,000
# shap_values.csv holds one phi per explained sample, taxon and class.
N_SHAP_ROWS = N_EXPLAINED * N_TAXA * N_CLASSES        # 30 x 100 x 2 = 6,000


# ---------------------------------------------------------------------------
# Run values: the global ranking (bottom left)
# ---------------------------------------------------------------------------
# The four taxa with the largest mean |phi|, largest first.
# Read from: metrics/shap_importance.csv, the first four rows (the file is
# sorted by mean_abs_phi, largest first): columns feature and mean_abs_phi,
# rounded to 5 decimals. The drawing writes them with 3; typing only 4 would
# round twice and can change the last digit (0.027458 -> 0.0275 -> 0.028,
# where the report prints 0.027).
TOP_TAXA = [
    ("Stenotrophomonas", 0.04322),
    ("Taibaiella", 0.03209),
    ("Variovorax", 0.02909),
    ("Pseudorhodoferax", 0.02746),
]


# ---------------------------------------------------------------------------
# Run values: one taxon and one class (bottom right)
# ---------------------------------------------------------------------------
# The taxon at the top of the global ranking (checked below), and the
# positive class (dataset.positive_class in config_metaflux_demo.yaml, also
# the log line "Positive class: Diseased"): for a two-class target it is the
# only panel the report's figure importance_by_class draws.
SCATTER_TAXON = "Stenotrophomonas"
SCATTER_CLASS = "Diseased"
# One point per explained sample: (value the model saw, phi).
# value_model is log10(relative abundance + 1e-6), see ABSENT_VALUE above,
# so a taxon absent from a sample would show as -6. In the run of
# 2026-12-14 Stenotrophomonas has reads in all 30 explained samples, so no
# point sits at -6 and the "absent" label below is not drawn.
# Read from: metrics/shap_values.csv, the rows with feature =
# "Stenotrophomonas" and class = "Diseased" (30 rows): columns value_model
# (3 decimals) and phi (4 decimals), sorted by value_model.
SCATTER_POINTS = [
    (-3.161, 0.0856), (-2.944, 0.0605), (-2.743, 0.0605),
    (-2.665, 0.0337), (-2.246, 0.0289), (-2.035, 0.0651),
    (-2.017, 0.0503), (-1.961, 0.0260), (-1.955, 0.0223),
    (-1.945, 0.0321), (-1.914, 0.0732), (-1.888, 0.0358),
    (-1.876, 0.0303), (-1.797, 0.0424), (-1.757, -0.0042),
    (-1.752, 0.0529), (-1.745, 0.0436), (-1.560, 0.0034),
    (-1.500, 0.0569), (-1.447, -0.0305), (-1.382, 0.0209),
    (-1.375, -0.0780), (-1.304, -0.0085), (-1.299, -0.0319),
    (-1.262, -0.0435), (-1.243, -0.0465), (-1.208, -0.0189),
    (-0.752, -0.0506), (-0.708, -0.0831), (-0.704, -0.0765),
]
# Strength and direction for the same taxon and class.
# Read from: metrics/shap_class_contributions.csv, the row with
# feature = "Stenotrophomonas" and class = "Diseased": columns mean_abs_phi,
# mean_phi and direction_rho (rounded to 5 decimals, 4 for rho, for the
# reason given at TOP_TAXA) and direction (as text).
STRENGTH = 0.04322       # mean |phi|
SIGNED_MEAN = 0.01174    # mean phi, with its sign
DIRECTION_RHO = -0.8087  # Spearman correlation of value_model and phi
DIRECTION_LABEL = "more of it: lower P(class)"

# Safety checks for a redraw. Each one stops the script with a message
# instead of drawing a wrong picture without warning.
# 1. The list must hold one point per explained sample, or a row was lost
#    while typing the values in.
assert len(SCATTER_POINTS) == N_EXPLAINED, "SCATTER_POINTS needs one point per explained sample"
# 2. The scatter shows the taxon at the top of the global ranking, and its
#    strength is the length of the first global bar. With two classes this
#    must hold: a sample's two class probabilities add up to 1, so whatever
#    a taxon adds to one class it takes from the other, the phi of the two
#    classes mirror each other, and the mean |phi| of one class equals the
#    global mean |phi| over both classes (run values: 0.0432 for both).
assert SCATTER_TAXON == TOP_TAXA[0][0], "SCATTER_TAXON must be the first taxon of TOP_TAXA"
assert round(STRENGTH, 3) == round(TOP_TAXA[0][1], 3), \
    "STRENGTH must equal the first value of TOP_TAXA (two classes: per-class = global mean |phi|)"
# 3. Every point must lie inside the scatter's axis limits, or matplotlib
#    would cut it off without a message. If this fails after a new run,
#    widen SCATTER_X_LIMITS or SCATTER_Y_LIMITS (and check the previews).
#    The x ticks (SCATTER_X_TICKS) are whole log10 steps inside the x limits;
#    with a point at -6 (a sample without the taxon) the limits must reach
#    -6.4 and the ticks -6.
SCATTER_X_LIMITS = (-3.4, -0.4)     # value the model saw (log10)
SCATTER_X_TICKS = [-3, -2, -1]
SCATTER_Y_LIMITS = (-0.11, 0.11)    # phi
for value, phi in SCATTER_POINTS:
    x_inside = SCATTER_X_LIMITS[0] <= value <= SCATTER_X_LIMITS[1]
    y_inside = SCATTER_Y_LIMITS[0] <= phi <= SCATTER_Y_LIMITS[1]
    assert x_inside and y_inside, f"point ({value}, {phi}) lies outside the scatter's axis limits"

# The colours the report gives each direction label
# (R/tabflux_figure_helpers.R, shap_direction_colours; grey60 is #999999).
# They are not part of the documentation palette: the drawing uses the one
# for DIRECTION_LABEL once, as the fill of the sample bar at the bottom right
# (the bar importance_by_class draws for this taxon). The label text itself
# stays dark, so the report's colour appears only on that bar.
REPORT_DIRECTION_COLOURS = {
    "more of it: higher P(class)": "#1f78b4",
    "more of it: lower P(class)": "#e31a1c",
    "no variation": "#999999",
}


def with_minus(text):
    """Swap the keyboard hyphen for a real minus sign (U+2212) in a number."""
    return text.replace("-", "−")


# ---------------------------------------------------------------------------
# Canvas, title and subtitle
# ---------------------------------------------------------------------------
HEIGHT = 7.4
fig, ax = canvas(12.0, HEIGHT)
title_block(ax, HEIGHT, "What the two SHAP figures summarise",
            f"Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0: final {BEST_LEARNER} model, "
            f"{N_EXPLAINED} explained samples, {N_TAXA} taxa")


# ---------------------------------------------------------------------------
# Top flow: boxes B1-B4, from the final model to shap_values.csv
# ---------------------------------------------------------------------------
# Four boxes side by side at y 4.7-6.3, with a short arrow in each 0.17 in
# gap. Each box is drawn by draw_flow_box() below: the box, then its lines of
# text from the top down.
FLOW_Y = 4.7         # bottom of the four boxes
FLOW_H = 1.6         # their height
FLOW_TOP = FLOW_Y + FLOW_H
# Distance of each text line below the box top: heading first, then the
# other lines about 0.26 in apart.
LINE_OFFSETS = [0.28, 0.56, 0.82, 1.08, 1.34]


def draw_flow_box(x, w, fill, border, lines):
    """One box of the top flow, with its text.

    x and w are the box's left edge and width in inches. lines is a list of
    (text, colour, weight) from the top down: the first one is the box
    heading. Text starts 0.15 in inside the left border.
    """
    box(ax, x, FLOW_Y, w, FLOW_H, fill, border)
    for (text, colour, weight), offset in zip(lines, LINE_OFFSETS):
        label(ax, x + 0.15, FLOW_TOP - offset, text, size=BODY, color=colour, weight=weight)


# B1, violet: the final model is fitted once on all training samples, so it
# carries the violet of "the final model" (see the colour code in tf_style.py).
# The last two lines name the score: step 14 picks the best learner by its
# balanced accuracy over the outer folds.
draw_flow_box(0.45, 2.5, LIGHT_VIOLET, VIOLET, [
    ("Final model", VIOLET, "bold"),
    ("of the best learner:", INK, "regular"),
    (f"{BEST_LEARNER}, {N_TAXA} taxa", INK, "regular"),
    ("balanced accuracy", MUTED, "regular"),
    (f"{BEST_SCORE:.3f} over the folds", MUTED, "regular"),
])
# B2: which samples are explained: a random subset of the training samples,
# as many as shap_max_rows and tabpfn_shap_max_rows allow (both 30 in this
# config; for TabPFN the smaller one applies). The box names only the TabPFN
# setting, the one that limits a TabPFN model.
draw_flow_box(3.12, 2.6, PALE, LINE, [
    ("Samples explained", INK, "bold"),
    (f"{N_EXPLAINED} of {N_TRAINING} training", INK, "regular"),
    ("samples, at random", INK, "regular"),
    ("tabpfn_shap_max_rows", MUTED, "regular"),
])
# B3: the work done for each explained sample. iml's Shapley method makes
# 2 x draws x taxa made-up rows and predicts them in one call to the model;
# its random numbers start from the run seed + 400 + the sample's row id.
draw_flow_box(5.89, 3.2, PALE, LINE, [
    ("Per sample: iml Shapley", INK, "bold"),
    (f"2 × {N_DRAWS} draws × {N_TAXA} taxa", INK, "regular"),
    (f"= {N_MADE_UP_ROWS:,} made-up rows,", INK, "regular"),
    ("all in one model call", INK, "regular"),
    ("seed + 400 + row id", MUTED, "regular"),
])
# B4: the table the step writes, which both report figures read.
draw_flow_box(9.26, 2.29, PALE, LINE, [
    ("shap_values.csv", INK, "bold"),
    ("phi per sample,", INK, "regular"),
    ("taxon and class:", INK, "regular"),
    (f"{N_SHAP_ROWS:,} rows", INK, "regular"),
    (f"({N_EXPLAINED} × {N_TAXA} × {N_CLASSES})", MUTED, "regular"),
])
# Arrows in the three gaps between the boxes, at mid-height of the boxes.
for gap_start in [2.95, 5.72, 9.09]:
    arrow(ax, (gap_start, 5.5), (gap_start + 0.17, 5.5))


# ---------------------------------------------------------------------------
# Definition line, between the top flow and the two bottom panels
# ---------------------------------------------------------------------------
# "SHAP value" is the name the report's figures use for phi, so the reader
# can match the drawing to the report.
label(ax, 0.45, 4.42,
      "phi (SHAP value): how far a taxon moved this sample’s probability of "
      "the class from the model’s average prediction",
      size=NOTE, color=MUTED)


# ---------------------------------------------------------------------------
# Bottom left: the global ranking (the report's figure importance_shap)
# ---------------------------------------------------------------------------
box(ax, 0.45, 0.35, 4.6, 3.75, PALE, LINE)
label(ax, 0.65, 3.82, "Global ranking", size=BODY, weight="bold")
label(ax, 0.65, 3.53, "mean |phi| over samples and classes", size=NOTE, color=MUTED)

# One horizontal violet bar per taxon: the bar starts at x 2.5 and is
# 32 in long per unit of mean |phi| (0.05 -> 1.6 in). The taxon name sits
# right-aligned just left of the bar, the value just right of the bar end.
BAR_START = 2.5
INCHES_PER_UNIT = 32
BAR_H = 0.3
bar_rows_y = [3.05, 2.6, 2.15, 1.7]   # centre of each bar, top to bottom
for (taxon, value), y in zip(TOP_TAXA, bar_rows_y):
    bar_length = value * INCHES_PER_UNIT
    ax.add_patch(Rectangle((BAR_START, y - BAR_H / 2), bar_length, BAR_H,
                           facecolor=VIOLET, edgecolor="none"))
    label(ax, BAR_START - 0.1, y, taxon, size=NOTE, ha="right", style="italic")
    label(ax, BAR_START + bar_length + 0.08, y, f"{value:.3f}", size=NOTE)
# The other taxa of the model are not drawn.
n_not_drawn = N_TAXA - len(TOP_TAXA)
label(ax, BAR_START, 1.3, f"… {n_not_drawn} more", size=NOTE, color=MUTED)
# Name the report figure this panel stands for, in the free space at the
# bottom of the panel, left-aligned with the panel heading.
label(ax, 0.65, 0.75, "report figure importance_shap", size=NOTE, color=MUTED)


# ---------------------------------------------------------------------------
# Bottom right: one taxon and one class (the report's figure importance_by_class)
# ---------------------------------------------------------------------------
box(ax, 5.3, 0.35, 6.25, 3.75, PALE, LINE)
label(ax, 5.5, 3.82, "Per class: strength and direction", size=BODY, weight="bold")
# Second line: the genus name in italics, then the rest of the sentence in
# upright text. The second piece starts after the measured width of the name
# plus one space. The space is measured, not typed at the start of the second
# piece, because browsers drop a leading space in SVG text.
label(ax, 5.5, 3.53, SCATTER_TAXON, size=NOTE, color=MUTED, style="italic")
taxon_and_space_width = text_width(fig, SCATTER_TAXON + " ", NOTE, style="italic")
label(ax, 5.5 + taxon_and_space_width, 3.53,
      f"and the class {SCATTER_CLASS}, {N_EXPLAINED} samples", size=NOTE, color=MUTED)

# The scatter plot is a small separate plotting area (inset axes) placed on
# the canvas. add_axes() takes its position as fractions of the canvas:
# [left, bottom, width, height] / canvas size. In inches it spans
# x 6.25-8.45 and y 1.1-3.2. Its left edge sits 0.95 in inside the panel so
# the y tick labels and the "phi" label stay inside the panel border; its
# bottom sits 0.75 in above the panel bottom to leave room for the x tick
# labels and the x label.
INSET_LEFT, INSET_BOTTOM, INSET_W, INSET_H = 6.25, 1.1, 2.2, 2.1
inset = fig.add_axes([INSET_LEFT / 12.0, INSET_BOTTOM / HEIGHT,
                      INSET_W / 12.0, INSET_H / HEIGHT])
inset.set_facecolor("white")
# Axis limits: set with the safety checks near the top of the script, which
# stop the script if a point falls outside them.
inset.set_xlim(*SCATTER_X_LIMITS)
inset.set_ylim(*SCATTER_Y_LIMITS)
# Tick labels are typed in, so they carry a real minus sign.
inset.set_xticks(SCATTER_X_TICKS)
inset.set_xticklabels([with_minus(str(t)) for t in SCATTER_X_TICKS])
inset.set_yticks([-0.1, 0, 0.1])
inset.set_yticklabels([with_minus("-0.1"), "0", "0.1"])
inset.tick_params(labelsize=NOTE, colors=MUTED)
# x axis: the value the model saw, log10(relative abundance + 1e-6) in this
# config (see ABSENT_VALUE near the top of the script).
inset.set_xlabel("log10 relative abundance", fontsize=NOTE, color=MUTED)
inset.set_ylabel("phi", fontsize=NOTE, color=MUTED)
# Only the left and bottom axis lines, in the secondary grey.
inset.spines["top"].set_visible(False)
inset.spines["right"].set_visible(False)
inset.spines["left"].set_color(MUTED)
inset.spines["bottom"].set_color(MUTED)
# Dashed line at phi = 0: above it the taxon raised this sample's
# probability of the class, below it lowered it.
inset.axhline(0, color=LINE, linestyle="--", linewidth=1.2, zorder=1)
# The points: one per explained sample.
point_x = [value for value, phi in SCATTER_POINTS]
point_y = [phi for value, phi in SCATTER_POINTS]
inset.scatter(point_x, point_y, s=25, color=INK, zorder=2)
# The stack of points at ABSENT_VALUE (-6) are the samples without the
# taxon. The label sits just right of the top point of that stack (centred
# above it, it would cross the y axis line); its height is read from the
# points, so it follows them after a new run. If no explained sample lacks
# the taxon, there is no stack and no label.
absent_phis = [phi for value, phi in SCATTER_POINTS if value == ABSENT_VALUE]
if absent_phis:
    inset.text(ABSENT_VALUE + 0.25, max(absent_phis), "absent",
               fontsize=NOTE, color=MUTED, ha="left", va="center")

# Text column right of the scatter: the two numbers the report's
# importance_by_class figure draws for this taxon and class. The first line
# names that figure. Lines 0.27 in apart from y 3.15 down; grey lines say
# what each number becomes in the figure. The signed mean phi is in the
# table (shap_class_contributions.csv) but not drawn by the report, which
# the grey line under it says.
column_lines = [
    ("in importance_by_class:", MUTED, "regular"),
    ("strength (bar length)", MUTED, "regular"),
    (f"mean |phi| = {STRENGTH:.3f}", INK, "bold"),
    (with_minus(f"signed mean phi = {SIGNED_MEAN:+.3f}"), INK, "regular"),
    ("(table only; they cancel)", MUTED, "regular"),
    ("direction (bar colour)", MUTED, "regular"),
    ("Spearman rho(value, phi)", INK, "regular"),
    (with_minus(f"= {DIRECTION_RHO:.2f}"), INK, "bold"),
    (DIRECTION_LABEL, INK, "regular"),
]
COLUMN_X = 8.75
column_y = 3.15
for text, colour, weight in column_lines:
    label(ax, COLUMN_X, column_y, text, size=NOTE, color=colour, weight=weight)
    column_y -= 0.27

# Sample bar under the column: the bar importance_by_class draws for this
# taxon and class. Its length is the strength, on the same scale as the
# global bars on the left (INCHES_PER_UNIT), and its fill is the report's own
# colour for DIRECTION_LABEL (the only place that colour appears). Centre at
# y 0.62: about 0.1 in below the last text line and above the panel bottom.
sample_bar_length = STRENGTH * INCHES_PER_UNIT
ax.add_patch(Rectangle((COLUMN_X, 0.62 - BAR_H / 2), sample_bar_length, BAR_H,
                       facecolor=REPORT_DIRECTION_COLOURS[DIRECTION_LABEL],
                       edgecolor="none"))


# ---------------------------------------------------------------------------
# Write the SVG and the previews
# ---------------------------------------------------------------------------
save(fig, "shap-per-class")
