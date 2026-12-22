"""Diagram "engine-160-vs-170": where the computing happens, 1.6.0 against 1.7.0.

What the drawing shows
    Two lanes, one per version, for one taxonomic level as the wrapper
    (scripts/run_multi_tax_levels.R) runs it.
    - Top lane, TabFlux 1.6.0: one Quarto render runs the notebook. Its 19
      code chunks compute while the report is built, in the same process.
      A failure gives only "Child render failed" and leaves no log in the run
      folder; a new report means running the whole notebook again.
    - Bottom lane, TabFlux 1.7.0: two separate processes. (1) The step runner
      (scripts/tabflux_run_level.R) runs the same code as 19 step files and
      saves each step's output under report_parts/ in the run folder.
      (2) Quarto renders the report template, which only shows those parts.
      A failure names its step; after step 03 (which makes the run folder)
      its log stays in the run folder. The report can be rebuilt without
      computing again.
    The two rows of 19 small squares sit one above the other, so the reader
    sees the same 19 pieces of code move out of Quarto into the step runner.

Where it is used
    docs/about/whats-new.md, section "How a run is executed" (Figure 1).

Where the content comes from
    No run data: every label is a fact about the code.
    - 1.7.0: scripts/run_multi_tax_levels.R starts the step runner, then
      "quarto render" only after a complete run; R/tabflux_runner_helpers.R
      (run_level()) saves each step's printed text, figures and log in
      report_parts/<step>/ of the run folder (steps 01-02 are held until
      step 03 has made that folder). On a failure it names the step; if the
      run folder exists by then, it also saves the failed step's log and
      prints its path, report_parts/<step>/output.txt. Step 03 makes the
      folder near its end, so in practice this holds for a failure in step
      04 or later; an earlier failure leaves the console as the only record.
      analysis/tabflux.qmd stops unless TABFLUX_RUN_DIR names a run folder
      with report_parts/.
      The wrapper still stops with "Child render failed", but in 1.7.0 only
      when every step ran and Quarto could not build the report; that is
      the case the rebuild command is for. The drawing shows the message in
      the 1.6.0 lane only, so its 1.7.0 meaning belongs in the caption.
    - 1.6.0: the wrapper ran "quarto render" on the notebook, which had 19 R
      chunks and no cache or freeze settings, and stopped with
      "Child render failed" when the render failed.
    - The rebuild command is the one in the 1.7.0 entry of CHANGELOG.md.
    Nothing here changes after a re-run of the demo configs.

How to redraw it
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/engine-160-vs-170.py
    Writes docs/assets/diagrams/engine-160-vs-170.svg, plus PNG previews in
    the system temp folder (tabflux_diagrams/), see tf_style.py.

Colours (the shared colour code of tf_style.py)
    TEAL   the step runner, and the "1.7.0" lane label
    EARTH  Quarto ("brown" in the caption)
    RED    the 1.6.0 failure note
    MUTED  the "1.6.0" lane label and secondary text
    PALE / LINE  the neutral report_parts/ box

Layout
    Canvas 12.0 x 5.3 inches. All positions are in inches from the lower-left
    corner of the canvas. Box A1 (top lane) spans exactly the width of boxes
    B1 + B2 + B3 (bottom lane), from x 1.9 to x 10.2, and the two "report"
    boxes (A2, B4) sit one above the other at the right margin.
    The bottom-lane boxes are 1.35 in high, the top-lane boxes 1.2 in:
    report_parts/ (B2) holds four lines, which need the extra height to keep
    0.27 in between lines and 0.15 in of room inside the border.
"""

import sys
from pathlib import Path

# Let Python find tf_style.py, which sits in the same folder as this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tf_style import (canvas, title_block, box, label, arrow, save, Rectangle,
                      INK, MUTED, TEAL, LIGHT_TEAL, EARTH, LIGHT_EARTH,
                      PALE, LINE, RED, HEADING, BODY, NOTE)


# ---------------------------------------------------------------------------
# Shared pieces
# ---------------------------------------------------------------------------

# The strip of 19 small squares: one square per piece of analysis code
# (a notebook chunk in 1.6.0, a step file in 1.7.0). The same strip is drawn
# in both lanes, at the same x, so the two rows line up.
N_PIECES = 19        # scripts/steps/ holds 19 step files; the 1.6.0 notebook had 19 R chunks
SQUARE = 0.14        # side of one square, in inches
SQUARE_STEP = 0.17   # distance from one square's left edge to the next


def strip_of_pieces(ax, x, y, border):
    """Draw the 19 squares in a row, the first one's lower-left corner at (x, y).

    Takes the drawing area, the start point and the border colour (EARTH in
    the 1.6.0 lane, TEAL in the 1.7.0 lane). The squares are filled white, so
    only the border colour tells which program runs the code.
    """
    for i in range(N_PIECES):
        square_x = x + i * SQUARE_STEP
        ax.add_patch(Rectangle((square_x, y), SQUARE, SQUARE,
                               facecolor="white", edgecolor=border, linewidth=1.1))


def report_box(ax, x, y, height):
    """The finished HTML report: a white box with an EARTH border.

    (x, y) is the lower-left corner; the box is 1.1 in wide and as high as
    the other boxes of its lane (height). "report" (bold) and "(HTML)" are
    centred in it, one above the other. Used at the end of both lanes.
    """
    width = 1.1
    box(ax, x, y, width, height, "white", EARTH)
    centre_x = x + width / 2
    centre_y = y + height / 2
    label(ax, centre_x, centre_y + 0.13, "report", size=BODY, weight="bold", ha="center")
    label(ax, centre_x, centre_y - 0.15, "(HTML)", size=NOTE, ha="center")


# ---------------------------------------------------------------------------
# Canvas, title and subtitle
# ---------------------------------------------------------------------------
HEIGHT = 5.3
fig, ax = canvas(12.0, HEIGHT)
# Title at y 4.95, subtitle at y 4.58 (title_block places them).
title_block(ax, HEIGHT, "Same analysis, new engine",
            "One taxonomic level as the wrapper runs it; the wrapper command is the same")

# Bottom edge, height and vertical middle of the boxes in each lane. The
# arrows between boxes run along the middle line of their lane.
LANE1_BOTTOM = 2.85
LANE1_HEIGHT = 1.2
LANE1_MIDDLE = LANE1_BOTTOM + LANE1_HEIGHT / 2    # 3.45
LANE2_BOTTOM = 0.95
LANE2_HEIGHT = 1.35
LANE2_MIDDLE = LANE2_BOTTOM + LANE2_HEIGHT / 2    # 1.625


# ---------------------------------------------------------------------------
# Lane labels, at the left margin (x 0.45)
# The version number names the lane; the two small lines under it say how
# many processes run one taxonomic level in that version.
# ---------------------------------------------------------------------------
# 1.6.0 lane (top): grey, as "TabFlux 1.6.0" is in every version figure.
label(ax, 0.45, 3.65, "1.6.0", size=HEADING, weight="bold", color=MUTED)
label(ax, 0.45, 3.35, "one Quarto", size=NOTE, color=MUTED)
label(ax, 0.45, 3.08, "render", size=NOTE, color=MUTED)

# 1.7.0 lane (bottom): teal, the colour of the step runner and of "TabFlux 1.7.0".
label(ax, 0.45, 1.83, "1.7.0", size=HEADING, weight="bold", color=TEAL)
label(ax, 0.45, 1.53, "two child", size=NOTE, color=MUTED)
label(ax, 0.45, 1.26, "processes", size=NOTE, color=MUTED)


# ---------------------------------------------------------------------------
# A. Lane 1, TabFlux 1.6.0 (y 2.85 to 4.05)
# ---------------------------------------------------------------------------

# A1. The one Quarto render (brown): it runs the notebook, and the notebook's
# 19 chunks compute while Quarto builds the report.
box(ax, 1.9, LANE1_BOTTOM, 8.3, LANE1_HEIGHT, LIGHT_EARTH, EARTH)
label(ax, 2.1, 3.8, "quarto render analysis/tabflux.qmd", size=BODY, weight="bold", color=EARTH)
label(ax, 2.1, 3.5, "the notebook: its 19 chunks compute while the report is built",
      size=NOTE, color=INK)
strip_of_pieces(ax, 2.1, LANE1_BOTTOM + 0.13, border=EARTH)    # y 2.98

# A2. The render ends in the HTML report.
arrow(ax, (10.2, LANE1_MIDDLE), (10.45, LANE1_MIDDLE), color=EARTH)
report_box(ax, 10.45, LANE1_BOTTOM, LANE1_HEIGHT)

# What a failure meant in 1.6.0 (red): the wrapper only reported
# "Child render failed", nothing was kept in the run folder, and a new report
# meant running the whole notebook again (it had no cache or freeze settings).
label(ax, 1.9, 2.6,
      "a failure: “Child render failed”, no log in the run folder; "
      "a new report runs the notebook again",
      size=NOTE, color=RED)


# ---------------------------------------------------------------------------
# B. Lane 2, TabFlux 1.7.0 (y 0.95 to 2.30)
# Inside every box: the bold heading 0.25 in below the top edge (y 2.05),
# the lines under it every 0.27 in (y 1.77, 1.50, 1.23).
# ---------------------------------------------------------------------------

# B1. Child process 1, the step runner (teal): it runs the same code, now as
# 19 step files, and this is where the computing happens in 1.7.0. The line
# "the 19 step files compute" mirrors the lane-1 line ("its 19 chunks
# compute") and labels the teal squares under it. Its strip sits directly
# under the strip of lane 1.
# The number and the name are joined by two no-break spaces (\u00a0): a
# browser shows two ordinary spaces in an SVG as one.
box(ax, 1.9, LANE2_BOTTOM, 3.55, LANE2_HEIGHT, LIGHT_TEAL, TEAL)
label(ax, 2.1, 2.05, "1\u00a0\u00a0step runner", size=BODY, weight="bold", color=TEAL)
label(ax, 2.1, 1.77, "scripts/tabflux_run_level.R", size=NOTE, color=INK)
# y 1.49, not 1.50 as in B2 and B3: the underscores and the slash of the path
# line above reach lower than ordinary letters, and at 1.50 the two lines
# would be 0.075 in apart, under the 0.08 in minimum between texts. The
# 0.01 in step is too small to see next to the other boxes' lines.
label(ax, 2.1, 1.49, "the 19 step files compute", size=NOTE, color=INK)
strip_of_pieces(ax, 2.1, LANE2_BOTTOM + 0.13, border=TEAL)    # y 1.08

# B2. What the step runner saves (neutral grey box): each step's printed
# text and figures, in report_parts/ inside the run folder. Per step that is
# fig_NN.png (the figures), output.rds (the printed text and the figures'
# file names, in order, for the report) and output.txt (the readable log).
# The steps' R objects (data, fitted models) are not saved there.
arrow(ax, (5.45, LANE2_MIDDLE), (5.7, LANE2_MIDDLE), color=TEAL)
box(ax, 5.7, LANE2_BOTTOM, 2.05, LANE2_HEIGHT, PALE, LINE)
label(ax, 5.85, 2.05, "report_parts/", size=BODY, weight="bold")
label(ax, 5.85, 1.77, "each step’s text", size=NOTE)
label(ax, 5.85, 1.50, "and figures", size=NOTE)
label(ax, 5.85, 1.23, "in the run folder", size=NOTE, color=MUTED)

# B3. Child process 2, Quarto (brown): it renders the report template, which
# reads report_parts/ and computes nothing.
arrow(ax, (7.75, LANE2_MIDDLE), (8.0, LANE2_MIDDLE), color=MUTED)
box(ax, 8.0, LANE2_BOTTOM, 2.2, LANE2_HEIGHT, LIGHT_EARTH, EARTH)
label(ax, 8.15, 2.05, "2\u00a0\u00a0quarto render", size=BODY, weight="bold", color=EARTH)
label(ax, 8.15, 1.77, "shows the parts,", size=NOTE)
label(ax, 8.15, 1.50, "computes nothing", size=NOTE)

# B4. The same HTML report as in 1.6.0, directly under A2.
arrow(ax, (10.2, LANE2_MIDDLE), (10.45, LANE2_MIDDLE), color=EARTH)
report_box(ax, 10.45, LANE2_BOTTOM, LANE2_HEIGHT)

# What changes for failures and rebuilding in 1.7.0.
# First line (teal, the step runner's colour): on a failure the step runner
# names the step. Its log is kept in report_parts/<step>/output.txt only once
# the run folder exists, and step 03 makes that folder near its end. So the
# line says "after step 03": a failure in step 01 or 02 (finding the project
# folder, reading the config, loading packages), or in step 03 before the
# folder is made, leaves the console as the only record.
label(ax, 1.9, 0.70,
      "a failure names its step; after step 03, its log stays in report_parts/<step>/output.txt",
      size=NOTE, color=TEAL)
# Second line: the command that rebuilds the report from a finished run
# folder without computing again (the wrapper sets TABFLUX_RUN_DIR itself;
# by hand it is the full path of the run folder). The line says
# "<full path>", as run-organisation does: the command is typed from the
# repository root, but the template reads TABFLUX_RUN_DIR from analysis/
# (where Quarto starts R), so a relative path or a bare folder name is not
# found there and the render stops with "No report_parts/ folder".
label(ax, 1.9, 0.41,
      "rebuild without computing: TABFLUX_RUN_DIR=<full path> quarto render analysis/tabflux.qmd",
      size=NOTE, color=INK)


# ---------------------------------------------------------------------------
# Write the SVG and the previews.
# ---------------------------------------------------------------------------
save(fig, "engine-160-vs-170")
