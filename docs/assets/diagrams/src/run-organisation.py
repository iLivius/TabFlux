"""Diagram "run-organisation": how one TabFlux run is organised.

What the drawing shows
    One run of the wrapper (scripts/run_multi_tax_levels.R), seen for one
    taxonomic level. For each level the wrapper writes a one-level config and
    starts two child processes, one after the other:
      1. the child run (scripts/tabflux_run_level.R) computes: it runs the
         19 step files in one R process and saves what each step printed and
         drew under report_parts/<step>/ in the run folder;
      2. the child render (quarto render on a copy of analysis/tabflux.qmd)
         computes nothing: it only lays out those saved parts as the HTML
         report, and it starts only when all 19 steps ran.
    Two red boxes say what each failure message ("Child run failed",
    "Child render failed") leaves on disk. After the last level the wrapper
    writes the multi-level folder.
    Colours (the shared code of tf_style.py): blue = the wrapper, teal = the
    step runner, brown (EARTH) = Quarto, red = a failure.

Where it is used
    docs/workflow/structure.md, section "How a run flows", above the numbered
    list. Troubleshooting, "Step by step", and the output reference link to it.

Where the content comes from
    No run numbers: every name in the drawing is a pattern (<date>, <id>,
    <level> ...), taken from the code:
      - scripts/run_multi_tax_levels.R: the loop over dataset.tax_level, the
        one run date, the one-level config in a temporary folder, the
        run-folder and report names, the two child processes (the render
        works on a private copy of the template), the two failure messages,
        the move of the report to output.dir, and the multi-level folder
        with its manifest;
      - R/tabflux_runner_helpers.R: run_level() runs the steps in one R
        process; save_step_output() writes output.txt and output.rds;
        figures are saved as fig_01.png, fig_02.png ...; a failed step's log
        stays in report_parts/<step>/output.txt once step 03 has made the
        run folder;
      - analysis/tabflux.qmd: the report template stops without
        TABFLUX_RUN_DIR or report_parts/, and computes nothing.
    So the drawing only needs redrawing when one of these names changes.

How to redraw
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/run-organisation.py
    This writes docs/assets/diagrams/run-organisation.svg and PNG previews in
    the system temp folder (see tf_style.py).
"""

import sys
from pathlib import Path

# Make the shared style module (tf_style.py, in this same folder) importable.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tf_style import (canvas, title_block, box, label, arrow, text_width, save,
                      Rectangle,
                      INK, MUTED, PALE, LINE, RED,
                      BLUE, LIGHT_BLUE, TEAL, LIGHT_TEAL, EARTH, LIGHT_EARTH,
                      HEADING, BODY, NOTE)

# All positions below are in inches on the canvas, measured from the
# lower-left corner. box(ax, x, y, w, h, ...) takes the lower-left corner,
# the width and the height. label(ax, x, y, text, ...) places a text with its
# left edge (or its centre, with ha="center") at x and its vertical middle at y.
# Layout: a left column (x 0.6-3.2), a middle column (x 3.45-7.65) and a
# right column (x 7.85-11.45). The loop frame (B) runs from x 0.45 to 11.55.
# The left column sits 0.15 in inside it and the right column 0.10 in, so no
# box border runs on top of the frame. The right column is the wider of the
# two outer columns because its longest line, the quarto command in F7, needs
# the room. All texts of the right column start at x 8.0.
HEIGHT = 8.4
fig, ax = canvas(12.0, HEIGHT)

# Wide gap between two names on one line, and after the "1" and "2" of the
# two child processes. A browser shows several normal spaces in an SVG text as
# one space, so the gap is made of no-break spaces (U+00A0), which it keeps.
# They are as wide as normal spaces.
GAP2 = "\u00a0" * 2
GAP3 = "\u00a0" * 3

# ── Title and subtitle ────────────────────────────────────────────────────────
title_block(ax, HEIGHT,
            "One run, one taxonomic level at a time",
            "For each level the wrapper starts two child processes: "
            "one computes, the other builds the report")

# ── A. Wrapper bar (blue) ─────────────────────────────────────────────────────
# The command the user types. It reads config.yaml once and fixes one run
# date (output.run_date, or today), so every level's folder gets the same
# date prefix even if the run crosses midnight.
box(ax, 0.45, 6.75, 11.1, 0.6, LIGHT_BLUE, BLUE)
label(ax, 0.65, 7.05, "Wrapper", size=HEADING, weight="bold", color=BLUE)
label(ax, 2.0, 7.05, "Rscript scripts/run_multi_tax_levels.R config.yaml",
      size=BODY, color=INK)
label(ax, 11.35, 7.05, "one run date for all levels", size=NOTE, color=MUTED, ha="right")
# Short arrow from the wrapper into the loop below.
arrow(ax, (1.2, 6.75), (1.2, 6.57))

# ── B. Loop band (solid grey frame) ───────────────────────────────────────────
# Everything inside this frame happens once per taxonomic level listed in
# dataset.tax_level, one level after another. The wrapper stops at the first
# failed level, so the combined tables never mix finished and unfinished levels.
# The frame is solid, not dashed: in the shared colour code a dashed grey
# border means "removed, absent or optional", and nothing in this loop is
# optional. The label below says that the frame is a loop.
box(ax, 0.45, 1.1, 11.1, 5.45, "white", MUTED, radius=0.2)
label(ax, 0.7, 6.33,
      "for each level in dataset.tax_level, one after another; "
      "the first failure stops the run",
      size=NOTE, color=MUTED)

# ── C. Left column: what the wrapper prepares, and the child-run failure ─────
# C1. The wrapper copies the config with only this level in it. The copy,
# named after the config file and the level (e.g. config_genus.yaml), goes
# into a new folder that tempfile() makes in R's temporary folder.
box(ax, 0.6, 5.15, 2.6, 0.95, PALE, LINE)
label(ax, 0.75, 5.89, "One-level config", size=BODY, weight="bold")
label(ax, 0.75, 5.59, "<config>_<level>.yaml", size=NOTE, color=INK)
label(ax, 0.75, 5.34, "temporary file", size=NOTE, color=MUTED)

# C2. How the children learn what to do. The wrapper sets five environment
# variables (TABFLUX_CONFIG, TABFLUX_WORKDIR, TABFLUX_NOTEBOOK_PATH,
# TABFLUX_RUN_DIR, TABFLUX_CHECK) before it starts each child. The names are too
# wide for this column, so the drawing says it in words; the text below the
# figure on the page links to the list.
label(ax, 0.6, 4.85, "the wrapper passes both", size=NOTE, color=MUTED)
label(ax, 0.6, 4.60, "children the config and", size=NOTE, color=MUTED)
label(ax, 0.6, 4.35, "the run folder’s path", size=NOTE, color=MUTED)

# C3. Failure box of the child run. "Child run failed" means the step runner
# stopped: a step failed, step 03 made a different run folder from the one the
# wrapper expected, or the runner could not start. No report is built. Only a
# step that failed after step 03 had made the run folder left its log behind,
# in report_parts/<step>/output.txt.
box(ax, 0.6, 1.25, 2.6, 1.45, "white", RED, lw=1.4)
label(ax, 0.75, 2.47, "“Child run failed”", size=NOTE, weight="bold", color=RED)
label(ax, 0.75, 2.22, "no report", size=NOTE, color=INK)
label(ax, 0.75, 1.97, "step log, if step 03 ran:", size=NOTE, color=MUTED)
label(ax, 0.75, 1.72, "report_parts/<step>/", size=NOTE, color=INK)
label(ax, 0.75, 1.47, "output.txt", size=NOTE, color=INK)
# Dashed red arrow: that log is the output.txt in the run folder's
# report_parts/ (box E), so the arrow ends at E's report_parts line.
arrow(ax, (3.2, 1.72), (3.45, 2.92), color=RED, ls="--")

# ── D. Child run (teal): the computing ────────────────────────────────────────
# Process 1 of each level: the step runner runs steps 01 to 19 in one fresh
# R process. Step 03 creates the run folder, so it is the filled square.
box(ax, 3.45, 4.4, 4.2, 1.7, LIGHT_TEAL, TEAL)
label(ax, 3.65, 5.85, "1" + GAP2 + "Child run", size=HEADING, weight="bold", color=TEAL)
label(ax, 3.65, 5.53, "Rscript scripts/tabflux_run_level.R", size=NOTE, color=INK)
# A strip of 19 small squares, one per step file, left to right. The last
# square ends at x 7.52, inside the box's right border (7.65).
SQUARE = 0.18      # side of one square
STEP_GAP = 0.205   # distance from one square's left edge to the next
for step_number in range(1, 20):
    square_x = 3.65 + (step_number - 1) * STEP_GAP
    # Step 03 is filled teal; all other steps are white with a teal border.
    if step_number == 3:
        square_fill = TEAL
    else:
        square_fill = "white"
    ax.add_patch(Rectangle((square_x, 5.03), SQUARE, SQUARE,
                           facecolor=square_fill, edgecolor=TEAL, linewidth=1.1))
label(ax, 3.65, 4.85, "steps 01 to 19 in one R process;", size=NOTE, color=MUTED)
label(ax, 3.65, 4.62, "step 03 (filled) creates the run folder", size=NOTE, color=MUTED)
# After each step, the runner saves that step's printed output and figures
# into the run folder (box E below). Steps 01 and 02 are held in memory and
# saved as soon as step 03 has made the folder. The label sits halfway
# between the two boxes, so it keeps the same distance from both borders.
arrow(ax, (5.55, 4.4), (5.55, 4.07), color=TEAL)
label(ax, 5.7, 4.225, "after each step", size=NOTE, color=MUTED)

# ── E. Run folder (neutral): what the child run leaves on disk ────────────────
# One folder per level, in output.dir. Its name is built from the run date and
# the config's dataset.id, dataset.version, dataset.target and the level.
# report_parts/<step>/ holds what each step printed (output.txt for people,
# output.rds for the report) and drew (fig_01.png ...); the models, metrics
# tables, figures and per-fold files sit next to it.
box(ax, 3.45, 1.3, 4.2, 2.75, PALE, LINE)
label(ax, 3.65, 3.80, "Run folder, one per level", size=BODY, weight="bold")
label(ax, 3.65, 3.50, "<date>_<id>_<version>_target_", size=NOTE, color=MUTED)
label(ax, 3.65, 3.27, "<target>_tax_<level>_saved_learners/", size=NOTE, color=MUTED)
label(ax, 3.65, 2.92, "report_parts/<step>/", size=NOTE, weight="bold", color=TEAL)
label(ax, 3.90, 2.67, "output.txt" + GAP3 + "output.rds" + GAP3 + "fig_01.png …",
      size=NOTE, color=INK)
label(ax, 3.65, 2.32, "metrics/" + GAP3 + "figures/" + GAP3 + "outer_fold_NN/",
      size=NOTE, color=INK)
label(ax, 3.65, 2.05, "<learner>_tuned_learner.rds" + GAP3 + "…", size=NOTE, color=INK)

# ── F. Right column: the report (brown), built only after a complete run ──────
# The column runs from x 7.85 to 11.45 (boxes 3.6 in wide); its middle,
# x 9.65, carries the gate text and the vertical arrows. Every text in the
# column starts at x 8.0, so the left edges line up from F3 to F7.
RIGHT_X = 7.85         # left border of every box in this column
RIGHT_W = 3.60         # width of every box in this column (right border 11.45)
RIGHT_MID = 9.65       # middle of the column
RIGHT_TEXT_X = 8.0     # where every text in this column starts

# F1. Gate: the wrapper starts the render only when the child run ended with
# status 0, that is when all 19 steps ran. Dashed = a condition, not a process.
box(ax, RIGHT_X, 5.6, RIGHT_W, 0.42, "white", TEAL, ls="--")
label(ax, RIGHT_MID, 5.81, "only if all 19 steps ran", size=NOTE, color=INK, ha="center")
arrow(ax, (7.65, 5.81), (RIGHT_X, 5.81), color=TEAL)

# F2. From the gate down to the child render.
arrow(ax, (RIGHT_MID, 5.6), (RIGHT_MID, 5.37), color=EARTH)

# F3. Child render: process 2 of each level. Quarto renders the report
# template, which reads report_parts/ of the run folder and computes nothing.
# The wrapper does not render analysis/tabflux.qmd itself but a private copy
# of it, made in analysis/ with a random name (tabflux_render_<random>.qmd)
# and deleted when the render ends. Quarto names its temporary files after
# the file it renders, so two runs started from one TabFlux folder no longer
# share (and delete) each other's temporary files. The copy is identical to
# the template, so the report is the same, and a Quarto error names the copy.
# Hence "a copy of" in the second line. (The rebuild by hand in F7 renders
# the template itself.)
box(ax, RIGHT_X, 4.05, RIGHT_W, 1.3, LIGHT_EARTH, EARTH)
label(ax, RIGHT_TEXT_X, 5.10, "2" + GAP2 + "Child render", size=HEADING, weight="bold",
      color=EARTH)
label(ax, RIGHT_TEXT_X, 4.80, "quarto render", size=NOTE, color=INK)
label(ax, RIGHT_TEXT_X, 4.57, "a copy of analysis/tabflux.qmd", size=NOTE, color=INK)
label(ax, RIGHT_TEXT_X, 4.30, "shows report_parts/ only", size=NOTE, color=MUTED)

# F4. Dashed brown arrow from the run folder's report_parts/ line up to the
# child render: the render reads those saved parts. It is straight, so it
# stays in the narrow gap between the two columns. Its head ends at y 4.45,
# on the straight part of the render box's left side (the rounded corner
# ends at y 4.19), and on the way up the line keeps about 0.09 in from the
# Report box's upper-left corner. It is drawn a little thicker than the
# other arrows (lw 2.0 instead of 1.7), because a thin dashed line in this
# narrow gap is easy to miss when the page shows the drawing small.
arrow(ax, (7.65, 2.92), (RIGHT_X, 4.45), color=EARTH, ls="--", lw=2.0)

# F5. From the child render down to the report.
arrow(ax, (RIGHT_MID, 4.05), (RIGHT_MID, 3.78), color=EARTH)

# F6. The report: one self-contained HTML file per level, named after the
# template, dataset.version and the level. Quarto writes it in analysis/;
# the wrapper then moves it to output.dir.
box(ax, RIGHT_X, 2.75, RIGHT_W, 1.0, "white", EARTH)
label(ax, RIGHT_TEXT_X, 3.50, "Report", size=BODY, weight="bold")
label(ax, RIGHT_TEXT_X, 3.20, "tabflux_<version>_<level>.html", size=NOTE, color=INK)
label(ax, RIGHT_TEXT_X, 2.95, "moved to output.dir", size=NOTE, color=MUTED)

# F7. Failure box of the child render. "Child render failed" means every step
# ran but Quarto could not build the report. All step outputs are saved, so
# the report alone can be rebuilt later, without computing again, by pointing
# TABFLUX_RUN_DIR at the run folder and rendering the template.
# The line says "<full path>", not "<run folder>": the user types this
# command from the repository root, but the template reads TABFLUX_RUN_DIR
# from analysis/ (its working folder), so a relative path or a bare folder
# name would not be found there and the render would stop with
# "No report_parts/ folder". The template's own message asks for the full path.
box(ax, RIGHT_X, 1.3, RIGHT_W, 1.25, "white", RED, lw=1.4)
label(ax, RIGHT_TEXT_X, 2.32, "“Child render failed”", size=NOTE, weight="bold", color=RED)
label(ax, RIGHT_TEXT_X, 2.05, "all steps ran; rebuild with", size=NOTE, color=INK)
label(ax, RIGHT_TEXT_X, 1.78, "TABFLUX_RUN_DIR=<full path>", size=NOTE, color=INK)
label(ax, RIGHT_TEXT_X, 1.52, "quarto render analysis/tabflux.qmd", size=NOTE, color=INK)

# ── G. After the loop (blue): the multi-level folder ──────────────────────────
# When every level has finished, the wrapper stacks each level's metrics
# tables (performance, fold and, for grouped runs, LODO metrics) and writes a
# manifest of the run, in one folder named after the run date, dataset.id and
# dataset.version. The drawn label names only the main table and the manifest.
# The box is 0.56 in high, so the label "after the last level" fits between
# the loop frame (y 1.1) and the box (top at y 0.71) without touching either.
arrow(ax, (6.0, 1.1), (6.0, 0.73), color=BLUE)
label(ax, 6.15, 0.89, "after the last level", size=NOTE, color=MUTED)
box(ax, 0.45, 0.15, 11.1, 0.56, LIGHT_BLUE, BLUE)
label(ax, 0.65, 0.43, "<date>_<id>_<version>_multi_tax_results/",
      size=NOTE, weight="bold", color=BLUE)
label(ax, 5.3, 0.43, "every level’s metrics in one table, and the run manifest",
      size=NOTE, color=INK)

# ── Width check for the tightest texts ────────────────────────────────────────
# Each entry: the text, its size, its weight, where it starts (x) and the
# right edge it must stay inside (the box border minus 0.1 in of padding).
# A line is printed for any text that runs past its limit, so a change of
# wording or font shows up when the drawing is redrawn.
tight_texts = [
    ("<config>_<level>.yaml", NOTE, "regular", 0.75, 3.2 - 0.1),
    ("<target>_tax_<level>_saved_learners/", NOTE, "regular", 3.65, 7.65 - 0.1),
    ("output.txt" + GAP3 + "output.rds" + GAP3 + "fig_01.png …", NOTE, "regular",
     3.90, 7.65 - 0.1),
    ("a copy of analysis/tabflux.qmd", NOTE, "regular", RIGHT_TEXT_X,
     RIGHT_X + RIGHT_W - 0.1),
    ("tabflux_<version>_<level>.html", NOTE, "regular", RIGHT_TEXT_X,
     RIGHT_X + RIGHT_W - 0.1),
    ("TABFLUX_RUN_DIR=<full path>", NOTE, "regular", RIGHT_TEXT_X,
     RIGHT_X + RIGHT_W - 0.1),
    ("quarto render analysis/tabflux.qmd", NOTE, "regular", RIGHT_TEXT_X,
     RIGHT_X + RIGHT_W - 0.1),
]
for text, size, weight, start_x, right_limit in tight_texts:
    end_x = start_x + text_width(fig, text, size, weight=weight)
    if end_x > right_limit:
        print(f"too wide: '{text}' ends at x {end_x:.2f}, limit {right_limit:.2f}")

save(fig, "run-organisation")
