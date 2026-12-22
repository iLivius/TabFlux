"""Diagram "docker-run": what one `docker run` of the TabFlux image connects.

What the drawing shows
    The documented container command (getting-started/installation.md,
    "Container (recommended)") laid out as a picture:
    - left, "Your computer": the folders, the token and the GPU on the host;
    - right, "Container": where each of them appears inside the running
      container;
    - between them, one arrow per option of the command (-v, -e, --gpus);
    - top: the three things downloaded on first use (the image, the TabPFN
      weights, the cFMD release);
    - bottom: two notes on mkdir and --rm, and what the image already holds.

Which page uses it
    getting-started/installation.md, section "Container (recommended)", after
    the command block and before the table of the command's parts. The quick
    start page links to it.

Where the content comes from
    No run data: nothing in this drawing changes with a re-run.
    - the command and its options: getting-started/installation.md (the
      command block and the notes under it) and the commented commands at
      the end of the Dockerfile;
    - /work, the four configs, the amplicon demo copied in with tests/, the
      weight cache /work/.cache/tabpfn (TABPFN_MODEL_CACHE_DIR) and the
      default command (the cFMD demo): the Dockerfile;
    - the cFMD cache out/cfmd_cache: input.cfmd.cache_dir in
      config_cfmd_demo.yaml and config_cfmd_category.yaml;
    - the TabPFN weights: the tabpfn package checks the licence acceptance
      with Prior Labs through the key, then downloads the weights from
      Hugging Face.
    The R, PyTorch and tabpfn version numbers are left out on purpose:
    about/citation.md lists them, and a drawing with them would need a redraw
    at every release.

Colour code (see tf_style.py)
    The drawing is neutral: no role colour applies.
    - dark (INK) two-way arrows: the two folders mounted read-write;
    - dashed grey (MUTED) arrows: optional read-only mounts (dashed = optional);
    - plain grey (MUTED) arrows: everything else passed in or downloaded.

How to redraw
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/docker-run.py
    Writes docs/assets/diagrams/docker-run.svg and a PNG preview in the
    system temp folder (tabflux_diagrams/), plus a browser preview there
    when Chrome or Chromium is installed. It also prints a width check of
    the longest texts (see the end of this script).
"""

import sys
from pathlib import Path

# Let Python find tf_style.py, which sits in the same folder as this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tf_style import (canvas, title_block, box, label, arrow, save, text_width,
                      NOTE, INK, MUTED, PALE, LINE)

# Canvas: 12 in wide like every documentation diagram, 7.9 in high.
# Coordinates below are inches from the lower-left corner.
HEIGHT = 7.9
fig, ax = canvas(12.0, HEIGHT)

# Inner padding: text starts this far to the right of its box's left edge.
PAD = 0.15


def keep_spaces(s):
    """Return s with every double space made safe for a browser.

    Some row texts use two spaces as a gap ("out/  results: ..."). A
    browser showing the SVG shrinks two spaces to one; matplotlib's own PNG
    does not. Replacing the second space with a no-break space (U+00A0,
    same width in DejaVu Sans) keeps the gap in both.
    """
    # "\u00a0" is the no-break space, written as an escape so it stays
    # visible here: typed as a character it would look like a plain space.
    return s.replace("  ", " \u00a0")



# ---------------------------------------------------------------------------
# Title and subtitle
# Same place on every diagram (title_block in tf_style.py): title at
# y 7.55, subtitle at y 7.18. The subtitle names the image and its tag.
# ---------------------------------------------------------------------------
title_block(ax, HEIGHT,
            "What one docker run connects",
            "ghcr.io/ilivius/tabflux:1.7.0, started with the command above")


# ---------------------------------------------------------------------------
# I1-I3: the three downloads at the top (y 5.85-6.85)
# Each box: a bold first line (where it comes from), then one or two notes
# (what is downloaded, when, and where it is kept).
# - I1 ghcr.io: the image itself, pulled by the first docker run only.
# - I2 Hugging Face: the TabPFN weights (~876 MB), fetched at the first
#   TabPFN fit, after Prior Labs has checked the key. They are kept in the
#   mounted weight cache, so later runs skip the download; the box does not
#   say so, because row 2 below ("~/.cache/tabpfn/  TabPFN weights") shows
#   where they are kept.
# - I3 GitHub: the public cFMD release, fetched only by the two cFMD configs
#   and kept in out/cfmd_cache.
# Text lines: bold line 0.25 below the box top, notes 0.27 apart below it.
# ---------------------------------------------------------------------------
DL_Y = 5.85     # lower edge of the three boxes
DL_H = 1.0      # their height
DL_TOP = DL_Y + DL_H

# (left edge, width, bold first line, note lines)
downloads = [
    (0.45, 3.6, "ghcr.io",
     ["the image, first run only"]),
    (4.25, 3.55, "Hugging Face",
     ["TabPFN weights, first TabPFN fit,",
      "after Prior Labs checks the key"]),
    (7.95, 3.6, "GitHub",
     ["cFMD release, cFMD configs only;",
      "kept in out/cfmd_cache"]),
]

for x, w, source, notes in downloads:
    box(ax, x, DL_Y, w, DL_H, PALE, LINE)
    label(ax, x + PAD, DL_TOP - 0.25, source, size=NOTE, weight="bold")
    for i, line in enumerate(notes):
        label(ax, x + PAD, DL_TOP - 0.25 - 0.27 * (i + 1), line, size=NOTE)

# Arrows from each download to where it lands (MUTED, plain):
# - the image is stored by Docker on the host: I1 -> "Your computer";
# - weights and cFMD release are fetched by the running container:
#   I2 and I3 -> "Container".
arrow(ax, (2.25, 5.85), (2.25, 5.57))
arrow(ax, (6.6, 5.85), (7.45, 5.57))
arrow(ax, (9.75, 5.85), (9.75, 5.57))


# ---------------------------------------------------------------------------
# The two large boxes: the host on the left, the running container on the right
# Both span y 1.55-5.55. The heading of each sits 0.25 below its top.
# The container runs as the calling user (--user), so what it writes into
# the mounted folders belongs to that user, not to root.
# ---------------------------------------------------------------------------
box(ax, 0.45, 1.55, 3.6, 4.0, PALE, LINE)
label(ax, 0.6, 5.3, "Your computer", size=NOTE, weight="bold")

box(ax, 7.15, 1.55, 4.4, 4.0, PALE, LINE)
label(ax, 7.3, 5.3, "Container, running as you (--user)", size=NOTE, weight="bold")


# ---------------------------------------------------------------------------
# Rows 1-6: one row per option of the command
# Each row: what it is on the host (left), the option written above the
# arrow (centred at x 5.6, 0.17 above the arrow), and what it becomes inside
# the container (right).
# Arrow kinds, matching the caption:
# - "rw":  the two read-write folder mounts of the documented command;
#          dark (INK), two-way (data go in and out), thicker line (2.4 pt,
#          the default path);
# - "ro":  your own data and config, mounted read-only and only needed for
#          your own analyses; grey (MUTED), dashed (optional), one-way;
# - "in":  token and GPU, passed in; grey (MUTED), plain, one-way.
# "…" in the -v labels stands for the host path, which differs per machine.
# Each left text names the host side and what it holds, so rows 1-2 say what
# the two read-write folders keep: out/ the results (the report and the
# metric tables), ~/.cache/tabpfn/ the TabPFN weights.
# Rows 3-4 alone do not run your own data: the command must also end with
# "Rscript scripts/run_multi_tax_levels.R config.yaml", and that config must
# set output.dir to "/work/out" (the commented commands at the end of the
# Dockerfile). Without a command the image runs the cFMD demo (image box,
# bottom right). The drawing leaves this to the caption.
# ---------------------------------------------------------------------------
ROW_Y = [4.85, 4.25, 3.65, 3.05, 2.45, 1.85]

# (left text, option label, right text, arrow kind)
rows = [
    ("out/  results: report, tables", "-v …:/work/out",
     "/work/out", "rw"),
    ("~/.cache/tabpfn/  TabPFN weights", "-v …:/work/.cache/tabpfn",
     "/work/.cache/tabpfn", "rw"),
    ("input/  your data, optional", "-v …:/work/input:ro",
     "/work/input  (read-only)", "ro"),
    ("config.yaml  yours, optional", "-v …:/work/config.yaml:ro",
     "/work/config.yaml  (read-only)", "ro"),
    ("shell: TABPFN_TOKEN=<key>", "-e TABPFN_TOKEN",
     "TABPFN_TOKEN  (the Prior Labs key)", "in"),
    ("NVIDIA driver + container toolkit", "--gpus all",
     "GPU for TabPFN", "in"),
]

ARROW_X0 = 4.1      # arrow starts just right of the left box (edge 4.05)
ARROW_X1 = 7.1      # and ends just left of the right box (edge 7.15)
FLAG_X = 5.6        # centre of the option label

for y, (left, flag, right, kind) in zip(ROW_Y, rows):
    label(ax, 0.6, y, keep_spaces(left), size=NOTE)
    label(ax, 7.3, y, keep_spaces(right), size=NOTE)
    if kind == "rw":
        # Two-way: the run reads from and writes to these folders.
        arrow(ax, (ARROW_X0, y), (ARROW_X1, y), color=INK, lw=2.4, style="<|-|>")
        flag_colour = INK
    elif kind == "ro":
        # One-way, dashed: optional, and the container can only read them.
        arrow(ax, (ARROW_X0, y), (ARROW_X1, y), color=MUTED, ls="--")
        flag_colour = MUTED
    else:
        # One-way, plain: a value or a device handed to the container.
        arrow(ax, (ARROW_X0, y), (ARROW_X1, y), color=MUTED)
        flag_colour = MUTED
    label(ax, FLAG_X, y + 0.17, flag, size=NOTE, color=flag_colour, ha="center")


# ---------------------------------------------------------------------------
# Notes under "Your computer" (MUTED, x 0.45)
# Two facts a first run trips over, two lines each:
# - a mount folder that does not exist yet is created by Docker as root, and
#   the container, running as you, then cannot write to it; this covers both
#   read-write folders, so rows 1-2 do not repeat it;
# - --rm removes the container when the run ends, so anything the run
#   writes outside out/ and the weight cache is gone. The note names these
#   two folders instead of saying "the mounted folders": input/ and
#   config.yaml are mounted too, but read-only, so the run writes nothing
#   there.
# Lines within a note are 0.25 apart; the larger step between the second
# and third line (0.35) keeps the two notes apart, so they do not read as
# one four-line sentence.
# ---------------------------------------------------------------------------
notes = [
    "mkdir -p out ~/.cache/tabpfn first:",
    "a folder Docker makes is root’s",
    "--rm deletes the container at the end;",
    "what the run writes stays only in out/ and the cache",
]
for y, line in zip([1.25, 1.0, 0.65, 0.4], notes):
    label(ax, 0.45, y, line, size=NOTE, color=MUTED)


# ---------------------------------------------------------------------------
# Image box under the container (white fill, y 0.15-1.4)
# What the image brings, so no download or mount is needed for it:
# the TabFlux code, the four shipped configs, the amplicon demo's input
# tables (copied in with tests/), and the pinned R and Python stack.
# Without a command after the image name, the image runs the cFMD demo.
# ---------------------------------------------------------------------------
box(ax, 7.15, 0.15, 4.4, 1.25, "white", LINE)
label(ax, 7.3, 1.17, "Inside the image", size=NOTE, weight="bold")
label(ax, 7.3, 0.92, "code, the four configs, the amplicon demo", size=NOTE)
label(ax, 7.3, 0.67, "R, PyTorch and tabpfn, versions pinned", size=NOTE)
label(ax, 7.3, 0.42, "no command given: the cFMD demo", size=NOTE)


# ---------------------------------------------------------------------------
# Width check (prints only; changes nothing in the drawing)
# The longest strings, each with the space it has: from its x position to
# the right edge of its box minus the padding, or the gap between the two
# large boxes for the option labels. A "TOO WIDE" line means a text would
# touch a border: shorten the text or move the boxes before keeping the
# drawing.
# ---------------------------------------------------------------------------
checks = [
    # (text, weight, space in inches)
    ("TabPFN weights, first TabPFN fit,", "regular", 3.55 - 2 * PAD),
    ("after Prior Labs checks the key", "regular", 3.55 - 2 * PAD),
    ("cFMD release, cFMD configs only;", "regular", 3.6 - 2 * PAD),
    ("Container, running as you (--user)", "bold", 11.55 - PAD - 7.3),
    ("NVIDIA driver + container toolkit", "regular", 4.05 - PAD - 0.6),
    ("~/.cache/tabpfn/  TabPFN weights", "regular", 4.05 - PAD - 0.6),
    ("out/  results: report, tables", "regular", 4.05 - PAD - 0.6),
    ("config.yaml  yours, optional", "regular", 4.05 - PAD - 0.6),
    ("-v …:/work/config.yaml:ro", "regular", 7.15 - 4.05 - 2 * PAD),
    ("-v …:/work/.cache/tabpfn", "regular", 7.15 - 4.05 - 2 * PAD),
    ("TABPFN_TOKEN  (the Prior Labs key)", "regular", 11.55 - PAD - 7.3),
    ("/work/config.yaml  (read-only)", "regular", 11.55 - PAD - 7.3),
    ("code, the four configs, the amplicon demo", "regular", 11.55 - PAD - 7.3),
    ("R, PyTorch and tabpfn, versions pinned", "regular", 11.55 - PAD - 7.3),
    # The notes have no box: their limit is the image box at x 7.15.
    ("--rm deletes the container at the end;", "regular", 7.15 - PAD - 0.45),
    ("what the run writes stays only in out/ and the cache", "regular",
     7.15 - PAD - 0.45),
]
for text, weight, space in checks:
    width = text_width(fig, keep_spaces(text), NOTE, weight=weight)
    verdict = "ok" if width <= space else "TOO WIDE"
    print(f"{verdict:8s} {width:4.2f} of {space:4.2f} in  {text}")

save(fig, "docker-run")
