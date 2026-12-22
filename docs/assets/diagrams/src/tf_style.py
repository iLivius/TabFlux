"""Shared drawing style for the TabFlux documentation diagrams.

What this file is for
    Each diagram in the documentation (docs/assets/diagrams/<id>.svg) is drawn
    by its own short script, docs/assets/diagrams/src/<id>.py. This module
    holds what those scripts share: the colours, the font sizes and a few
    drawing helpers. The look matches the three introduction figures
    (docs/assets/intro/*.svg): the same palette, DejaVu Sans, text kept as
    live text in the SVG, white background.

How to redraw a diagram
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/<id>.py
    -B stops Python writing a __pycache__/ folder into docs/.
    -I ignores the user's own site-packages and the current folder.
    Redrawing needs matplotlib 3.6 or newer. Building the documentation site
    does not need matplotlib: it only uses the finished SVG files.

How a diagram script uses this module
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from tf_style import canvas, title_block, box, label, save, INK, MUTED
    (import each name the script uses, not "*", so a reader sees where it
    comes from)
    The script then draws on canvas(12.0, <height>) and ends with
    save(fig, "<id>").

What save() writes
    docs/assets/diagrams/<id>.svg       the file the documentation pages show
    <system temp folder>/tabflux_diagrams/<id>.png
                                        matplotlib's own rendering (preview)
    <system temp folder>/tabflux_diagrams/<id>_chrome.png
                                        how a browser draws the SVG; written
                                        only when Chrome or Chromium is installed
    The previews never go into the repository. Look at them before keeping a
    drawing: no text may touch another text, a border or an arrow.

Colour code: the same colour means the same thing in every diagram
    BLUE    the wrapper (scripts/run_multi_tax_levels.R)
    TEAL    the step runner (the 19 step files, which compute); in the two
            version figures also "TabFlux 1.7.0"
    EARTH   Quarto, which only lays out the report ("brown" in captions)
    GREEN   repeated in every outer fold: the estimate
    VIOLET  once on all training samples: the final model, its setting,
            what it predicts and explains
    RED     a stop, a failure, a wrong reading, an undefined score
    INK     main text, emphasis, the default path
    MUTED   secondary text, arrows, axes; "TabFlux 1.6.0"
    PALE, LINE  neutral box fill and border, rules
    GREEN and VIOLET are the two accents of the metro map on the home page.
    - A role colour is used only where its role applies. Everything else is
      neutral: INK, MUTED, PALE, LINE.
    - A dashed MUTED border or line means removed, absent or optional.
    - Ordered values (numbers of trees, dataset segments) use a grey ramp,
      light to dark: #C5CED5, #8D9BA7, MUTED, INK.
    - One exception: shap-per-class shows the report's own red (#e31a1c)
      once, as a sample of the colour the report uses.
    - Captions name the colours in words: blue, teal, brown, green, violet,
      red, grey, dark.
"""

from pathlib import Path
import shutil       # finds a browser for the optional preview
import subprocess   # runs that browser
import tempfile     # finds the system temp folder for the previews

import matplotlib

# "Agg" draws into files only, without opening a window, so the scripts also
# run on a machine without a screen (over SSH, in CI).
matplotlib.use("Agg")
import matplotlib.pyplot as plt
# Rectangle, Circle and Polygon are not used in this module; diagram scripts
# can import them from here together with the other drawing names.
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle, Circle, Polygon

# Where the files go.
# OUT is the folder one level above src/, that is docs/assets/diagrams/:
#   the SVG files written there are the ones the documentation pages show.
# PREVIEWS is a folder inside the system temp folder: the PNG previews are
#   only for checking a drawing by eye, so they stay outside the repository.
OUT = Path(__file__).resolve().parent.parent
PREVIEWS = Path(tempfile.gettempdir()) / "tabflux_diagrams"
OUT.mkdir(parents=True, exist_ok=True)
PREVIEWS.mkdir(parents=True, exist_ok=True)

# Palette of the introduction figures.
INK = "#172A3A"          # main text
MUTED = "#526372"        # secondary text, arrows
TEAL = "#087F76"
LIGHT_TEAL = "#E7F3F0"
BLUE = "#426E9A"
LIGHT_BLUE = "#E8EFF7"
EARTH = "#9A5B32"
LIGHT_EARTH = "#F5EDE6"
PALE = "#F5F7F8"         # neutral box fill
LINE = "#D2DCE1"         # box borders, rules
RED = "#A54447"          # warnings, stops
# Accents of the metro map (home page).
GREEN = "#27A00C"        # repeated in every outer fold: the estimate
LIGHT_GREEN = "#E9F6E6"
VIOLET = "#5B3FD6"       # once, on all training data: the final model
LIGHT_VIOLET = "#F0ECFD"

# Font sizes in points, for a 12-inch-wide canvas (the docs show it at about
# 720-860 px, so 13.5 pt stays readable).
TITLE = 20
SUBTITLE = 14
HEADING = 16
BODY = 14
NOTE = 13.5

# Settings that apply to every drawing made after this module is imported:
# DejaVu Sans at BODY size, INK text, white background, and text written into
# the SVG as text (so it stays sharp, searchable and selectable in a browser).
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": BODY,
    "text.color": INK,
    "svg.fonttype": "none",     # keep text as text in the SVG
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})
# matplotlib names each clipping area in an SVG with an ID made from a random
# value. A fixed value instead ("tabflux") gives the same IDs on every redraw,
# so a redrawn SVG differs in the git diff only where the drawing changed.
plt.rcParams["svg.hashsalt"] = "tabflux"


def canvas(width=12.0, height=4.5):
    """A blank drawing area in inches; data coordinates = inches.

    Takes the size in inches: every documentation diagram is 12.0 wide, the
    height is set per diagram. Returns the figure and its one drawing area
    (axes) with the axis lines hidden, so x and y are plain inch positions
    measured from the lower-left corner. All helpers below draw onto that
    area; save() writes the figure out at the end.
    """
    fig, ax = plt.subplots(figsize=(width, height))
    ax.set_xlim(0, width)
    ax.set_ylim(0, height)
    ax.axis("off")
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    return fig, ax


def box(ax, x, y, w, h, fill=PALE, border=LINE, radius=.14, lw=1.2, ls="-"):
    """Rounded rectangle with its lower-left corner at (x, y).

    w and h are width and height in inches. fill and border are colours (by
    default the neutral PALE fill with a LINE border). radius rounds the
    corners, lw is the border width in points, and ls="--" draws a dashed
    border (in these diagrams: removed, absent or optional). Returns the
    drawn shape, in case a script needs to change it afterwards.
    """
    patch = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={radius}",
                           facecolor=fill, edgecolor=border, linewidth=lw, linestyle=ls)
    ax.add_patch(patch)
    return patch


def label(ax, x, y, s, size=BODY, color=INK, weight="regular", ha="left", va="center", **kw):
    """Text; use ha/va to anchor it. Multi-line text with \\n.

    (x, y) is the anchor point in inches: by default the left edge of the
    text at its vertical centre; ha="center" or ha="right" moves the anchor
    to the middle or the right edge. size, color and weight take the
    constants above (NOTE, MUTED, "bold" ...). Any extra keyword goes
    straight to matplotlib, for example style="italic" for a genus name,
    rotation=90, or bbox=dict(fc="white", ec="none", pad=1.5) for a white
    background behind a label that sits on a line. Returns the text object.
    """
    return ax.text(x, y, s, fontsize=size, color=color, fontweight=weight,
                   ha=ha, va=va, linespacing=1.35, **kw)


def arrow(ax, start, end, color=MUTED, lw=1.7, style="-|>", rad=0.0, ls="-"):
    """Arrow from start to end (x, y); rad bends it (0 = straight).

    start and end are (x, y) points in inches. By default the arrow is MUTED,
    1.7 pt wide, with a filled head at the end point. style="<|-|>" puts a
    head on both ends (a two-way link), ls="--" dashes the line, and a
    non-zero rad bends it into an arc (the sign picks the side).
    """
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle=style, mutation_scale=17, lw=lw,
                                 color=color, linestyle=ls,
                                 connectionstyle=f"arc3,rad={rad}"))


def pill(ax, x, y, w, text, fill, ink, h=.42, size=BODY, border=None, ls="-", weight="bold"):
    """Small filled rounded label.

    A rounded box with one short text centred in it, used for tags and for
    the steps in a row of steps. (x, y) is the lower-left corner, w and h the
    size in inches, fill the box colour and ink the text colour.
    border=None (the default) gives the border the fill colour, so the pill
    reads as one filled shape. A white fill with border=MUTED and ls="--"
    draws an open, dashed pill: a step that runs only under some settings.
    weight="regular" drops the bold text.
    """
    # No border colour given: use the fill colour, as all pills did before
    # the border option existed.
    if border is None:
        border = fill
    box(ax, x, y, w, h, fill, border=border, radius=.13, ls=ls)
    label(ax, x + w / 2, y + h / 2, text, size=size, weight=weight, color=ink, ha="center")


def text_width(fig, s, size, weight="regular", style="normal"):
    """Width in inches that the text s takes when drawn at this size.

    Takes the figure from canvas(), the text, its size in points, and
    optionally weight ("bold") and style ("italic"). Scripts use the result
    to place a second text piece right after a first one on the same line
    (a bold coloured word, or an italic genus name inside a sentence), and
    to check that a text fits the space it has.
    How it measures: a temporary text is added to the figure, its width is
    read from matplotlib's renderer (the part that turns the figure into
    pixels) and divided by the figure's pixels per inch, and the temporary
    text is removed again, so nothing is left in the drawing.
    """
    renderer = fig.canvas.get_renderer()
    probe = fig.text(0, 0, s, fontsize=size, fontweight=weight, fontstyle=style)
    width_px = probe.get_window_extent(renderer=renderer).width
    probe.remove()
    return width_px / fig.dpi


def title_block(ax, height, title, subtitle):
    """Title and subtitle at the top left, in the same place on every diagram.

    height is the canvas height in inches (the number given to canvas()).
    The title (TITLE size, bold, INK) is centred 0.35 in below the top edge,
    the subtitle (SUBTITLE size, MUTED) 0.72 in below it, both starting at the
    left margin, x = 0.45. The introduction figures use the same positions,
    so every diagram starts the same way.
    """
    label(ax, 0.45, height - 0.35, title, size=TITLE, weight="bold", color=INK)
    label(ax, 0.45, height - 0.72, subtitle, size=SUBTITLE, color=MUTED)


def save(fig, name):
    """Write the SVG for the docs and the PNG previews (see the module notes).

    name is the diagram id, e.g. "run-organisation". In order:
    1. the SVG goes to docs/assets/diagrams/<name>.svg, with no date and no
       creator in its metadata, so redrawing an unchanged diagram gives an
       identical file and the file carries no tool or author block;
    2. matplotlib's own PNG preview goes to the temp preview folder;
    3. the font name in the SVG gets a fallback (see the comment below);
    4. if Chrome or Chromium is installed, it opens the SVG without a window
       and saves a screenshot next to the PNG preview, to show how a browser
       draws the file. Without a browser, only the PNG of step 2 is written.
    The figure is closed, so it cannot be drawn on after save().
    """
    svg = OUT / f"{name}.svg"
    fig.savefig(svg, format="svg", metadata={"Creator": None, "Date": None})
    fig.savefig(PREVIEWS / f"{name}.png", format="png", dpi=110)
    # Browser window size for the screenshot: 96 pixels per inch, the size a
    # browser shows the SVG at.
    width_px = int(fig.get_figwidth() * 96)
    height_px = int(fig.get_figheight() * 96)
    plt.close(fig)
    # A viewer without DejaVu Sans falls back to a sans-serif face, not a serif one.
    # matplotlib 3.6 writes the font in the short CSS form
    # ("font: 14px 'DejaVu Sans'"), older versions as "font-family: 'DejaVu Sans'";
    # replacing the quoted name itself covers both.
    svg_text = svg.read_text(encoding="utf-8")
    svg_text = svg_text.replace("'DejaVu Sans'", "'DejaVu Sans', sans-serif")
    svg.write_text(svg_text, encoding="utf-8")
    # Optional browser preview: look for Chrome first, then Chromium.
    browser = shutil.which("google-chrome") or shutil.which("chromium")
    if browser:
        try:
            subprocess.run([browser, "--headless=new", "--no-sandbox", "--disable-gpu",
                            "--hide-scrollbars", f"--window-size={width_px},{height_px}",
                            f"--screenshot={PREVIEWS / (name + '_chrome.png')}", svg.as_uri()],
                           capture_output=True, timeout=90)
        except Exception as e:  # the matplotlib preview is still there
            print(f"browser preview failed: {e}")
    else:
        print(f"no Chrome or Chromium found: only the matplotlib preview was written "
              f"({PREVIEWS / (name + '.png')})")
    print(f"wrote {svg}")
