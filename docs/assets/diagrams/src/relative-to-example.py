"""Diagram "relative-to-example": the same Variovorax reads under two divisors.

What the drawing shows
    Two roots of the amplicon demo, one healthy and one diseased, carry about
    the same number of Variovorax reads (37 and 40). Each root is one bar,
    drawn to scale: the whole bar is all reads of the root, the dark part is
    the reads named at genus. In the healthy root almost every read belongs to
    one ASV whose taxonomy stops at the family (Rhizobiaceae, no genus name),
    so only 457 of 52,176 reads are named at genus. A small table on the right
    gives Variovorax's share of each root under the two settings of
    preprocessing.relative_to:
        level      divide by the reads named at genus (the default)
        all_reads  divide by all reads of the root
    Under level the healthy root shows about 90 times more Variovorax than the
    diseased one; under all_reads the two are about equal. The divisor alone
    makes the difference.

Where it is used
    docs/workflow/data-preparation.md, section "Which total:
    preprocessing.relative_to", next to the example in its text.

Where the numbers come from
    Input data only, no run output: the amplicon demo shipped with TabFlux
    (MetaFlux 16S run of BioProject PRJNA562911, field pea root rot):
        tests/data/metaflux_PRJNA562911/metadata.tsv      health, field
        tests/data/metaflux_PRJNA562911/asv_table_seqs.txt.gz
            one row per ASV, one column of read counts per sample, and a
            "taxonomy" column (prefixed: d__;...;f__;g__)
    For each of the two samples, three numbers were counted from that table:
        all reads           the sum of the sample's column
        reads named at genus  the reads of ASVs whose taxonomy has a g__
                            field with a real name (TabFlux's prefix rules:
                            taxonomy_field() and clean_taxon_labels() in
                            R/tabflux_data_helpers.R; a missing or bare g__,
                            or a placeholder such as "uncultured", is unnamed)
        Variovorax reads    the reads of ASVs whose genus is Variovorax
    These numbers do not change when TabFlux is run again; they change only if
    the demo table changes. Everything else in the drawing (bar lengths,
    percentages, log10 values) is computed below from these counts.
    Cross-check, possible only in some runs: the log10 value under level for
    the healthy root (-1.09) is the "value_model" of Variovorax for
    SRR10043900 in a run's metrics/shap_values.csv (config_metaflux_demo.yaml,
    genus level), but only if both are in that file. SHAP explains a seeded
    random draw of training samples (shap_max_rows and tabpfn_shap_max_rows
    are 30 in that config, so 30 of the 144 samples), and only the taxa the
    run selected appear as features. If SRR10043900 was not drawn, or
    Variovorax was not selected, the file has no such row and this check
    cannot be made; the drawing is not wrong because of that.

How to redraw
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/relative-to-example.py
    It writes docs/assets/diagrams/relative-to-example.svg and a PNG preview
    in the system temp folder (see tf_style.py).
"""

import sys
import math
from pathlib import Path

# Make the shared style module (tf_style.py, in this same folder) importable.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tf_style import (canvas, label, save, text_width, Rectangle, Polygon,
                      INK, MUTED, PALE, LINE,
                      TITLE, SUBTITLE, HEADING, BODY, NOTE)


# ---------------------------------------------------------------------------
# The data: three counts per root, from the demo table (see the notes above).
# ---------------------------------------------------------------------------

# Healthy root: SRR10043900, field 8. Its largest ASV alone has 51,419 of the
# 52,176 reads (98.5 %); that ASV's taxonomy ends at f__Rhizobiaceae, with no
# g__ field, so those reads are not named at genus.
HEALTHY_ALL_READS = 52176
HEALTHY_NAMED_AT_GENUS = 457
HEALTHY_VARIOVORAX = 37

# Diseased root: SRR10043893, field 6.
DISEASED_ALL_READS = 60043
DISEASED_NAMED_AT_GENUS = 43361
DISEASED_VARIOVORAX = 40

# The pseudocount TabFlux adds before taking log10 with tss_log
# (preprocessing.pseudocount, default 1e-6; normalize_abundance() in
# R/tabflux_data_helpers.R).
PSEUDOCOUNT = 1e-6


# ---------------------------------------------------------------------------
# Arithmetic: the shares under the two divisors, and what the model sees.
# ---------------------------------------------------------------------------

# Variovorax's share of each root under relative_to = "level"
# (divide by the reads named at genus) ...
healthy_share_level = HEALTHY_VARIOVORAX / HEALTHY_NAMED_AT_GENUS          # 0.0810
diseased_share_level = DISEASED_VARIOVORAX / DISEASED_NAMED_AT_GENUS       # 0.00092
# ... and under relative_to = "all_reads" (divide by every read of the root).
healthy_share_all = HEALTHY_VARIOVORAX / HEALTHY_ALL_READS                 # 0.00071
diseased_share_all = DISEASED_VARIOVORAX / DISEASED_ALL_READS              # 0.00067
# Under level the healthy share is 87.8 times the diseased one: the drawing
# writes "about 90-fold". Under all_reads the ratio is 1.06: "about equal".

# With normalization tss_log the model sees log10(share + pseudocount).
healthy_log_level = math.log10(healthy_share_level + PSEUDOCOUNT)          # -1.09
diseased_log_level = math.log10(diseased_share_level + PSEUDOCOUNT)        # -3.03
healthy_log_all = math.log10(healthy_share_all + PSEUDOCOUNT)              # -3.15
diseased_log_all = math.log10(diseased_share_all + PSEUDOCOUNT)            # -3.18


def as_percent(share):
    """A share (0-1) written as a per cent with two significant digits.

    8.1 %, 0.092 %, 0.071 %, 0.067 %: two digits are enough to show the
    90-fold gap and keep the four values comparable. A space goes before %.
    Python's ".2g" format drops a trailing zero (8.0 would print as "8"),
    which none of the four values here has.
    """
    return f"{share * 100:.2g} %"


def as_log(value):
    """A log10 value with two decimals and a true minus sign (U+2212)."""
    return f"{value:.2f}".replace("-", "\u2212")


# ---------------------------------------------------------------------------
# Drawing helpers used only in this diagram.
# ---------------------------------------------------------------------------

def pieces(fig, ax, x, y, parts, size, color, weight="regular"):
    """Write one line made of several text pieces, left to right.

    A genus name inside a sentence is set in italics, so a line such as
    "Same Variovorax reads, two divisors" is drawn as three pieces. parts is
    a list of (text, style) pairs, style being "normal" or "italic". Each
    piece starts where the previous one ends: its width is measured with
    text_width() from tf_style.py. Spaces between words go at the END of a
    piece (a browser drops a space at the start of an SVG text). Returns the
    x position where the line ends.
    """
    for text, style in parts:
        label(ax, x, y, text, size=size, color=color, weight=weight, style=style)
        x = x + text_width(fig, text, size, weight=weight, style=style)
    return x


def marker(ax, x, y, size=0.13):
    """A small dark downward triangle centred at (x, y): marks Variovorax reads.

    Drawn as a shape rather than the character so its size and position are
    exact. size is the width in inches; the height is 0.85 of the width.
    """
    half_width = size / 2
    half_height = size * 0.85 / 2
    corners = [(x - half_width, y + half_height),
               (x + half_width, y + half_height),
               (x, y - half_height)]
    ax.add_patch(Polygon(corners, closed=True, facecolor=INK, edgecolor="none"))


def fits(fig, text, size, space, what, weight="regular"):
    """Print a warning if a text is wider than the space it is drawn in.

    A check for the person redrawing the diagram: a text that fills more
    than half of its box is measured, so a longer number after a data change
    cannot run over the box edge unnoticed. Nothing is printed when the text
    fits.
    """
    width = text_width(fig, text, size, weight=weight)
    if width > space:
        print(f"WARNING: '{text}' ({width:.2f} in) does not fit {what} ({space:.2f} in)")


# ---------------------------------------------------------------------------
# Canvas and scale.
# ---------------------------------------------------------------------------

HEIGHT = 5.2
fig, ax = canvas(12.0, HEIGHT)

# Bars are drawn to scale: the larger root (60,043 reads) is 4.0 in long.
INCH_PER_READ = 4.0 / DISEASED_ALL_READS
BAR_X = 2.75          # where every bar starts
BAR_H = 0.5           # bar height

# The healthy root's 457 named reads would be 0.03 in long to scale, too thin
# to see. They are drawn 0.05 in wide, and the pale part next to them is
# shortened by the same 0.02 in, so the whole bar keeps its true length. The
# caption says the bars are to scale; 0.02 in changes nothing a reader sees.
SLIVER_W = 0.05


# ---------------------------------------------------------------------------
# A. Title and subtitle (same positions as title_block() in tf_style.py, but
#    drawn in pieces because "Variovorax" is in italics).
# ---------------------------------------------------------------------------

pieces(fig, ax, 0.45, HEIGHT - 0.35,
       [("Same ", "normal"), ("Variovorax ", "italic"), ("reads, two divisors", "normal")],
       size=TITLE, color=INK, weight="bold")
pieces(fig, ax, 0.45, HEIGHT - 0.72,
       [("Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0: two roots, similar ", "normal"),
        ("Variovorax ", "italic"), ("read counts", "normal")],
       size=SUBTITLE, color=MUTED)


# ---------------------------------------------------------------------------
# B. Row 1, the healthy root: a sliver named at genus, the rest unnamed.
# ---------------------------------------------------------------------------

row1_bottom = 2.95
row1_mid = row1_bottom + BAR_H / 2

# Left labels: which root, then its sample ID and field.
label(ax, 0.45, 3.34, "Healthy root", size=BODY, weight="bold")
label(ax, 0.45, 3.06, "SRR10043900 · field 8", size=NOTE, color=MUTED)

# The bar: the dark sliver (reads named at genus), then the pale rest.
row1_total_w = HEALTHY_ALL_READS * INCH_PER_READ                 # 3.476 in
row1_unnamed_reads = HEALTHY_ALL_READS - HEALTHY_NAMED_AT_GENUS   # 51,719
ax.add_patch(Rectangle((BAR_X, row1_bottom), SLIVER_W, BAR_H,
                       facecolor=INK, edgecolor="none"))
row1_rest_x = BAR_X + SLIVER_W
row1_rest_w = row1_total_w - SLIVER_W
ax.add_patch(Rectangle((row1_rest_x, row1_bottom), row1_rest_w, BAR_H,
                       facecolor=PALE, edgecolor=LINE, linewidth=1.2))
row1_rest_text = f"no genus name: {row1_unnamed_reads:,} reads"
fits(fig, row1_rest_text, NOTE, row1_rest_w - 0.3, "the pale part of row 1")
label(ax, row1_rest_x + row1_rest_w / 2, row1_mid, row1_rest_text,
      size=NOTE, color=MUTED, ha="center")

# Marker above the sliver, and a callout above it, joined by a short leader
# line. The callout sits 0.42 in above the marker so that the leader has room
# between the text and the marker without touching either.
row1_marker_x = BAR_X + 0.03
marker(ax, row1_marker_x, 3.53)
ax.plot([row1_marker_x, row1_marker_x], [3.61, 3.75], color=MUTED, lw=1.2)
pieces(fig, ax, BAR_X, 3.95,
       [(f"{HEALTHY_NAMED_AT_GENUS:,} named at genus, {HEALTHY_VARIOVORAX} of them ", "normal"),
        ("Variovorax", "italic")],
       size=NOTE, color=INK)

# Total read count, just right of the bar end.
label(ax, BAR_X + row1_total_w + 0.10, row1_mid, f"{HEALTHY_ALL_READS:,} reads",
      size=NOTE, color=MUTED)


# ---------------------------------------------------------------------------
# C. Row 2, the diseased root: about three quarters named at genus.
# ---------------------------------------------------------------------------

row2_bottom = 1.75
row2_mid = row2_bottom + BAR_H / 2

label(ax, 0.45, 2.14, "Diseased root", size=BODY, weight="bold")
label(ax, 0.45, 1.86, "SRR10043893 · field 6", size=NOTE, color=MUTED)

# The bar: dark part (43,361 reads named at genus, 72.2 %), then the pale rest
# (16,682 reads with no genus name). Both to scale.
row2_total_w = DISEASED_ALL_READS * INCH_PER_READ                 # 4.0 in
row2_named_w = DISEASED_NAMED_AT_GENUS * INCH_PER_READ            # 2.889 in
ax.add_patch(Rectangle((BAR_X, row2_bottom), row2_named_w, BAR_H,
                       facecolor=INK, edgecolor="none"))
ax.add_patch(Rectangle((BAR_X + row2_named_w, row2_bottom), row2_total_w - row2_named_w, BAR_H,
                       facecolor=PALE, edgecolor=LINE, linewidth=1.2))
row2_named_text = f"{DISEASED_NAMED_AT_GENUS:,} named at genus"
fits(fig, row2_named_text, NOTE, row2_named_w - 0.3, "the dark part of row 2")
label(ax, BAR_X + row2_named_w / 2, row2_mid, row2_named_text,
      size=NOTE, color="white", ha="center")

# Marker above the left end of the dark part: the 40 Variovorax reads are
# among the named reads, at no particular place in the bar.
row2_marker_x = BAR_X + 0.03
row2_marker_y = row2_bottom + BAR_H + 0.08                         # 2.33
marker(ax, row2_marker_x, row2_marker_y)

# Callout for row 2, the mirror of row 1's: the same offsets above the marker
# (leader from 0.08 to 0.22 in above it, text 0.42 in above it). It puts the
# 40 Variovorax reads in the drawing next to row 1's 37, so a reader sees
# that the two counts are about equal. "of them" refers to the 43,361 reads
# named at genus written inside the bar. The text sits between this marker
# and the bottom of row 1's bar (y 2.95), at least 0.10 in from each.
ax.plot([row2_marker_x, row2_marker_x],
        [row2_marker_y + 0.08, row2_marker_y + 0.22], color=MUTED, lw=1.2)
pieces(fig, ax, BAR_X, row2_marker_y + 0.42,
       [(f"{DISEASED_VARIOVORAX} of them ", "normal"), ("Variovorax", "italic")],
       size=NOTE, color=INK)

label(ax, BAR_X + row2_total_w + 0.10, row2_mid, f"{DISEASED_ALL_READS:,} reads",
      size=NOTE, color=MUTED)


# ---------------------------------------------------------------------------
# D. Value table: Variovorax's share of each root under the two divisors.
#    One column per setting of preprocessing.relative_to; the rows sit level
#    with the bars they belong to. The default (level) says so in its header,
#    and its values are in bold.
# ---------------------------------------------------------------------------

col_level = 9.2
col_all = 10.85

# "level (default)" is 1.50 in wide, centred at 9.2: it leaves 0.43 in
# before "all_reads".
label(ax, col_level, 4.02, "level (default)", size=NOTE, weight="bold", ha="center")
label(ax, col_all, 4.02, "all_reads", size=NOTE, weight="bold", ha="center")
label(ax, col_level, 3.74, "÷ reads at genus", size=NOTE, color=MUTED, ha="center")
label(ax, col_all, 3.74, "÷ all reads", size=NOTE, color=MUTED, ha="center")

# Row 1 (healthy) and row 2 (diseased), level with the bar centres.
label(ax, col_level, row1_mid, as_percent(healthy_share_level), size=HEADING, weight="bold", ha="center")
label(ax, col_all, row1_mid, as_percent(healthy_share_all), size=HEADING, ha="center")
label(ax, col_level, row2_mid, as_percent(diseased_share_level), size=HEADING, weight="bold", ha="center")
label(ax, col_all, row2_mid, as_percent(diseased_share_all), size=HEADING, ha="center")

# Footer row: what the two columns say, read top to bottom. A thin rule
# separates it from the two value rows, and y 1.5 keeps it closer to the
# table than to the legend below (y 1.0), so it reads as part of the table.
ax.plot([8.4, 11.4], [1.72, 1.72], color=LINE, lw=1.2)
label(ax, col_level, 1.5, "about 90-fold", size=NOTE, weight="bold", ha="center")
label(ax, col_all, 1.5, "about equal", size=NOTE, color=MUTED, ha="center")


# ---------------------------------------------------------------------------
# E. Legend: what the dark part, the pale part and the marker mean.
# ---------------------------------------------------------------------------

SWATCH = 0.18     # side of the legend squares, in inches

# Line 1, left: dark square = reads named at genus.
ax.add_patch(Rectangle((0.45, 1.0 - SWATCH / 2), SWATCH, SWATCH,
                       facecolor=INK, edgecolor="none"))
label(ax, 0.45 + SWATCH + 0.12, 1.0, "named at genus: kept at this level", size=NOTE)

# Line 1, right: pale square = reads with no genus name.
ax.add_patch(Rectangle((4.6, 1.0 - SWATCH / 2), SWATCH, SWATCH,
                       facecolor=PALE, edgecolor=LINE, linewidth=1.2))
label(ax, 4.6 + SWATCH + 0.12, 1.0, "no genus name: counted only by all_reads", size=NOTE)

# Line 2: the marker = where the Variovorax reads are (not to scale).
marker(ax, 0.45 + SWATCH / 2, 0.72)
pieces(fig, ax, 0.45 + SWATCH + 0.12, 0.72,
       [("Variovorax ", "italic"), ("reads, not to scale", "normal")],
       size=NOTE, color=INK)


# ---------------------------------------------------------------------------
# F. Bottom line: the values the model actually sees with tss_log.
# ---------------------------------------------------------------------------

bottom_text = (f"With tss_log the model sees log10 values: "
               f"{as_log(healthy_log_level)} and {as_log(diseased_log_level)} under level, "
               f"{as_log(healthy_log_all)} and {as_log(diseased_log_all)} under all_reads.")
label(ax, 0.45, 0.4, bottom_text, size=NOTE, color=MUTED)


save(fig, "relative-to-example")
