"""Diagram: one taxonomy string, read two ways (by position and by prefix).

What the drawing shows
    The taxonomy string of the amplicon demo's most abundant ASV, and a table
    that reads its seven ranks (kingdom ... species) in two ways. The drawing
    calls the parts of the string between the ";" "positions" (the R code
    calls them "fields"); it avoids the word "field" because the amplicon demo
    also groups its samples by pea field.
    - by position: position 1 = kingdom ... position 6 = genus, position 7 =
      species, as TabFlux 1.6.0 read every string and as 1.7.0 still reads
      strings without rank prefixes;
    - by prefix: each rank is the part that starts with its own prefix
      (k__, p__, c__, o__, f__, g__, s__), as TabFlux 1.7.0 reads any string
      that has prefixes.
    SILVA 144 puts a kingdom (k__) after the domain (d__), so read by position
    every rank from the phylum down is one position off and position 6 (the
    genus) holds a family, Rhizobiaceae (in red). Read by prefix, the string
    has no g__ part, so the genus is unassigned and the ASV's reads are
    dropped when the table is summed up to genus level.

Where it is used
    docs/getting-started/your-data.md, section "How features are named",
    after the naming table. Linked from docs/workflow/data-preparation.md,
    "Aggregation to a taxonomic level".

Where the content comes from
    Input data only (no run output), so the drawing does not change when the
    demo is run again:
    - tests/data/metaflux_PRJNA562911/asv_table_seqs.txt.gz: the MetaFlux
      16S table of BioProject PRJNA562911 (field pea root rot). One row per
      ASV: its sequence, one count column per sample, and the taxonomy string
      in the last column ("taxonomy").
    - The reading rules are in R/tabflux_data_helpers.R:
      taxonomy_rank_positions (the field number of each rank),
      taxonomy_rank_prefixes (the prefix of each rank) and taxonomy_field()
      (reads by prefix when any field starts with 1-3 lower-case letters and
      "__", otherwise by position; the kingdom falls back to d__ only when
      there is no k__). clean_taxon_labels() strips the prefix from the name.

How to redraw
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/taxonomy-prefix-vs-position.py
    This writes docs/assets/diagrams/taxonomy-prefix-vs-position.svg and the
    PNG previews in the system temp folder (see tf_style.py).
"""

import sys
from pathlib import Path

# tf_style.py sits in the same folder as this script; adding the folder to
# Python's search path lets the import below find it from any working folder.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tf_style import (canvas, title_block, box, label, save,
                      INK, MUTED, RED, PALE, LINE, NOTE)


# ── Data (input data, hard-coded) ────────────────────────────────────────────
# The ASV with the largest read total in asv_table_seqs.txt.gz.
# TabFlux names an ASV "ASV_" + the first 12 characters of the md5 checksum of
# its sequence (sequence_based_feature_ids() in R/tabflux_data_helpers.R).
# The taxonomy string is copied from that row's "taxonomy" column, cut after
# the third ";" so it fits on two lines in the drawing.
# Why the string stops at the family: MetaFlux classified the ASVs with SINTAX
# and drops every rank whose support is below its 0.8 cutoff (sintax_cutoff,
# tests/data/metaflux_PRJNA562911/config_used.yaml). This ASV's genus call
# (Rhizobium--other) had support 0.70 (tests/data/metaflux_PRJNA562911/
# README.md), so MetaFlux wrote no g__ part. "Unassigned" at genus is therefore the
# correct reading of this string, not a loss caused by reading by prefix.
asv_id = "ASV_2743823e7602"
taxonomy_line_1 = "d__Bacteria;k__Pseudomonadati;p__Pseudomonadota;"
taxonomy_line_2 = "c__Alphaproteobacteria;o__Hyphomicrobiales--other;f__Rhizobiaceae"

# Read counts for the footer. How to read them again from the table:
#   asv_reads   = sum of the count columns in this ASV's row;
#   total_reads = sum of all count columns over all rows (every read in the demo).
asv_reads = 1112736
total_reads = 8073951
asv_percent = 100 * asv_reads / total_reads      # 13.78..., written as 13.8 %

# The seven ranks, one row each: (rank, read by position, read by prefix).
# - By position: the part at position N of the string, with its prefix
#   removed; a string with only 6 parts has no position 7, so the species is
#   unassigned.
# - By prefix: the part that starts with the rank's prefix; the string has no
#   g__ and no s__ part, so genus and species are unassigned.
# The genus row gets its own style in block D below (bold, red, on a band).
rows = [
    ("kingdom", "position 1: Bacteria", "k__: Pseudomonadati"),
    ("phylum", "position 2: Pseudomonadati", "p__: Pseudomonadota"),
    ("class", "position 3: Pseudomonadota", "c__: Alphaproteobacteria"),
    ("order", "position 4: Alphaproteobacteria", "o__: Hyphomicrobiales--other"),
    ("family", "position 5: Hyphomicrobiales--other", "f__: Rhizobiaceae"),
    ("genus", "position 6: Rhizobiaceae, a family", "no g__: unassigned"),
    ("species", "no position 7: unassigned", "no s__: unassigned"),
]

# Layout of the table, in inches from the lower-left corner of the canvas.
# One row every 0.35 in, from y 3.4 (kingdom) down to y 1.3 (species).
row_y = [3.4, 3.05, 2.7, 2.35, 2.0, 1.65, 1.3]
x_rank = 0.65        # column 1: the rank
x_position = 2.3     # column 2: read by position
x_prefix = 7.0       # column 3: read by prefix

height = 6.2
fig, ax = canvas(12.0, height)

# ── A. Title and subtitle ────────────────────────────────────────────────────
title_block(ax, height, "One taxonomy string, read two ways",
            "Amplicon demo (PRJNA562911): its most abundant ASV, "
            "as MetaFlux wrote it from SILVA 144")

# ── B. The taxonomy string, as it stands in the input table ──────────────────
# A neutral box holding the ASV ID (bold) and its taxonomy string over two
# lines. The ID sits on the left as a label; both lines of the string start
# at x 2.95, so the two lines read as one string and not as a new row.
# Measured widths (text_width() at NOTE): the ID is 2.08 in wide, so it ends
# at x 2.73 and leaves 0.22 in before x 2.95; line 2 is 6.45 in wide, so it
# ends at x 9.40, well inside the box edge at x 11.55.
box(ax, 0.45, 4.2, 11.1, 0.95, PALE, LINE)
label(ax, 0.65, 4.9, asv_id, size=NOTE, weight="bold")
label(ax, 2.95, 4.9, taxonomy_line_1, size=NOTE)
label(ax, 2.95, 4.5, taxonomy_line_2, size=NOTE)

# ── C. Table headers and the rule under them ─────────────────────────────────
# The position column is grey (MUTED): the old reading, and the one TabFlux
# still uses for strings without prefixes. The prefix column is dark (INK):
# what TabFlux 1.7.0 does with this string.
label(ax, x_rank, 3.85, "rank", size=NOTE, weight="bold", color=MUTED)
label(ax, x_position, 3.85, "read by position (6th = genus)",
      size=NOTE, weight="bold", color=MUTED)
label(ax, x_prefix, 3.85, "read by prefix (what TabFlux does)",
      size=NOTE, weight="bold", color=INK)
ax.plot([0.45, 11.55], [3.65, 3.65], color=LINE, lw=1.2)

# ── D. One row per rank ──────────────────────────────────────────────────────
# A pale band marks the genus row, the level the demo is modelled at. It is
# drawn first so the row's text sits on top of it.
box(ax, 0.45, 1.48, 11.1, 0.34, PALE, PALE)

for (rank, by_position, by_prefix), y in zip(rows, row_y):
    if rank == "genus":
        # The genus row: by position, position 6 (the genus) holds a family
        # (a wrong reading, so red); by prefix the genus is unassigned.
        label(ax, x_rank, y, rank, size=NOTE, weight="bold")
        label(ax, x_position, y, by_position, size=NOTE, weight="bold", color=RED)
        label(ax, x_prefix, y, by_prefix, size=NOTE, weight="bold", color=INK)
    else:
        label(ax, x_rank, y, rank, size=NOTE)
        label(ax, x_position, y, by_position, size=NOTE, color=MUTED)
        label(ax, x_prefix, y, by_prefix, size=NOTE, color=INK)

# ── E. Why the positions shift, and what it costs at genus level ─────────────
# The note explains the one-position shift; the footer gives the consequence
# for the demo: an unassigned genus means the ASV's reads are dropped when the
# counts are summed up to genus level (TabFlux reports the number of dropped
# features and the share of reads kept; aggregate_counts_by_taxon() in
# R/tabflux_data_helpers.R).
label(ax, 0.45, 0.85,
      "From phylum down every rank is one position off: SILVA 144 puts k__ after d__.",
      size=NOTE, color=MUTED)
# The numbers come from the data block at the top: ":," writes them with
# thousands separators (1,112,736), ".1f" rounds the per cent to one decimal.
footer = (f"At genus level this ASV has no name, so its reads are dropped: "
          f"{asv_reads:,} of the demo’s {total_reads:,} reads ({asv_percent:.1f} %).")
label(ax, 0.45, 0.45, footer, size=NOTE, color=INK)

save(fig, "taxonomy-prefix-vs-position")
