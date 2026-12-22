"""Draw cfmd-categories-by-dataset.svg: where each cFMD category's samples come from.

What the drawing shows
    The seven food categories of the cFMD case study, one horizontal bar each.
    Every bar is split into the datasets (studies) its samples come from, one
    segment per dataset, largest first. The largest dataset is the dark
    segment, with its number of samples written in it; a one-line key above
    the bars says so, so the number is not read as a percentage. The other
    datasets alternate two light greys. Bars show shares, not sizes: each bar
    is 100 % of its category, and the sample and dataset counts stand in two
    columns on the right. Drawn to scale, the bars would range 33 : 1 (dairy
    2,467 samples, fermented_grains 75), and the three smallest bars would be
    too short to read.
    Why it matters: grouped evaluation holds out whole datasets. A category
    that lives mostly in one or two datasets (fermented_beverages, fish,
    fermented_grains) keeps few training samples of that category in the
    fold that holds those datasets out. How each category scores is in
    docs/cfmd/results.md; scores depend on the run, so the drawing leaves
    them out.

Where it is used
    docs/cfmd/database.md, section "How the categories are distributed",
    directly after the table of categories (samples, datasets).
    Linked from the grouping page and from cfmd/results.md.

Where the numbers come from
    Input data, not results: they do not depend on any learner, seed or fold
    draw, so they stay the same as long as the cFMD release and the config's
    filters stay the same.
    Run:    the cFMD case study, config_cfmd_category.yaml (cFMD v1.3.2,
            input.cfmd.datasets: [] = all datasets,
            input.cfmd.min_samples_per_dataset: 10,
            preprocessing.min_samples_per_class: 50).
    The 10-sample minimum counts all of a dataset's samples, so a dataset can
    add fewer than 10 to one category (fish: 4 and 1). Example: FlintA_2023
    has 12 samples, 8 meat and 4 fish.

    How to read the values again after a re-run: first choice, no R needed
        File:   <run folder>/report_parts/06_preprocess_data/output.txt,
                the block "Groups x target".
        Step 06 prints this table after all of its own filters, so it holds
        exactly the samples the run used. One row per dataset, one column per
        category; R prints the columns in two blocks when they do not fit the
        line. For each category, take the non-zero numbers in its column and
        sort them, largest first: that is one list in DATASET_SIZES below.

    Alternative, in R, from the cFMD cache
        File:   cfmd_v1.3.2_meta.csv in <cache_dir>/v1.3.2/subsets/<key>/
                <cache_dir> = input.cfmd.cache_dir of the config;
                <key> = a short hash of the selection settings (datasets,
                completeness threshold, min_samples_per_dataset);
                selection.txt in the same folder lists them.
        This file holds the samples left after the filters of
        cfmd_prepare_inputs() (R/tabflux_cfmd_helpers.R: completeness,
        metadata match, datasets under 10 samples): 65 datasets, 3,886
        samples.
        Columns: category, dataset.
            meta <- read.csv("<cache_dir>/v1.3.2/subsets/<key>/cfmd_v1.3.2_meta.csv")
            n_per_category <- table(meta$category)
            # keep the categories with at least 50 samples, as step 06 does
            kept <- names(n_per_category)[n_per_category >= 50]
            meta <- meta[meta$category %in% kept, ]
            per_dataset <- table(meta$category, meta$dataset)
            # one line per category: its dataset sizes, largest first
            for (category in kept) {
                sizes <- per_dataset[category, ]
                print(sort(sizes[sizes > 0], decreasing = TRUE))
            }
        This recipe skips one step 06 filter: before counting, step 06 drops
        samples with zero reads at the modelled level (its output then shows
        "Dropping N sample(s) with zero reads"). If it dropped any, the R
        counts come out higher than the run's; the "Groups x target" table
        is then the one to use.

How to redraw
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/cfmd-categories-by-dataset.py
    Writes docs/assets/diagrams/cfmd-categories-by-dataset.svg and the PNG
    previews in the system temp folder (tabflux_diagrams/, see tf_style.py).
    Prints "does not fit: ..." for any text that has outgrown its space.
"""

import sys
from pathlib import Path

# tf_style.py sits in the same folder as this script; put that folder first on
# Python's search list so the import below finds it.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tf_style import (canvas, title_block, label, save, text_width, Rectangle,
                      INK, MUTED, NOTE)


# ---------------------------------------------------------------------------
# Data: the number of samples each dataset contributes to each category.
# ---------------------------------------------------------------------------
# One entry per category, in the order of the table on the page (largest
# category first). Each list holds the dataset sizes within that category,
# largest first, so its sum is the category's sample count.
# Source and recipe to read them again: see the notes at the top of the file.
# The seven categories total 3,680 samples. The lists hold 73 dataset entries
# but only 57 distinct datasets, because 11 datasets carry more than one of
# the seven categories (they appear in more than one list).
DATASET_SIZES = {
    "dairy": [262, 181, 158, 149, 144, 135, 132, 128, 113, 100, 88, 79, 77,
              73, 69, 62, 56, 49, 42, 39, 36, 32, 30, 24, 22, 22, 19, 18,
              18, 18, 15, 13, 12, 12, 10, 10, 10, 10],
    "fermented_beverages": [375, 21, 14, 12],
    "fruits_and_vegetables": [50, 40, 33, 23, 18, 16, 12, 12, 10, 10],
    "meat": [59, 57, 45, 12, 9, 8, 7],
    "fermented_meat": [50, 37, 16, 16, 15, 11, 9],
    "fish": [79, 57, 4, 1],
    "fermented_grains": [40, 30, 5],
}


# ---------------------------------------------------------------------------
# Layout (inches, origin at the lower left of the canvas)
# ---------------------------------------------------------------------------
HEIGHT = 5.85                # canvas height; the width is the usual 12 in
ROW_Y = [4.30, 3.75, 3.20, 2.65, 2.10, 1.55, 1.00]   # vertical centre of each bar
BAR_H = 0.36                 # bar height
NAME_RIGHT = 2.75            # category names end here (right-aligned)
BAR_LEFT = 2.9               # a bar starts here (0 %) ...
BAR_RIGHT = 9.4              # ... and ends here (100 %)
BAR_LEN = BAR_RIGHT - BAR_LEFT   # 6.5 in = 100 % of a category
SAMPLES_RIGHT = 10.35        # the "samples" column ends here (right-aligned)
DATASETS_RIGHT = 11.5        # the "datasets" column ends here (right-aligned)
HEADER_Y = 4.70              # height of the two column headers and of the key
TICK_LABEL_Y = 0.60          # height of the 0 / 50 / 100 % labels
AXIS_TITLE_Y = 0.32          # height of the axis title, the lowest text
MIN_GAP = 0.08               # smallest space allowed around a text (checks)

# Grey ramp for ordered values (the diagram colour code: light to dark
# #C5CED5, #8D9BA7, MUTED, INK). tf_style.py has no names for the two light
# greys, so they are written out here.
GREY_LIGHT = "#C5CED5"
GREY_MID = "#8D9BA7"

fig, ax = canvas(12.0, HEIGHT)

# Strings that turned out too wide for their space are collected here (blocks
# B and C) and reported at the end, so a change of text or data that breaks
# the layout is noticed.
too_wide = []


# ---------------------------------------------------------------------------
# A. Title and subtitle (same place on every diagram, see tf_style.title_block)
# ---------------------------------------------------------------------------
title_block(ax, HEIGHT,
            "Where each category’s samples come from",
            "cFMD v1.3.2, the 57 datasets of the cFMD case study: "
            "each bar is one category, split by dataset")


# ---------------------------------------------------------------------------
# B. Header row: a key to the dark segment (left) and the headers of the two
# number columns (right)
# ---------------------------------------------------------------------------
# B1. Key. The white number in the dark segment is a count of samples, not a
# percentage, although the axis below is in per cent (fish's dark segment
# reads "79" and ends at 56 %). This line says what the dark segment and its
# number are. It starts where the bars start and sits in the empty left part
# of the header row.
KEY_TEXT = "dark: the largest dataset, number = its samples"
label(ax, BAR_LEFT, HEADER_Y, KEY_TEXT, size=NOTE, color=MUTED, ha="left")

# B2. Column headers over the two number columns on the right.
label(ax, SAMPLES_RIGHT, HEADER_Y, "samples", size=NOTE, weight="bold",
      color=MUTED, ha="right")
label(ax, DATASETS_RIGHT, HEADER_Y, "datasets", size=NOTE, weight="bold",
      color=MUTED, ha="right")

# B3. Width check: the key shares its line with the "samples" header, so it
# must end at least MIN_GAP before that header begins.
key_right = BAR_LEFT + text_width(fig, KEY_TEXT, NOTE)
samples_header_left = SAMPLES_RIGHT - text_width(fig, "samples", NOTE, weight="bold")
if key_right + MIN_GAP > samples_header_left:
    too_wide.append("key in the header row")


# ---------------------------------------------------------------------------
# C. One row per category: name, bar split by dataset, the two counts
# ---------------------------------------------------------------------------
for category, row_y in zip(DATASET_SIZES, ROW_Y):
    sizes = DATASET_SIZES[category]
    n_samples = sum(sizes)       # the category's sample count
    n_datasets = len(sizes)      # how many datasets it comes from
    bar_bottom = row_y - BAR_H / 2

    # C1. Category name, left of the bar. It must fit between the left margin
    # (0.45 in) and NAME_RIGHT; the 0.15 in from NAME_RIGHT to the bar keeps
    # it clear of the bar.
    label(ax, NAME_RIGHT, row_y, category, size=NOTE, color=INK, ha="right")
    name_width = text_width(fig, category, NOTE)
    if name_width > NAME_RIGHT - 0.45:
        too_wide.append(f"category name {category}")

    # C2. The bar: one segment per dataset, left to right, largest first.
    # A segment's length is the dataset's share of the category:
    # dataset samples / category samples x 6.5 in.
    # The first (largest) segment is INK; after it the segments alternate
    # the mid and the light grey, so neighbouring datasets stay apart.
    segment_left = BAR_LEFT
    boundaries = []              # x of each joint between two segments
    for position, dataset_n in enumerate(sizes):
        segment_len = dataset_n / n_samples * BAR_LEN
        if position == 0:
            colour = INK
        elif position % 2 == 1:
            colour = GREY_MID
        else:
            colour = GREY_LIGHT
        ax.add_patch(Rectangle((segment_left, bar_bottom), segment_len, BAR_H,
                               facecolor=colour, edgecolor="none"))
        segment_left = segment_left + segment_len
        boundaries.append(segment_left)

    # C3. Thin white lines on the joints between segments (not on the right
    # end of the bar), so that two segments of the same grey stay apart.
    for joint_x in boundaries[:-1]:
        ax.plot([joint_x, joint_x], [bar_bottom, bar_bottom + BAR_H],
                color="white", lw=0.8, solid_capstyle="butt")

    # C4. The largest dataset's sample count, in white, centred in the dark
    # segment. It must fit inside that segment with MIN_GAP on both sides.
    largest = sizes[0]
    largest_len = largest / n_samples * BAR_LEN
    label(ax, BAR_LEFT + largest_len / 2, row_y, f"{largest:,}", size=NOTE,
          weight="bold", color="white", ha="center")
    count_width = text_width(fig, f"{largest:,}", NOTE, weight="bold")
    if count_width + 2 * MIN_GAP > largest_len:
        too_wide.append(f"largest-dataset count of {category}")

    # C5. The two counts in the right-hand columns: samples (with a thousands
    # separator, e.g. 2,467) and datasets.
    label(ax, SAMPLES_RIGHT, row_y, f"{n_samples:,}", size=NOTE, color=INK, ha="right")
    label(ax, DATASETS_RIGHT, row_y, f"{n_datasets}", size=NOTE, color=INK, ha="right")


# ---------------------------------------------------------------------------
# D. x axis under the last bar: three short ticks (0, 50 and 100 %), their
# labels and the axis title. The bars show shares, so the axis is in per cent.
# ---------------------------------------------------------------------------
# The ticks hang from the bottom edge of the last bar and stop 0.06 in lower,
# which leaves about 0.065 in of white above the tick labels.
last_bar_bottom = ROW_Y[-1] - BAR_H / 2
tick_top = last_bar_bottom
tick_bottom = tick_top - 0.06
for tick_x, tick_text in [(BAR_LEFT, "0 %"),
                          (BAR_LEFT + BAR_LEN / 2, "50 %"),
                          (BAR_RIGHT, "100 %")]:
    ax.plot([tick_x, tick_x], [tick_bottom, tick_top], color=MUTED, lw=1.2,
            solid_capstyle="butt")
    label(ax, tick_x, TICK_LABEL_Y, tick_text, size=NOTE, color=MUTED, ha="center")
# The axis title is the lowest text. At y 0.32 it keeps 0.09 in of white
# between it and the tick labels, and about 0.2 in above the bottom edge of
# the canvas, so it does not crowd the edge of the white panel the drawing
# makes in the dark theme of the site.
label(ax, BAR_LEFT + BAR_LEN / 2, AXIS_TITLE_Y, "share of the category’s samples",
      size=NOTE, color=MUTED, ha="center")


# ---------------------------------------------------------------------------
# E. Report any string that did not fit, then write the SVG and the preview
# ---------------------------------------------------------------------------
for what in too_wide:
    print(f"does not fit: {what}")

save(fig, "cfmd-categories-by-dataset")
