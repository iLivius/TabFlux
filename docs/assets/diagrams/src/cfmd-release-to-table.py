"""Diagram: from the cFMD release to the table the models see.

What the drawing shows
    A top-to-bottom flow of what happens to the curated Food Metagenomic Data
    (cFMD) release v1.3.2 before any model is fitted, for the cFMD case study
    (config_cfmd_category.yaml, all datasets). Each box is one filter and
    gives what is left after it; the grey notes on the right say what that
    filter removed. The first four boxes are the cFMD module, which step 03
    calls (input.cfmd; R/tabflux_cfmd_helpers.R, cfmd_prepare_inputs()); the
    last box is step 06: its class filter (preprocessing.min_samples_per_class)
    and, right after it, the removal of the taxa that none of the kept
    samples has.
    A dashed box at the bottom gives the same path for the cFMD demo
    (config_cfmd_demo.yaml, 18 named datasets).
    "Taxa" in the drawing: the SGBs plus the few eukaryotic taxa with EUK
    ids (t__EUK...), which MetaPhlAn profiles carry next to the SGBs; about
    1 % of each count (56 of the 7,285 the case-study models see).

Where it is used
    docs/cfmd/database.md, top of the section "How TabFlux reads it", before
    the table of the module's steps. Linked from cfmd/index.md and
    cfmd/running.md.

Where the numbers come from
    All numbers are input data and config filters, not model results: they
    do not change unless the cFMD release or the filter settings change.
    - Release counts (metadata rows, datasets, profile columns, taxa):
      counted from the release files that the module caches under
      input.cfmd.cache_dir, folder v1.3.2/ (cFMD_metadata.tsv and the
      <dataset>_taxonomic_profiles.tsv files). Taxa are counted by their
      t__ name (t__SGB... or t__EUK...), not by full lineage (see the B2
      note in block B).
    - Taxa that step 06 drops because no kept sample has them: its line
      "Dropping 562 taxa with no reads in the 3680 samples kept", or counted
      from the module's table in the same cache, folder
      v1.3.2/subsets/<id>/ (see the B5 note in block D).
    - What the module kept: its messages in the step 03 output of a case-study
      run, report_parts/03_set_parameters/output.txt
      ("cFMD v1.3.2: 3886 samples x 7847 taxa from 65 datasets ...").
    - What step 06 kept: report_parts/06_preprocess_data/output.txt
      ("After filtering:  3680 samples and 7285 features", then the class and
      group tables).
    - The demo: the same two files in a cFMD demo run folder.

How to redraw it
    From the repository root:
        python3 -I -B docs/assets/diagrams/src/cfmd-release-to-table.py
    This writes docs/assets/diagrams/cfmd-release-to-table.svg and a PNG
    preview in the system temp folder (see tf_style.py).
"""

import sys
from pathlib import Path

# tf_style.py sits next to this script; make it importable from any folder.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tf_style import canvas, title_block, box, label, arrow, save
from tf_style import BODY, NOTE, INK, MUTED, PALE, LINE


# ---------------------------------------------------------------------------
# A. Canvas, title and subtitle
# ---------------------------------------------------------------------------
# 12 x 7.6 inches, like every documentation diagram 12 in wide. title_block()
# puts the title 0.35 in and the subtitle 0.72 in below the top edge.
HEIGHT = 7.6
fig, ax = canvas(12.0, HEIGHT)
title_block(ax, HEIGHT,
            "From the cFMD release to the table the models see",
            "cFMD v1.3.2 and config_cfmd_category.yaml (all datasets), TabFlux 1.7.0")


# ---------------------------------------------------------------------------
# B. The five main boxes, one per filter, top to bottom
# ---------------------------------------------------------------------------
# Every box spans x 0.9-5.9. Inside it: a bold heading (BODY) naming the
# filter, then one or two NOTE lines with what is left after that filter.
# All boxes are neutral (PALE fill, LINE border); only the last one, the
# table the models are trained on, gets a dark INK border.
#
# The counts, and where to read them again:
#   B1  4,125 rows in 109 datasets: rows and distinct dataset_name values of
#       cFMD_metadata.tsv in the cache.
#   B2  107 profile files (step 03 message "107 dataset profile(s) to load");
#       4,067 sample columns and 8,161 distinct taxa in those files
#       (8,080 SGBs and 81 EUK ids).
#       The files hold 8,168 distinct lineage rows (rows starting with
#       "k__"), 7 more than there are taxa. The reason: HeilCS_2018, a
#       1-sample profile in the older file format, names 7 SGBs (SGB991,
#       SGB1190, SGB1192, SGB1194, SGB1200, SGB17307, SGB89217) with the
#       older phylum names (Proteobacteria, Actinobacteria instead of
#       Pseudomonadota, Actinomycetota). The module merges the profiles on
#       the full lineage (cfmd_prepare_inputs() in R/tabflux_cfmd_helpers.R),
#       so each of these 7 SGBs is two rows until HeilCS_2018 is dropped at
#       B4. The drawing counts taxa by their t__ name, the unit of B4 and
#       B5. To count again, in the cache folder v1.3.2/:
#         cut -f1 *_taxonomic_profiles.tsv | grep '^k__' | sort -u | wc -l
#       gives the 8,168 lineage rows; cutting each of those lines down to
#       its "t__" part before "sort -u" gives the 8,161 taxa.
#   B3  two checks per sample, both in cfmd_prepare_inputs(). First, the
#       sample's profile must sum to at least 99 %: the sum of its relative
#       abundances, not genome completeness (input.cfmd.completeness_threshold,
#       default 99 in R/tabflux_config_helpers.R; profiles of older cFMD
#       releases left an unclassified share out of the file and sum to
#       less). Second, the sample needs a matching row in cFMD_metadata.tsv.
#       In v1.3.2 both remove nothing, so B3 repeats no count.
#   B4  min_samples_per_dataset: 10 (config_cfmd_category.yaml). Step 03
#       message "3886 samples x 7847 taxa from 65 datasets"; the 15
#       categories are the "Levels:" line of the step 05 output. From here
#       on there is one row per taxon again, because HeilCS_2018 is one of
#       the dropped datasets (7,847 rows, 7,847 t__ names in the taxa file
#       of the cache folder v1.3.2/subsets/<id>/).
#   B5  min_samples_per_class: 50 (config_cfmd_category.yaml). Step 06
#       output "After filtering:  3680 samples and 7285 features"; its class
#       table has 7 categories and its group table 57 datasets. 7,285 =
#       7,847 - 562: step 06 drops the 562 taxa that occur in none of the
#       3,680 kept samples (its line "Dropping 562 taxa with no reads in the
#       3680 samples kept"; B5 side note in block D).
BOX_X = 0.9          # left edge of the main boxes
BOX_W = 5.0          # width: the boxes end at x 5.9
TEXT_X = 1.1         # left edge of the text inside the boxes (0.2 in padding)

# One entry per box: bottom y, top y, heading (text, y), lines [(text, y)],
# border colour and border width. In every box the heading sits 0.30 in
# above the first line and the lines are 0.27 in apart, which leaves at
# least 0.08 in between the letters of two lines; the text keeps 0.19-0.21 in
# from the top and bottom borders.
main_boxes = [
    {   # B1: the release as published on GitHub
        "y0": 5.75, "y1": 6.45,
        "heading": ("cFMD v1.3.2 on GitHub", 6.25),
        "lines": [("109 datasets · 4,125 metadata rows", 5.95)],
        "border": LINE, "lw": 1.2,
    },
    {   # B2: profile files read; only lineage rows (k__|p__|...|t__SGB) kept
        "y0": 4.75, "y1": 5.45,
        "heading": ("Profiles read, lineage rows only", 5.25),
        # 8,161 taxa, not the 8,168 lineage rows of the files (block B notes).
        "lines": [("107 datasets · 4,067 samples · 8,161 taxa", 4.95)],
        "border": LINE, "lw": 1.2,
    },
    {   # B3: the two per-sample checks of cfmd_prepare_inputs(): the
        # profile's abundance sum (not genome completeness) and a matching
        # metadata row. The line sits at 3.96, not 3.95 as in B1 and B2:
        # a 0.01 in shift, not visible.
        "y0": 3.75, "y1": 4.45,
        "heading": ("Sample checks", 4.25),
        "lines": [("profile sums to ≥ 99 % · has a metadata row", 3.96)],
        "border": LINE, "lw": 1.2,
    },
    {   # B4: small datasets dropped (a held-out dataset needs samples to score)
        "y0": 2.5, "y1": 3.45,
        "heading": ("Datasets with ≥ 10 samples", 3.26),
        "lines": [("65 datasets · 3,886 samples ·", 2.96),
                  ("7,847 taxa · 15 categories", 2.69)],
        "border": LINE, "lw": 1.2,
    },
    {   # B5: rare categories dropped in step 06; this is the modelling table
        "y0": 1.25, "y1": 2.2,
        "heading": ("Categories with ≥ 50 samples (step 06)", 2.01),
        "lines": [("57 datasets · 3,680 samples ·", 1.71),
                  ("7,285 taxa · 7 categories", 1.44)],
        "border": INK, "lw": 1.6,
    },
]

for b in main_boxes:
    box(ax, BOX_X, b["y0"], BOX_W, b["y1"] - b["y0"],
        fill=PALE, border=b["border"], lw=b["lw"])
    heading_text, heading_y = b["heading"]
    label(ax, TEXT_X, heading_y, heading_text, size=BODY, weight="bold", color=INK)
    for line_text, line_y in b["lines"]:
        label(ax, TEXT_X, line_y, line_text, size=NOTE, color=INK)


# ---------------------------------------------------------------------------
# C. Arrows down the middle, from each box to the next
# ---------------------------------------------------------------------------
# Plain MUTED arrows at x 3.4 (the middle of the boxes), from the bottom edge
# of one box to the top edge of the box below it.
ARROW_X = 3.4
for upper, lower in zip(main_boxes[:-1], main_boxes[1:]):
    arrow(ax, (ARROW_X, upper["y0"]), (ARROW_X, lower["y1"]))


# ---------------------------------------------------------------------------
# D. Side notes: what each filter removed
# ---------------------------------------------------------------------------
# NOTE size, MUTED, starting at x 6.2. A short leader line (x 5.9-6.1) ties
# the first line of each note to its box. The leader is thin, solid and
# MUTED: a pale or dotted line almost disappears at the page width of
# 720 px, and a dashed MUTED line would mean "removed or absent" in these
# diagrams. Two-line notes keep 0.27-0.28 in between their lines, as the
# boxes do. The three-line B5 note sits level with the three text rows of
# its box (2.01 / 1.71 / 1.44).
#   B1  KawaiT_2012 (2 rows) and RippF_2014 (1 row) are in cFMD_metadata.tsv
#       but have no profile file (header of R/tabflux_cfmd_helpers.R).
#       55 metadata rows in 18 datasets name a sample that has no column in
#       its dataset's profile file (metadata keys "<dataset_name>__<sample_id>"
#       against the profile column names).
#   B2  step 03 message "HeilCS_2018: 6 non-lineage row(s) dropped". These
#       six rows are the metadata rows (macrocategory, category, type, ...)
#       that profiles carried up to cFMD v1.3.0 and that v1.3.1 removed
#       everywhere except in HeilCS_2018 (header of R/tabflux_cfmd_helpers.R).
#       They hold no abundances, so skipping them loses nothing; HeilCS_2018
#       (1 sample) is itself dropped at B4.
#   B3  no step 03 message for either check: nothing removed.
#   B4  the 42 datasets named in the step 03 message "dataset(s) with fewer
#       than 10 samples dropped" (181 samples: 4,067 - 3,886); 8,161 - 7,847
#       = 314 taxa with zero abundance in every kept sample. Counted in
#       lineage rows it is 8,168 - 7,847 = 321: the 7 extra rows are the
#       old-name lineages of HeilCS_2018 (block B notes), whose SGBs stay
#       in the table under their new names.
#   B5  15 - 7 = 8 categories and 3,886 - 3,680 = 206 samples; 65 - 57 = 8
#       datasets held only samples of those categories.
#       562 of the 7,847 taxa occur in none of the 3,680 kept samples. Right
#       after the class filter, step 06 drops the taxa with no reads in any
#       kept sample (its line "Dropping 562 taxa with no reads in the 3680
#       samples kept"), so 7,285 taxa reach the models ("After filtering:
#       3680 samples and 7285 features"). To count again: in the cache folder
#       v1.3.2/subsets/<id>/, keep the samples of cfmd_v1.3.2_meta.csv whose
#       category has at least 50 samples, then count the rows of
#       cfmd_v1.3.2_counts.csv.gz that are 0 in all of those samples.
NOTE_X = 6.2
LEADER_X0, LEADER_X1 = 5.9, 6.1

side_notes = [
    # (lines of the note, y of each line); the leader sits at the first line
    [("no profile file: KawaiT_2012, RippF_2014 (3 rows)", 6.25),
     ("no profile column: 55 rows in 18 datasets", 5.97)],                # B1
    [("HeilCS_2018: 6 metadata rows in the profile skipped", 5.1)],        # B2
    [("v1.3.2: no sample removed", 4.1)],                                  # B3
    [("−42 datasets (181 samples);", 3.1),
     ("314 taxa no longer in any sample", 2.83)],                          # B4
    [("−8 categories (206 samples),", 2.01),
     ("which empties 8 datasets;", 1.71),
     ("562 taxa now in no sample are dropped", 1.44)],                     # B5
]

for note in side_notes:
    first_y = note[0][1]
    ax.plot([LEADER_X0, LEADER_X1], [first_y, first_y],
            color=MUTED, lw=1.0, solid_capstyle="butt")
    for note_text, note_y in note:
        label(ax, NOTE_X, note_y, note_text, size=NOTE, color=MUTED)


# ---------------------------------------------------------------------------
# E. Bracket: which boxes belong to the cFMD module (step 03)
# ---------------------------------------------------------------------------
# A thin MUTED vertical line left of the boxes, from the bottom of B4 (y 2.5)
# to the top of B1 (y 6.45), with short ticks towards the boxes at both ends.
# Its label is turned 90 degrees and centred on the line's middle.
BRACKET_X = 0.75
TICK_X = 0.85
BRACKET_Y0, BRACKET_Y1 = 2.5, 6.45
ax.plot([BRACKET_X, BRACKET_X], [BRACKET_Y0, BRACKET_Y1], color=MUTED, lw=1.2)
ax.plot([BRACKET_X, TICK_X], [BRACKET_Y0, BRACKET_Y0], color=MUTED, lw=1.2)
ax.plot([BRACKET_X, TICK_X], [BRACKET_Y1, BRACKET_Y1], color=MUTED, lw=1.2)
label(ax, 0.55, (BRACKET_Y0 + BRACKET_Y1) / 2, "cFMD module, step 03 (input.cfmd)",
      size=NOTE, color=MUTED, ha="center", rotation=90)


# ---------------------------------------------------------------------------
# F. Dashed box: the same path for the cFMD demo
# ---------------------------------------------------------------------------
# White fill, dashed border, across the full content width. Numbers from
# a cFMD demo run: step 03 message "1020 samples x 4494 taxa from 18
# datasets"; step 06 "Dropping 541 taxa with no reads in the 891 samples
# kept" and "After filtering:  891 samples and 3953 features", with four
# categories (dairy 447, fermented_meat 154, fruits_and_vegetables 159,
# meat 131).
# Border colour: the mid grey #8D9BA7, darker than LINE, because a dashed
# LINE border almost disappears at the page width of 720 px. It is not
# MUTED, because a dashed MUTED border means "removed or absent" in these
# diagrams, and the demo path is neither.
DEMO_BORDER = "#8D9BA7"
box(ax, 0.45, 0.12, 11.1, 0.85, fill="white", border=DEMO_BORDER, ls="--")
label(ax, 0.65, 0.72,
      "cFMD demo (config_cfmd_demo.yaml): 18 named datasets → 1,020 samples · 4,494 taxa",
      size=NOTE, color=INK)
label(ax, 0.65, 0.4, "→ step 06: 891 samples · 3,953 taxa · 4 categories", size=NOTE, color=INK)


save(fig, "cfmd-release-to-table")
