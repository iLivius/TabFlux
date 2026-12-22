# =============================================================================
# Step 04 of 19: Report title
# =============================================================================
# Why this step
#   All reports come from one template, titled "TabFlux report", and the
#   wrapper (scripts/run_multi_tax_levels.R) makes one report per taxonomic
#   level. This step titles each report after what it models (target and
#   level) or with the title set in the config. It prints the title block as
#   YAML (the plain-text settings format of a Quarto file's header); Quarto
#   reads the report's title from it. No data is read.
#
# Takes in
#   - tabflux_config (step 02): output.report_title, output.report_author
#   - target, tax_level, format_tax_level_label() (step 03): class column,
#     this run's level and its display name (ASV, SGB or the rank name)
#   - ds, ver (step 03): dataset.id and dataset.version, the run label
# What it does
#   1. Stops the run if the title or author holds a backslash (see below).
#   2. Chooses title and subtitle.  3. Prints them (and the author) as YAML.
# Produces
#   - In the report: title, subtitle and, when set, an "Author" line at the
#     top of the page (no section of its own). The step runner saves the
#     printed block in report_parts/04_report_title/, where the report
#     template reads it.
#   - yaml_quote, report_title, report_subtitle, report_author, default_title,
#     level_label, author_lines: no later step uses them
# Run by hand: run steps 01 to 03 first in the same R session
#   (docs/getting-started/interactive.md); the block then only prints in the
#   console. Usually the step runner runs all 19.
# Former notebook chunk: "report title" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----

# Quote one text (title, subtitle or author) for YAML: wrap it in double
# quotes and put a backslash before each double quote inside, so a title that
# contains quotes stays one valid value. Backslashes are not escaped here:
# the check below refuses them in the two settings the user writes.
# Returns the quoted text; used by the cat() call at the end of this step.
yaml_quote <- function(x) paste0('"', gsub('"', '\\"', x, fixed = TRUE), '"')

# The two report settings from the config (step 02); both default to "".
# Empty or only spaces counts as not set: default title, no author line.
report_title  <- as.character(tabflux_config$output$report_title[[1]])
report_author <- as.character(tabflux_config$output$report_author[[1]])

# A backslash in the title or the author cannot reach the page intact. YAML
# reads it as the start of a special character: "\n" becomes a line break
# and an unknown one such as "\d" makes the block invalid, so the report
# render, which only starts after all 19 steps, would stop with a YAML error
# that names neither setting. Escaping it for YAML is not enough either: the
# page converter (pandoc) then reads a word that starts with a backslash as a
# LaTeX command and drops it ("C:\data" would show as "C:"). So the run stops
# here, a few seconds in, and the message names the two settings to change.
if (grepl("\\", paste0(report_title, report_author), fixed = TRUE)) {
  stop("output.report_title and output.report_author cannot contain a backslash (\\): ",
       "remove it or use another character, e.g. /.", call. = FALSE)
}
default_title <- !nzchar(trimws(report_title))

# Title and subtitle. No title in the config: the title says what the run
# models, e.g. "Predicting health from genus-level profiles", and the subtitle
# is the run label "<dataset.id> · run <dataset.version>". A title set in
# the config is kept, and the subtitle then names target and level, so the
# reports of one wrapper run still differ. The level is shown by its display
# name from format_tax_level_label() (step 03): "ASV", "SGB" or the rank name,
# however the config or the wrapper spelled it (the wrapper writes "" for ASV
# and "sgb" for SGB into each level's config, which would otherwise print as
# "-level" and "sgb-level").
# "\u00b7" in the text below prints as the middle dot "·".
level_label <- format_tax_level_label(tax_level)
if (default_title) {
  report_title <- sprintf("Predicting %s from %s-level profiles", target, level_label)
  report_subtitle <- sprintf("%s \u00b7 run %s", ds, ver)
} else {
  report_subtitle <- sprintf("Target: %s \u00b7 Taxonomic level: %s \u00b7 run %s", target, level_label, ver)
}

# The author lines, only when output.report_author is set. Quarto reads this
# block from the step's printed output, not from the file's own header, and
# then shows an author on the page only in its list form ("authors:" with a
# "- name:" entry), as an "Author" line next to the date. The plain "author:"
# key is kept too: it fills the hidden <meta name="author"> tag in the HTML
# file's head.
author_lines <- ""
if (nzchar(trimws(report_author))) {
  author_lines <- paste0("author: ", yaml_quote(report_author), "\n",
                         "authors:\n  - name: ", yaml_quote(report_author), "\n")
}

# Print the YAML block between two "---" lines.
# The report template's "report title" chunk prints this text back as it is
# (no box around it), so Quarto reads it as part of the report's header and
# its title replaces the placeholder "TabFlux report".
cat("---\n",
    "title: ", yaml_quote(report_title), "\n",
    "subtitle: ", yaml_quote(report_subtitle), "\n",
    author_lines,
    "---\n", sep = "")
# ---- End of step code ----
