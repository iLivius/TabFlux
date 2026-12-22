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
#   - target, tax_levels (step 03): class column, this run's taxonomic level
#   - ds, ver (step 03): dataset.id and dataset.version, the run label
# What it does
#   1. Chooses title and subtitle.  2. Prints them (and the author) as YAML.
# Produces
#   - In the report: title and subtitle at the top of the page (no section of
#     its own). An author is not shown on the page: Quarto only writes it
#     into the HTML file's hidden metadata (<meta name="author">). The step
#     runner saves the printed block in report_parts/04_report_title/, where
#     the report template reads it.
#   - yaml_quote, report_title, report_subtitle, report_author, default_title:
#     no later step uses them
# Run by hand: run steps 01 to 03 first in the same R session
#   (docs/getting-started/interactive.md); the block then only prints in the
#   console. Usually the step runner runs all 19.
# Former notebook chunk: "report title" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----

# Quote one text (title, subtitle or author) for YAML: wrap it in double
# quotes and put a backslash before each double quote inside, so a title that
# contains quotes stays one valid value. A backslash is passed on as it is,
# and YAML reads it as the start of a special character: "\n" turns into a
# space in the title, and an unknown one such as "\d" makes the block invalid,
# so the report render (after all 19 steps) stops with a YAML error. Keep
# backslashes out of output.report_title and output.report_author.
# Returns the quoted text; used by the cat() call at the end of this step.
yaml_quote <- function(x) paste0('"', gsub('"', '\\"', x, fixed = TRUE), '"')

# The two report settings from the config (step 02); both default to "".
# Empty or only spaces counts as not set: default title, no author line.
report_title  <- as.character(tabflux_config$output$report_title[[1]])
report_author <- as.character(tabflux_config$output$report_author[[1]])
default_title <- !nzchar(trimws(report_title))

# Title and subtitle. No title in the config: the title says what the run
# models, e.g. "Predicting health from genus-level profiles", and the subtitle
# is the run label "<dataset.id> · run <dataset.version>". A title set in the
# config is kept, and the subtitle then names target and level, so the reports
# of one wrapper run still differ. The level is shown as this run's config
# gives it; the wrapper writes it in lower case and as "" for ASV, so the
# default title of its ASV-level reports reads
# "Predicting <target> from -level profiles".
# "\u00b7" in the text below prints as the middle dot "·".
if (default_title) {
  report_title <- sprintf("Predicting %s from %s-level profiles", target, tax_levels[[1]])
  report_subtitle <- sprintf("%s \u00b7 run %s", ds, ver)
} else {
  report_subtitle <- sprintf("Target: %s \u00b7 Taxonomic level: %s \u00b7 run %s", target, tax_levels[[1]], ver)
}

# Print the YAML block between two "---" lines; the author line only when set.
# The report template's "report title" chunk prints this text back as it is
# (no box around it), so Quarto reads it as part of the report's header and
# its title replaces the placeholder "TabFlux report".
cat("---\n",
    "title: ", yaml_quote(report_title), "\n",
    "subtitle: ", yaml_quote(report_subtitle), "\n",
    if (nzchar(trimws(report_author))) paste0("author: ", yaml_quote(report_author), "\n") else "",
    "---\n", sep = "")
# ---- End of step code ----
