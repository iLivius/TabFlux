# =============================================================================
# Step 04 of 19: Report title
# =============================================================================
# Report part: the title block (title, subtitle, author) shown at the top of the
# page; it has no heading of its own. This code was the chunk "report title" of
# the former notebook analysis/tabflux.qmd; it is copied below unchanged.
#
# What it is for
#   Gives the HTML report a title that says what the run models (target and
#   taxonomic level), or the title set in the config, plus a subtitle with the run
#   label, instead of the placeholder title "TabFlux report" in the report's header.
#   The reports of one batch (one per taxonomic level) can then be told apart at a
#   glance. It only builds text: no data is read, nothing is computed or saved.
#
# Takes in
#   - tabflux_config (made by step 02 Methods and Libraries): output.report_title
#     and output.report_author ("" = default title, no author line)
#   - target, tax_levels, ds, ver (step 03 Set Parameters): the target column,
#     the taxonomic level as written in the config, the dataset id and version
#   - files: none
#
# What it does
#   1. yaml_quote(): puts a text in double quotes and escapes any double quote
#      inside it, so a title containing quotes does not break the YAML (the
#      format of the report's header).
#   2. No title in the config: title "Predicting <target> from <level>-level
#      profiles", subtitle "<dataset id> · run <version>". A title set in the
#      config is kept, with the subtitle "Target: <target> · Taxonomic level:
#      <level> · run <version>".
#   3. Prints a small YAML block: "---", title, subtitle, author (only when
#      output.report_author is set), "---".
#
# Produces
#   - yaml_quote, report_title, report_subtitle, report_author, default_title:
#     no later step uses them
#   - files in the run folder: none
#   - in the report: the printed block, copied in unchanged (the report's title
#     chunk shows this step's output raw, with output: asis). Quarto reads it
#     as part of the header, so it sets the report's title, subtitle and author.
#
# Random numbers
#   None.
#
# To run it by hand: run steps 01 to 03 first in the same R session; the block
# then prints in the console. Normally scripts/tabflux_run_level.R runs all 19
# steps (see docs/getting-started/interactive.md).
# =============================================================================

# ---- Step code (moved from the notebook chunk "report title") ----
# Name the HTML report after the run. Quarto merges the YAML block printed here
# with the header at the top of the file, so title/subtitle/author come from
# config.yaml rather than being typed into the notebook:
#   output.report_title   "" = "Predicting <target> from <tax_level>-level profiles"
#   output.report_author  "" = no author line
# The default title says what the run does. The subtitle carries the run label
# (id, version) and, when a custom title is set, the target and taxonomic level
# too, so two reports of the same batch can always be told apart.
yaml_quote <- function(x) paste0('"', gsub('"', '\\"', x, fixed = TRUE), '"')
report_title  <- as.character(tabflux_config$output$report_title[[1]])
report_author <- as.character(tabflux_config$output$report_author[[1]])
default_title <- !nzchar(trimws(report_title))
if (default_title) {
  report_title <- sprintf("Predicting %s from %s-level profiles", target, tax_levels[[1]])
  report_subtitle <- sprintf("%s \u00b7 run %s", ds, ver)
} else {
  report_subtitle <- sprintf("Target: %s \u00b7 Taxonomic level: %s \u00b7 run %s", target, tax_levels[[1]], ver)
}
cat("---\n",
    "title: ", yaml_quote(report_title), "\n",
    "subtitle: ", yaml_quote(report_subtitle), "\n",
    if (nzchar(trimws(report_author))) paste0("author: ", yaml_quote(report_author), "\n") else "",
    "---\n", sep = "")
# ---- End of step code ----
