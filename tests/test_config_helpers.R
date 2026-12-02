# Tests for the report helpers in R/tabflux_config_helpers.R — plain script,
# no test framework. Run from the repository root:
#   Rscript tests/test_config_helpers.R
# report_note() and report_warning() replace message() and warning() for
# everything that describes a run. They must:
#   1. outside a report render (tests, chunk-by-chunk use, scripts) behave
#      exactly like message() and warning(), so handlers that catch them by
#      their text keep working;
#   2. during a render (knitr sets the option knitr.in.progress) print the
#      text instead, because the notebook's chunks run with message = FALSE and
#      warning = FALSE, which would otherwise throw the text away.
source(file.path("R", "tabflux_config_helpers.R"))
ok <- function(label, cond) { stopifnot(cond); cat("PASS:", label, "\n") }

# 1. Outside a render: an ordinary message and an ordinary warning.
options(knitr.in.progress = NULL)
caught_message <- NULL
withCallingHandlers(
  report_note("Kept ", 3, " of 5 features."),
  message = function(m) { caught_message <<- conditionMessage(m); invokeRestart("muffleMessage") }
)
ok("outside a render, report_note() raises a message with the pasted text",
   identical(caught_message, "Kept 3 of 5 features.\n"))
caught_warning <- NULL
withCallingHandlers(
  report_warning("Fold ", 2, " lacks a class."),
  warning = function(w) { caught_warning <<- conditionMessage(w); invokeRestart("muffleWarning") }
)
ok("outside a render, report_warning() raises a warning with the pasted text",
   identical(caught_warning, "Fold 2 lacks a class."))
ok("report_warning() accepts call. like warning() does",
   is.character(suppressWarnings(report_warning("x", call. = FALSE))))

# 2. During a render: printed text, no condition raised.
options(knitr.in.progress = TRUE)
printed <- capture.output(
  raised <- tryCatch({ report_note("Config source: demo.yaml"); "none" },
                     message = function(m) "message")
)
ok("during a render, report_note() prints the text and raises no message",
   identical(printed, "Config source: demo.yaml") && identical(raised, "none"))
printed <- capture.output(
  raised <- tryCatch({ report_warning("dataset-local IDs"); "none" },
                     warning = function(w) "warning")
)
ok("during a render, report_warning() prints 'Warning: ' and raises no warning",
   identical(printed, "Warning: dataset-local IDs") && identical(raised, "none"))
options(knitr.in.progress = NULL)

cat("\nAll config-helper tests passed.\n")
