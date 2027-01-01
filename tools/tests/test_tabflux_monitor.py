"""Tests that tools/monitor.yaml still fits TabFlux.

monitor.yaml repeats names and messages that live in the R code: the steps, the config keys, and the texts with which a
run stops. tools/status.py looks for these texts on the console of a run, to tell the user why it ended and how it goes
on. If a text changed in the R code only, a known stop would be reported as an unknown failure, or for a wrong reason.
These tests fail then, and show which entry to change. They need no R: each one writes the last lines of a console into a
temporary folder and lets status.py read them.
"""
from pathlib import Path

import pytest
import status
import yaml

REPO = Path(__file__).resolve().parents[2]
MONITOR = status.load_monitor(REPO / "tools" / "monitor.yaml")
R_FILES = [path for folder in ("R", "scripts") for path in sorted((REPO / folder).rglob("*.R"))]
R_CODE = "\n".join(path.read_text(encoding="utf-8") for path in R_FILES)


def failed_step(step, message):
    """The console lines of a step that fails with this message, as the step runner prints them."""
    return [f"== Step {step} started", f"== Step {step} failed (7.6 s)", f"Step {step} failed: {message}"]


def reported_problem(folder, last_lines):
    """What status.py says about a run that ended with exit status 1 and these last lines on its console."""
    console = ["### bioflux attempt 1 started 2027-01-31 09:00:00",
               "Running full pipeline for taxonomic level 'genus' (1/1).", *last_lines]
    (folder / "console.log").write_text("\n".join(console) + "\n", encoding="utf-8")
    (folder / "status.txt").write_text("started 2027-01-31 09:00:00\nexit 1 2027-01-31 10:00:00\n")
    return status.summarize(folder, None, None, MONITOR)["problem"]


# ------------------------------------------------------------------ names that must exist in TabFlux

def test_the_steps_exist():
    steps = {path.stem for path in (REPO / "scripts" / "steps").glob("*.R")}
    assert {stage["finished_rule"] for stage in MONITOR["stages"]} <= steps
    assert {stop["rule"] for stop in MONITOR["stops"]} <= steps


def test_the_config_keys_exist_in_the_template():
    template = yaml.safe_load((REPO / "config.yaml").read_text(encoding="utf-8"))
    keys = [MONITOR["launch"]["output_dir_key"], *MONITOR["launch"]["input_dir_keys"]]
    keys += [stage["when"]["key"] for stage in MONITOR["stages"] if "when" in stage]
    for key in keys:
        section, name = key.split(".")
        assert name in template[section], key


# ------------------------------------------------------------------ messages

# Pieces of R code that print what monitor.yaml looks for in every run (a level started, a step started, finished or failed,
# where its output is, stopped by hand), and pieces of some messages. The number says in how many places of the R code a
# piece stands now. When a text is changed, even in one of several places, its number is another one and the test fails:
# monitor.yaml then needs the same change.
LINES_IN_CODE = [
    ('log_line("== Step ", step, " started")', 1),
    ('log_line("== Step ", step, end_word, ', 1),
    ('" finished (" else " failed ("', 1),
    ('log_line("Step ", step, " failed: ", ', 1),
    ('log_line("Its output is in ", ', 1),
    ("The run stopped: ", 1),
    ('"Running full pipeline"', 1),
    ('"%s for taxonomic level \'%s\' (', 1),
    ('" stopped by Ctrl+C or kill at "', 1),
    ("Cannot write to the output folder '", 2),
    ("Cannot write to the run folder '", 2),
    (" weights are not in the model cache (", 1),
    ('"the fit failed:"', 3),
    ('"the prediction failed:"', 1),
    ("Set execution.num_jobs to %d", 1),
]


@pytest.mark.parametrize("in_code, places", LINES_IN_CODE)
def test_the_r_code_still_prints_these_lines(in_code, places):
    assert R_CODE.count(in_code) == places


# TabFlux stops on purpose: the step, its message, and a piece of the message as the R code holds it.
STOPS = [
    ("03_set_parameters", "The run folder x_saved_learners holds tunings or fold predictions made from other input files or "
     "other settings than this run uses (execution.seed: saved 42, now 7).",
     "holds tunings or fold predictions made from other input files"),
    ("09_define_task", "ranger, final model: the saved tuning (ranger_tuned_instance.rds) scored its settings on other inner "
     "folds (loo) than this run", "the saved tuning (%s) scored its settings on other inner folds"),
    ("10_prepare_modeling_inputs", "Stopped before training: a tuning would stop the run for certain, because a class is ...",
     "Stopped before training: a tuning would stop the run for certain"),
    ("10_prepare_modeling_inputs", "preprocessing.smote = 'balance' and evaluation.prior_correction = true both correct for "
     "class imbalance, and together ...", "' and evaluation.prior_correction = true both correct for "),
    ("13_train_models", "ranger, final model: the saved tuning (ranger_tuned_instance.rds) was made on other data (144 "
     "samples, 906 taxa) than this run", "the saved tuning (%s) was made on other data"),
    ("13_train_models", "ranger, final model: the saved tuning (ranger_tuned_instance.rds) was made with the classes in "
     "another order (a, b) than this run", "the saved tuning (%s) was made with the classes in another order"),
    ("14_benchmark", "ranger, outer fold 2: the saved tuning (outer_fold_02/ranger_tuned_instance.rds) was made on other data "
     "(96 samples, 906 taxa) than this run", "the saved tuning (%s) was made on other data"),
    ("14_benchmark", "Outer fold 2: the predictions saved in outer_fold_02 have no record of the data they were made on",
     "Outer fold %d: the predictions saved in %s have no record of the data they were made on"),
    ("14_benchmark", "Outer fold 2: the tuning files saved in outer_fold_02 were made for other samples than this fold uses",
     "Outer fold %d: the %s saved in %s were made for other samples"),
]


@pytest.mark.parametrize("step, message, in_code", STOPS)
def test_a_stop_on_purpose_is_recognised(tmp_path, step, message, in_code):
    problem = reported_problem(tmp_path, failed_step(step, message))
    assert (problem["kind"], problem["rule"]) == ("deliberate_stop", step)
    assert in_code in R_CODE


# Known failures: the last lines, words of the cause that must be reported, and a piece of the message as the R code
# holds it, or None for a message of another program.
FAILURES = [
    (["Status 137 means the step runner was killed from outside, most often by the system for lack of memory"],
     "for lack of memory", " means the step runner was killed from outside, most often "),
    (["Error: Another TabFlux run is using the run folder 'x_saved_learners' (config a.yaml, started ...)."],
     "left its lock folder behind", "Another TabFlux run is using the run folder '"),
    (["Error: This run must write into folders or files that an earlier run left in output.dir ..."],
     "belong to another user", "This run must write into folders or files that an earlier run left"),
    (["Error: Cannot write to the output folder 'x' (output.dir)."], "cannot be written", "Cannot write to the output folder '"),
    (failed_step("03_set_parameters", "Cannot write to the run folder 'x'."), "cannot be written",
     "Cannot write to the run folder '"),
    (["Error: Quarto CLI not found in PATH."], "Quarto is not on the PATH", "Quarto CLI not found in PATH"),
    (["Error: Child render failed for taxonomic level 'genus'."], "could not build its report",
     "Child render failed for taxonomic level '"),
    (["Error: Could not write the report to x.html."], "the report could not be written", "Could not write the report to "),
    (["The run stopped: Step 03 made a different run folder from the one the wrapper expects."], "another run folder",
     "Step 03 made a different run folder from the one the wrapper expects"),
    (["The run stopped: The step runner needs the R package 'evaluate'."], "an R package is missing",
     "The step runner needs the R package '"),
    (failed_step("02_methods_and_libraries", "TabPFN v3.5 weights are not in the model cache (x) and no TabPFN key is set, so"),
     "no key is set", ") and no TabPFN key is set, so TabPFN cannot run. "),
    (failed_step("02_methods_and_libraries", "HF_TOKEN missing. TabPFN v2.x weights ..."), "Hugging Face token",
     "HF_TOKEN missing."),
    (failed_step("02_methods_and_libraries", "TabPFN Python not found at 'x/bin/python', built from ..."),
     "environment is missing", "TabPFN Python not found at '"),
    (failed_step("02_methods_and_libraries", "Python 'x/bin/python' failed the TabPFN import check: No module named 'torch'"),
     "environment is missing", "Python '%s' failed the TabPFN import check"),
    (failed_step("09_define_task", "execution.num_jobs comes to 40 tuning workers, but this run may use 4 cores, and ..."),
     "more tuning workers than the cores allow", "execution.num_jobs comes to %d tuning workers"),
    (failed_step("19_feature_importance", "SHAP: the work could not be sent to the worker processes: what each one would "
                 "receive is more than execution.future_globals_max_gb (2 GB) allows."),
     "is larger than execution.future_globals_max_gb allows", "is more than execution.future_globals_max_gb"),
    (failed_step("13_train_models", "Could not save x.rds: the file written cannot be read back in full (cannot allocate "
                 "vector of size 1.2 Gb)."),
     "too little memory to read it", "the file written cannot be read back in full"),

    # The R package future, which runs the parallel workers. Both messages come from runs in which one worker was killed:
    # before it was sent its next piece of work, and while it was at work.
    (failed_step("13_train_models", "Caught an unexpected error of class FutureError when trying to launch future "
                 "('future_mapply-8') on backend of class MultisessionFutureBackend. The reason was: MultisessionFuture "
                 "('future_mapply-8') failed to launch future on cluster RichSOCKnode #2 (PID 4242 on localhost 'localhost'). "
                 "The reason reported was 'error writing to connection'. Post-mortem diagnostic: No process exists ..."),
     "worker process ended", None),
    (failed_step("19_feature_importance", "Future ('future_lapply-4') of class MultisessionFuture interrupted (pid 4242)"),
     "worker process ended", None),
    # R itself, on a full disk.
    (failed_step("13_train_models", "error writing to connection"), "the disk is full", None),
    # The Python package tabpfn: the licence server does not answer, or refuses the key.
    (failed_step("13_train_models", "TabPFN failed (train): TabPFNLicenseError: Could not reach the license server to verify "
                 "your token."), "nothing says that the key is wrong", None),
    (failed_step("13_train_models", "TabPFN failed (train): TabPFNLicenseError: TabPFN requires a one-time license acceptance"),
     "no valid key", None),
]


@pytest.mark.parametrize("last_lines, words, in_code", FAILURES)
def test_a_known_failure_gets_its_cause(tmp_path, last_lines, words, in_code):
    problem = reported_problem(tmp_path, last_lines)
    assert problem["kind"] == "known_failure" and words in problem["reason"]
    assert in_code is None or in_code in R_CODE


def test_an_error_quoted_in_a_table_is_not_the_cause(tmp_path):
    # With preprocessing.learner_fallback: true the run goes on when a fit fails, and step 19 prints a table of these
    # fits with their errors. A later failure has nothing to do with them.
    table = [" method       where                       answered                                     cause",
             " tabpfn final model every prediction of the model the fit failed: TabPFNLicenseError: TabPFN requires ..."]
    problem = reported_problem(tmp_path, [*table, *failed_step("19_feature_importance", "an error of another kind")])
    assert problem["kind"] == "failure"


def test_a_run_stopped_with_ctrl_c_has_not_lost_a_worker(tmp_path):
    # Ctrl+C makes the package future say "interrupted" too, in words much like those for a worker that was killed. The
    # wrapper's last line tells the two apart.
    message = "future_mapply() interrupted at 2027-01-31T09:59:58, while running on 'server' (pid 4242)"
    last_line = "Error: Run stopped by Ctrl+C or kill at 13_train_models (level=genus)."
    problem = reported_problem(tmp_path, [*failed_step("13_train_models", message), last_line])
    assert problem["kind"] == "stopped_by_signal"
