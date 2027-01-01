# Stages, stops and failures of a TabFlux run

`tools/status.py` finds the messages of this page by itself, with the patterns in `tools/monitor.yaml`. Every other message is explained in `docs/troubleshooting.md`: search it for the first words of the message. `…` stands for the part that changes.

**Same run or new run.** "Resume" means `launch.py --resume` in the same output folder: finished tunings, models and folds are used again. "New run" means a config with a new `dataset.version` and a new `output.dir` (`configure` skill). A setting that is put back to its old value is a resume. Any other changed setting is a new run, except `execution.num_threads`, `execution.num_jobs` and `execution.future_globals_max_gb`.

## The stages, in order

Each level runs steps 01 to 19, then its report is built. The cross-level tables come once, after the last level.

| Stage in the status | Step | What it does |
|---|---|---|
| import data | 05 | reads the tables, sums the counts to the level |
| prepare modeling inputs | 10 | last check before the first model. Steps 01 to 10 are also what the check of a config runs |
| feature selection | 11 | chooses the taxa; not listed with `preprocessing.selecting: false` |
| train models | 13 | tunes and fits the final model of each learner. Here the TabPFN weights are downloaded when they are missing |
| benchmark | 14 | repeats selection and training in every outer fold and scores the samples left out. Usually the longest step |
| feature importance | 19 | explains the best model; not listed with `importance.method: none` |
| report | after 19 | `tabflux_<version>_<level>.html` in the output folder |
| cross-level tables | at the end | `<date>_<id>_<version>_multi_tax_results/` |

## Where a run stopped

| Last lines of `console.log` | Where it was | What is saved |
|---|---|---|
| a message of its own, no `== Step … started` line | before the first level | nothing was computed |
| `Step … failed: …`, without `Its output is in …` | steps 01 to 03, before the run folder existed | nothing new |
| `Step … failed: …`, then `Its output is in …` | the step named | every earlier step, and the failed step's `output.txt` |
| `Status 137 means the step runner was killed from outside …` | the last step that started | every finished step, tuning and fold |
| `Child render failed …` or `Could not write the report to …` | the report, after step 19 | every result of the level; only the report is missing |
| `Run stopped by Ctrl+C or kill at … (level=…).` | the step named | every finished step, tuning and fold |

## TabFlux stopped on purpose

Nothing is broken: TabFlux refuses to mix results that do not belong together, or to start a training that is certain to fail. The user decides.

| The message contains | Step | Why | The way on |
|---|---|---|---|
| `The run folder … holds tunings or fold predictions made from other input files or other settings` | 03 | the run folder belongs to a run with other tables or settings. The brackets name the differences that TabFlux records, not every change | put all changed settings back (`configure` skill, step 1) and resume, or a new run |
| `the saved tuning (…) scored its settings on other inner folds` | 09, 13, 14 | `evaluation.inner`, `inner_folds`, `inner_repeats` or `dataset.group` changed, or the samples did | put them back and resume, or a new run |
| `the saved tuning (…) was made on other data` / `… with the classes in another order` | 13, 14 | the tables, the seed, a preprocessing setting or `dataset.positive_class` changed | put them back and resume, or a new run |
| `Stopped before training: a tuning would stop the run for certain` | 10 | a class is found in a single group of a training part, and `glmnet`, `svm` on two classes or `adasyn` cannot be fitted without it | new run, as the end of the message says: groups that carry the class, classes merged or dropped, other learners, or `preprocessing.learner_fallback: true` |
| `preprocessing.smote = '…' and evaluation.prior_correction = true both correct for class imbalance` | 10 | both would correct the same imbalance | new run with `smote: "none"`, or with `prior_correction: false` |
| `Outer fold …: the predictions saved in … were made …` / `… have no record of the data they were made on` | 14 | the saved folds belong to other samples, other data or the other `evaluation.nested` setting | new run. If the message says that deleting the `outer_fold_*/` folders is enough, the user may do that instead and resume |

## Known failures

| The message contains | Cause | The way on |
|---|---|---|
| `Status 137 means the step runner was killed from outside` | most often too little memory | lower `execution.num_jobs` (steps 13 and 14) or `execution.num_threads` (step 19), then resume |
| `Future … of class … interrupted (pid …)`, `… failed to … cluster … The reason reported was …` | a parallel worker process ended before its work was done, most often for lack of memory | the same |
| `error writing to connection` | the disk is full | the user frees space, then resume |
| `… the file written cannot be read back in full (…)` | the disk is full, or there was too little memory to read the file. R's reason stands in the brackets: `cannot allocate vector of size …` means memory | memory: lower `execution.num_jobs` or give the run more memory. Disk: the user frees space. Then resume |
| `more than execution.future_globals_max_gb … allows`, `future.globals.maxSize` | the data for one worker are larger than the limit | raise `execution.future_globals_max_gb`, then resume |
| `execution.num_jobs comes to … tuning workers` | more workers than the cores allow | the number after `Set execution.num_jobs to` in the message, or fewer, then resume |
| `Another TabFlux run is using the run folder` | another run holds it, or a killed run left its lock | wait for that run. A lock counts as live until the user has made sure (`run` skill, A lock folder) |
| `Could not reach the license server` | Prior Labs' licence server gave no answer, so TabPFN could not check the key. Nothing says that the key is wrong | check this machine's connection to Prior Labs, then resume |
| `TabPFNLicenseError` with another text, `… no TabPFN key is set` | no weights, and no valid key of an account that accepted the licence | `get-databases`, then resume; or a new run without `tabpfn` |
| `HF_TOKEN missing.` | the TabPFN 2.x weights need a Hugging Face token | the user sets it in `~/.Renviron`, then resume; or a new run with `model_version: "v3.5"` and `env_name: "tabflux-tabpfn35-gpu"` |
| `TabPFN Python not found at …`, `Python '…' failed the TabPFN import check` | TabPFN's environment is missing or incomplete | `check-setup`; the user makes or completes the environment, then resume |
| `The step runner needs the R package '…'` | a package is missing in `tabflux-r` | the user runs `Rscript conda/install_r_packages.R`, then resume |
| `Quarto CLI not found in PATH` | `tabflux-r` was not active | the user activates it and starts Claude Code again, then resume |
| `This run must write into folders or files that an earlier run left`, `Cannot write to the output folder`, `Cannot write to the run folder` | the folders belong to another user, usually root after a container run | the user takes them over (`docs/troubleshooting.md`, Container outputs are owned by root), then resume; or a new `output.dir` |
| `Child render failed for taxonomic level`, `Could not write the report to` | Quarto could not build the report, or the report could not be written | fix the cause, then resume: that also runs the levels still to come and joins the tables. Rebuilding the report alone (`docs/troubleshooting.md`, Rebuilding a report) does neither |
| `Step 03 made a different run folder from the one the wrapper expects` | usually a `TABFLUX_` line in an `.Renviron` file | the user removes the line, then resume |

A resume repeats every step, but takes finished tunings, models and folds from the run folder. So a level that was done is quick, and a level that was not started takes as long as in a first run. So does a level that stopped before its first model: nothing of its training is saved yet.

## Lines that look like failures and are not

- `Warning: …`, `Message: …` and `Note: …`: the run goes on. A `Warning:` can quote the error of a learner, and so can the table at the end of step 19: with `preprocessing.learner_fallback: true` a stand-in that ignores the taxa answered instead, and `metrics/stand_in_log.csv` lists where (`summarize` skill).
- Warnings of step 09 on outer folds with a single class, or on a class that is missing from a training part: the run goes on, but the scores of these folds mean little. Tell the user early: another design may be better (`docs/troubleshooting.md`, Grouped designs).
- A rerun that says `predictions found on disk, fold skipped` or `Refit from saved tuning archive`: it uses what was saved.

Sources: `tools/monitor.yaml`, `docs/troubleshooting.md` (Tables 1, 2 and 5; Memory, workers and run time; Caching and reruns), `docs/workflow/structure.md`.
