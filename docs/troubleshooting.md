# Troubleshooting

Messages you may meet, what they mean, and what to do.

Many of them are errors that stop one of the 19 steps of a run (the step files in
`scripts/steps/`). In a run started by the wrapper, the console then shows the step and
the message as `Step <step> failed: <message>`, for example
`Step 02_methods_and_libraries failed: HF_TOKEN missing. …`, and the wrapper stops with
`Child run failed for taxonomic level '…'` (see
[A taxonomic level stops](#a-taxonomic-level-stops)).

## The run stops at the start

**`Only 1 class left in the target column '…' — a classifier needs at least two.`** —
after the class filter, fewer than two classes survived. The message names the surviving
classes and the filter, `preprocessing.min_samples_per_class`; lower it, or use more
data.

**`evaluation.outer = 'lodo' needs dataset.group set`** — name the grouping column, or
choose another `outer`.

**`dataset.group and dataset.pta both name …`** — the grouping column cannot also be the
protected attribute: a group held out of training has no samples inside that fold to
compare against. Use a different column, or leave `pta` empty.

**`preprocessing.smote = 'blsmote' cannot be used`** — step 10 (Prepare Modeling Inputs)
stops the run because its class balancing would apply (a binary target, uneven enough
classes, `evaluation.prior_correction: false`) and cannot run reliably; see
[class balancing](workflow/data-preparation.md#class-balancing). Set `preprocessing.smote`
to `smote`, `adasyn` or `balance`.

**`Multiple taxonomic levels detected`** — `dataset.tax_level` lists several levels, but
one run of the steps models one level. The wrapper gives each level its own one-level
copy of the config; run by hand ([Run it step by step](getting-started/interactive.md)),
the steps read the config as it is. Run the wrapper, which runs the levels one at a
time, or keep a single level in the config.

## A taxonomic level stops

For each taxonomic level the wrapper starts the step runner
(`scripts/tabflux_run_level.R`), which runs the 19 steps one after another in one R
process; once every step has run, Quarto builds the level's report from what they saved.

**`Child run failed for taxonomic level '…'`** — the step runner of that level stopped:
the level gets no report, and the wrapper stops without running the levels after it.
The step runner's last lines, just above, say why; a failed step prints
`Step <step> failed: <message>`. When the step failed after step 03 (Set Parameters) had
made the run folder, the next line gives the path of its saved output,
`<run folder>/report_parts/<step>/output.txt`: what the step printed, its messages and
warnings, and the error. Any other stop is only in the console, and a `report_parts/`
folder already in that run folder is then from an earlier run.

**`Step 03 made a different run folder from the one the wrapper expects.`** — step 03
built the run folder from the config the steps read, and it is not the folder the
wrapper worked out for this level. Both paths are printed below the message; the part
that differs (output folder, date, id, version, target or level) points to the setting.
A `TABFLUX_CONFIG` or `TABFLUX_RUN_DIR` line in a `.Renviron` file can cause it: R reads
that file when it starts, and its values replace the ones the wrapper sets, so remove
the line. No step output is saved.

**`The step runner needs the R package '…'`** — the step runner uses the R package
evaluate to record what each step prints and draws, and the report uses knitr to lay it
out. The step runner checks for both before step 01, so nothing has run yet. Install the
one named, as the message says; the container image and `conda/install_r_packages.R`
include both.

**`Child render failed for taxonomic level '…'`** — every step ran, but Quarto could not
build the report (its own error is printed above), and the wrapper stops. The results
and step outputs are all in the run folder, so the report can be rebuilt without
computing again: [Rebuild the report](getting-started/interactive.md#rebuild-the-report).

## TabPFN

**`HF_TOKEN missing.`** (v2.5 only) — put `HF_TOKEN=hf_…` in `~/.Renviron`. A blank
`HF_TOKEN=` in a project-level `.Renviron` masks the global value.

**The 3.5 weights will not download in a non-interactive run** — the package wants a
browser for the licence step. Accept the licence once at the Prior Labs site, then set
`TABPFN_TOKEN=…` and `TABPFN_NO_BROWSER=1` in `~/.Renviron`. The weights and the token
are cached under `~/.cache/tabpfn/`. In the container, export `TABPFN_TOKEN` in the shell
and pass `-e TABPFN_TOKEN`; the image sets `TABPFN_NO_BROWSER=1`, and the weights persist
when `$HOME/.cache/tabpfn` is mounted at `/work/.cache/tabpfn`.

**`TabPFN failed (train): …` or `TabPFN failed (predict): …`** — TabPFN raised an error
while training or predicting; its own message follows the colon.
`tabpfn.errors.TabPFNLicenseError` means there are no weights in the cache and TabPFN
could not download them: there is no valid token for an account that accepted the
licence (a missing token, a rejected one and a licence not yet accepted give the same
message), or the Prior Labs licence server could not be reached ("Could not reach the
license server …"); see the entry above. The step that hit the error stops, in a new
run usually step 13 (Train models). Fix the cause and run again. With
`preprocessing.learner_fallback: true` the run carries on instead: the majority-class
stand-in answers for TabPFN, and this error is the cause its warnings give; after fixing
the cause, rerun in a new run folder (see
[The majority-class stand-in](#the-majority-class-stand-in)).

**`TabPFN returned no probabilities for some samples (NaN)`** — TabPFN ran without an
error but gave no answer for some samples. The run stops, as for an error above, or, with
`preprocessing.learner_fallback: true`, the stand-in answers for every sample of that
prediction.

**MKL / `libmkl_*.so` not found** (conda route, v2.5 environment) — the conda-forge
PyTorch of `tabflux-tabpfn-gpu` is linked against MKL, which an embedded interpreter
finds only through `LD_LIBRARY_PATH`. The wrapper sets it for the step runner of every
level; a run by hand needs
`export LD_LIBRARY_PATH="$LD_LIBRARY_PATH:$(conda info --base)/envs/tabflux-tabpfn-gpu/lib"`
first, in the shell from which you then start R or the editor. Building the report
starts no Python, so a rebuilt report needs no export. The 3.5 environment and the
container are unaffected.

**`mlp` and `tabpfn` in one run** — two torch stacks cannot share an R session. Run them
in separate configurations.

**Everything is very slow** — TabPFN on CPU. Add `--gpus all` (the host needs the NVIDIA
container toolkit), or keep to a small `input.cfmd.datasets` subset.

## The majority-class stand-in

**Warnings about the majority-class stand-in** — with
`preprocessing.learner_fallback: true`, a fit or a prediction of the learner the warning
starts with failed, or the learner returned samples without probabilities, and the
stand-in answered instead: mlr3's `classif.featureless`, which ignores the taxa. Most of
these warnings name the result (`tuning`, `final model`, `outer fold <n>, test part`,
`outer fold <n>, tuning`, `test set`, `external test set` or `importance`), what the
stand-in answered for, and why, with the learner's own error. Two do not:
`<method>, refit: the fit of the chosen setting failed (…)` (step 13, or
`<method>, outer fold <n>, refit: …` in a nested run) gives the error, and the
predictions of that model are recorded where they are made; the warning after the
benchmark table counts the outer folds the stand-in answered for. Scores made from
these answers are the stand-in's, not the learner's: balanced accuracy at chance and AUC
0.5, while plain accuracy can look good on an unbalanced target. Every answer is listed
in `metrics/stand_in_log.csv`, and the outer folds concerned in the column `stand_in` of
`metrics/fold_metrics.csv`.
Fix the cause, then run again in a new run folder (change `dataset.version`; a rerun on
the same day, or with `output.run_date` set, goes into the same folder), or delete the
learner's `<method>_tuned_instance.rds` and `<method>_tuned_learner.rds` and the
`outer_fold_*/` folders. A rerun into the same folder reuses the saved tuning and fold
predictions, with the stand-in's answers in them, and reports those answers again, also
with `learner_fallback: false`. With `learner_fallback: false` the first new failure
stops the run with the learner's own error
([When a fit or a prediction fails](workflow/learners.md#when-a-fit-or-a-prediction-fails)).

**`Outer fold <n>: the saved predictions of … in … have no record of the majority-class stand-in`** —
a rerun read the fold's saved predictions back, but those of the learners named were
saved without the record of the stand-in's answers (`stand_in.csv` in the fold's
folder), so whether it answered for them is not known: the column `stand_in` of
`metrics/fold_metrics.csv` says `not recorded`. Delete the fold's `predictions_*.rds`
files and run again: the fold is predicted again, with its record.

## Grouped designs

**A held-out group's balanced accuracy equals its plain accuracy, or AUC is `NA`** — the
group holds a single class, so its fold measures only that class's recall. Switch
`evaluation.outer` to `cv` with a small fold count, which pools several groups per fold,
or restrict the run to groups that contain every class. The [grouping](workflow/grouping.md) page has the reasoning.

**Fewer folds than asked for** — the fold count is capped by the number of groups;
without a grouping column, by the size of the rarest class. The report prints the fold
table it used. The inner folds of a tuning are capped by the groups of the training part
they split, with the note
`<method>, outer fold <n>, tuning: inner folds reduced from … to … (number of groups in the training part).`
([The inner loop](workflow/evaluation.md#4-the-inner-loop)).

**`Outer fold <n>: class(es) … occur in the held-out part but not in the training part`** —
the fold holds out every group that carries those classes, so its model is trained
without them and each of their samples is scored wrong. Some learners cannot be fitted
on such a training part and, with `preprocessing.learner_fallback: false`, stop the run
with their own error: glmnet (`one multinomial or binomial class has 1 or 0 observations`),
svm when a single class is left (`Model is empty!`), and every learner with
`preprocessing.smote: adasyn` (`missing value where TRUE/FALSE needed`). The warning names
those of the run. Add groups that carry the classes, raise
`preprocessing.min_samples_per_class`, or set `preprocessing.learner_fallback: true` to let
the majority-class stand-in answer for those fits.

**`… keeps a single sample of class …` or `… keeps a single sample of at least one of the classes …`** —
the training part of some inner folds of a tuning
(`glmnet, tuning: in <n> of <m> inner folds …`) or of an outer fold (`Outer fold <n>: …`)
keeps one sample of a class. glmnet needs at least two samples of each class and, with
`preprocessing.learner_fallback: false`, stops the run there with
`one multinomial or binomial class has 1 or 0 observations`; the other learners are
fitted, except xgboost and mlp with `preprocessing.smote: adasyn` in a grouped run: in
the tuning they hold back a fifth of the rows, whole groups, for early stopping, and
when that takes the group with the sample (or with all samples of the class, when they
come from one group), ADASYN stops on a single class (`missing value where TRUE/FALSE
needed`), which over a tuning is likely. With fast tuning (`preprocessing.fast_tuning`),
glmnet is first tuned on a tenth of each class's samples in a fold's training part, so a
class with 10 or fewer samples there keeps one and glmnet stops with the same error,
without this warning; set `preprocessing.fast_tuning: false`. Merge or drop classes
found in only one or two groups, raise `preprocessing.min_samples_per_class`, or set
`preprocessing.learner_fallback: true`.

**`… the training part keeps a single group (dataset.group) …`** — the folds of feature
selection and the inner folds of a tuning hold out whole groups, which needs at least
two groups in the training part (feature selection on 10 training samples or fewer needs
6 or more: its ensemble mode keeps 5 folds inside each 80 % subsample of the groups). In
a nested run (`Feature selection, outer fold <n>: …` or `<method>, outer fold <n>,
tuning: …`) the outer fold left a single group for training, for example under
`evaluation.outer: lodo` over two groups: use data with more groups, or set
`evaluation.nested: false`, so that the outer folds refit the final models instead of
selecting and tuning their own. For the final models (`Feature selection: …` or
`<method>, tuning: …`), the data hold a single group, or `evaluation.test_split` left a
single group for training: use data with more groups, or lower `evaluation.test_split`.

## Caching and reruns

**A rerun finishes suspiciously fast, or reports old numbers** — tuned models and
out-of-fold predictions are cached per run folder, and a rerun skips every outer fold
whose predictions are on disk. Bump `dataset.version`, or delete the `outer_fold_*/`
folders together with `<method>_tuned_instance.rds` and `<method>_tuned_learner.rds` to
retune.

**`Outer fold <n>: the predictions saved in … were made for other samples than this fold uses now.`** —
the run folder was written by TabFlux 1.6.0 or earlier, or before a change that moves
samples between the folds (`execution.seed`, `evaluation.outer`, `evaluation.outer_folds`,
`evaluation.test_split`, `dataset.group`, or samples added or removed). Step 14
(Benchmark) stops rather than score predictions made for other samples. Use a new run
folder: change `dataset.version` and run again. When a fold stopped before its
predictions were saved, the message names the fold's tuning files instead.

**`<method>, … tuning: the saved tuning (…) scored its settings on other inner folds (…) than this run would use (…).`** —
the run folder holds a tuning made with another inner resampling: `evaluation.inner`,
`evaluation.inner_folds`, `evaluation.inner_repeats` or `dataset.group` changed since it
was saved, or the samples did (`auto` chooses by the numbers of samples and groups), or
the run folder was written by an earlier TabFlux version. Step 13 (Train models) stops on
a final model's tuning, step 14 (Benchmark) on a nested outer fold's, rather than reuse
it. Use a new run folder: change `dataset.version` and run again. To tune again in the
same folder, delete the `<method>_tuned_instance.rds` and `<method>_tuned_learner.rds`
files of every method and the `outer_fold_*/` folders
([The inner loop](workflow/evaluation.md#4-the-inner-loop)).

**`Outer fold <n>: the predictions saved in … were made by a run with evaluation.nested: … (…), and this run has evaluation.nested: ….`** —
the run folder was filled by a run with the other `evaluation.nested` setting. A nested
run selects and tunes inside each outer fold, a run with `nested: false` refits the final
models there, so their fold predictions are different estimates. Step 14 (Benchmark)
stops rather than report the other design's predictions. Use a new run folder: change
`dataset.version` and run again; or delete the `outer_fold_*/` folders to compute the
folds again in the same one (the final models do not depend on `nested` and can stay).
Each fold's `design.csv` records its design; for a fold saved before that record
existed, the message says that it judged by the saved tunings, which only a nested run
writes. A fold that holds the saved tunings of only some learners stops a rerun with
either setting ("which evaluation.nested setting made the predictions … cannot be
told"): use a new run folder or delete the `outer_fold_*/` folders as above.

**`<method>: the saved model … cannot be read`** — step 14 (Benchmark) could not read
the final model that step 13 (Train models) saved for that method: the file is damaged,
for example by a power cut while it was saved (see the next entry). Delete the file
named in the message and run again: step 13 then refits the method from its saved tuning
(`<method>_tuned_instance.rds`) without tuning again. The same message starting with
`Outer fold <n>:` names a model saved in that fold's folder (nested runs); after you
delete it, the fold refits the method from its saved tuning. A TabPFN model that cannot
be read never causes this message: TabPFN is fitted again from its saved tuning, by step
13 for the final model and by the fold for a fold's model.

**A rerun stops with `error reading from connection` or `no lines available in input`** —
R could not read a file an earlier run saved, and the message names no file (a message
that names one, as in the entry above, says which file to delete). Each file a rerun
reads back is written under a temporary name (`<file>.partial-…`), read back, and
renamed once complete, so a run stopped during a write (Ctrl+C, a stopped job) leaves
the earlier file or none, never one cut short. On a full disk the run stops instead,
with R's `error writing to connection` (or `Error writing to connection: …`) or with
`Could not save <file>: the file written cannot be read back in full (…)`; either way the
earlier file stays as it was: free some space and run again. The `Could not save` message
also comes when there is too little memory to read the file back; it then gives R's
reason, for example `cannot allocate vector of size …`: free some memory and run again.
After a power cut or a crash of the operating system, some filesystems can still lose the
files written in the last seconds before it. The step's log shows where the rerun stopped.
After `=== Outer fold <n> of …` (step 14, Benchmark): delete that fold's folder,
`outer_fold_NN/` (for example `outer_fold_02/` for fold 2); the fold is then computed
again. After `##### Method: …` (step 13, Train models): delete that method's
`<method>_tuned_instance.rds` and `<method>_tuned_learner.rds`; the method is then tuned
again. In step 03 (Set Parameters) of a cFMD run: delete `manifest.rds` in the release's
folder under `input.cfmd.cache_dir`; the release is then downloaded again. A
`*.partial-*` file, left by a run killed outright during a write, is never read and can
be deleted.

**`<method>: no tuned model, neither in memory nor in …`** — step 14 found no final
model for a method in `methods.pick`. Step 13 makes one for every method: in a run by
hand ([Run it step by step](getting-started/interactive.md)), run step 13 first; a
method added to `methods.pick` after step 13 ran has none.

**Container outputs are owned by root** — the container ran without
`--user "$(id -u):$(id -g)"`, or Docker created a missing `out/` itself. Run
`mkdir -p out` and add `--user` next time. To take over what is already there, without
administrator rights: `docker run --rm --user 0 -v "$PWD/out:/o" ghcr.io/ilivius/tabflux:1.7.0 chown -R "$(id -u):$(id -g)" /o`.

## Rebuilding a report

**`TABFLUX_RUN_DIR is not set: this report only shows a finished run.`** — the report
template, `analysis/tabflux.qmd`, computes nothing: it lays out what the steps of one
run saved, and this variable names that run's folder. A render or preview without it
stops here. Run the analysis with the wrapper, or name a finished run folder as in
[Rebuild the report](getting-started/interactive.md#rebuild-the-report).

**`No report_parts/ folder in '…'`** — `TABFLUX_RUN_DIR` does not name a finished run
folder: a typo, a relative path (read from `analysis/`, not from where you typed the
command), a run that stopped before step 03 made the run folder, or a run folder made by
TabFlux 1.6.0 or earlier, which has no `report_parts/` and cannot be shown. Give the full
path ([Rebuild the report](getting-started/interactive.md#rebuild-the-report)).

**The report says "This step has not been run yet."** — the run in that folder stopped
at an earlier step, or was stopped while the step runner saved this step's output (it
saves a step's `output.rds` complete or not at all), and the report was rebuilt by hand
(the wrapper builds none for such a run). It shows the steps that ran, the failed step
with its error, and this line for the rest; the failed step's log is in its
`report_parts/<step>/output.txt`
([Rebuild the report](getting-started/interactive.md#rebuild-the-report)).

## The cFMD module

**`Could not list the cFMD release '…' from GitHub`** — anonymous GitHub API calls are
limited to 60 an hour per public IP address, shared by every machine behind that address
(an institute or company network, for example). The module needs one call per run, falls back to the cached manifest when the
data are already downloaded, and uses `GITHUB_TOKEN` from `~/.Renviron` when present (in
the container, pass it with `-e GITHUB_TOKEN`).

**A dataset is missing from the run** — smaller than `input.cfmd.min_samples_per_dataset`
once samples below `input.cfmd.completeness_threshold` are dropped, or its class fell
below `preprocessing.min_samples_per_class`. The Set Parameters section of the report
lists what the cFMD module dropped and why; the Preprocess Data section shows the classes
and datasets left after the class filter.
