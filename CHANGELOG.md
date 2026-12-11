# Changelog

All notable changes to TabFlux. Released versions are tagged in git from 1.6.0 on.

## Unreleased

- **The analysis now runs as 19 R step files; the move changes no result.** The 19
  chunks of the former notebook are now the step files
  `scripts/steps/01_project_setup.R` to `19_feature_importance.R`. The code is the same,
  line for line, apart from seven messages that spoke of the notebook, its chunks or
  rendering, three comments in step 13, the comments on `num_jobs: auto` in steps 03 and
  09, and the lines of steps 02, 03, 10, 13 to 15 and 17 to 19 changed by nineteen fixes
  and changes (*Fixed: worker processes kept running after a step stopped*, *SHAP
  explains its samples in worker processes* and the three entries after it, *Fixed: a
  failed TabPFN fit stops the run*, *Fixed: a method whose final model cannot be loaded
  or refit stops the run*, *Every answer of the majority-class stand-in is recorded* and
  the six entries after it, *Fixed: an explicit `evaluation.inner` never reached the
  final models*, *Fixed: a run stopped while saving a file left the file cut short*,
  *Fixed: `preprocessing.smote: blsmote` stopped the run* and the entry after it, and
  *The report names files relative to the run folder*, below); each file starts with a
  header saying what the step takes in, does and produces, and which steps must run
  before it. For each taxonomic level the wrapper starts the step runner
  (`scripts/tabflux_run_level.R`), which runs the 19 steps one after another in one R
  process, so each step finds what the earlier ones made. The step runner saves what
  each step printed and drew in the run folder, under `report_parts/<step>/`. Once every
  step has run, Quarto renders the report template `analysis/tabflux.qmd`, which now
  computes nothing and shows those outputs where the chunks showed theirs. The step
  runner runs the code as a Quarto render did (same order, same working folder, the R
  options a render sets, no random draws of its own), so moving the code changed no
  number, figure or line of printed output; results still differ from 1.6.0 for another
  reason (see *One random stream per learner* below). The move changes neither the
  wrapper command nor the config keys.
- **`quarto render analysis/tabflux.qmd` alone no longer runs an analysis.** The report
  template now only shows what a run saved, so rendered on its own it stops with a
  message. Run a single taxonomic level with the wrapper instead (`dataset.tax_level`
  set to one level). To rebuild a run's report without computing again, for example
  after "Child render failed", name its run folder:
  `TABFLUX_RUN_DIR=<full path of the run folder> quarto render analysis/tabflux.qmd`
  (the wrapper sets this variable for each level; the HTML is written as
  `analysis/tabflux.html`). A run folder made by 1.6.0 or earlier has no `report_parts/`
  and cannot be shown. See *Rebuild the report* on the documentation page
  *Run it step by step*.
- **A failed run names the failing step and keeps its output.** The console (or docker
  log) now shows when each step starts and ends, how long it took, and what it prints,
  including the messages and warnings the chunks of the former notebook threw away;
  printed lines can arrive late, in bursts. Each step's log (printed text, messages,
  warnings, any error) is saved as `report_parts/<step>/output.txt` in the run folder. A
  failing step stops the run with `Step <step> failed: <message>` and the path of its
  log; the wrapper then stops with "Child run failed for taxonomic level '…'" and
  renders no report. Only a step that fails once step 03 has created the run folder
  leaves its log there; for any other stop (an earlier step, a missing package, a run
  folder other than the one the wrapper expects) the console is the only record.
  "Child render failed" now means that every step ran but Quarto could not build the
  report.
- **To run or change the analysis by hand, use the step files.** The chunks of the
  report template now only show saved outputs, so it can no longer be run chunk by
  chunk. Open the step files in RStudio, Positron or VS Code instead and run them in
  order without restarting R; each header says which steps must run before it. Run this
  way, TabFlux's notes and warnings stay ordinary R messages and warnings, and nothing
  goes to `report_parts/`: the report shows only what the step runner saved in its last
  run. If you changed the code of the 1.6.0 notebook, move the changes into the matching
  step file: a notebook that computes, passed to the wrapper as its report template,
  would run the whole analysis a second time. See *Run it step by step* in the
  documentation.
- **Fixed: worker processes kept running after a step stopped, when the steps are run
  by hand.** Steps 13, 14 and 19 started worker R processes (the future package's
  multisession plan), and so does the tuning (`train_methods()`); the plan went back to
  sequential, which stops them, only at the end of the tuning or of step 19. When a step
  run by hand stopped with an error, or was interrupted, the plan stayed on multisession
  and workers kept running in the R session (memory, cores); later code ran with that
  plan. With `evaluation.nested: false`, step 14's workers also kept running until
  step 19. The tuning and step 19 now stop their workers however their work ends, and
  steps 13 and 14 no longer start workers of their own, which nothing used. In a run of
  the wrapper or the step runner, the R process ends after a failed step, and its
  workers with it. No result changes.
- **Report and console wording follows the step files.** A few sentences of the report
  that still described the notebook now describe the steps, and the report section
  "Visualize Model Results" is now "Inspect Selected Taxa", which is what it shows (PCA
  and t-SNE maps of the selected taxa). Messages that spoke of the notebook, its chunks
  or rendering now speak of the steps and the run (for example
  "Start again from step 03."), and the wrapper's summary says "Report template:"
  instead of "Notebook:".
- **Taxonomy strings with rank prefixes are read by prefix.** The genus is the `g__`
  field wherever it sits. Before, every string was read by position, so on SILVA 144,
  PR2, COI, gyrB and Kraken2 strings (extra ranks above the genus) the "genus" was the
  family or another rank, without any warning. Strings without prefixes are read by
  position as before. A species value that already holds the whole name
  (`s__Candida_haemuloni`) is kept as it is instead of being doubled
  ("Candida Candida_haemuloni").
- **Rerunning into an existing run folder works again.** The timing summary picked
  up its own earlier output (`metrics/timings.csv`) and stopped the run at the Benchmark
  section with an `rbind()` column mismatch.
- **New amplicon demo (`config_metaflux_demo.yaml`).** It tells healthy from diseased
  (root rot) field pea plants by their root and rhizosphere bacteria, from MetaFlux
  output for public 16S amplicon reads. The input tables are in
  `tests/data/metaflux_PRJNA562911/`; the image ships them and the config. See *The
  amplicon demo* on the documentation page *Quick start*.
- **SHAP on TabPFN about three times faster, same values.** For every explained sample
  iml asked again for two predictions it only uses for its printout (the sample itself
  and the whole background table); each TabPFN call starts a fresh process (~10 s).
  These now come from one stored prediction of the background table, so each sample
  costs one call instead of three. The Shapley values do not change (unit test on a toy
  model: identical values, 4 calls instead of 9 for 3 samples). On the cFMD case study,
  SHAP and the report take 17 min instead of 51.
- **SHAP explains its samples in worker processes for the R learners; same values.**
  With `execution.num_threads` above 1, step 19 now shares the samples SHAP explains out
  to `num_threads` worker R processes (at most one per sample, and no more than the
  cores the run may use), for every learner but `mlp` and `tabpfn`; before, it explained
  them one after another in the run's own R process. Each sample still starts from its
  own seed, so the values are the same, number for number (unit test on a toy model: the
  same values in one R process and in two worker processes; amplicon demo with ranger:
  the same SHAP files as before). The printed model-call count and the answers of the
  majority-class stand-in (with `preprocessing.learner_fallback: true`) come back from
  the workers. Memory use grows with `num_threads`: each worker loads every package of
  the run (about 0.4 GB) and, while it explains a sample, needs what one sample takes,
  which grows with `shap_sample_size` and with the square of the number of taxa
  explained (small with feature selection; see *Cost* in the importance docs). On the
  amplicon demo (genus level, ranger only, no feature selection: 906 taxa; 8 explained
  samples, `shap_sample_size: 10`), step 19 took 50 s with `num_threads: 4` instead of
  2.6 min. `mlp` and `tabpfn`, whose fitted model lives outside R, and runs with
  `num_threads: 1` explain the samples one after another as before. So do runs whose
  workers would receive more than `execution.future_globals_max_gb` allows (the model,
  the training table and the function that explains a sample, which future counts
  twice), with a note naming the setting to raise.
- **Step 19's worker processes compute on one thread each; same values, faster.** Each
  worker process of SHAP and of permutation importance ran data.table (the table package
  of mlr3 and iml) on half the machine's cores, so with many workers far more threads
  ran than there are cores. Each worker now starts with `OMP_NUM_THREADS=1`, which gives
  data.table one thread; the run's own R process (and TabPFN in it) and the tuning
  workers keep their threads. On a 32-core machine (amplicon demo at order level,
  glmnet, 40 explained samples, `num_threads: auto`, so 32 workers), step 19 took 1.6
  min instead of 4.5, with the same SHAP values.
- **Fixed: permutation importance stopped the run when `num_threads` was far above the
  cores.** Step 19 started `execution.num_threads` worker processes for permutation
  importance, however few cores the run may use; with more than three times as many
  (e.g. a config with `num_threads: 32` in a container limited to 4 CPUs), parallelly
  refused to start them and the run stopped in its last step. Permutation importance now
  starts no more workers than those cores, as SHAP already did. The scores do not depend
  on the number of workers (amplicon demo: the same `permutation_importance.csv` with
  32, 12 and 4 workers).
- **Permutation importance over the size limit names the setting to raise.** When what
  each worker process of permutation importance would receive (the model and the
  training table) was more than `execution.future_globals_max_gb` allows, future refused
  to send it, and the run stopped in its last step with an error naming only future's R
  option `future.globals.maxSize`. The run still stops there, before any taxon is
  shuffled (permutation importance cannot run in the run's own R process), but the
  message now names `execution.future_globals_max_gb`; a rerun into the same run folder
  with a higher value reuses the saved tuning and models.
- **TabPFN's fixed setting is fitted once, not once per inner fold.** TabPFN has no
  real hyperparameters, so scoring its single setting on every inner fold chose nothing
  and cost about 20 s per fold (26 min of the amplicon demo). It is now fitted once on
  the training rows, which still stops the run when TabPFN cannot run, unless
  `preprocessing.learner_fallback` is on (see the fixes below). On the cFMD case study,
  TabPFN's tuning over the five outer folds takes 3 min instead of 11; with the faster
  SHAP above, the whole run takes 52 min instead of 1 h 37 min.
- **Fixed: a failed TabPFN fit stops the run, with TabPFN's own error.** TabPFN runs in
  a separate R process, behind a majority-class stand-in that answered when a fit
  failed. The check added in 1.6.0, which should then stop the run, never fired: the
  stand-in sat on TabPFN inside its preprocessing graph (the filters and scaling in
  front of every learner), mlr3 recorded a failure in training only there, and the check
  counted the failures of the graph as a whole; a failure in prediction was not
  recorded at all. A run without the TabPFN weights and token therefore finished and
  reported the stand-in's chance-level scores as TabPFN's, without a warning. TabPFN
  itself now has no stand-in: any TabPFN error, in training or in prediction, in any
  step, stops the run with `TabPFN failed (train)` or `TabPFN failed (predict)` followed
  by TabPFN's message, for example its licence error; so do samples for which TabPFN
  returns no probabilities. With `preprocessing.learner_fallback: true`, TabPFN gets the
  same recorded stand-in as every other learner, behind its whole pipeline (see *Every
  answer of the majority-class stand-in is recorded*, below).
  `tests/test_training_helpers.R` checks the three cases with a toy learner, with and
  without `learner_fallback`. A TabPFN model saved by 1.6.0 or earlier still carries
  the old stand-in: a rerun into such a run folder no longer reuses it but fits TabPFN
  again from its saved tuning, and so it does when the saved file cannot be read.
- **Fixed: a method whose final model cannot be loaded or refit stops the run.** Step 14
  (Benchmark) printed one line and went on without the method. The external test then
  left the method out without a word; the internal test and the feature importance read
  its saved file again and fitted it, or failed with a less clear error; and in a run
  without nested folds the outer evaluation stopped with "attempt to apply
  non-function". Step 14 now stops and names the method; for a saved model that cannot
  be read, the message says which file to delete (step 13 then refits the method from
  its saved tuning). See *Troubleshooting*. With `preprocessing.learner_fallback: true`,
  a failed refit of any learner is answered by the majority-class stand-in instead,
  with a warning and a record (see below).
- **Fixed: a nested outer fold cut off halfway resumes.** When a run stopped inside a
  nested outer fold after some of its learners had finished, the rerun stopped with
  "attempt to apply non-function". The learners that had finished are now fitted again
  from their saved models, with the same seed, so they give the same model; the others
  go on as before (refit from their saved tuning, or tuned if none was saved).
- **Every answer of the majority-class stand-in is recorded, for every learner.** With
  `preprocessing.learner_fallback: true`, a fit or prediction that fails is answered by
  a majority-class stand-in (mlr3's `classif.featureless`, which ignores the taxa), and
  the run carries on. In 1.6.0 only the fits and predictions that failed during tuning
  were counted, in one warning; a failed refit of a final model, failed predictions on
  the outer folds, the test sets or in the feature importance, and samples a learner
  returned without probabilities went unreported, and TabPFN's stand-in sat inside its
  pipeline, where no check saw it. Now every learner, TabPFN included, has the stand-in
  behind its whole pipeline, and every answer is reported where it happens: a warning
  that names the learner, the result and the cause; a row in the new
  `metrics/stand_in_log.csv`; and the new columns `stand_in` of
  `metrics/fold_metrics.csv` (per outer fold: `none`, `all samples`,
  `samples without probabilities` or `not recorded`) and `stand_in_folds` of
  `metrics/benchmark_metrics.csv`. Each folder keeps its record in a `stand_in.csv`, so
  a resumed run reports the answers of its saved tuning and folds again; fold
  predictions saved before this change are `not recorded`. Feature importance is not
  computed for a model whose fit failed, and SHAP values are not saved when the stand-in
  answered any of SHAP's predictions. The tuning warning counts the fits the stand-in
  answered for out of all fits; 1.6.0 set the failed fits and predictions against the
  evaluations, so it could read "12 of 3", and missed samples without probabilities. A
  model read back from its file gets the stand-in setting of the current run. The
  configuration page, the comments and the docs said that a learner whose every tuning
  evaluation fails stops the run; with `learner_fallback` on it never did, and they now
  say so. With `learner_fallback: false` (the default) a failure still stops the run;
  the new file and columns are written anyway. See *When a fit or a prediction fails* in
  the documentation.
- **Fixed: with `preprocessing.learner_fallback: true`, the stand-in answered every
  prediction of every learner but TabPFN, in nearly every configuration.** In 1.6.0 and
  earlier, with the setting on, these learners ran each fit and prediction in a new R
  process. mlr3fselect, which the run loads, adds a column role to every task, and for a
  prediction mlr3 loads in that process only the packages the learner names, not
  mlr3fselect (for a fit it loads mlr3fselect too, so the fits worked, except with
  `dataset.pta` set: mlr3fairness, which adds a column role of its own, is not loaded
  there for a fit either). The preprocessing steps that start nearly every pipeline (any
  `filtering` but `false`, or `selecting` on, which forces `minimal`) then failed on the
  unknown role at every prediction. The majority-class stand-in therefore answered every
  prediction of these pipelines, in tuning, on the outer folds, on the test sets and in
  the feature importance: their scores and importance were the stand-in's. In 1.6.0 only
  the tuning warning showed it. With `filtering: false` and `selecting` off the pipeline
  has neither step, and the predictions were the learners' own, except with class
  balancing on a grouped task, where the step that drops the grouping column inside the
  graph failed the same way. The fits and predictions now run where the rest of the run
  does, in its R process or, during parallel tuning, in its worker processes, as
  TabPFN's pipeline already did; no R process is started for each. A crash in a
  learner's compiled code now ends the run, as with `learner_fallback: false`, instead
  of being answered by the stand-in. Runs with `learner_fallback: false`, the default
  and the setting of every config shipped with TabFlux, were not affected.
- **Fixed: external predictions and feature importance could give a sample another
  sample's prediction.** When a stand-in answered for the samples a learner returned
  without probabilities (with `learner_fallback: true`; in 1.6.0 also TabPFN's own
  stand-in, whatever the setting), mlr3 returns their rows last. Steps 18 (External Test
  Set) and 19 (Feature Importance) took the rows by position, so in
  `external_predictions.csv`, in the tables and figure made from it
  (`per_class_recall_external.csv`, `external_calibration.csv`, P(positive class) per
  sample) and in the permutation importance and SHAP values, every sample from the first
  one without probabilities onward could carry another sample's prediction, also samples
  the learner had answered itself. The rows are now matched to the samples by mlr3's row
  id. The other scores, `external_test_metrics.csv`, `external_test_metrics_ci.csv` and
  `external_test_metrics_by_group.csv` among them, were not affected: they are computed
  from mlr3's predictions, where each row keeps its id.
- **Fixed: with `dataset.pta` set, parallel tuning failed in nearly every
  configuration.** mlr3fairness, which the run loads only when `dataset.pta` is set,
  adds the column role `pta` to every task. Before each fit in a parallel worker, mlr3
  has the worker load the packages on a list that mlr3 keeps, and mlr3fairness does
  not put itself on that list, so the workers did not know the role. The preprocessing
  steps that rewrite a task's column roles therefore rejected every task ("… but has
  extra elements {'pta'}"): those that start the learner graph for any `filtering` but
  `false` (or with `selecting` on), and the step that takes the grouping column out
  before class balancing on a grouped task. With more than one tuning worker
  (`execution.num_jobs`; `auto` gives one per inner fold, or per group with
  `dataset.group`, up to `num_threads`) every tuning fit of the R learners with such a
  graph failed: with `learner_fallback: false`, the default, the run stopped at the
  first one; with `true` the majority-class stand-in answered every one of them. Step
  02 now puts mlr3fairness on mlr3's list when `dataset.pta` is set. TabPFN, which
  always tunes in one process, and runs with `num_jobs: 1` were not affected; no config
  shipped with TabFlux sets `dataset.pta`.
- **Fixed: permutation importance stopped with "object 'feature_cols' not found", and
  for `mlp` and `tabpfn` with a package conflict.** Step 19 has iml spread permutation
  importance over worker R processes (`execution.num_threads` of them, never more than
  the cores the run may use; `auto` = every core the run may use) for every learner but
  `mlp` and `tabpfn`; iml sends them the function that asks the model for probabilities,
  but none of the objects that function read from step 19's workspace. So
  `importance.method: perm` stopped the run in step 19 whenever it used worker
  processes. The function is now made by a helper and carries those objects with it; the
  scores do not depend on the number of worker processes. With `execution.num_threads:
  1` the future package did that work in the run's own R process, where it stopped with
  "[conflicted] set_names found in 2 packages"; one worker process now does it. `mlp`
  and `tabpfn` cannot use worker processes (their fitted model lives outside R, in torch
  or Python), and in the run's own R process permutation importance stopped with that
  same error. When one of them is the best model, step 19 now explains it with SHAP
  instead, with the SHAP settings (`importance.shap_*`, for TabPFN
  `importance.tabpfn_shap_*`), and a warning in the report says to read
  `metrics/shap_importance.csv` and the other SHAP files; no
  `permutation_importance.csv` is written. With `perm` and either learner in
  `methods.pick`, step 03 says at the start of the run that this can happen. With
  `preprocessing.learner_fallback: true`, the function also reports the answers the
  majority-class stand-in gives in the worker processes, so that they are warned about
  and recorded like every other answer. Runs with the configs shipped with TabFlux,
  which all use SHAP, were not affected.
- **Step 14's warning about a missing scaling step names its cause.** With
  `preprocessing.filtering: false` and `selecting: false` the learner graph has no
  scaling step, and without class balancing step 14 warned for every learner: "The
  specified pipeop 'scale' has no valid Task output. Was the graph learner trained with
  fallback encapsulation or did training fail? Only filter summary will be shown."
  Neither causes the warning any more: with `learner_fallback` on, the preprocessing
  steps of every final model now run in the run's own R process, which keeps their
  outputs, and step 14 leaves out the summary of a model whose fit failed. The warning
  now reads: "The graph has no step 'scale' with a Task output (with
  preprocessing.filtering false and no class balancing there is no scaling step). Only
  the filter summary is shown." (1.6.0 raised the old text inside `suppressWarnings()`,
  so it was never shown; TabFlux's own warnings now reach the report, see below.)
- **Fixed: `execution.num_threads: auto` ignored CPU limits.** `auto` counted every core
  of the machine (`parallel::detectCores()`), also under a limit on the cores the run may
  use: a container started with `docker run --cpus`, a job of a scheduler such as Slurm,
  PBS, SGE or LSF, or a process pinned to some CPUs. TabFlux then started more worker R
  processes than the run may use, for tuning (`execution.num_jobs: auto`: one per inner
  fold or group, up to `num_threads`) and for permutation importance (`num_threads` of
  them), and gave each learner and the feature selection more threads. The future
  package, which starts the worker processes, warns when they outnumber the cores the
  run may use and refuses to start more than three times as many. Under
  `docker run --cpus=2` on a 32-core machine, for example, `auto` gave 32: step 19's
  permutation importance asked for 32 worker processes and stopped, and so did tuning
  whenever `num_jobs: auto` came to more than six workers, as in the amplicon demo (one
  worker per field, 9). `auto` now counts the cores the run may use, with
  `parallelly::availableCores()`, which reads these limits and the R option `mc.cores`.
  Without a limit it gives the same number as before, so such runs do not change.
  parallelly, which future already installs, is now a direct dependency: step 02
  attaches it and `conda/install_r_packages.R` lists it.
- **The cFMD results page says how to get its numbers on any machine.** It said to set
  `num_threads` and `num_jobs` to 32, the threads of the machine that made them. Where
  the run may use 10 cores or fewer, the run then stopped when the tuning began: the
  future package refuses more than three worker processes per core. The page now gives
  the `docker run` command with `-e R_PARALLELLY_MAXWORKERS_LOCALHOST=1,32`, which lets
  the 32 workers start on a smaller machine, and says what each setting changes:
  `num_jobs` sets how many XGBoost settings are tried at once, and `num_threads`
  divided by `num_jobs` the threads of each XGBoost fit, which can change its
  probabilities in the last digits. *Random numbers*, in the learners page, now says
  the same, and how to start more workers than the limit allows.
- **Fixed: an explicit `evaluation.inner` never reached the final models.** `cv`,
  `repeated_cv` or `loo` were used only for the tuning inside the outer folds of a nested
  run: step 13 tuned the final models by the `auto` rules whatever the setting, so with
  `nested: false` the setting had no effect. Step 13 now tunes the final models with the
  same inner resampling as the folds; with `nested: false` it shapes the final models,
  whose settings the folds then refit. TabPFN's one fixed setting is still fitted once,
  without inner folds. Results change only for runs that set `evaluation.inner` to `cv`,
  `repeated_cv` or `loo`; the default and every config shipped with TabFlux use `auto`.
  With `loo` and no grouping column, the final models now also take one refit per
  training sample for every candidate setting. A rerun into an existing run folder whose
  final models were tuned by the `auto` rules stops where their inner folds differ (see
  below): delete `<method>_tuned_instance.rds` and `<method>_tuned_learner.rds` to tune
  them again, and the `outer_fold_*/` folders, whose saved predictions a rerun reuses as
  well (see *The inner loop* on the documentation page *Evaluation design*).
- **Fixed: a nested run with as many inner folds as groups stopped in its first outer
  fold.** With `dataset.group` set, `evaluation.inner: cv` or `repeated_cv` took its
  fold count from the groups of all the training data (at most
  `evaluation.inner_folds`), but the training part of an outer fold lacks the groups the
  fold holds out: on the amplicon demo under `lodo`, `inner_folds: 9` or more gave 9
  inner folds over 8 fields. One inner fold was then empty, and step 14 (Benchmark)
  stopped with mlr3's `DataBackend did not return the queried rows correctly` (`cv`) or
  `Assertion on 'truth' failed: Must have length >= 1` (`repeated_cv`). `auto` could
  stop the same way above `max(inner_folds, 10)` groups, when the outer folds or
  `evaluation.test_split` took several groups away. The inner folds are now lowered to
  the number of groups in the training part they split, with a note. A training part
  with a single group (a nested run under `lodo` over two groups) stops the run with a
  message that says what to change. Runs that finished before give the same results.
- **Fixed: a rerun did not notice a changed `evaluation.inner`.** A rerun into an
  existing run folder reused each learner's saved tuning, also one made with another
  `evaluation.inner`, `inner_folds` or `inner_repeats`: the final models and, in a
  nested run, the outer folds' estimate then came from the old inner resampling, without
  a word. The saved tuning keeps the resampling it used. A rerun now compares how it
  drew its inner folds (scheme, fold count, repeats, grouping) with what the settings
  give now, and stops on a difference: in step 13 (Train models) for a final model, in
  step 14 (Benchmark) for a nested outer fold. The message names the learner and the
  file, and says to use a new run folder (`dataset.version`) or which files to delete. A
  rerun with unchanged settings reuses the saved tuning as before.
- **Fixed: a rerun with the other `evaluation.nested` setting reused the saved fold
  predictions.** A rerun skips each outer fold whose predictions are saved, and knew the
  fold only by its number. So a nested rerun into a run folder filled with
  `nested: false` (or the reverse) reported the other design's predictions as its own;
  a nested rerun only noted that the folds had no saved tuning. Each fold now records
  its design in `outer_fold_NN/design.csv`, and a rerun with the other setting stops in
  step 14 (Benchmark) with a message: use a new run folder (`dataset.version`), or
  delete the `outer_fold_*/` folders. A fold saved before this record existed is judged
  by its saved tunings, which only a nested run writes; with the same design it is
  reused as before and gets its record. A fold that holds the saved tunings of only some
  learners (a nested run cut off inside it, then refit by a rerun with `nested: false`)
  stops a rerun with either setting. No result changes.
- **Fixed: a run stopped while saving a file left the file cut short, and the rerun
  stopped on it.** A rerun into an existing run folder reads back the tuning archives
  and models (`<method>_tuned_instance.rds`, `<method>_tuned_learner.rds`), each outer
  fold's `predictions_<method>.rds` (which every rerun saves again), the records of the
  majority-class stand-in (`stand_in.csv`), the `timings.csv` files and the SHAP values
  (`<method>_shap_values.rds`); a cFMD run reads back the `manifest.rds` of its
  downloads. These files were written straight under their final name, so a run stopped
  during a write (Ctrl+C, a stopped job) left the file cut short, and so could a full
  disk. The rerun then stopped with R's bare `error reading from connection` (a tuning
  archive, fold predictions, the cFMD manifest) or `no lines available in input`
  (`stand_in.csv`), which name no file; a cut-short final model gave a clear message
  (*Fixed: a method whose final model cannot be loaded or refit stops the run*, above),
  cut-short SHAP values were computed again, and a `timings.csv` left empty dropped that
  folder's timings from `metrics/timings.csv` without a word. Each of these files is now
  written under a temporary name in the same folder
  (`<file>.partial-<process id>-<random part>`), read back, and renamed once complete,
  so a file under its final name is always complete: a stop during a write leaves the
  earlier file or none. On a full disk, where R's writers do not always report the
  failure, reading back shows it: the run stops with
  `Could not save <file>: the file written cannot be read back in full (<reason>)`, and
  the earlier file stays. Reading back costs one more read of each file: a few seconds
  for the largest, usually a tuning archive (`<method>_tuned_instance.rds`), and, while
  it is read, memory for the copy read back, which can be many times the file's size.
  The files hold the same content as before. A `*.partial-*` file left by a run killed
  outright is never read and can be deleted. After a power cut, some filesystems can
  still lose the newest files; see *Troubleshooting*. `tests/test_config_helpers.R`
  checks the new helper, `write_complete_file()`, on writes that fail halfway, are
  stopped, or end normally after leaving an empty or cut-short file.
- **Fixed: a run stopped while the step runner saved a step's output left it cut
  short.** After each step the step runner saves `report_parts/<step>/output.rds`, which
  the report reads, and `output.txt`, the step's log. Both were written straight under
  their final names, so a run stopped during the write (Ctrl+C, a stopped job) left them
  cut short: rebuilding the report then stopped with R's bare
  `error reading from connection`, and `output.txt` held part of the log. Both are now
  written under a temporary name and renamed once complete, like the files a rerun reads
  back (entry above): each file is saved complete or not at all, and a rebuilt report
  shows a step without `output.rds` as not run yet. The files hold the same content as
  before. The step runner now loads `R/tabflux_config_helpers.R`, where the helper
  lives, next to its own helpers.
- **Fixed: the warning about inner folds without a class never appeared.** With
  `dataset.group` set, the inner (tuning) folds hold out whole groups and are not
  stratified by class, so a class found in one group only, or in a few groups that end
  up in the same fold, has no sample in the training part of the fold that holds those
  groups out. On such a fold glmnet stops the run with its own error ("one multinomial
  or binomial class has 1 or 0 observations"), which does not say why, or, with
  `preprocessing.learner_fallback: true`, the majority-class stand-in answers for it; so
  does svm ("Model is empty!") when the training part is left with a single class, as
  always on a binary target, and so does every learner with
  `preprocessing.smote: adasyn`, whose class balancing cannot run on such a fold. ranger
  only warns "Dropped unused factor level(s) in dependent variable"; xgboost, kknn and
  svm with two or more classes left are fitted without the class and give no sign of it.
  The check added in 1.6.0 to warn about this ran before the folds were drawn, failed,
  and its failure was silenced, so it never warned. The folds are now drawn first, then
  checked, then used for tuning. The warning names the learner (and, in a nested run,
  the outer fold), the missing classes and how many inner folds lack them, and a rerun
  warns again, also for the outer folds of a nested run that it skips because their
  predictions are saved. The advice to lower `evaluation.inner_folds` is gone: with 10
  or fewer groups (and `evaluation.inner: auto`, the default) the inner folds are
  leave-one-group-out whatever that setting says, and with more groups fewer folds make
  it more likely that a class's few groups share a fold. The warning now says to merge
  or drop classes found in only one or two groups, and, where the run stops (glmnet, svm
  when it cannot be fitted, adasyn), to set `preprocessing.learner_fallback: true`; with
  adasyn and a learner that can be fitted on such a fold, it also offers
  `preprocessing.smote` none, smote or balance. When the check cannot run (for example
  for a skipped fold whose saved tuning is missing), a note says why. No number changes:
  the folds, the settings tried and the scores are the same as before.
- **Fixed: glmnet stopped the run without a warning on a fold that keeps a single sample
  of a class.** glmnet needs at least two samples of each class and otherwise stops with
  "one multinomial or binomial class has 1 or 0 observations", which does not say why.
  With `dataset.group` set, an inner or outer fold that holds out most of the groups
  carrying a class can leave one sample of it in the training part, and the checks for
  folds without a class counted only classes with no sample. Such folds now get a
  warning that names glmnet and the class, with the advice of the matching warning about
  folds without a class (inner or outer) and `preprocessing.learner_fallback: true`.
  There is none where `preprocessing.smote: balance` copies the sample first, nor for
  the other learners, which are fitted on such a fold (except xgboost and mlp with
  `preprocessing.smote: adasyn` in a grouped run, which are likely to stop in the
  tuning: the fifth of the rows they hold back for early stopping, drawn by whole
  groups, takes the group with that sample in some fits, and ADASYN then stops on a
  single class). No number changes.
- **Fixed: the warning about an outer fold without a class did not say that the run
  stops there.** With `dataset.group` set, an outer fold that holds out every group
  carrying a class trains without that class. The warning about it said only that the
  class's samples are scored wrong. On such a training part glmnet, svm left with a
  single class (as always on a binary target) and every learner with
  `preprocessing.smote: adasyn` then stopped the run with their own errors, which do not
  say why. The warning now names those of the run and quotes their errors, and adds
  `preprocessing.learner_fallback: true` to the advice; with adasyn and no learner that
  stops anyway, it also offers `preprocessing.smote` none, smote or balance. With no
  such learner the warning is as before. No number changes.
- **Fixed: `preprocessing.smote: blsmote` stopped the run in the middle of the tuning.**
  Where its class balancing applied (a binary target with uneven enough classes, and
  `evaluation.prior_correction: false`), Borderline-SMOTE (smotefamily) stopped the
  tuning with its own error: `K cannot exceed the size of DANGER` whenever a training
  part had K or fewer minority samples near the border with the majority class, and
  `object 'knc' not found` for every setting with C = 1. With
  `preprocessing.learner_fallback: true` the majority-class stand-in answered for those
  fits instead. The tuned number of new samples per real one was also misnamed
  (`dup_size` instead of `dupSize`) and had no effect. Step 10 now stops such a run
  before feature selection and tuning, also with `learner_fallback: true`, and names
  `smote`, `adasyn` and `balance`, which work. Where `blsmote` balances nothing (even
  classes) or is replaced by `balance` (more than two classes), runs do not change.
- **Fixed: `preprocessing.smote: smote` and `adasyn` made rows of missing values in
  folds with few samples of the smaller class.** SMOTE and ADASYN (smotefamily) make
  each new sample between a sample of the smaller class and one of its K nearest
  neighbours in that class, so they need K + 1 such samples. Step 10 tunes K from 2 to
  at most 5, capped by the smallest class of the whole training data, but the training
  part of an inner or outer fold can keep fewer, most often with `dataset.group` set.
  There smotefamily warned "k should be less than sample size!" and could make rows of
  missing values: glmnet, kknn, svm and mlp stopped the run, and ranger and xgboost were
  fitted on those rows. Now K is lowered for that fit to one less than the samples of
  the smaller class, and a training part with a single such sample (adasyn: two or
  fewer) is left unbalanced; a note names the learner and the folds. Numbers change only
  for fits that gave that warning: most of them stopped or used rows of missing values;
  the others now make other new samples. ADASYN still stops the run, with any K, where
  no sample of the smaller class has one of the other class among its K nearest
  neighbours ("missing value where TRUE/FALSE needed"). A tuning stopped there before as
  well, as it always tries K = 2; the outer-fold refit of a run with `evaluation.nested:
  false`, where ranger and xgboost were fitted on rows of missing values before, can now
  stop there too.
- **New setting `preprocessing.relative_to`.** What relative abundances divide by:
  `level` (default, as before: the sample's reads at the modelled level) or `all_reads`
  (every read, also those not named at that rank). At ASV or SGB level the two are the
  same. See *From table to features* in the documentation.
- **The report now shows TabFlux's own notes and warnings.** The report leaves out
  messages and warnings to keep package chatter out, which also kept TabFlux's
  explanations out of it: the config read, the share of reads kept at the rank,
  the features selection kept, why a section was skipped, fallback and missing-class
  warnings. They are printed into the report now (`report_note()`,
  `report_warning()`); in a step run by hand they stay ordinary messages and warnings.
- **The report names files relative to the run folder.** The lines TabFlux prints into
  the report name no file or folder by its full path, which would show where the
  project, the run folder or Python sat on the machine of the run. The run folder is
  named by its name (date, dataset, version, target and level):
  `Created new directory: <run folder>` or `Using existing directory: <run folder>`.
  Files and folders inside it are named by their path from there:
  `Saved metric exports to: metrics/ in the run folder`; `outer_fold_03/` in the
  warning about fold predictions saved without a record of the majority-class
  stand-in; `tabpfn_tuned_learner.rds` (or `outer_fold_03/tabpfn_tuned_learner.rds`)
  when a saved TabPFN model is fitted again. A cFMD run names the folder of its input
  files by its place in the cache, `<ref>/subsets/<key> in the cFMD cache`.
  `Config source:` gives the config file's name, and `Using TabPFN env:` the
  environment's name. In a wrapper run the steps read a one-level copy of the config,
  which is now named after the config file and the level, `<config name>_<level>.yaml`
  (before, `tabflux_<level>_<random>.yaml`): characters other than A-Z, a-z, digits,
  `.`, `_` and `-` (accented letters included) become `_`, one per byte, and the config
  name is cut to 50 characters. Two outputs that 1.6.0 reports showed change as well. On
  a resumed run, step 14 names the saved model by its file name
  (`Method: ranger -> ranger_tuned_learner.rds | file exists, loading from disk`). A
  run with TabPFN shows the versions of Python, numpy, the tabpfn package and the
  TabPFN model instead of reticulate's `py_config()` listing, which gave the paths of
  the Python interpreter, its library and numpy. Error messages keep full paths: they
  tell the person running TabFlux which file to delete or fix, and the wrapper renders
  no report after an error. So do the console lines of the step runner and the wrapper
  (`Run folder: …`, `Wrapper config: …`), which do not reach the report.
- **The run manifest names files from its own folder.** `multi_tax_run_manifest.csv`, in
  `<date>_<id>_<version>_multi_tax_results/`, gave each level's metrics file, run folder
  and report by their full paths. These showed where `output.dir` sat (`/work/out/…` in
  the container) and led nowhere once the folder was moved or copied, or read outside
  the container. The manifest now gives the paths from its own folder:
  `../<run folder>/metrics/performance_metrics_long.csv`, `../<run folder>` and
  `../tabflux_<version>_<level>.html`. The stacked tables do not change.
- **Reads kept at the rank, per sample and per class.** The import step prints the
  spread and the median share per class; the depth line is labelled as reads at the
  modelled level, which after aggregation can be far below the sequencing depth.
- **Per-group table shows how a held-out group went wrong.** It lists balanced
  accuracy, recall, specificity and AUC per held-out group, named after the grouping
  column; before, the printout was cut to accuracy and balanced accuracy.
- **Fixed: "Out-of-fold accuracy per true class" printed counts as accuracy** (e.g. 58
  instead of 0.806). Only that printed table was wrong; no file or later number used it.
- **Importance figures name the organism at ASV level.** Each ASV keeps its ID and gets
  the last two ranks its taxonomy names: `ASV_a0b1f105f827 (f__Comamonadaceae;
  g__Variovorax)`. At a rank the figures show the original taxon names
  (`Duganella--other`) instead of the model's column names (`Duganella.other`).
  `feature_name_map.csv` gains the column `feature_label`; the other CSV files are
  unchanged.
- **One random stream per learner; results change once.** Every learner now tunes and
  refits from its own seed, derived from the stage seed and the learner's name. Before,
  the learners of a stage (each outer fold, the final models) drew from one shared
  stream in turn, so a learner's results depended on the others: when TabPFN stopped
  being tuned, the random forest's scores on the amplicon demo changed. A learner now
  gives the same results alone or next to others, in any order. The outer folds get
  their own seed as well; before, they depended on the random draws of the plots made
  before them. Runs of earlier versions are not reproduced exactly. On the cFMD case
  study, the five folds now hold out other datasets, so the scores change; the
  case-study pages show a 1.7.0 run. A run folder written by 1.6.0 or earlier should not
  be resumed: a rerun now stops with a message when an outer fold's saved predictions or
  tuning were made for other samples than the same fold uses now, and asks for a new run
  folder (`dataset.version`). Before, it reused such folds and credited one group's
  scores to another.
- **A rerun gives the same numbers, SHAP included, and reuses saved SHAP values.**
  The final models are refit with each learner's own seed, so a rerun explains the
  same model; before, it refit the forest on a different random stream, and on the
  amplicon demo at ASV level SHAP ranks 6 to 10 moved. Each explained sample now has
  its own seed, and the raw values are saved as `<method>_shap_values.rds` with what
  they depend on (training and explained samples, SHAP settings, seed, and the model's
  settings, R package versions and probabilities); a rerun that finds all of it
  unchanged reads them back, which for TabPFN saves about 10 s per explained sample.
  With `preprocessing.learner_fallback: true`, values computed while the
  majority-class stand-in answered some of SHAP's predictions are flagged in the report
  and not saved (see *Every answer of the majority-class stand-in is recorded*, above).
  Permutation importance is seeded too.
- **The image pins every R and Python package, at the versions of the 1.6.0 image.**
  Before, torch and tabpfn were pinned, but the Python packages they pull in came in
  their newest versions on the day of the build; `conda/python_constraints.txt`, a list
  of exact versions used only by the Dockerfile, now fixes each of them.
  mlr3extralearners (the TabPFN wrapper) and the seven mlr-org packages it needs that are
  not on CRAN also came as they were on the day of the build, from mlr-org's r-universe
  repository; the image now installs them from fixed commits of their GitHub
  repositories, listed in `conda/install_r_packages.R`. CRAN packages come from the same
  dated snapshot as before. The Ubuntu system libraries are not pinned. Outside the
  image, `conda/install_r_packages.R` still takes mlr3extralearners from r-universe.
- **knitr and evaluate are direct dependencies.** The step runner uses evaluate to
  record what each step prints and draws, and the report template uses knitr to lay it
  out as Quarto laid out a chunk's output: knitr is the package Quarto uses to run R
  code, evaluate the one knitr uses. `conda/install_r_packages.R` now lists both. They
  come with rmarkdown, which Quarto needs anyway, so existing installs already have
  them; if one is missing, the run stops and says how to install it.
- **Tests for the step runner.** `tests/test_runner_helpers.R` checks the step runner's
  rules on toy steps: text and figures in order, figure size, what a failed step saves,
  the run-folder checks. `tests/test_runner_fidelity.R` renders the same toy code once
  as notebook chunks and once through the step runner and the report template, and
  requires the two HTML files to be identical byte for byte; without Quarto or the
  TabPFN Python it prints SKIP, but in CI, which sets `TABFLUX_CI=1`, it fails instead,
  so the check cannot be switched off unnoticed. CI runs every test inside the image it
  has just built, before any image is published, so an update of knitr, evaluate,
  reticulate, cli or Quarto after which the step runner no longer matches a real render
  is caught first. The wrapper test in `tests/test_summary_helpers.R` now also covers a
  failing step and, like `tests/test_runner_fidelity.R`, fails in CI instead of printing
  SKIP when Quarto or a package it needs is missing.

## 1.6.0 — 2026-09-29

- **One decision rule for every learner** (`evaluation.prior_correction`, on by
  default). The predicted category is the largest probability divided by that
  category's frequency in the training rows, the decision that maximises balanced
  accuracy; probabilities and log-loss are unchanged. It applies in the outer folds
  (each with its own training frequencies), on the internal and external test sets,
  in tuning and in the random-forest feature selection. TabPFN's own
  `balance_probabilities` is off: with it on, TabPFN alone was scored under this rule
  and the other learners under the largest probability. Never combined with class
  balancing: an automatic `smote` becomes `none`, an explicit one stops the run. The
  binary Platt report uses one cut for raw and calibrated labels.
- **Learner audit**, with an end-to-end toy-data test for every learner except TabPFN
  (`tests/test_all_learners.R`):
    - budget parameters (trees, row fraction) are refit at the top of their range, not
      at the winning row's budget;
    - the row-subsample budget samples rows, stratified by class, not whole studies;
    - a fallback to the majority-class dummy is counted: an error for TabPFN, a
      warning otherwise;
    - resume checks for a finished tuning result; before, every re-render refit;
    - an inner fold without one of the classes is reported;
    - the one-SE rule uses a paired standard error; the between-fold SE on grouped data
      exceeded the spread between settings, so every setting qualified;
    - `preprocessing.fast_tuning` is resolved once, before feature selection, so every
      outer fold tunes under the same protocol;
    - `kknn`'s `k` is bounded by the rarest class and the row-subsample floor.
- **XGBoost**: random search (80 / 40 settings) replaces Hyperband; `nrounds` is found
  by early stopping and refit on the inner folds' mean; `eta` starts at 0.01 instead of
  1e-4, where half the draws could not fit a model in 1,000 rounds.
- **LDA and naive Bayes retired.** LDA needs more samples per class than features and
  ran only on PCA scores whose rank had to stay below the rarest class; naive Bayes
  assumes features independent given the class, which relative abundances are not.
  Neither was competitive.
- **MLP tuning rebuilt.** The final refit used the setting as evaluated — epochs at
  the cap, early stopping and the 20 % validation slice still on — so the shipped
  network trained on 80 % of its rows, stopped afresh on one grouped holdout and,
  since mlr3torch keeps the last epoch, ended past its own best. It now trains the
  inner folds' mean epoch count on every row. Early stopping watches log-loss first
  (the slice is whole groups and often lacks a class, which balanced accuracy hides),
  every epoch, patience 10. Random search with a fixed count (40 / 80) replaces
  Hyperband, whose budget was width or batch size, neither a fidelity: one family of
  equal-width networks, a smaller box under `fast_tuning`; learning rate capped at
  1e-2; AdamW weight decay fixed at 0.01 and stated; one torch thread per fit instead
  of one per worker.
- **Container image published to GHCR** on a `v*` tag, after the unit tests and the
  cFMD smoke run pass: the version tag and `latest`.
- cFMD case study re-run with TabPFN, random forest and XGBoost under the one rule; new
  documentation page comparing the three, and a "Why TabFlux" page.
- **Per-class SHAP figure rebuilt** (`importance_by_class`): each class's most
  influential taxa by mean |SHAP|, coloured by whether more of the taxon raises or
  lowers that class's probability (Spearman correlation between its value and its
  SHAP value). The signed mean SHAP it replaces largely cancels over samples.
  `metrics/shap_class_contributions.csv` holds `mean_phi`, `mean_abs_phi`,
  `direction_rho` and `direction` per taxon and class.
- A method whose every tuning evaluation fails stops the run instead of shipping an
  untuned model.
- An external-test sample with no reads in the model's features is reported and
  skipped instead of stopping the run.
- The default TabPFN environment is `tabflux-tabpfn35-gpu`, matching the default
  `v3.5`, in the built-in defaults, the notebook and the wrapper.
- The wrapper creates `output.dir` when it does not exist.
- R packages loaded but never used removed from the notebook and the install script
  (coin, cowplot, farff, FactoMineR, httr, mlr3oml, mlr3tuningspaces, plotly, vegan,
  wordcloud, wordcloud2); the image is smaller.
- The image sets `TABPFN_NO_BROWSER=1` and includes `config_cfmd_category.yaml`. One
  image name everywhere, `ghcr.io/ilivius/tabflux:<version>`, also for a local build.
- `config_cfmd_demo.yaml` drops HellmannSL_2020 (8 samples, always removed by
  `min_samples_per_dataset`): 18 datasets.
- The renv route (`renv.lock`, `renv/`, `.Rprofile`, `dependencies.R`) and the
  scratch config `config_cfmd_cat_smoke.yaml` removed; the image and conda are the
  two installs.
- CI: the cFMD smoke test runs the random forest only, since a clean runner has no
  Prior Labs key for the TabPFN weights, and passes `GITHUB_TOKEN` for the cFMD
  listing; the published image name uses a lowercase owner.
- `scripts/make_cfmd_comparison.R` recomputes the tables and figures of the cFMD
  learner comparison from a run folder.
- Documented container commands create `out/` and the weight cache first and run as
  the calling user (`--user "$(id -u):$(id -g)"`), so results belong to the user, not
  to root.
- **Development container** (`.devcontainer/`): VS Code (or Positron) opens the
  repository inside the TabFlux image and runs the notebook chunk by chunk with the
  image's R, packages, TabPFN and GPU; files it writes belong to the host user.
- The image carries TabFlux's own labels (name, description, version, source, licence,
  authors) instead of those of the rocker base image.
- **Known limitation:** metagenomic taxonomic profiles are supported at demo stage (the
  cFMD case study). An external test set at SGB level is not supported yet and stops the
  run at that step; fuller support comes with the next release.

## 1.5.0 — 2026-09-21

- **Renamed metaML to TabFlux.** `SegataLab/metaml` is MetAML (Pasolli et al.,
  *PLoS Comput Biol* 2016), a microbiome machine-learning tool from the same group
  that curates the cFMD data this workflow ships as its case study — the collision
  was in the same field, on the same data. TabFlux joins the BioFlux family
  (BacFlux, MetaFlux, FunFlux): the prefix names what goes in, a table. Helper
  files, the notebook, the conda environments, the image tag, the environment
  variables (`TABFLUX_*`) and `dataset.id` all follow.

- **Selection leak in the outer loop fixed.** Feature selection ran once on all the
  training data and the outer folds were handed the reduced task, so each fold's
  "nested" selection could only re-rank a shortlist drawn with its own held-out
  samples in view. On the cFMD category run that was 7,847 SGBs cut to 250 before
  any fold started, and every per-fold selection a subset of those 250. The outer
  loop now starts from the full feature space and each fold selects on its training
  part alone; the final model, which should use the selection made on all the
  training data, is unchanged. cFMD numbers measured before this fix cannot be
  compared with those now reported; the case study has been re-run.
- **Inner resampling bounded on grouped tasks.** `auto` returned leave-one-group-out
  for any grouped task: ten refits per candidate setting with ten groups, but 57
  on the 57 cFMD datasets — 9,975 fits to tune
  one random forest — for a ranking whose scores are never reported. Up to
  `max(inner_folds, 10)` groups it stays leave-one-group-out; above that it is
  k-fold over the groups. Whole groups stay together either way. The cFMD category
  run, 7 h 43 under the old rule with three learners, takes 1 h 53 with two.
- `dataset.lodo` is now **`dataset.group`**. The old name said what the column was
  *for* rather than what it *is*: naming it never selected leave-one-dataset-out —
  `evaluation.outer` does that — and every outer strategy honours it. Old configs are
  translated with a message. `"lodo"` remains the name of the `evaluation.outer`
  strategy and of the `lodo_metrics*.csv` files.
- **Per-class recall table** for every prediction set (`per_class_recall_*.csv`, and
  printed in the report): one row per class, one column per method, what each class is
  mistaken for, and a mean row that reproduces balanced accuracy. Balanced accuracy is
  the mean of the per-class recalls, and on unequal classes the single number hides
  which classes a model never gets right.
- **`preprocessing.smote: "balance"`** — `po("classbalancing")`, which resamples every
  class towards the largest by copying rows. The automatic mode now chooses by target
  type, and a SMOTE variant asked for on a multi-class target switches to `balance`
  with a message: the SMOTE family interpolates towards one minority class and
  mis-balances everything else.
- **Figures exported at print resolution** to `figures/` in each run folder, PNG (300
  dpi) and SVG, for slides and manuscripts.
- **`metrics/timings.csv`**: wall clock per learner for the final models and for
  every outer fold, with the outer loop's total as a last row. Each training call
  writes a copy next to the learners it produced; the notebook gathers them. What
  a run costs is a table now, not something to scrape out of the report.
- **The report title describes the run.** An empty `output.report_title` used to
  fall back to `<dataset.id> <dataset.version>`, which for the shipped cFMD configs
  rendered as "TabFlux category" and read as a software version. The default is now
  "Predicting <target> from <tax_level>-level profiles"; the run label moves to the
  subtitle, and a custom title keeps target and rank in the subtitle so two reports
  of one batch stay distinguishable.
- Tuning fixes found by adding `xgboost` to the cFMD configs: its Hyperband budget
  started at 10 boosting rounds, so the widest bracket trained 64 settings on models
  too small to mean anything (over an hour on 295 samples, against five minutes for
  the random forest); floor raised to 100, matching ranger. And `booster` is now set
  explicitly, because mlr3 gates `colsample_bylevel` on it being *set* rather than
  defaulted — without it a run dies after tuning finishes, when the learners are
  reassembled for scoring.
- Grouped cross-validation reporting: fold labels no longer concatenate every group in
  the fold (which pushed the figure off its own canvas), the chance line is `1 / number
  of classes` instead of a hard-coded 0.5, and a figure only calls itself LODO when
  that is the strategy in use.
- `preprocessing.smote` and `preprocessing.filtering` are validated at startup: a typo
  used to disable them silently while the report announced they had been applied.
- **The image runs as the calling user.** `docker run --user "$(id -u):$(id -g)"`
  was documented but failed: Quarto renders next to the notebook and TabPFN caches
  under `HOME`, both root-owned in the image, so everything under `out/` came back
  owned by root. The work directories are now world-writable and `HOME` is `/tmp`.
  The "Invalid cross-device link" warning printed before the copy-and-delete
  fallback across the image layer and the mounted volume is silenced.
- Documentation checked against the code; the container commands corrected (the TabPFN
  licence token, the weights cache mount, `output.dir`); renv made opt-in so a fresh
  clone no longer hijacks the R library.

## 1.4.0 — 2026-09-15

- Configuration cleanup: one set of tuning-fold keys (`evaluation.inner_folds` /
  `inner_repeats`; `execution.kfold` / `repeats` removed and translated),
  `num_jobs: auto`, `term_min` SVM-only, no evaluation caps left on any tuner,
  `methods.pick: all` removed, one `min_samples_per_class`, the SMOTE threshold
  under `preprocessing`, the `filtering` override announced, the `fast_tuning`
  auto-off rule documented.
- `runtime.tabpfn` values in `config.yaml` now win over the `TABPFN_*`
  environment variables; the wrapper puts the TabPFN environment's `lib/` on
  the loader path for every render (conda-forge PyTorch needs MKL).
- cFMD input module (`input.source: "cfmd"`): run the whole workflow on a
  public release of the curated Food Metagenomic Data, downloaded once and
  rewritten in the three-file layout.
- TabPFN-3.5 support: `conda/tabflux-tabpfn35-gpu.yml`, `model_version: "v3.5"`,
  generation-specific fixed settings.
- Public release preparation: Apache 2.0 licence, NOTICE, CITATION.cff, this file.

## 1.3.0 — 2026-09-07

- `evaluation.test_split` replaces the `holdout` strategy: an internal test set
  reserved before selection, tuning and the outer folds, scored by the final
  models like the external set.
- Prediction-set summaries for the pooled out-of-fold predictions, the internal
  and the external test set: per-sample tables, bootstrap 95 % intervals,
  per-site tables, right/wrong-per-class figures, benchmark-vs-test dumbbells
  with fold spread and intervals, per-fold ROC and calibration curves;
  `benchmark_metrics_spread.csv`.

## 1.2.1 — 2026-09-05

- Random forest tuned properly: the 25-evaluation cap that stopped Hyperband
  inside its first bracket (every forest had 16 trees) removed; Hyperband budget
  100–1000 trees; per-method parallel tuning (TabPFN alone stays
  single-process).
- Wide site × rank LODO table; nested-aware per-site figure.

## 1.2.0 — 2026-09-04

- Nested resampling: an explicit outer evaluation loop (`evaluation` block;
  cv / repeated_cv / subsampling / loo / lodo) with feature selection and tuning
  repeated inside every fold; per-fold and per-site metrics; one-SE rule on the
  Pareto front for the final hyperparameters.

## 1.1.2 — 2026-09-01

- Platt calibration fitted on out-of-fold predictions and applied to the external
  test set; `renv` lockfile and dependency manifest.

## 1.1.1 — 2026-08-31

- Explicit hyperparameter selection rule, SHAP orientation on the positive
  class, review fixes (integer64 counts, placeholder taxa, positional taxonomy
  parsing, duplicate sequences).

## 1.1.0 — 2026-08-28

- Three-file input layout (counts, taxa, metadata) with sequence-hashed feature
  ids; per-sample depth normalisation (`tss_log`); external test set with
  per-group metrics; leave-one-site-out over all sites; multi-rank wrapper with
  version-stamped reports.

## 1.0.0 — 2026-08-14

- First release: mlr3 workflow with TabPFN and random forest, train/test split,
  LODO by study, SHAP importance.
