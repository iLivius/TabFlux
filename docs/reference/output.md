# Output files

This page lists every file a run writes, where it sits and what its columns hold. Each
taxonomic level gets one report and one run folder, and the wrapper adds one multi-level
folder ([The multi-level folder](#the-multi-level-folder)). The tables give the
condition under which each file is written. Start with Table 1: it names the file that
answers each common question.

!!! note "Terms used on this page"

    - **Out-of-fold prediction**: made by a model whose training part did not hold the
      sample ([Evaluation design](../workflow/evaluation.md)).
    - **Majority-class stand-in**: the model that answers when a learner's fit or
      prediction fails, with `preprocessing.learner_fallback: true`
      ([When a fit or a prediction fails](../workflow/learners.md#when-a-fit-or-a-prediction-fails)).
    - **`<learner>`**: the learner's value in `methods.pick` (`ranger`, `tabpfn`, …).
    - **Steps**: number and report section ("14 Benchmark" =
      `scripts/steps/14_benchmark.R`; [The 19 steps](../workflow/structure.md#the-19-steps)).

## Where to start

**Table 1.** The file that answers each common question, and the runs in which it
exists. The report holds the same numbers, with the figures.

| question | file (in `metrics/`) | exists when |
|---|---|---|
| How well does each learner predict samples it has not seen? | `benchmark_metrics.csv`, the mean over the outer folds (SD in `benchmark_metrics_spread.csv`) | always |
| And scored on all out-of-fold predictions together? | `oof_metrics.csv` | always |
| Does it hold up for every group? | `lodo_metrics.csv` | `dataset.group` is set |
| Which classes does it get, and what does it confuse them with? | `per_class_recall_oof.csv` | always |
| How does it score on samples set aside, or from elsewhere? | `test_metrics.csv` / `external_test_metrics.csv` | `evaluation.test_split` > 0 / `input.test_*` set and two or more samples can be scored |
| Which taxa did each final model use? | `final_features.csv` | always, unless every fit failed, or `preprocessing.filtering: false` with `selecting: false` runs without class balancing |
| Which taxa drive it? | `shap_class_contributions.csv` (SHAP) or `permutation_importance.csv` | `importance.method` is not `none`, and the level is in `importance.levels` (`[]` = all) |
| Did the majority-class stand-in answer anywhere? | `stand_in_log.csv` | always; a header line only = never |
| How long did each part take? | `timings.csv` | always |

## Where a run writes

How the wrapper, the step runner and Quarto produce these files:
[How a run flows](../workflow/structure.md#how-a-run-flows).

**Table 2.** The parts of the names of the report, the run folder and the multi-level
folder, with the amplicon demo's values.

| placeholder | set by | amplicon demo |
|---|---|---|
| `<date>` | `output.run_date`; `""` = the day the wrapper starts, one date for every level | 2026-12-14 (the day of the run) |
| `<id>` | `dataset.id` | `TabFlux` |
| `<version>` | `dataset.version`: your run label, not the TabFlux version | `metaflux_demo` |
| `<target>` | `dataset.target`, in lower case, every run of other characters as `-`; `unspecified` when empty | `health` |
| `<level>` | `asv` (also for an empty `tax_level`), `sgb`, or the rank | `genus` |

Examples: `2026-12-14_TabFlux_metaflux_demo_target_health_tax_genus_saved_learners/`,
`2026-12-14_TabFlux_metaflux_demo_multi_tax_results/` and the report
`tabflux_metaflux_demo_genus.html` (`tabflux` is the report template's file name).

**Table 3.** What `output.dir` holds after one wrapper call (the project folder when
`output.dir` is empty).

| item | written by | when | read next by |
|---|---|---|---|
| `tabflux_<version>_<level>.html`, one per level | Quarto, from the report template; moved here by the wrapper | only after all 19 steps of the level ran | you |
| the run folder, `<date>_<id>_<version>_target_<target>_tax_<level>_saved_learners/`, one per level | step 03 creates it; steps 05–19 and the step runner fill it | from step 03 on | you, the report template, the wrapper, a rerun |
| `<run folder>.lock`, one per level | the wrapper | while the wrapper runs; removed when it ends, also after an error or Ctrl+C, but not when the wrapper is killed (`docker stop`, `docker kill`, `kill`): delete it then; the stop message names it | the next wrapper run: a second run into the same run folder stops before step 01 |
| `<date>_<id>_<version>_multi_tax_results/` | the wrapper | created at the start, filled after the last level | you |
| `logs/run_outcome.tsv` | the wrapper | a row is added when a run ends, also after an error or Ctrl+C, but not when the wrapper is killed | you, or a script that watches your runs ([The outcome file](#the-outcome-file)) |
| `cfmd_cache/` (cFMD input; `input.cfmd.cache_dir` is `/work/out/cfmd_cache` in both cFMD configs): the release's files, `manifest.rds`, and per selection of datasets `<release>/subsets/<key>/` with the three input files | step 03, the cFMD module | first cFMD run | later cFMD runs ([How TabFlux reads it](../cfmd/database.md#how-tabflux-reads-it)) |

A run ended by `docker stop`, `docker kill` or `kill -9` can also leave copies of the
report template, `analysis/<template>_render_*`, in the TabFlux folder: safe to delete.

## The report

`tabflux_<version>_<level>.html` is self-contained (every figure and table). Its name
holds neither target nor id: a later run with the same `dataset.version` and level
replaces it, with a note naming the file, also when the earlier report belongs to root.

The report shows what each step printed (TabFlux's notes and `Warning:` lines included),
its figures and, for a failed step, the error. R's own messages and warnings stay in the
step's log, `report_parts/<step>/output.txt`, the place to look after a failure
([A taxonomic level stops](../troubleshooting.md#a-taxonomic-level-stops)). To build the
report again without computing:
[Rebuild the report](../getting-started/interactive.md#rebuild-the-report).

## The run folder

The tables give the step that writes each file and when ("always" = every run).

### Models and caches

**Table 4.** The saved models, and the files a rerun reads back
([What a rerun reuses](#what-a-rerun-reuses)), in the run folder and its
`outer_fold_NN/` folders.

| file | holds | written by | written when |
|---|---|---|---|
| `<learner>_tuned_instance.rds` | the tuning archive: every setting tried and its scores | 13 Train models | always |
| `<learner>_tuned_learner.rds` | the final model: the chosen setting fitted on all training samples | 13 | always |
| `outer_fold_NN/` | per outer fold: `predictions_<learner>.rds`; `design.csv` (the `evaluation.nested` value, and the `data_fingerprint` and `class_order` rows a rerun compares); `stand_in.csv` (per learner, the stand-in's answers for the test part, `none` when it did not answer, and, nested, during the fold's tuning). Nested runs also `selected_features.csv` (selection on), `<learner>_tuned_*.rds`, `timings.csv` and, in selection's ensemble mode, `feature_selection_stability.csv` | 14 Benchmark | always; the nested files in nested runs |
| `input_record.csv` | `key`, `value`: the md5 of each training file and the data settings a rerun compares (Table 13) | 03 Set Parameters | always; not added to a folder that already holds saved results without one |
| `<learner>_shap_values.rds` | the raw Shapley values, with what a rerun checks them against (Table 13) | 19 Feature Importance | SHAP ran, and the stand-in answered none of its predictions |
| `timings.csv` | time per learner for the final models (`method`, `seconds`, `started`, `finished`) | 13 | always; a resumed run rewrites it with the learners it fitted |
| `stand_in.csv` | the stand-in's answers for the results kept in the run folder: tuning, final models, test sets, feature importance | 13 starts it; 14, 15, 18, 19 add to it | always; gathered into `metrics/stand_in_log.csv` |
| `<file>.partial-<id>` | a file cut off while it was written | any step that writes a file a rerun reads | only after a run killed during a write; never read, can be deleted |

### Files for preparing new samples

**Table 5.** Files that describe how the training table was prepared, for aligning new
samples.

| file | holds | written by | written when |
|---|---|---|---|
| `feature_name_map.csv` | `feature_original` (the taxon name), `feature_model` (the models' column name), `renamed` (whether they differ), `feature_label` (the figures' label: the name; at ASV level the ID and the last two named ranks) | 05 Import Data | always |
| `reference_features.csv` | `feature_model`: every taxon of the table before selection | 08 Normalize Abundances | always |
| `normalization.json` | `normalization`, `pseudocount`, `relative_to`, `tax_level`, `n_features`, `n_samples` | 08 | always |
| `calibration.json` | the Platt correction: `intercept`, `slope`, `cut`, `raw_threshold`, `model`, `positive_class`, `fitted_on`, `n` | 14 Benchmark | binary target and `preprocessing.calibration: platt`, the default (the three demo configs set `none`) |

To apply the correction: calibrated p = plogis(`intercept` + `slope` × qlogis(p)); the
sample is positive when the calibrated p is at least `cut` (the positive class's training
frequency under the default decision rule, 0.5 otherwise).

### metrics/: the benchmark

**Table 6.** The out-of-fold scores of each learner.

| file | holds | written by | written when |
|---|---|---|---|
| `benchmark_metrics.csv` | the headline: per learner, the mean of each score over the outer folds; picks the best learner (balanced accuracy, then the lower log-loss on a tie). `stand_in_folds`: outer folds in which the stand-in answered for the test part (0 = never; `NA` = a fold has no record) | 17 Save Metrics | always |
| `benchmark_metrics_spread.csv` | per learner and score: `mean`, `sd` (across the outer folds), `n_folds` | 14 Benchmark | always |
| `oof_metrics.csv` | per learner: `n` (out-of-fold predictions) and the same scores, computed once on all folds' predictions pooled | 14 | always |
| `fold_metrics.csv` | per learner and outer fold: scores, `n_test`, `class_counts`, `stand_in` | 14 | always |
| `lodo_metrics.csv` | the same rows labelled with the held-out group(s) | 14 | `dataset.group` is set; a rerun without it removes the file |
| `oof_predictions.csv` | every tested sample's out-of-fold prediction by every learner (Table 10) | 14 | always |
| `per_class_recall_oof.csv` | recall per class and learner, and what each class is confused with (Table 17) | 14 | always |
| `predictions.csv` | the best learner's out-of-fold predictions, one row per sample (Table 10) | 14 | always |
| `final_features.csv` | `method`, `feature`: the taxa each final model saw after its preprocessing (model column names) | 14 | at least one final model has a list |
| `selected_features.csv` | `feature`: the taxa feature selection kept for the final models | 11 Feature Selection | `preprocessing.selecting: true` |
| `feature_selection_stability.csv` | `scope`, `jaccard`: overlap of the taxa sets the ensemble selected (1 = always the same) | 11 | selection ran on 10 or fewer training samples (ensemble mode) |
| `stand_in_log.csv` | every answer of the stand-in: `method`, `where`, `answered`, `cause` | 14, 15, 18, 19 | always; a header line only when it never answered |
| `timings.csv` | `stage`, `method`, `seconds`, `started`, `finished`, `minutes`: the final models, every outer fold and the outer loop as a whole | 14 | always |

In `fold_metrics.csv` and `lodo_metrics.csv`, `iteration` is mlr3's fold number, not the
group; `class_counts` reads like `Diseased=8; Healthy=8`; `heldout_group` (grouped runs)
is `heldout_dataset` in `lodo_metrics.csv`; `task_id` is always `backend`;
`resampling_id` is mlr3's scheme (`loo` under `lodo`). Score columns have spaces
(`balanced accuracy`, `pr auc`): read them with `read.csv(check.names = FALSE)` or readr.

`stand_in` is `none`, `all samples`, `samples without probabilities` (some or all
samples came back without probabilities) or `not recorded` (predictions saved without a
record). `where` in `stand_in_log.csv` is `tuning`, `final model`,
`outer fold <n>, test part`, `outer fold <n>, tuning` (nested runs), `test set`,
`external test set` or `importance`. A rerun with `learner_fallback: false` into a folder
once run with it on still lists the answers in the tuning and fold predictions it reuses.

### metrics/: test sets

**Table 7.** Scores on the internal and the external test set.

| file | holds | written by | written when |
|---|---|---|---|
| `test_metrics.csv` | scores of every learner's final model on the internal test set | 17 Save Metrics | `evaluation.test_split` > 0 |
| `test_predictions.csv`, `test_metrics_by_group.csv`, `per_class_recall_test.csv` | predictions, scores per group, recall per class on that set | 15 Prediction | the same |
| `external_predictions.csv` | probabilities and quality columns for every external sample (Table 10) | 18 External Test Set | `input.test_*` set |
| `external_test_metrics.csv`, `_by_group.csv` | scores on the scoreable external samples, overall and per `input.test_group` | 18 | two or more scoreable samples; `_by_group` with `test_group` |
| `external_test_metrics_ci.csv` | bootstrap 95 % interval per score: `estimate`, `ci_low`, `ci_high`, `n_boot_valid` (resamples in which the score was defined) | 18 | as `external_test_metrics.csv` |
| `per_class_recall_external.csv` | recall per class on the external samples | 18 | one or more scoreable samples |
| `external_calibration.csv` | balanced accuracy at the raw and at the calibrated cut | 18 | binary target with Platt scaling |

The internal test set's intervals are the `ci_low` and `ci_high` columns of
`performance_metrics_long.csv` and `test_metrics_ci` in `performance_metrics.rds`. A
rerun that reaches step 18 removes the external files and writes them again; files it
does not write this time are gone.

### metrics/: combined tables

**Table 8.** The tables step 17 Save Metrics joins for the report and the wrapper.

| file | holds | written when |
|---|---|---|
| `performance_metrics_long.csv` | one row per learner, data split and score (Table 9); the file the wrapper stacks | always |
| `performance_metrics_wide.csv` | the same, one column per score | always |
| `performance_metrics.rds` | six tables: `benchmark_metrics`, `benchmark_spread`, `test_metrics`, `test_metrics_ci`, `performance_metrics_wide`, `performance_metrics_long` | always (`test_*` empty without an internal test set) |

**Table 9.** The columns of `performance_metrics_long.csv`; the pooled scores of
`oof_metrics.csv` are not in it.

| column | meaning |
|---|---|
| `tax_level` | the level's label: ASV, SGB or the rank |
| `tax_level_key` | the level as in file names |
| `data_split` | `train_benchmark` = mean over the outer folds; `test_prediction` = internal test set |
| `target` | the name of the predicted column, not a class |
| `n_samples` | training samples |
| `n_features` | taxa the final models use, after selection (amplicon demo: 100) |
| `method`, `learner_id` | the learner's display name (Random Forest) and its value in `methods.pick` (`ranger`) |
| `metric`, `value` | the score and its value |
| `sd` | standard deviation across the outer folds, benchmark rows only |
| `ci_low`, `ci_high` | bootstrap 95 % interval, internal-test rows only |

### Per-sample prediction files

**Table 10.** The four per-sample prediction files name their columns differently; this
table is for scripts that read them.

| file | one row per | probabilities | right or wrong | other columns |
|---|---|---|---|---|
| `oof_predictions.csv`, `test_predictions.csv` | sample × learner (repeated designs: once per repeat; under `subsampling`, only samples some outer fold tested) | `prob.<class>` | `match` | `method`, `row_id`, `Sample`, `group`, `truth`, `response` |
| `predictions.csv` | training sample, best learner only; probabilities averaged over the folds that tested it, a tie between fold labels decided by that mean | `prob_positive` (binary); none on more classes (`mean_response` instead) | `correct` | `row_ids`, `truth`, `fold_response`, `response`, `Sample` |
| `external_predictions.csv` | external sample × learner; a sample with no reads in the reference taxa once, with an empty `method` | `prob_<class>`; with Platt, `prob_<positive>_calibrated` and `response_calibrated` for the best learner | none: compare `label` with `response`; `scoreable` marks the rows that count | quality columns `reads_at_rank`, `reads_in_reference`, `pct_reads_in_reference`, `below_training_min_depth` |

### metrics/: feature importance

**Table 11.** The importance files of step 19 Feature Importance.

| file | holds | written when |
|---|---|---|
| `shap_values.csv` | one row per explained sample × taxon × class: `phi` (the SHAP value), `phi.var` (variance of the sampled contributions `phi` averages), `feature.value`, `raw_count`, `proportion`, `value_model` (the value the model saw), `sample_id`, `row_id`, `Sample` | `importance.method: shap`, or `perm` on an `mlp` or `tabpfn` best learner |
| `shap_importance.csv` | the global ranking: `mean_abs_phi`, the mean absolute SHAP value per taxon | the same |
| `shap_class_contributions.csv` | one row per taxon × class: `mean_phi`, `mean_abs_phi`, `direction_rho` (Spearman correlation between `value_model` and the SHAP value; `NA` when either does not vary, or the taxon has no reads in any explained sample), `direction` (`more of it: higher P(class)`, `more of it: lower P(class)`, or `no variation` when `direction_rho` is `NA`) | the same |
| `permutation_importance.csv` | permutation importance per taxon | `importance.method: perm` and the best learner is not `mlp` or `tabpfn` |

How to read `mean_abs_phi` and `direction`:
[The per-class figure](../workflow/importance.md#the-per-class-figure). A rerun that
reaches step 19 removes these files and writes them again; `<learner>_shap_values.rds`
is read back when it still fits (Table 13).

### figures/

**Table 12.** Print copies in `figures/`: each a PNG (300 dpi; 10 × 6.5 in, except
`importance_by_class`, 11 in wide and taller with more classes) and, when the R package
svglite is installed (it is in the image), an SVG.

| file stem | report section | written when | shows |
|---|---|---|---|
| `per_group_balanced_accuracy` | 14 Benchmark | `dataset.group` is set; a rerun without it removes the figure | balanced accuracy per held-out group, or per outer fold under grouped `cv`; one panel per learner |
| `out_of_fold_by_class` | 14 Benchmark | always | share predicted right and wrong per true class and learner |
| `calibration_curve` | 14 Benchmark | binary target | binned out-of-fold P(positive) of the best learner against the observed share |
| `internal_test_by_class` | 15 Prediction | `evaluation.test_split` > 0 | as `out_of_fold_by_class`, on the internal test set |
| `importance_shap` or `importance_perm` | 19 Feature Importance | `importance.method` not `none` | mean \|SHAP\| per taxon, or the permutation importance; at most the 30 strongest taxa (the CSV keeps all) |
| `importance_by_class` | 19 Feature Importance | SHAP ran | the strongest taxa, coloured by direction: 10 for the positive class on a binary target, 5 per class (one panel each) otherwise |

The other report figures (PCA, t-SNE, class distribution, the per-fold boxplot, score
bars, ROC, the external-set figures) exist only as `report_parts/<step>/fig_NN.png`, in
the order a step draws them
([Run it step by step](../getting-started/interactive.md) lists them).

### report_parts/

One folder per step (for example `report_parts/14_benchmark/`), saved by the step runner
for the report:

- `output.txt`: the step's log: printed text, `[figure NN]` where a figure was drawn,
  R's messages (`Message: …`) and warnings (`Warning: …`), and any error (`Error: …`).
- `output.rds`: the text and figure list the report reads.
- `fig_01.png`, `fig_02.png`, …: the step's figures, 300 dpi.

A rerun replaces the folder once step 03 has run. A run by hand saves nothing here.

## What a rerun reuses

A rerun into the same run folder (same date, id, version, target and level) reuses what
the earlier run saved, after checking that it was made from the same data and design;
change `dataset.version` for a fresh folder.
Before any level runs, the wrapper also stops when another run holds the run folder
(`<run folder>.lock`), or when an earlier run left files in `output.dir` that your user
cannot change.

**Table 13.** What a rerun into the same run folder does with each saved file, and what
it checks first.

| saved file | a rerun … | checked first; a mismatch stops the run | to compute it again |
|---|---|---|---|
| `input_record.csv` (step 03) | compares this run's record with the saved one, when the folder holds saved models or `outer_fold_*/` folders | the md5 of the training files; `dataset.group`, `execution.seed`, `evaluation.test_split`; in `preprocessing`: `min_samples_per_class`, `samples_to_keep`, `feat_to_keep`, `normalization`, `pseudocount`, `relative_to`, `filtering`, `selecting`, `smote`, `smote_imbalance_threshold`. Step 03 names each difference and changes nothing | a new run folder, or delete the saved models and the `outer_fold_*/` folders |
| `<learner>_tuned_instance.rds` (step 13; nested runs also in `outer_fold_NN/`) | reuses the tuning: no new search. A learner stopped during its search left no archive and is tuned again | the inner folds the settings give now (scheme, count, repeats, grouping): step 09, again in steps 13 and 14; the data of the tuning (samples, class labels, groups, taxon values) and the class order (`dataset.positive_class`): steps 13 and 14 | delete it with the model and the `outer_fold_*/` folders, or a new run folder |
| `<learner>_tuned_learner.rds` (step 13) | reuses the model when its tuning finished; otherwise, or when the model is missing, refits the chosen setting from the archive, with no new search | TabPFN, step 13: a model saved by 1.6.0 or earlier, or unreadable, is refitted (no stop). Other learners: step 14 stops if it cannot read the file | delete it: step 13 refits it from the saved tuning |
| `outer_fold_NN/predictions_<learner>.rds`, with the fold's `stand_in.csv` and `design.csv` (step 14) | skips the fold when every picked learner's predictions are there (log: `predictions found on disk, fold skipped`); after a learner is added, every fold is computed again, the earlier learners refitted from their saved models with the same numbers; a nested fold cut off halfway refits the finished learners from their saved models | the same held-out samples; the same `evaluation.nested`; the data fingerprint and class order in `design.csv` (a fold without them stops); nested: the same inner folds. A fold without a stand-in record gives a warning and `not recorded` | delete the fold's folder; a new run folder when samples moved between folds |
| `<learner>_shap_values.rds` (step 19) | reads the values back | the model, the explained samples, the SHAP settings, the seed and the package versions; a training probability that differs by more than 1e-6. A change recomputes them, with a note (no stop) | nothing to do |
| `timings.csv` (run folder and folds) | rewrites it with the learners fitted now; leaves it as it is when it fits none | - | - |
| `stand_in.csv` (run folder) | starts it afresh in step 13 | - | - |
| `report_parts/` | never reuses it: removed and written again once step 03 has run | - | - |
| cFMD `manifest.rds` and downloads under `input.cfmd.cache_dir/<release>/` (step 03) | reuses each download whose hash matches the release; asks GitHub first, falls back to the manifest when it cannot be reached; rebuilds an unreadable manifest from GitHub | the release's file hashes; a damaged file is downloaded again, with a note | nothing to do |
| `<file>.partial-<id>` | never reads it | - | delete it |

Every file a rerun reads back is written under a temporary name and renamed once
complete, so a run stopped during a write leaves the earlier file or none.

Settings outside these checks are not compared, and the saved results are reused:
`methods.*`, `importance.*`, `input.test_*`, `output.*`, `visualization.*`, the TabPFN
runtime and the thread counts, `calibration`, `prior_correction`, `fast_tuning`,
`tuning_selection`, `term_min` and `learner_fallback`. Change `dataset.version` whenever
you change one of them. A run folder made by TabFlux 1.6.0 or earlier cannot be resumed:
its saved folds have no record of their data, and the rerun stops. The stop messages:
[Caching and reruns](../troubleshooting.md#caching-and-reruns).

## The multi-level folder

How the wrapper builds it: [How a run flows](../workflow/structure.md#how-a-run-flows).

**Table 14.** The files of `<date>_<id>_<version>_multi_tax_results/`; the manifest's
paths are relative to this folder.

| file | holds |
|---|---|
| `performance_metrics_all_tax_levels.csv` / `.rds` | every level's `performance_metrics_long.csv` stacked |
| `fold_metrics_all_tax_levels.csv` | every level's fold rows stacked, `tax_level` and `tax_level_key` in front, `stand_in` included |
| `lodo_metrics_all_tax_levels.csv` / `.png` / `.svg` | with `dataset.group` only: the per-group rows stacked, and the per-group figure (its subtitle says whether the estimates are nested) |
| `lodo_metrics_all_tax_levels_wide.csv` | with `dataset.group` only: `method`, `metric`, `heldout_dataset`, `n_test`, then one column per level in config order. One block per learner and score (balanced accuracy, and AUC on binary targets): a row per outer fold and a `mean` row, the plain mean of the rows |
| `multi_tax_run_manifest.csv` | `tax_level`, `tax_level_key`, and each level's metrics, run folder and report: `../<run folder>/metrics/performance_metrics_long.csv`, `../<run folder>`, `../tabflux_<version>_<level>.html` |

In the wide table a row joins the levels only where their folds held out the same
groups. A fold that held out several groups is labelled `fold <i> (<k> groups)` (the
long CSV keeps the full list); a group held out alone in more than one fold is
`<group> (fold <i>)`; `[<level>]` after a label marks a fold that only the levels named
drew.

Every wrapper run with the same date, id and version writes into this folder: it
replaces an earlier run's tables after its last level, with a note at the start, and a
stopped wrapper leaves it empty or with the earlier tables. Runs with different targets
need their own `dataset.version` to keep both.

## The outcome file

`logs/run_outcome.tsv` in `output.dir` says how each run ended: when, whether it finished
and, if not, at which step. Read it after a night's run, or let a script read it. The
wrapper adds one row when a run ends and never changes the earlier rows; the last row is
the latest run.

**Table 15.** The columns of `run_outcome.tsv`, tab-separated text with one header line.

| column | holds |
|---|---|
| `finished` | when the run ended, for example `2026-12-29T21:14:05`: local time; in the container UTC, or the zone given with `docker run -e TZ=Europe/Vienna` |
| `outcome` | `success`: every level, its report and the multi-level tables are done; `failure`: an error ended the run; `stopped`: Ctrl+C, or a plain `kill` of the step runner or of Quarto |
| `failed_jobs` | the step that failed or was cut short and its level, for example `13_train_models (level=species)`. Three names are not steps: `step_runner (level=…)`, the step runner ended before step 01; `report (level=…)`, the steps ran but the report was not built; `cross_level_tables`, the levels ran but the multi-level tables were not written. `-` after a success |
| `job_logs` | that step's log, `<run folder>/report_parts/<step>/output.txt`, as a path from the folder the run was started in (in the container from `/work`: `out/…`), or in full when it lies elsewhere. `-` when there is none: the step runner was killed, or the step failed before step 03 had made the run folder; the reason is then on the console only |
| `snakemake_log` | always `-`; the column is there for Snakemake workflows that write the same table |

No row is added when the wrapper stops before the first level (a wrong path, an
`output.dir` it cannot write to, another run's lock), by a check (`--check`), or when the
wrapper itself is killed (`docker stop`, `docker kill`, `kill`, a closed terminal). Runs
with the same `output.dir` share the file, and a row does not name its run: give each run
its own `output.dir` if a script reads the file. A file that cannot be written gives a note
on the console; the run goes on.

## Metrics

<figure markdown="span">
  ![Flow diagram: the saved fold predictions split into two routes. Route A scores each outer fold and averages; route B pools all folds' predictions and scores them once. Each route ends in the metrics files named in the caption; step 17 and the wrapper combine route A's tables.](../assets/diagrams/output-metric-tables.svg){ width="720" loading=lazy }
  <figcaption>Figure 1. Where the score tables come from. Route A (left) scores each
  outer fold (<code>fold_metrics.csv</code>; <code>lodo_metrics.csv</code> if grouped)
  and averages per learner (<code>benchmark_metrics.csv</code>, spread in
  <code>benchmark_metrics_spread.csv</code>). Route B (right) pools the folds'
  predictions (<code>oof_predictions.csv</code>) and scores them once
  (<code>oof_metrics.csv</code>, <code>per_class_recall_oof.csv</code>);
  <code>predictions.csv</code> gives <code>calibration.json</code> (binary target,
  <code>calibration: platt</code>). Dashed boxes: files
  only some runs write. Bottom: step 17 and the wrapper combine route A and the internal
  test set only. Drawn from steps 14 and 17, TabFlux 1.7.0. The routes agree on balanced
  accuracy for certain only when every fold holds the same number of samples of each
  class (<a href="#reading-the-per-class-table">Reading the per-class table</a>).</figcaption>
</figure>

**Table 16.** The scores, as named in the CSV files: nine on binary targets, three
(accuracy, balanced accuracy, log-loss) on more classes, plus fairness gaps with
`dataset.pta` on a binary target.

| column | what it measures | range and reference values | targets |
|---|---|---|---|
| `accuracy` | share of samples labelled correctly | 0–1, higher is better; always naming the largest class scores that class's share | all |
| `balanced accuracy` | mean of the per-class recalls ([What gets reported](../workflow/evaluation.md#what-gets-reported)) | 0–1, higher is better; chance = 1 / number of classes (0.500 for two) | all |
| `logloss` | mean of -ln(probability given to the true class) | 0 = certain and right, lower is better; equal probabilities give ln(number of classes), 0.693 for two | all |
| `precision`, `recall`, `specificity`, `f1` | share of predicted positives that are positive; share of positives found; share of negatives found; harmonic mean of precision and recall | 0–1, higher is better | binary |
| `auc` | chance that a random positive sample gets a higher P(positive) than a random negative one ([Fawcett 2006](https://doi.org/10.1016/j.patrec.2005.10.010)) | 0.5 = random ranking, 1 = perfect | binary |
| `pr auc` | area under the precision-recall curve | a random ranking scores about the share of positives ([Saito and Rehmsmeier 2015](https://doi.org/10.1371/journal.pone.0118432)), 0.500 in the amplicon demo | binary |
| `fairness fpr gap`, `fairness tpr gap`, `fairness balanced accuracy gap` | false-positive rate, true-positive rate, balanced accuracy: highest minus lowest `dataset.pta` group | 0 = equal, lower is better; `NA` with fewer than two groups | binary with `dataset.pta` |

The binary scores other than accuracy, balanced accuracy and log-loss refer to the
positive class (`dataset.positive_class`, [Configuration](configuration.md#dataset)).
Fairness gaps are in `benchmark_metrics.csv` and `oof_metrics.csv`, computed once per
learner on the pooled out-of-fold predictions (so without SD), and in
`test_metrics.csv`; not per fold, not on the external test set. A `dataset.pta` group
counts only with at least 5 distinct samples of the class involved; step 14 notes the
groups left out. No shipped configuration sets `dataset.pta`.

The metric tables do not say whether the estimate is nested: the report's Define Task
section prints the design (`Evaluation design: …`), and each `outer_fold_NN/design.csv`
records it. Fold scores carry a standard deviation, test sets a bootstrap 95 % interval
([What gets reported](../workflow/evaluation.md#what-gets-reported)).

## Reading the per-class table

`per_class_recall_oof.csv` splits balanced accuracy into the per-class recalls
(`per_class_recall_test.csv` and `per_class_recall_external.csv`: the test sets).

**Table 17.** `metrics/per_class_recall_oof.csv` of the amplicon demo (PRJNA562911,
genus), TabFlux 1.7.0.

| class | n | TabPFN | Random Forest | confused_with |
|---|---:|---:|---:|---|
| Diseased | 72 | 0.806 | 0.819 | Healthy |
| Healthy | 72 | 0.792 | 0.778 | Diseased |
| mean (pooled balanced accuracy) | 144 | 0.799 | 0.799 | confusions shown for TabPFN |

Columns: `n` is the class's samples in the pooled out-of-fold set. Each learner column
holds the recall (share of the class's samples predicted as that class, 0–1).
`confused_with` gives up to two classes the reference learner put them in, most frequent
first; the reference learner has the highest mean recall, the first learner column on a
tie (here both have 0.799). Rows run from the reference learner's best class to its
worst; the last row is the mean of the recalls, with `n` = all samples.

The mean row is the pooled balanced accuracy of `oof_metrics.csv`, not the fold mean of
`benchmark_metrics.csv`. The two agree for certain only when every fold holds the same
number of samples of each class; when and why they differ:
[What gets reported](../workflow/evaluation.md#what-gets-reported).

A recall of 0.000 does not mean the model never emits that class: check
`oof_predictions.csv` before describing a class as unused.

## Reusing a saved model

The simplest way to score new samples is an external test set (`input.test_*`,
[The external test set](../getting-started/your-data.md#the-external-test-set)): step 18
aligns and normalises them as below, predicts them with the final models, and applies the
decision rule and Platt scaling. To use a saved model directly, in R:

```r
library(mlr3)
library(mlr3pipelines)
library(mlr3learners)
library(mlr3fselect)      # the saved model's task needs it
# library(mlr3fairness)   # only for a run with dataset.pta
learner <- readRDS("<run folder>/ranger_tuned_learner.rds")
pred <- learner$predict_newdata(new_table)
pred$prob
```

- **Columns.** Rename the taxa with `feature_name_map.csv` (`feature_original` to
  `feature_model`), add every missing taxon of `reference_features.csv` as 0 reads, and
  normalise over all reference taxa with the settings in `normalization.json`
  ([Depth normalisation](../workflow/data-preparation.md#depth-normalisation)). Extra
  columns are ignored.
- **Labels.** `predict_newdata()` gives the largest-probability label; TabFlux's tables
  use the default decision rule (`evaluation.prior_correction: true`,
  [Which category is predicted](../workflow/evaluation.md#which-category-is-predicted)).
  Platt scaling for the best learner: Table 5.
- **Learners.** `mlp` is saved packed: call `learner$unmarshal()` first. A saved TabPFN
  holds no fitted model and must be refitted on the training samples, as step 15 does.
  Run it in the image for the same package versions.

## References

1. Fawcett T (2006). An introduction to ROC analysis. *Pattern Recognition Letters*
   27(8):861–874. <https://doi.org/10.1016/j.patrec.2005.10.010>
2. Saito T, Rehmsmeier M (2015). The precision-recall plot is more informative than the
   ROC plot when evaluating binary classifiers on imbalanced datasets. *PLOS ONE*
   10(3):e0118432. <https://doi.org/10.1371/journal.pone.0118432>
