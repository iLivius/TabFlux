# Output files

Each run writes one self-describing run folder (step 03, Set Parameters, creates it),
`<date>_<id>_<version>_target_<target>_tax_<level>_saved_learners/`, in the project
root or under `output.dir`. If you open only two things: the HTML report, and
`metrics/lodo_metrics.csv` (or `external_test_metrics.csv` when a test set is
configured). The "written by" column names the report section; the step file of the
same name in `scripts/steps/` writes the file (Benchmark: `14_benchmark.R`; all 19 are
listed under [The 19 steps](../workflow/structure.md#the-19-steps)).

## The report

`tabflux_<version>_<level>.html`, the self-contained report with every figure and
table. The wrapper writes it next to the run folder, in `output.dir` (the project root
when empty), not inside it. It is made in two parts, for each level: the step runner
(`scripts/tabflux_run_level.R`, started by the wrapper) runs the 19 steps and saves what
each printed and drew in the run folder, under `report_parts/`; once every step has
run, Quarto lays those files out as the report, computing nothing. To build it again
from a finished run folder without computing, see
[Rebuild the report](../getting-started/interactive.md#rebuild-the-report).

## The run folder

| file | what it holds | written by |
|---|---|---|
| `<method>_tuned_learner.rds`, `<method>_tuned_instance.rds` | the final tuned learner and its tuning archive; reused by a rerun into the same run folder, which stops instead when the archive's inner folds differ from those the settings now give ([The inner loop](../workflow/evaluation.md#4-the-inner-loop)) | Train models |
| `<method>_shap_values.rds` | the raw Shapley values of the explained model, with what they depend on (training samples, explained samples, SHAP settings, seed, the model's settings, R package versions and probabilities); a rerun reads them back when all of it is unchanged | Feature Importance |
| `timings.csv` | wall clock per learner for the final models; a resumed run that fits some of them rewrites it with only those | Train models |
| `stand_in.csv` | the answers of the majority-class stand-in (`preprocessing.learner_fallback`) for the results kept in the run folder: tuning, final models, test sets, feature importance. Started afresh by every run; gathered into `metrics/stand_in_log.csv` | Train models, Benchmark, Prediction, External Test Set, Feature Importance |
| `outer_fold_NN/` | one folder per outer fold: that fold's `predictions_<method>.rds`, its `design.csv` (the design they were made with: `evaluation.nested`, `true` or `false`), its `stand_in.csv` (the record of the majority-class stand-in: one row per method for its test part, `none` when the stand-in did not answer, and, in a nested run, its answers during the fold's tuning) and, in a nested run, its `selected_features.csv` (when feature selection is on), `<method>_tuned_*.rds` and `timings.csv`. It is the resume cache: a rerun skips every fold whose predictions are there and reads their record back from `stand_in.csv` (in a nested fold cut off halfway, it refits the learners that had finished from their saved models), and stops with a message if a fold's saved predictions or tuning were made for other samples than the fold uses now, if they were made with the other `evaluation.nested` setting, or if a nested fold's saved tuning used other inner folds than the settings now give (then use a new run folder: change `dataset.version`) | Benchmark |
| `feature_name_map.csv` | original taxon name → model-safe column name, and the label the figures show (`feature_label`: the original name; at ASV level the ID plus the last two named ranks of its taxonomy) | Import Data |
| `normalization.json`, `reference_features.csv` | the normalisation settings and the full pre-selection feature space, for aligning new data | Normalize Abundances |
| `calibration.json` | the Platt correction fitted on the out-of-fold probabilities, for rescaling probabilities on new data; written whenever `calibration: platt` is set on a binary target, external test set or not | Benchmark |
| `metrics/selected_features.csv` | the taxa kept by feature selection | Feature Selection |
| `metrics/benchmark_metrics.csv` | fold-averaged metrics per method, and `stand_in_folds`: in how many outer folds the majority-class stand-in answered for the method (0 when it never did, always so in a run folder never run with `preprocessing.learner_fallback: true`; above 0, the method's scores are partly the stand-in's; `NA` when a fold has no record) | Save Metrics |
| `metrics/benchmark_metrics_spread.csv` | mean and standard deviation of every metric across the outer folds | Benchmark |
| `metrics/fold_metrics.csv` | one row per method × fold, with the test-set class counts and `stand_in`: whether the majority-class stand-in answered for the fold's test part (`none`; `all samples`; `samples without probabilities`, for the samples the learner returned without probabilities, some or all; or `not recorded` for predictions saved without a record) | Benchmark |
| `metrics/lodo_metrics.csv` | the fold rows labelled with the held-out group (grouped designs) | Benchmark |
| `metrics/oof_predictions.csv` | every sample's out-of-fold prediction by every method: name, group, truth, response, probabilities, right or wrong | Benchmark |
| `metrics/per_class_recall_oof.csv` | per-class recall, one column per method, with what each class is mistaken for; the last row is the mean, which is balanced accuracy | Benchmark |
| `metrics/predictions.csv` | the out-of-fold prediction of the best method only | Benchmark |
| `metrics/stand_in_log.csv` | every answer of the majority-class stand-in in the run (`preprocessing.learner_fallback`), one row per learner and result: `method`, `where` (`tuning`, `final model`, `outer fold <n>, test part`, `outer fold <n>, tuning` in nested runs, `test set`, `external test set`, `importance`), `answered` (what it answered for: fits, samples or predictions) and `cause` (why: the learner's error, or that it returned samples without probabilities). Header only when it never answered, as in every run folder never run with `learner_fallback: true`; a rerun with it off into a folder once run with it on still lists the answers in the tuning and fold predictions it reuses | Benchmark, Prediction, External Test Set, Feature Importance |
| `metrics/timings.csv` | wall clock per learner for the final models and for every outer fold, gathered from the `timings.csv` files above (a resumed run rewrites each with only the learners it fitted, also in a nested outer fold), plus the outer loop as a whole, in seconds and minutes | Benchmark |
| `metrics/test_metrics.csv` | scores on the internal test set (`evaluation.test_split > 0`) | Save Metrics |
| `metrics/test_predictions.csv`, `test_metrics_by_group.csv` | predictions and per-group scores on the internal test set | Prediction |
| `metrics/per_class_recall_test.csv`, `per_class_recall_external.csv` | the same per-class table for the internal and external test sets | Prediction, External Test Set |
| `metrics/performance_metrics_wide.csv`, `_long.csv`, `.rds` | training and test scores stamped with level, target and counts; the long file is what the wrapper stacks; the `.rds` bundles every table, intervals included | Save Metrics |
| `metrics/external_predictions.csv` | probabilities and quality control for every external sample | External Test Set |
| `metrics/external_test_metrics.csv`, `_by_group.csv`, `_ci.csv` | scores on the labelled external samples, overall, per group, with bootstrap intervals | External Test Set |
| `metrics/external_calibration.csv` | balanced accuracy on the external samples at the raw and at the calibrated threshold | External Test Set |
| `metrics/shap_values.csv` | one row per explained sample × taxon × class: the SHAP value (`phi`), the raw count, the proportion and `value_model`, the normalised value the model saw | Feature Importance |
| `metrics/shap_importance.csv` | the global ranking: mean absolute SHAP value per taxon | Feature Importance |
| `metrics/shap_class_contributions.csv` | one row per taxon × class: `mean_phi` (signed mean), `mean_abs_phi` (mean absolute value, the strength), `direction_rho` (Spearman correlation between `value_model` and the SHAP value; `NA` when either does not vary) and `direction` (more of the taxon raises or lowers the probability of that class, or no variation) | Feature Importance |
| `metrics/permutation_importance.csv` | permutation importance (`importance.method: perm`); not written when the best model is `mlp` or `tabpfn`, which get the SHAP files above instead | Feature Importance |
| `figures/*.png`, `*.svg` | print-resolution copies of the result figures a run produces: `out_of_fold_by_class`, `internal_test_by_class`, `per_group_balanced_accuracy`, `calibration_curve`, `importance_<method>`, and `importance_by_class`, the most influential taxa per class (mean \|SHAP\|), coloured by direction; 300 dpi PNG for slides, SVG for print | Benchmark, Prediction, Feature Importance |
| `report_parts/<step>/` | one folder per step (e.g. `report_parts/14_benchmark/`) with what the step printed and drew, which the report lays out: `output.txt`, the step's log (printed text, `[figure NN]` where a figure was drawn, messages, warnings and any error; the report shows the text, the figures and the error, not the messages and warnings); `output.rds`, the text and figure list the report reads; `fig_01.png`, `fig_02.png` …, the step's figures (300 dpi). A rerun into the same run folder replaces it all once step 03 has run | every step, saved by the step runner (a run by hand saves nothing here) |

SHAP values are measured against the model's average prediction, so over the explained
samples a taxon's pushes up and down largely cancel: a strong taxon can have a
`mean_phi` near zero. Read `mean_abs_phi` for how much a taxon matters to a class and
`direction` for which way more of it pushes.

## The multi-level folder

The wrapper adds `<date>_<id>_<version>_multi_tax_results/`:

| file | what it holds |
|---|---|
| `performance_metrics_all_tax_levels.csv` / `.rds` | every level's `performance_metrics_long.csv` stacked |
| `fold_metrics_all_tax_levels.csv` | every level's fold rows stacked, the `stand_in` column included |
| `lodo_metrics_all_tax_levels.csv` / `.png` / `.svg` | the per-group rows stacked, and the per-group figure (its subtitle states whether the estimates are nested) |
| `lodo_metrics_all_tax_levels_wide.csv` | the same scores as a group × level table, one block per method for balanced accuracy and AUC, with a mean row |
| `multi_tax_run_manifest.csv` | where each level's metrics, run folder and report are, as paths from this folder: `../<run folder>/metrics/performance_metrics_long.csv`, `../<run folder>`, `../tabflux_<version>_<level>.html` |

## Metrics

Binary targets: accuracy, balanced accuracy, log-loss, precision, recall, specificity,
F1, AUC, PR-AUC. Multi-class targets: accuracy, balanced accuracy, log-loss. Fairness
gaps (false-positive rate, true-positive rate, balanced accuracy per subgroup) are added
when `dataset.pta` is set on a binary task.

Resampling results carry the standard deviation across folds, never a standard error;
test sets carry a bootstrap 95 % interval. The [evaluation design](../workflow/evaluation.md#what-gets-reported)
page says why.

## Reading the per-class table

Balanced accuracy is the **mean of the per-class recalls**, so a single figure hides
which classes a model gets. `per_class_recall_*.csv` takes it apart: one row
per class with its size, one column per method, and the classes the reference method
confuses it with.

On an unbalanced target, plain accuracy and balanced accuracy can pick different
winners; the [cFMD case study](../cfmd/results.md) is a worked example.

A recall of 0.000 does not mean the model withholds the label. It can emit that class
freely and never land it on a sample that carries it. Check `oof_predictions.csv` before
describing a class as unused.

The mean row is computed on the pooled predictions of that set. The benchmark table
averages the per-fold balanced accuracies instead, so the two differ when the folds hold
unequal numbers of samples. Both are correct.

## Reusing a saved model

```r
learner <- readRDS("<run folder>/ranger_tuned_learner.rds")
learner$predict_newdata(new_table)     # columns aligned to reference_features.csv,
                                       # normalised with normalization.json
```

The External Test Set step (`scripts/steps/18_external_test.R`) does exactly this
alignment and normalisation; the simplest way to score new samples is to hand them over
as `input.test_*` files.
