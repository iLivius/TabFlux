# The result tables of a TabFlux run

All tables are comma-separated text with one header line, except `logs/run_outcome.tsv` (tabs). "Out-of-fold" means: predicted by a model that had not seen the sample. `docs/reference/output.md` describes every file; its table numbers are given here.

Some column names hold a space (`balanced accuracy`, `pr auc`): in R, read the files with `read.csv(<file>, check.names = FALSE)`.

## In `<run folder>/metrics/`

| File | One row per | Columns that matter | Exists when |
|---|---|---|---|
| `stand_in_log.csv` | answer of the stand-in | `method`, `where`, `answered`, `cause` | always; only a header line = never |
| `benchmark_metrics.csv` | learner | `method`, `learner_id`, the scores, `stand_in_folds` (0 = the stand-in never answered for a test part, `NA` = not recorded) | always |
| `benchmark_metrics_spread.csv` | learner and score | `method`, `metric`, `mean`, `sd`, `n_folds` | always |
| `oof_metrics.csv` | learner | `n` (predictions pooled) and the scores | always |
| `fold_metrics.csv` | learner and outer fold | `iteration`, `n_test`, `class_counts`, `stand_in`, `heldout_group` (grouped runs), the scores | always |
| `lodo_metrics.csv` | learner and left-out group | `heldout_dataset`, then as above. With `outer: cv` a row is a fold of several groups, joined by `;` | `dataset.group` is set |
| `per_class_recall_oof.csv` | class; the last row is the mean | `class`, `n`, one recall column per learner, `confused_with` | always |
| `test_metrics.csv` | learner | the scores of the final models on the internal test set | `evaluation.test_split` above 0 |
| `external_test_metrics.csv`, `external_test_metrics_ci.csv` | learner; learner and score | the scores; `estimate`, `ci_low`, `ci_high` | an external test set with two or more samples of a known class |
| `selected_features.csv`, `final_features.csv` | taxon; learner and taxon | `feature`; `method`, `feature` | `preprocessing.selecting: true`; almost always |
| `shap_class_contributions.csv` | taxon and class | `mean_abs_phi` (how strongly), `direction`, `direction_rho` | SHAP ran |
| `shap_importance.csv` | taxon | `mean_abs_phi`, the ranking over all classes | SHAP ran |
| `permutation_importance.csv` | taxon | `feature`, `importance` (how much the error rises without the taxon's information) | `importance.method: perm`, and the best learner is not `mlp` or `tabpfn` |
| `performance_metrics_long.csv` | learner, data split and score | `data_split` (`train_benchmark` = mean over the folds, `test_prediction` = internal test set), `metric`, `value`, `sd`, `ci_low`, `ci_high`, `n_samples`, `n_features` | always |
| `timings.csv` | stage and learner | `stage`, `method`, `minutes` | always |

One row per sample, so never printed: `oof_predictions.csv`, `predictions.csv`, `test_predictions.csv`, `external_predictions.csv`, `shap_values.csv`.

## Across levels, in `<date>_<id>_<version>_multi_tax_results/`

| File | Holds |
|---|---|
| `performance_metrics_all_tax_levels.csv` | `performance_metrics_long.csv` of every level; `tax_level` and `tax_level_key` name the level |
| `fold_metrics_all_tax_levels.csv` | the fold rows of every level |
| `lodo_metrics_all_tax_levels_wide.csv` | with a grouping column: `method`, `metric`, `heldout_dataset`, `n_test`, then one column per level, and a `mean` row per learner and score |
| `multi_tax_run_manifest.csv` | the run folder and the report of each level |

## The scores

| Column | What it measures | Read it against |
|---|---|---|
| `balanced accuracy` | mean of the recalls of all classes; picks the best learner | chance: 1 / number of classes |
| `accuracy` | share of samples predicted right | the share of the largest class |
| `logloss` | error of the predicted probabilities, lower is better; decides between learners of equal balanced accuracy | ln(number of classes), 0.693 for two |
| `auc` | two classes only: how well the positive samples rank above the others | 0.5 = random |
| `pr auc` | two classes only: area under the precision-recall curve | the share of positive samples |
| `precision`, `recall`, `specificity`, `f1` | two classes only, for the positive class (`dataset.positive_class`; empty = the smaller class) | - |
| `fairness … gap` | with `dataset.pta`: largest minus smallest value over its groups, lower is better | 0 |

## Easy to get wrong

- **Two balanced accuracies.** `benchmark_metrics.csv` averages the folds; `oof_metrics.csv` and the last row of `per_class_recall_oof.csv` pool all samples. They differ when folds differ in size or lack a class. Say which one you report.
- **The learners' names.** `method` is the display name (`Random Forest`) in the score tables and the config's name (`ranger`) in `final_features.csv`, `stand_in_log.csv` and `timings.csv`. Link tables by `learner_id` where it exists.
- **`iteration`** is the number of a fold, not a group. The group stands in `heldout_group` or `heldout_dataset`.
- **`resampling_id`** reads `loo` under `evaluation.outer: lodo`: each group is left out once.
- **The best learner** is the one with the highest mean balanced accuracy, on a tie the one with the lower log-loss. Only its final model is explained by SHAP, also when another learner is as good.
- **Taxon names.** The models use names that R accepts as column names (`X1959.1` for `1959-1`). `feature_name_map.csv` in the run folder links `feature_model` to `feature_original`.
- **The direction of a taxon** (`more of it: higher P(class)`) is about the model's probability for that class, not about the taxon's abundance in the class.
- **Selected taxa** are those of the final models. Each outer fold made its own selection (`outer_fold_NN/selected_features.csv`), and a dropped taxon can still carry signal.
- **A recall of 0** does not mean that the model never predicts the class.

Sources: `docs/reference/output.md` (Tables 1, 6 to 11, 14, 16, 17), `docs/workflow/evaluation.md` (What gets reported), `docs/workflow/importance.md` (What the values do not say), `docs/cfmd/results.md`.
