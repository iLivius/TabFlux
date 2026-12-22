# Evaluation design

**What this page covers.** How TabFlux turns the samples into a performance estimate:
the optional test set, the outer folds, nested tuning, the decision rule and the scores
it reports.

**The problem.** A score overstates how a model does on new samples when feature
selection or tuning has seen the test samples ([Ambroise and McLachlan
2002](https://doi.org/10.1073/pnas.102102699)), or when samples from one study, site or
field sit on both sides of a split ([Roberts et al.
2017](https://doi.org/10.1111/ecog.02881)).

**How TabFlux handles it.** With a grouping column set, every outer fold holds out whole
groups. With `nested: true`, the default, feature selection and tuning are repeated
inside each fold on its training part only ([Nested, or not](#3-nested-or-not)). The
amplicon demo holds out one of its nine fields at a time (Figure 1).

<figure markdown="span">
  ![Diagram: nine field boxes; a green panel with selection, tuning and scoring repeated for each held-out field; a violet panel with the final models fitted once on all samples.](../assets/diagrams/nested-grouped-evaluation.svg){ width="720" loading=lazy }
  <figcaption>Figure 1. Nested, grouped evaluation (config_metaflux_demo.yaml: outer
  lodo, nested true, no internal test set). Green, in each of the 9 outer folds: one
  field (16 of the 144 samples) is held out; taxa are selected and the random forest
  tuned on the other 8 fields, with inner folds that each leave out one field (TabPFN,
  with one fixed setting, is fitted once); the refitted models score the held-out field. Right: the estimate, mean
  ± SD over the folds. Dashed: what nested false does instead. Violet: the final models,
  selected and tuned once on all samples. Amplicon demo (PRJNA562911, genus), TabFlux
  1.7.0. Each selection sees other samples: outer fold 1 keeps 12 genera, the final
  model 100.</figcaption>
</figure>

**Table 1.** The settings behind the evaluation design, and where each is explained;
defaults and accepted values are in
[Configuration](../reference/configuration.md#evaluation).

| decision | config keys | explained in |
|---|---|---|
| internal test set | `evaluation.test_split` | [1. Is there a test set?](#1-is-there-a-test-set) |
| samples that stay together | `dataset.group` | [2. How is the training data scored?](#2-how-is-the-training-data-scored); [Grouping and fold size](grouping.md) |
| outer folds | `evaluation.outer`, `outer_folds`, `outer_repeats` | [2. How is the training data scored?](#2-how-is-the-training-data-scored) |
| selection and tuning inside the folds | `evaluation.nested` | [3. Nested, or not](#3-nested-or-not) |
| inner folds | `evaluation.inner`, `inner_folds`, `inner_repeats` | [4. The inner loop](#4-the-inner-loop) |
| decision rule | `evaluation.prior_correction` | [Which category is predicted](#which-category-is-predicted) |
| calibration (binary targets) | `preprocessing.calibration` | [Calibration](#calibration) |

## 1. Is there a test set?

`evaluation.test_split` reserves part of the input *before* feature selection, tuning
and the outer folds see anything. `0` means no test set; any other value must be a
fraction below 0.5, or the run stops at the start (step 03, Set Parameters). Without a
grouping column the draw is stratified by class. With one it reserves **whole groups**
and the fraction counts groups, not samples, so `0.2` can reserve far more or fewer than
a fifth of the samples when groups differ in size.

Step 09 (Define Task) prints the samples reserved (on grouped data also their share in
per cent and the groups). It stops when a draw reserves no sample, leaves fewer than two
groups for training, or reserves every sample of a class, and warns on grouped data when
half the samples or more are reserved. Another `execution.seed` draws other groups
([Troubleshooting: Grouped designs](../troubleshooting.md#grouped-designs)).

The final models score the test set once, as they score an external test set; only an
external set gets the Platt columns ([Calibration](#calibration)) and the per-sample
read check ([The external test
set](../getting-started/your-data.md#the-external-test-set)).

`0` is the shipped choice. A fifth of a few hundred samples is about fifty; for two
classes of 25 at a balanced accuracy of 0.75–0.80 the standard error is about 0.06, a
95 % interval about ±0.12: too noisy to separate two designs ([Varoquaux
2018](https://doi.org/10.1016/j.neuroimage.2017.06.061): about ±10 percentage points
with a hundred samples). Those samples are also withheld from the model.

## 2. How is the training data scored?

**Table 2.** What a fold's test part holds under each value of `evaluation.outer`.
"Outer folds" is the number of train/test splits every learner is scored on;
"stratified" means each test part keeps the class shares of the training data.

| `outer` | outer folds | a test part holds, without `dataset.group` | a test part holds, with `dataset.group` |
|---|---|---|---|
| `cv` | `outer_folds` | about 1/`outer_folds` of the samples, stratified; each sample tested once | about 1/`outer_folds` of the groups, dealt out by count, not stratified; each sample tested once |
| `repeated_cv` | `outer_folds` × `outer_repeats` | as `cv`, new folds for each repeat; each sample tested once per repeat | as `cv`, over the groups |
| `subsampling` | `outer_repeats` | a random 1/`outer_folds` of the samples per split, stratified; a sample can be tested several times or never | a random 1/`outer_folds` of the groups per split; a group can be tested several times or never |
| `loo` | one per sample, or one per group | one sample | one group: the same folds as `lodo` |
| `lodo` | one per group | not available: the run stops | one group |

Grouped folds are not stratified, so a test or a training part can lack a class
(`<class>=0` in the column `class_counts` of `metrics/fold_metrics.csv`). Before
training, step 09 warns when outer folds test a single class or a training part lacks a
class ([When it does not
work](grouping.md#when-it-does-not-work-and-what-to-do-instead)); test parts lacking
only some of several classes get a note under the benchmark table. Under `subsampling`,
steps 09 and 14 note how many training samples are in no test part.

`loo` without a grouping column tests one sample per fold, so each fold scores balanced
accuracy 1 or 0 (the fold mean is plain accuracy) and AUC is undefined; the report
warns. Read the pooled scores (`metrics/oof_metrics.csv`, [What gets
reported](#what-gets-reported)) or prefer `repeated_cv` ([Varoquaux et al.
2017](https://doi.org/10.1016/j.neuroimage.2016.10.038)).

For `cv`, `repeated_cv` and `subsampling`, `outer_folds` is capped at the number of
groups (grouped) or the size of the rarest class (ungrouped), and is never below two.
The report notes a lowered count for `cv` and `repeated_cv`; for `subsampling` the cap
raises the share each split tests. A grouped `repeated_cv` with one group per fold has
only one way to split, so it runs once as `cv`, with a note that `outer_repeats` has no
effect and the design line `cv (evaluation.outer: repeated_cv, one group per fold)`.

### Choosing between them

Why random folds overstate the score on a new study, and which design fits which data:
[Choosing, in one rule](grouping.md#choosing-in-one-rule).

**Table 3.** The evaluation designs of the three shipped configurations
(`config_metaflux_demo.yaml`, `config_cfmd_demo.yaml`, `config_cfmd_category.yaml`), with
the folds as drawn in their TabFlux 1.7.0 runs.

| | amplicon demo | cFMD demo | cFMD case study |
|---|---|---|---|
| samples; classes | 144; 2 (72 Diseased, 72 Healthy) | 891; 4 food categories | 3,680; 7 food categories |
| grouping column; groups | `field`; 9 | `dataset`; 18 | `dataset`; 57 |
| groups holding one class | none: every field holds 8 + 8 | 13 of 18 | 46 of 57; none holds more than 3 |
| outer folds | `lodo`: 9 folds of 16 test samples | `cv`: 3 folds of 6 datasets, 164–398 test samples | `cv`: 5 folds of 11 or 12 datasets, 347–1,280 test samples |
| inner folds (`auto`) of the learners with settings to compare | leave-one-field-out: 9 folds for the final models, 8 in each outer fold | 5 folds over the datasets | 5 folds over the datasets |
| `nested`; `test_split`; `calibration` | true; 0; none | true; 0; none | true; 0; none |

The many single-class groups are why the two cFMD configs use grouped `cv` ([When it
does not work](grouping.md#when-it-does-not-work-and-what-to-do-instead)). Test samples
per fold: column `n_test` of `metrics/fold_metrics.csv`.

## 3. Nested, or not

`nested: true` repeats feature selection and tuning **inside every fold**: each fold
selects from the full feature space and tunes, on its training part alone. `false` runs
them once on all the training data; each fold then only refits the final models'
settings on the taxa the final selection kept.

With `nested: false` both were chosen on data that included the fold's held-out samples,
so those samples shaped the model that scores them. The estimate is then biased, usually
upwards ([Ambroise and McLachlan 2002](https://doi.org/10.1073/pnas.102102699); [Varma
and Simon 2006](https://doi.org/10.1186/1471-2105-7-91); [Cawley and Talbot
2010](https://www.jmlr.org/papers/v11/cawley10a.html)), by no fixed amount, and in a
given run it can also come out below the nested estimate. The report gives no warning;
only the design line of Define Task (`nested = FALSE`) and, on grouped designs, the
subtitle of the per-group figure name the design.

Nesting costs roughly *folds ×* the selection and tuning time. cFMD case study (cFMD
v1.3.2, SGB), TabFlux 1.7.0, whose taxa are mostly SGBs (species-level genome bins,
MetaPhlAn's species unit): the selection kept 80, 175, 175, 125 and 250 taxa in the five
folds and 175 for the final model; the outer loop (step 14) took
30.3 min, against 5.8 min for the final selection (step 11, 1.1 min) and the three final
models (step 13, 4.7 min) ([What the run cost](../cfmd/results.md#what-the-run-cost)).

## 4. The inner loop

`inner`, `inner_folds` and `inner_repeats` describe a second resampling, inside a fold's
training part, whose only job is to **rank candidate hyperparameter settings**. The
winning setting is refit on the whole training part and scored by the outer fold; the
final models are tuned the same way on all training data. The tuning printouts are
inflated twice (best of many settings, on taxa selected on the same samples): read them
as a ranking, not an estimate. With a grouping column the inner splits stay grouped too,
so tuning rewards settings that transfer between studies.

**Table 4.** How the inner folds are chosen for each learner; the first row that applies
wins.

| condition, checked in this order | inner folds | fits per candidate setting |
|---|---|---|
| learner `tabpfn` with its one fixed setting, whatever `inner` says (all three shipped configs) | none: one fit on the training part | 1 |
| `inner: cv`, `repeated_cv` or `loo` | that scheme, for every learner with settings to compare | `inner_folds`; `inner_folds` × `inner_repeats`; one per sample (one per group with a grouping column) |
| `auto`, grouping column, at most max(`inner_folds`, 10) groups in the data (amplicon demo) | leave-one-group-out | one per group of the training part |
| `auto`, grouping column, more groups (cFMD demo and case study) | k-fold over the groups | `inner_folds`, at most the groups of the training part |
| `auto`, no grouping column, the rarest class of the training part has `inner_folds` samples or fewer | k-fold, as many folds as that class has samples (at least 2) | that number |
| `auto`, no grouping column, training part of 500 samples or more, or learner `mlp`, `xgboost` (or `tabpfn` with settings to compare) | k-fold | `inner_folds` |
| `auto`, no grouping column, otherwise (`glmnet`, `kknn`, `ranger`, `svm` below 500 samples) | repeated k-fold | `inner_folds` × `inner_repeats` (15 with the defaults) |

With `inner: cv` or `repeated_cv`, `inner_folds` is capped at the groups (without
groups, at the rarest class) and is at least 2. Rows 3 and 4 count the groups over all
samples, including those `test_split` reserved; k-fold is then capped at the groups of
the training part being split (a nested outer fold's training part lacks the groups the
fold holds out), with a note when that lowers the count. Rows 5–7 look at the training
part itself. How many settings are compared depends on the tuner
([Tuning](learners.md#tuning)).

An explicit `inner` applies to the nested outer folds and the final models alike (with
`nested: false`, the folds refit the final models' settings). `loo` without a grouping
column refits once per training sample for every candidate setting, in the final models
and every nested outer fold: slow on a few hundred samples, and with one-sample folds
balanced accuracy, the tuning measure, becomes plain accuracy. With a grouping column,
`loo` leaves out one group at a time.

A rerun into the same run folder stops when `inner`, `inner_folds`, `inner_repeats` or
`dataset.group` now give other inner folds than a saved tuning: for the final models in
step 09 (Define Task), before selection and tuning; for a nested outer fold when step 14
reaches it. Use a new `dataset.version`, or force a retune ([What is cached, and how to
retune](learners.md#what-is-cached-and-how-to-retune); [Troubleshooting: Caching and
reruns](../troubleshooting.md#caching-and-reruns)).

Step 09 stops the run when the training data or a nested outer fold's training part
hold a single group ([Where groups stay whole](grouping.md#where-groups-stay-whole)).

!!! note "The bound on grouped tasks"

    On the 57 cFMD datasets, leave-one-group-out would need 57 refits per evaluated
    setting: about 2,000 fits for one tuning of the random forest (35 Hyperband
    evaluations), and the tuning runs again in every outer fold. Five folds over the
    groups need 5 × 35 = 175. Evaluation counts per learner and tuner:
    [Tuning](learners.md#tuning).

## The model you ship

The per-fold models only produce the estimate and are never combined. The model reported
and used for predictions is a **separate fit of the same procedure on all the training
data**: the final models, selected and tuned in steps 11 and 13 before the outer folds
run (Figure 1, violet). Every learner gets one, and each predicts the internal and the
external test set.

The **best learner** has the highest mean balanced accuracy over the outer folds,
compared at 4 decimals; a tie goes to the lower log-loss. A test set never takes part.
Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0: both learners reach 0.7986, and
TabPFN is the best learner by its lower log-loss, 0.432 against 0.461 for the random
forest. The report line: `>>> Best model by balanced accuracy: TabPFN (0.799). This
model is used for the prediction overview and the SHAP analysis.`

The best learner's out-of-fold predictions feed the prediction overview
(`metrics/predictions.csv`) and the Platt fit ([Calibration](#calibration)); its final
model is the one step 19 explains ([Explaining a model](importance.md)).

## Which category is predicted

A learner returns a probability per category. Under the default rule
(`evaluation.prior_correction: true`) the predicted category is the one with the largest
probability **divided by that category's frequency in the training rows** (per outer
fold); `false` takes the largest probability. The rule applies to every learner. On
unbalanced classes the largest probability favours the majority class; the divided one
is the decision that maximises balanced accuracy for calibrated probabilities ([Saerens
et al. 2002](https://doi.org/10.1162/089976602753284446)), and an approximation for tree
ensembles, whose probabilities are only roughly calibrated ([Niculescu-Mizil and Caruana
2005](https://doi.org/10.1145/1102351.1102430)). Probabilities are not changed, so
log-loss is the same either way.

- Tuning ranks candidate settings, and feature selection ranks subset sizes, by the
  balanced accuracy of the same rule.
- A tie goes to the first class.
- A class absent from a fold's training part gets frequency 1, so it is never pushed up.
- For very rare classes the rule magnifies noise: 2 of 400 training rows multiply the
  class's probability by 200, and many calls flip to that class. A fold's training count
  of a class is its count in step 10 (Prepare Modeling Inputs) minus the fold's
  `class_counts`. Merge such a class with a related one, or compare with
  `prior_correction: false`.

Class balancing (`preprocessing.smote`) corrects the same imbalance by resampling, and
the two together over-predict the small classes: with the default rule balancing stays
off, and a named method the imbalance gate would apply stops the run ([Class
balancing](data-preparation.md#class-balancing)). [The decision
rule](../cfmd/comparison.md#the-decision-rule) works the rule through on two case-study
samples and measures what it changes.

## What gets reported

Balanced accuracy is the mean over classes of recall, the share of a class's samples
predicted as that class. It weights every class equally, so a model that always answers
the majority class scores chance: 1 / number of classes, 1/2 = 0.500 for two and 1/7 =
0.143 for seven ([Brodersen et al. 2010](https://doi.org/10.1109/ICPR.2010.764)).

**Table 5.** Where each estimate is written in `metrics/`, and the uncertainty it
carries.

| estimate | computed on | files in `metrics/` | uncertainty given |
|---|---|---|---|
| mean per learner (the headline) | each outer fold's test part, scored; fold scores averaged | `benchmark_metrics.csv` | SD across folds: `benchmark_metrics_spread.csv` (`mean`, `sd`, `n_folds`) |
| per fold | one outer fold's test part | `fold_metrics.csv` (with `n_test`, `class_counts`, `stand_in`) | none: the rows are the spread |
| per held-out group (grouped designs) | the fold rows, labelled with their group or groups | `lodo_metrics.csv`; figure `per_group_balanced_accuracy` | none |
| pooled out-of-fold | all folds' test predictions, scored together | `oof_metrics.csv`; `oof_predictions.csv`; `per_class_recall_oof.csv`; `predictions.csv` (best learner) | none |
| internal test set | the final models, on the samples `test_split` reserved | `test_metrics.csv`, `test_predictions.csv`, `test_metrics_by_group.csv`, `per_class_recall_test.csv` | bootstrap 95 % interval: `ci_low`, `ci_high` in `performance_metrics_long.csv` |
| external test set | the final models, on `input.test_*` | `external_test_metrics.csv`, `external_test_metrics_by_group.csv`, `external_predictions.csv` | bootstrap 95 % interval: `external_test_metrics_ci.csv` |

Columns: the bootstrap interval runs from the 2.5th to the 97.5th percentile of the
metric over 1,000 resamples of the test samples ([Efron and Tibshirani
1993](https://doi.org/10.1007/978-1-4899-4541-9)). It covers the sampling noise of that
one test set and resamples samples, not groups: for a test set of whole groups it gives
the precision on those groups, not how the model would do on another group. Full column
lists: [Output files: Metrics](../reference/output.md#metrics).

The fold mean scores each fold on its own and averages the folds with equal weight,
whatever their size. The pooled score scores all folds' test predictions together, so
each class counts over all its samples; step 14 prints it under the benchmark table
("Pooled out-of-fold metrics"). The two agree when every fold holds every class in
similar numbers, and part when folds differ in size or lack classes, because a fold
scores only the classes present in its test part.

- Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0: every field holds 8 + 8 samples;
  pooled and fold-mean balanced accuracy are both 0.799, for both learners. The pooled
  AUC is lower (TabPFN 0.886 against 0.951, random forest 0.875 against 0.938), because
  pooling also ranks samples of different fields against each other.
- cFMD case study (cFMD v1.3.2, SGB), TabFlux 1.7.0: each of the five folds lacks some
  of the 7 food categories. Fold mean against pooled balanced accuracy: TabPFN 0.705
  against 0.766, XGBoost 0.681 against 0.751, random forest 0.657 against 0.718.

When folds test a single sample or class, or a metric cannot be computed in some folds,
the report warns and points to the pooled scores; when folds of a multi-class run lack
classes, as in the case study, a note gives each learner's pooled balanced accuracy.
Otherwise, when the best learner's two balanced accuracies differ by more than 0.01, a
note says why. A metric undefined in a fold is left out of its fold mean (`n_folds` in
`benchmark_metrics_spread.csv` counts the folds left). F1 is 0, not undefined, when a
fold holds positive samples and none is called positive.

<figure markdown="span">
  ![Two bar charts, random forest above TabPFN, one bar per held-out field, with a dashed mean line and a dotted chance line at 0.5.](../assets/figures/amplicon_per_group_balanced_accuracy.png){ width="720" loading=lazy }
  <figcaption>Figure 2. Balanced accuracy of each held-out field, one panel per learner.
  Each bar is one outer fold: a model selected and tuned on the other eight fields
  predicts the field's 16 samples (8 diseased, 8 healthy); the label above a bar is its
  number of test samples. Fields
  are ordered by the two learners' mean. Dashed red line: the learner's mean; dotted
  grey: chance, 0.500. Scores move in steps of 1/16 = 0.0625. Amplicon demo
  (PRJNA562911, genus; outer lodo, nested), TabFlux 1.7.0. Both learners average 0.799,
  but the forest's fields range from 0.500 to 1.000.</figcaption>
</figure>

A mean alone hides that spread (case study: [Per fold](../cfmd/results.md#per-fold)).
The spread is the SD across folds (across groups under `lodo`), never a standard error:
folds share training data, so no unbiased variance estimator exists for cross-validation
([Bengio and Grandvalet 2004](https://www.jmlr.org/papers/v5/grandvalet04a.html)), a
standard error across folds strongly underestimates the error bars ([Varoquaux
2018](https://doi.org/10.1016/j.neuroimage.2017.06.061)), and naive cross-validation
intervals are too narrow ([Bates et al.
2024](https://doi.org/10.1080/01621459.2023.2197686)).

## Calibration

A model can rank samples correctly and still put its decision cut-off in the wrong place
for a new population. With `preprocessing.calibration: platt` and a binary target,
step 14 fits Platt scaling, a two-parameter S-curve from the model's probability to the
observed share of the positive class (Platt 1999; [Niculescu-Mizil and Caruana
2005](https://doi.org/10.1145/1102351.1102430)), on the best learner's pooled
out-of-fold probabilities: training data alone, from held-out groups on a grouped
design. The fit is saved in the run folder as `calibration.json` (`intercept`, `slope`,
`cut`, `raw_threshold`). `platt` is the built-in default and the value in the template
`config.yaml`; the shipped configs set `none` (Table 3). Platt scaling corrects a single positive-class
probability, so on a multi-class target it is skipped: with `platt` set, step 14 says so
in a note and writes no `calibration.json`.

The map is applied only to the best learner's predictions of an external test set
(step 18): `external_predictions.csv` gains `prob_<positive class>_calibrated` and
`response_calibrated`, and `metrics/external_calibration.csv` gives balanced accuracy at
the raw and the calibrated cut, overall and per group of `input.test_group`. The
benchmark, the internal test set and the other learners stay uncalibrated. AUC does not
change, because the map keeps the sample order. Under the default rule the calibrated
probability is cut at the positive class's training frequency, not at 0.5;
`raw_threshold` is the raw probability where that happens.

**Table 6.** Ranking and cut-off in four held-out fields: TabPFN, amplicon demo
(PRJNA562911, genus), TabFlux 1.7.0 (`metrics/lodo_metrics.csv`). Recall and specificity
are the shares of the field's 8 diseased and 8 healthy samples called correctly; AUC 1
is a perfect ranking.

| held-out field | balanced accuracy | recall (Diseased) | specificity (Healthy) | AUC |
|---:|---:|---:|---:|---:|
| 4 | 0.562 | 1.000 | 0.125 | 1.000 |
| 1 | 0.875 | 0.750 | 1.000 | 1.000 |
| 2 | 0.688 | 0.375 | 1.000 | 0.828 |
| 8 | 1.000 | 1.000 | 1.000 | 1.000 |

Field 4 is ranked perfectly, yet 7 of its 8 healthy samples are called Diseased: the cut
sits too low there. Field 1, also ranked perfectly, calls 2 of its 8 diseased samples
Healthy: there the cut sits too high, as in field 2. One Platt map moves the cut for
every sample alike, so it cannot place it per field, and it cannot repair a ranking that
does not transfer to the new population.

<figure markdown="span">
  ![Calibration curve: mean predicted probability of Diseased against the observed share of diseased samples in 10 bins, with a diagonal for perfect calibration.](../assets/figures/amplicon_calibration_curve.png){ width="720" loading=lazy }
  <figcaption>Figure 3. Calibration of the out-of-fold probabilities of the best learner,
  TabPFN, in 10 equal-width bins of predicted P(Diseased); empty bins are not drawn. x: mean predicted P(Diseased) in the bin; y: share of diseased samples in it;
  point size: samples in the bin; dotted diagonal: perfect calibration. No Platt curve:
  the demo sets calibration to none. Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0.
  The large bins near 0 and 1 lie on the diagonal; the few-sample middle bins depart
  from it in both directions.</figcaption>
</figure>

## References

1. Ambroise C, McLachlan GJ (2002). Selection bias in gene extraction on the basis of
   microarray gene-expression data. *Proceedings of the National Academy of Sciences*
   99:6562–6566. <https://doi.org/10.1073/pnas.102102699>
2. Bates S, Hastie T, Tibshirani R (2024). Cross-validation: what does it estimate and
   how well does it do it? *Journal of the American Statistical Association*
   119:1434–1445. <https://doi.org/10.1080/01621459.2023.2197686>
3. Bengio Y, Grandvalet Y (2004). No unbiased estimator of the variance of K-fold
   cross-validation. *Journal of Machine Learning Research* 5:1089–1105.
   <https://www.jmlr.org/papers/v5/grandvalet04a.html>
4. Brodersen KH, Ong CS, Stephan KE, Buhmann JM (2010). The balanced accuracy and its
   posterior distribution. *20th International Conference on Pattern Recognition*,
   3121–3124. <https://doi.org/10.1109/ICPR.2010.764>
5. Cawley GC, Talbot NLC (2010). On over-fitting in model selection and subsequent
   selection bias in performance evaluation. *Journal of Machine Learning Research*
   11:2079–2107. <https://www.jmlr.org/papers/v11/cawley10a.html>
6. Efron B, Tibshirani RJ (1993). *An Introduction to the Bootstrap.* Chapman & Hall.
   <https://doi.org/10.1007/978-1-4899-4541-9>
7. Niculescu-Mizil A, Caruana R (2005). Predicting good probabilities with supervised
   learning. *Proceedings of the 22nd International Conference on Machine Learning*,
   625–632. <https://doi.org/10.1145/1102351.1102430>
8. Platt J (1999). Probabilistic outputs for support vector machines and comparisons to
   regularized likelihood methods. In: *Advances in Large Margin Classifiers*, MIT
   Press, 61–74.
9. Roberts DR, Bahn V, Ciuti S, Boyce MS, et al. (2017). Cross-validation strategies for
   data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography*
   40:913–929. <https://doi.org/10.1111/ecog.02881>
10. Saerens M, Latinne P, Decaestecker C (2002). Adjusting the outputs of a classifier to
    new a priori probabilities: a simple procedure. *Neural Computation* 14:21–41.
    <https://doi.org/10.1162/089976602753284446>
11. Varma S, Simon R (2006). Bias in error estimation when using cross-validation for
    model selection. *BMC Bioinformatics* 7:91. <https://doi.org/10.1186/1471-2105-7-91>
12. Varoquaux G (2018). Cross-validation failure: small sample sizes lead to large error
    bars. *NeuroImage* 180:68–77. <https://doi.org/10.1016/j.neuroimage.2017.06.061>
13. Varoquaux G, Raamana PR, Engemann DA, Hoyos-Idrobo A, Schwartz Y, Thirion B (2017).
    Assessing and tuning brain decoders: cross-validation, caveats, and guidelines.
    *NeuroImage* 145:166–179. <https://doi.org/10.1016/j.neuroimage.2016.10.038>
