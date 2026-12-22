# Comparing learners

**What this page covers.** TabPFN, the random forest and XGBoost of the
[case study](results.md), scored on the same 3,680 samples and five grouped outer folds:
how much of their difference comes from the learner and how much from the decision rule
that turns seven category probabilities into one category.

**The problem.** Learners compare fairly only when scored with the same folds, taxa and
decision rule. On unbalanced classes the rule matters most: the largest
probability favours the majority class (dairy, 2,467 of the 3,680 samples), while
dividing each probability by its category's training frequency matches the equal weight
balanced accuracy gives each category
([Saerens et al. 2002](https://doi.org/10.1162/089976602753284446);
[Collell et al. 2018](https://doi.org/10.1016/j.neucom.2017.08.035)). Five fold scores
that share training data have no unbiased variance estimate
([Bengio and Grandvalet 2004](https://www.jmlr.org/papers/v5/grandvalet04a.html)), so
small gaps cannot be ranked.

**How TabFlux handles it.** Every learner is scored with the frequency-corrected default
rule (`evaluation.prior_correction: true`), with TabPFN's own version of it switched off,
on shared folds and taxa
([How the three learners were fitted](#how-the-three-learners-were-fitted)).
`scripts/make_cfmd_comparison.R` rescores the saved out-of-fold probabilities under both
rules without refitting ([The decision rule](#the-decision-rule)).

!!! abstract "Where the numbers come from"

    Run: `config_cfmd_category.yaml`, cFMD case study (cFMD v1.3.2, SGB), TabFlux 1.7.0
    ([Results](results.md#the-run)). Log-loss: `metrics/benchmark_metrics_spread.csv`.
    Balanced accuracy, accuracy and recall: `metrics/oof_predictions.csv`, the run's own
    decision (`response`) for the default rule, the largest saved probability for the
    other. Each dataset's fold: `metrics/lodo_metrics.csv`. Step 14 (Benchmark) writes
    all three ([The run folder](../reference/output.md#the-run-folder)).

## How the three learners were fitted

**Table 1.** How each learner was fitted in this run (`preprocessing.fast_tuning: true`;
the learners and their references:
[The seven learners](../workflow/learners.md#the-seven-learners)).

| learner | tuning in this run | kept setting |
|---|---|---|
| TabPFN | none: one fixed setting (8 estimators, the TabPFN-3.5 checkpoint's value), fitted once as a check | the fixed one, refitted on all training rows |
| random forest (`ranger`) | Hyperband, brackets run once, 125 to 1,000 trees per candidate | one-SE rule among settings tuned with 1,000 trees; refit with 1,000 trees |
| XGBoost | random search, 40 settings; early stopping sets the rounds | one-SE rule; rounds = mean of the inner folds' early-stopping rounds |

One-SE rule: the lowest log-loss among the settings within one standard error of the
best balanced accuracy
([Two measures and one rule](../workflow/learners.md#two-measures-and-one-rule)); tuners
and ranges: [Tuning](../workflow/learners.md#tuning). The learners also share each fold's
selected taxa
([Filtering and feature selection](../workflow/data-preparation.md#filtering-and-feature-selection)),
the normalised abundances, inner folds of whole datasets (tuned learners) and the
decision rule.

## The decision rule

**Table 2.** The default rule
([Which category is predicted](../workflow/evaluation.md#which-category-is-predicted))
on two TabPFN predictions: per category, the probability, the category's share of the
fold's training samples (count in brackets) and their ratio. The largest probability and
the largest ratio are the two rules' answers; other categories have probabilities of
0.005 or less and change neither answer.

| sample | category | probability | share of training samples | probability ÷ share | answer |
|---|---|---:|---:|---:|---|
| A: `fermented_beverages`, dataset `MortensenS_xxxx`, fold 4 (2,918 training samples) | `dairy` | 0.762 | 0.760 (2,217) | 1.00 | largest probability: wrong |
| | `fermented_beverages` | 0.0801 | 0.0120 (35) | 6.68 | default rule: right |
| | `fermented_grains` | 0.144 | 0.0257 (75) | 5.62 | |
| B: `dairy`, dataset `YouL_2022`, fold 5 (3,333 training samples) | `dairy` | 0.975 | 0.672 (2,241) | 1.45 | largest probability: right |
| | `fermented_grains` | 0.0149 | 0.0090 (30) | 1.65 | default rule: wrong |

A rare category wins with a small probability once its training share is smaller still:
the rule makes A right and B wrong.

**Table 3.** Balanced accuracy, accuracy and log-loss under the two rules: mean ±
standard deviation over the five folds. Chance balanced accuracy is 1/7 = 0.143.
Log-loss (lower is better) uses the probabilities alone, so the rule does not change it
([Gneiting and Raftery 2007](https://doi.org/10.1198/016214506000001437)).

| learner | balanced accuracy, largest probability | balanced accuracy, default rule | accuracy, largest probability | accuracy, default rule | log-loss |
|---|---:|---:|---:|---:|---:|
| TabPFN | 0.660 ± 0.155 | 0.705 ± 0.129 | 0.862 ± 0.094 | 0.864 ± 0.067 | 0.485 ± 0.339 |
| random forest | 0.602 ± 0.162 | 0.657 ± 0.138 | 0.794 ± 0.205 | 0.812 ± 0.068 | 0.698 ± 0.407 |
| XGBoost | 0.616 ± 0.165 | 0.681 ± 0.146 | 0.799 ± 0.210 | 0.882 ± 0.059 | 0.576 ± 0.406 |

<figure markdown="span">
  ![Dot plot of each learner's mean balanced accuracy under the two rules.](../assets/cfmd_cmp_rule.png#only-light){ width="720" loading=lazy }
  ![Dot plot of each learner's mean balanced accuracy under the two rules.](../assets/cfmd_cmp_rule_dark.png#only-dark){ width="720" loading=lazy }
  <figcaption>Figure 1. Balanced accuracy of each learner, mean of the five outer folds:
  open circle = largest probability, filled circle = default rule. The length of a line
  is what the rule changes; the horizontal distance between filled circles is what the
  learner changes. cFMD case study (cFMD v1.3.2, SGB), TabFlux 1.7.0,
  <code>scripts/make_cfmd_comparison.R</code>. Each line is about as long as the largest
  gap between filled circles, or longer.</figcaption>
</figure>

- The rule moves each learner about as much as the learners differ, or more: +0.046
  (TabPFN), +0.054 (forest), +0.065 (XGBoost), against gaps of 0.024 (TabPFN to XGBoost)
  and 0.049 (TabPFN to the forest) under the default rule.
- It raises balanced accuracy in 14 of the 15 learner-fold pairs; the exception is
  XGBoost in fold 2 (-0.030). The largest gains are in fold 4 (forest +0.153, XGBoost
  +0.176), which holds out the large `fermented_beverages` dataset.
- Accuracy rises for all three (Table 3). Against 2,467 dairy samples, XGBoost, the
  forest and TabPFN answer dairy 3,020, 2,754 and 2,636 times under the largest
  probability, 2,379, 2,210 and 2,405 under the default rule.
- **Rules must match across learners.** With TabPFN's own version of the same correction
  (`balance_probabilities`) on and the trees on the largest probability, the comparison
  would read 0.705 against 0.602 and 0.616: half (forest) to three quarters (XGBoost) of
  that gap would come from the rule.

**Table 4.** What the default rule changes over each learner's 3,680 out-of-fold
predictions (`response` against the largest `prob.*` column in
`metrics/oof_predictions.csv`; the script does not write it). Arrows: largest
probability → default rule. Pooled counts, so not the fold-mean changes of Table 3.

| learner | predictions changed | wrong → right | right → wrong | wrong → other wrong | net correct |
|---|---:|---:|---:|---:|---:|
| TabPFN | 338 | 138 | 132 | 68 | +6 |
| random forest | 873 | 436 | 345 | 92 | +91 |
| XGBoost | 677 | 453 | 127 | 97 | +326 |

Net correct: wrong → right minus right → wrong.

## Per category

**Table 5.** Recall per category, pooled over all out-of-fold predictions; each cell:
largest probability → default rule. Datasets: those holding the category's samples
([How the categories are distributed](database.md#how-the-categories-are-distributed)).

| category | n | datasets | TabPFN | random forest | XGBoost |
|---|---:|---:|---:|---:|---:|
| `dairy` | 2,467 | 38 | 0.989 → 0.942 | 0.997 → 0.867 | 0.997 → 0.950 |
| `fermented_beverages` | 422 | 4 | 0.642 → 0.780 | 0.045 → 0.841 | 0.045 → 0.912 |
| `fruits_and_vegetables` | 224 | 10 | 0.714 → 0.723 | 0.665 → 0.750 | 0.710 → 0.777 |
| `meat` | 197 | 7 | 0.802 → 0.797 | 0.756 → 0.721 | 0.772 → 0.782 |
| `fermented_meat` | 154 | 7 | 0.851 → 0.877 | 0.799 → 0.838 | 0.799 → 0.831 |
| `fish` | 141 | 4 | 0.574 → 0.709 | 0.489 → 0.794 | 0.482 → 0.709 |
| `fermented_grains` | 75 | 3 | 0.000 → 0.533 | 0.000 → 0.213 | 0.000 → 0.293 |

<figure markdown="span">
  ![Recall per food category under the two rules, one dot per learner.](../assets/cfmd_cmp_per_class.png#only-light){ width="720" loading=lazy }
  ![Recall per food category under the two rules, one dot per learner.](../assets/cfmd_cmp_per_class_dark.png#only-dark){ width="720" loading=lazy }
  <figcaption>Figure 2. Recall per food category, pooled over all out-of-fold predictions;
  left panel: largest probability, right panel: default rule; one dot per learner;
  categories ordered by sample count (in brackets). cFMD case study (cFMD v1.3.2, SGB),
  TabFlux 1.7.0, <code>scripts/make_cfmd_comparison.R</code>. On the left dairy is near 1
  and fermented_grains at 0 for all three; on the right fermented_grains,
  fermented_beverages and fish rise, and dairy drops to 0.87–0.95.</figcaption>
</figure>

Most `fermented_beverages` samples are one dataset: under the default rule all three
learners recognise it, under the largest probability only TabPFN
([Per category](results.md#per-category) on Results).

## Per fold

<figure markdown="span">
  ![Line chart of each learner's balanced accuracy per outer fold.](../assets/cfmd_cmp_per_fold.png#only-light){ width="720" loading=lazy }
  ![Line chart of each learner's balanced accuracy per outer fold.](../assets/cfmd_cmp_per_fold_dark.png#only-dark){ width="720" loading=lazy }
  <figcaption>Figure 3. Balanced accuracy of each learner in each outer fold, default rule;
  each fold holds out 11 or 12 whole datasets; labels give its test samples. cFMD
  case study (cFMD v1.3.2, SGB), TabFlux 1.7.0,
  <code>scripts/make_cfmd_comparison.R</code>. The three lines mostly move together: from
  fold 1 to fold 2 each learner drops by 0.25–0.32, more than any gap between learners
  within a fold (at most 0.090); from fold 4 to fold 5 XGBoost rises while the other two
  fall.</figcaption>
</figure>

**Table 6.** Paired differences in balanced accuracy per outer fold, default rule;
positive = TabPFN ahead. Fold contents and scores: [Per fold](results.md#per-fold) on
Results.

| fold | TabPFN - forest | TabPFN - XGBoost |
|---:|---:|---:|
| 1 | +0.074 | +0.040 |
| 2 | +0.044 | +0.080 |
| 3 | +0.001 | -0.010 |
| 4 | +0.077 | +0.053 |
| 5 | +0.048 | -0.042 |
| **mean** | **+0.049** | **+0.024** |
| **SD** of the five | 0.031 | 0.049 |

- TabPFN is ahead of the forest in all five folds (in fold 3 by 0.001) and of XGBoost in
  three (folds 1, 2 and 4).
- Five paired differences from folds sharing training data are too few to call a
  winner ([Dietterich 1998](https://doi.org/10.1162/089976698300017197);
  [Nadeau and Bengio 2003](https://doi.org/10.1023/A:1024068626366)), so this page states
  the differences and does not rank the learners.
- Log-loss is lowest for TabPFN in folds 1 to 4; in fold 5 TabPFN and XGBoost are level
  (0.819 and 0.820). Fold 4 has the highest log-loss for all three (0.89–1.18).

## XGBoost's chosen settings

The validation slice for early stopping holds whole datasets and is used during tuning
only ([Tuning](../workflow/learners.md#tuning)).

**Table 7.** The setting the tuning chose for each XGBoost model. Rounds: the report
("Refit with tuned classif.xgboost.nrounds = N", Train Models and Benchmark sections);
`eta` and depth: `param_set$values` of `xgboost_tuned_learner.rds` (run folder and each
`outer_fold_0N/`).

| model | boosting rounds | eta | tree depth |
|---|---:|---:|---:|
| final (all training data) | 68 | 0.196 | 19 |
| fold 1 | 79 | 0.107 | 16 |
| fold 2 | 421 | 0.023 | 6 |
| fold 3 | 542 | 0.019 | 12 |
| fold 4 | 268 | 0.025 | 16 |
| fold 5 | 994 | 0.027 | 4 |

Columns: boosting rounds as in Table 1, rounded down, cap 1,000; eta, the learning rate
(searched 0.01–1, log scale); tree depth, the maximum tree depth (searched 1–20). No
learning rate sits at the 0.01 floor, but in fold 5 the inner folds' early stopping
ended at or next to the 1,000-round cap, so a higher cap could give a different model
there.

## Limits of this comparison

- The largest-probability columns come from models tuned and selected under the default
  rule; tuned under the other, they could differ. With
  `evaluation.prior_correction: false` a run tunes and selects under the largest
  probability, and the script then reports the same numbers under both rules.
- Each fold's taxa come from random-forest elimination, so the subset was chosen for a
  forest.
- Only three of TabFlux's seven learners ran (not `glmnet`, `kknn`, `svm` or `mlp`).
- TabFlux 1.6.0 (from its documentation) drew other folds from the same configuration;
  there the rule moved each learner more than the learners differed: +0.041, +0.074 and
  +0.052 against gaps of 0.028 and 0.036 (the
  [1.6.0 version of this page](https://github.com/iLivius/TabFlux/blob/v1.6.0/docs/cfmd/comparison.md),
  Table 1; the 1.6.0 fold means are also in
  [What's new in 1.7.0](../about/whats-new.md#the-case-study)).

## Reproducing the tables

In the container, from the folder holding `out/` (arguments: run folder, new output
folder):

```bash
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/out:/work/out" \
  ghcr.io/ilivius/tabflux:1.7.0 \
  Rscript scripts/make_cfmd_comparison.R out/<run>_saved_learners out/comparison
```

With R, data.table and ggplot2 installed, run the `Rscript` line alone from the
repository.

**Table 8.** The files the script writes (CSVs at full precision; this page rounds to
three decimals).

| file | one row per | holds |
|---|---|---|
| `headline.csv` | learner × rule | balanced accuracy and accuracy (mean, SD over folds), log-loss from the run |
| `per_class.csv` | learner × rule × category | pooled recall, category size |
| `per_fold.csv` | learner × rule × fold | test samples, balanced accuracy |
| `cfmd_cmp_rule`, `cfmd_cmp_per_class`, `cfmd_cmp_per_fold` (`.png` and `_dark.png`) | – | Figures 1–3, light and dark site theme |

The script warns when its default-rule scores do not reproduce the run's fold scores in
`lodo_metrics.csv`, which step 14 writes only for a grouped run, so the script needs one.
It stops on a run that tests a dataset in more than one outer fold
(`evaluation.outer: repeated_cv`) or has more than three learners.

## References

1. Bengio Y, Grandvalet Y (2004). No unbiased estimator of the variance of K-fold
   cross-validation. *Journal of Machine Learning Research* 5:1089–1105.
   <https://www.jmlr.org/papers/v5/grandvalet04a.html>
2. Collell G, Prelec D, Patil KR (2018). A simple plug-in bagging ensemble based on
   threshold-moving for classifying binary and multiclass imbalanced data.
   *Neurocomputing* 275:330–340. <https://doi.org/10.1016/j.neucom.2017.08.035>
3. Dietterich TG (1998). Approximate statistical tests for comparing supervised
   classification learning algorithms. *Neural Computation* 10(7):1895–1923.
   <https://doi.org/10.1162/089976698300017197>
4. Gneiting T, Raftery AE (2007). Strictly proper scoring rules, prediction, and
   estimation. *Journal of the American Statistical Association* 102(477):359–378.
   <https://doi.org/10.1198/016214506000001437>
5. Nadeau C, Bengio Y (2003). Inference for the generalization error. *Machine Learning*
   52(3):239–281. <https://doi.org/10.1023/A:1024068626366>
6. Saerens M, Latinne P, Decaestecker C (2002). Adjusting the outputs of a classifier to
   new a priori probabilities: a simple procedure. *Neural Computation* 14(1):21–41.
   <https://doi.org/10.1162/089976602753284446>
