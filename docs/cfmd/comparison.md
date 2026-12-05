# Comparing learners

TabPFN, a random forest and XGBoost in the [full run](results.md): the same 3,680
samples, five grouped folds, nested selection and tuning. Every number below comes from
that run's `metrics/` folder: log-loss as the run reports it, everything else recomputed
from the saved out-of-fold probabilities (`metrics/oof_predictions.csv`). The tables and
figures on this page come from `scripts/make_cfmd_comparison.R`, applied to the run
folder:

```bash
Rscript scripts/make_cfmd_comparison.R out/<run>_saved_learners out/comparison
```

## The decision rule

A learner returns one probability per category. Two rules turn that into a prediction:

- **largest probability**;
- **largest probability divided by the category's frequency in the training samples**:
  TabFlux's default (`evaluation.prior_correction`), applied per outer fold with that
  fold's training frequencies.

Both columns below come from the same saved probabilities, so log-loss is the same for
both rules. Mean over the five folds, ± the standard deviation across them:

| | balanced accuracy, largest probability | balanced accuracy, default rule | accuracy, largest probability | accuracy, default rule | log-loss |
|---|---:|---:|---:|---:|---:|
| TabPFN | 0.666 ± 0.143 | 0.690 ± 0.141 | 0.867 | 0.844 | 0.508 ± 0.364 |
| Random forest | 0.610 ± 0.170 | 0.669 ± 0.128 | 0.799 | 0.805 | 0.663 ± 0.470 |
| XGBoost | 0.621 ± 0.167 | 0.684 ± 0.154 | 0.802 | 0.880 | 0.566 ± 0.421 |

![Balanced accuracy of each learner under the two decision rules](../assets/cfmd_cmp_rule.png#only-light)
![Balanced accuracy of each learner under the two decision rules](../assets/cfmd_cmp_rule_dark.png#only-dark)

- The rule moves each learner more than the learners differ: +0.023 (TabPFN), +0.059
  (forest), +0.063 (XGBoost), against gaps of 0.006 (TabPFN to XGBoost) and 0.021
  (TabPFN to the forest) under the default rule.
- Accuracy moves both ways. The default rule lowers dairy recall (TabPFN 0.989 → 0.919,
  forest 0.997 → 0.848, XGBoost 0.997 → 0.943) and raises `fermented_beverages`
  recall (0.640 → 0.777, 0.040 → 0.846, 0.050 → 0.905). Net, TabPFN loses 0.023
  accuracy, the forest gains 0.006 and XGBoost 0.078.
- **Rules must match across learners.** TabPFN has the same correction built in
  (`balance_probabilities`). With it on and the trees on the largest probability, the
  comparison reads 0.690 against 0.610 and 0.621: most of that gap comes from the rule,
  not the learner. TabFlux turns TabPFN's option off and applies its own rule to every
  learner.

## Per category

Pooled recall over the out-of-fold predictions, largest probability → default rule.

![Recall per food category for the three learners under the two decision rules](../assets/cfmd_cmp_per_class.png#only-light)
![Recall per food category for the three learners under the two decision rules](../assets/cfmd_cmp_per_class_dark.png#only-dark)

| category | n | TabPFN | random forest | XGBoost |
|---|---:|---:|---:|---:|
| `dairy` | 2,467 | 0.989 → 0.919 | 0.997 → 0.848 | 0.997 → 0.943 |
| `fermented_beverages` | 422 | 0.640 → 0.777 | 0.040 → 0.846 | 0.050 → 0.905 |
| `fruits_and_vegetables` | 224 | 0.719 → 0.750 | 0.670 → 0.723 | 0.737 → 0.830 |
| `meat` | 197 | 0.822 → 0.812 | 0.741 → 0.711 | 0.761 → 0.756 |
| `fermented_meat` | 154 | 0.851 → 0.870 | 0.799 → 0.844 | 0.779 → 0.831 |
| `fish` | 141 | 0.553 → 0.674 | 0.603 → 0.837 | 0.539 → 0.695 |
| `fermented_grains` | 75 | 0.013 → 0.360 | 0.000 → 0.360 | 0.000 → 0.293 |

- Largest probability: all three keep 0.989–0.997 of dairy and recall at most 1 of the 75
  `fermented_grains` samples.
- Default rule: `fermented_grains` 0.29–0.36, `fish` 0.67–0.84, dairy 0.85–0.94.
- The trees gain most from the rule on `fermented_beverages` (forest 0.040 → 0.846,
  XGBoost 0.050 → 0.905), TabPFN on `fermented_grains` (0.013 → 0.360).
- Most `fermented_beverages` samples are one dataset. Under the default rule all three
  learners recognise it; under the largest probability only TabPFN does
  ([results](results.md#per-category)).

## Per fold

![Balanced accuracy per outer fold for the three learners, default rule](../assets/cfmd_cmp_per_fold.png#only-light)
![Balanced accuracy per outer fold for the three learners, default rule](../assets/cfmd_cmp_per_fold_dark.png#only-dark)

Paired differences in balanced accuracy, default rule:

| fold | n test | TabPFN − forest | TabPFN − XGBoost |
|---|---:|---:|---:|
| 1 | 550 | +0.070 | +0.006 |
| 2 | 1280 | +0.025 | +0.072 |
| 3 | 741 | −0.003 | −0.009 |
| 4 | 762 | +0.063 | +0.039 |
| 5 | 347 | −0.050 | −0.080 |
| **mean** | | **+0.021** | **+0.006** |

- TabPFN is ahead of the forest in three folds and of XGBoost in three.
- Five paired differences from folds that share training data: too few to call a winner.
- Fold means run from 0.52 to 0.83. Which datasets are held out moves the score more than
  which learner is used.

## XGBoost's configuration

Settings that decide what XGBoost can reach here
([learners and tuning](../workflow/learners.md#tuning)):

| setting | value | why |
|---|---|---|
| tuner | random search, 40 settings here (`fast_tuning: true`; 80 without it) | early stopping sets the number of rounds, so there is no budget for Hyperband to grow |
| boosting rounds | early stopping on a 20 % validation slice, 10 rounds of patience, at most 1,000; final refit on the inner folds' mean | the right number depends on `eta`; early stopping finds it per fit |
| `eta` | 0.01–1, log scale | below 0.01, 1,000 rounds cannot move the model far from its starting score |
| decision rule | default rule, as for every learner | see above |

- The `eta` floor: a log-scale range reaching down to 1e-4 would put half the draws
  below 0.01, where they are wasted; the floor at 0.01 spends every draw on a rate that
  can learn within 1,000 rounds.
- With these settings XGBoost comes within 0.006 of TabPFN in balanced accuracy and has
  the highest accuracy of the three, 0.880.

## Limits of this comparison

- One run, five folds, folds that share training data. A difference of 0.02 in balanced
  accuracy is inside the fold-to-fold spread and does not rank the learners.
- The largest-probability columns are recomputed from models that were tuned and whose
  features were selected under the default rule. Tuned and selected under the
  largest-probability rule, the models could differ.
- Per-category recall rests on few datasets per category: `fermented_grains` on three,
  `fermented_beverages` mostly on one.
