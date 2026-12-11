# Results

SGB level, nested, three learners: TabPFN 3.5, a random forest and XGBoost.
Every number below comes from the run's own `metrics/` files, and the shipped
`config_cfmd_category.yaml` reproduces it (on another machine with the core setting
given at the end of this page).
This is the full analysis. The container's default demo is a small slice of it and does
not score like it.

## Which food: seven categories, grouped cross-validation

!!! abstract "The run"

    3,680 samples · 57 datasets · 7 food categories · SGB level ·
    5 grouped CV folds · nested · no class balancing · no calibration · 52 min

Mean over the five outer folds, ± the standard deviation across them:

| | balanced accuracy | accuracy | log-loss |
|---|---:|---:|---:|
| TabPFN | 0.690 ± 0.141 | 0.844 ± 0.085 | 0.508 ± 0.364 |
| Random forest | 0.669 ± 0.128 | 0.805 ± 0.063 | 0.663 ± 0.470 |
| XGBoost | 0.684 ± 0.154 | 0.880 ± 0.058 | 0.566 ± 0.421 |

- **Read the balanced-accuracy column.** Dairy is 2,467 of the 3,680 samples, so
  answering "dairy" to everything scores 0.67 accuracy. Balanced accuracy weights the
  seven categories equally; its chance level is 1/7 = 0.143.
- **One decision rule for all three.** The predicted category is the one with the
  largest probability divided by that category's frequency in the fold's training samples
  ([which category is predicted](../workflow/evaluation.md#which-category-is-predicted)).
  Log-loss uses the probabilities unchanged.
- **No ranking.** The three means are 0.021 apart; the fold-to-fold standard deviation is
  0.13–0.15. [Comparing learners](comparison.md) has the detail.

### Per category

Pooled out-of-fold recall, from `metrics/per_class_recall_oof.csv`. The file lists the
confusions of the learner with the highest mean recall, here XGBoost:

| class | n | TabPFN | random forest | XGBoost | XGBoost mistakes it for |
|---|---:|---:|---:|---:|---|
| `dairy` | 2467 | 0.919 | 0.848 | 0.943 | fermented_grains, fruits_and_vegetables |
| `fermented_beverages` | 422 | 0.777 | 0.846 | 0.905 | fermented_grains, fruits_and_vegetables |
| `fermented_meat` | 154 | 0.870 | 0.844 | 0.831 | meat, dairy |
| `fruits_and_vegetables` | 224 | 0.750 | 0.723 | 0.830 | fermented_beverages, fermented_grains |
| `meat` | 197 | 0.812 | 0.711 | 0.756 | fish, fruits_and_vegetables |
| `fish` | 141 | 0.674 | 0.837 | 0.695 | meat, fruits_and_vegetables |
| `fermented_grains` | 75 | 0.360 | 0.360 | 0.293 | dairy, fermented_beverages |
| **mean (pooled)** | 3680 | **0.738** | **0.738** | **0.751** | |

The mean of a recall column is balanced accuracy over the pooled predictions. It is not
the fold average above (0.738 against 0.690 for TabPFN): the folds differ in size
(550 / 1,280 / 741 / 762 / 347 samples), and each fold's balanced accuracy averages only
the categories present in its test set. Pooled, XGBoost is ahead; averaged over the
folds, TabPFN.

![Out-of-fold predictions by class and method](../assets/cfmd_out_of_fold_by_class.png)

!!! warning "`fermented_beverages`: one dataset decides the row"

    375 of the 422 samples come from one dataset, held out in fold 4. The training part
    of that fold has 35 `fermented_beverages` samples, from two other datasets. Under the
    default rule the three learners assign most of the held-out dataset to
    `fermented_beverages`: TabPFN 323 of 375, the forest 343, XGBoost 367. With the
    largest probability as the rule the counts are 261, 10 and 9: the forest puts most of
    it in `fermented_grains`, XGBoost in dairy. For the two tree learners the row rests on
    the decision rule. It measures transfer from two small studies to one large one, and
    it depends on the split: with the folds of version 1.6.0, all three put most of the
    dataset in `fermented_grains` and recalled less than 0.09 of the row.

- **`fermented_grains`**: 75 samples in three datasets (40, 30 and 5). The 40 and the 5
  are held out together in fold 5, so that fold trains on the other 30, from one
  dataset. Recall 0.29–0.36. The learners emit the label 125–230 times, 22–27 of
  them correctly; most of the others are dairy samples.
- **Where the learners differ by more than 0.1**: `fermented_beverages` (TabPFN 0.777,
  XGBoost 0.905), `fruits_and_vegetables` (XGBoost 0.830, the others 0.72–0.75), `meat`
  (forest 0.711, TabPFN 0.812) and `fish` (forest 0.837, the others 0.67–0.70).
- **Confusions** follow substrate and flora: `fermented_meat` with `meat`, `meat` and
  `fish` with each other, `fermented_grains` with `fermented_beverages` and dairy. The
  most common error of all three is a dairy sample called `fermented_grains`: 65
  (XGBoost) to 162 (forest) times.

### Per fold

![Balanced accuracy per outer fold](../assets/cfmd_per_group_balanced_accuracy.png)

| fold | n test | TabPFN | random forest | XGBoost |
|---|---:|---:|---:|---:|
| 1 | 550 | 0.851 | 0.781 | 0.845 |
| 2 | 1280 | 0.550 | 0.525 | 0.478 |
| 3 | 741 | 0.822 | 0.825 | 0.831 |
| 4 | 762 | 0.662 | 0.599 | 0.623 |
| 5 | 347 | 0.564 | 0.614 | 0.644 |

- No learner is ahead in every fold.
- Within a fold the three are at most 0.08 apart. Across folds each spans 0.30–0.37.
- Each fold holds out 11 or 12 whole datasets; which datasets land together decides much
  of the score. Fold 2 is the lowest for all three: its test set is 1,115 dairy samples
  out of 1,280, but its balanced accuracy averages five categories, and two of them are
  one small dataset each that the learners barely recognise: 21 `fermented_beverages`
  samples (recall 0 for all three) and 30 `fermented_grains` (0–0.37). Its accuracy is
  0.84–0.91.
- Quote the mean with the spread beside it.

### Which taxa

Selection is nested: it runs inside every outer fold, on that fold's training part alone,
over the full table of 7,847 SGBs. The number it keeps varies from fold to fold: 80, 100,
125, 125 and 300 SGBs in folds 1 to 5. The 15 SGBs in `metrics/selected_features.csv` are
the final model's selection, fitted on all the training data.

SHAP is computed for TabPFN, the learner with the highest balanced accuracy averaged over
the folds, refitted on those 15 SGBs, over 100 training samples
(`importance.tabpfn_shap_max_rows`).

![Mean absolute SHAP value of the final TabPFN model over its 15 selected features](../assets/cfmd_shap_importance.png)

| taxon | mean \|SHAP\| |
|---|---:|
| *Streptococcus thermophilus* | 0.034 |
| *Lactococcus lactis* | 0.026 |
| *Lactococcus cremoris* | 0.025 |
| *Saccharomyces cerevisiae* | 0.023 |
| *Lactobacillus helveticus* | 0.020 |
| *Lactobacillus delbrueckii* | 0.020 |
| *Latilactobacillus sakei* | 0.016 |
| *Pantoea agglomerans* | 0.014 |

The global ranking does not say which category a taxon speaks for. Per category, the
taxa that move its predicted probability most:

![Most influential taxa per food category, final TabPFN model](../assets/cfmd_shap_by_class.png)

Bar length is the mean |SHAP value| for that category. Colour is the sign of the
Spearman correlation between the taxon's value and its SHAP value (`direction_rho` in
`metrics/shap_class_contributions.csv`): blue, more of the taxon raises the category's
probability; red, it lowers it. The figure is `importance_by_class` from the report's
Feature Importance section ([step 19](../workflow/structure.md#the-19-steps)), drawn
from this run's saved SHAP values.

| category | more of it raises P(category) | more of it lowers P(category) |
|---|---|---|
| `dairy` | *S. thermophilus*, *L. cremoris*, *L. lactis*, *L. helveticus* | *S. cerevisiae* |
| `fermented_beverages` | *S. cerevisiae* | *L. lactis*, *S. thermophilus*, *L. delbrueckii*, *L. helveticus* |
| `fermented_grains` | *L. delbrueckii*, *S. cerevisiae* | *S. thermophilus*, *L. cremoris*, *L. helveticus* |
| `fermented_meat` | *L. sakei* | *S. thermophilus* |
| `fish` | *Psychrobacter immobilis*, *Acinetobacter harbinensis* | *S. thermophilus*, *L. lactis* |
| `fruits_and_vegetables` | *Pantoea agglomerans* | *L. cremoris*, *S. cerevisiae*, *L. lactis*, *S. thermophilus* |
| `meat` | *Pseudomonas paraversuta*, *Carnobacterium divergens*, *A. harbinensis* | *L. lactis*, *S. thermophilus* |

- The table lists each category's top five taxa by mean |SHAP value|, except four
  whose correlation is below 0.3 in absolute value (*L. lactis*, *P. paraversuta* and
  *C. divergens* for `fermented_meat`, *Brochothrix thermosphacta* for `fish`): their
  SHAP values do not follow their abundance in one direction.
- The dairy starter bacteria (*S. thermophilus*, the *Lactococcus* species,
  *L. helveticus*) count for dairy and against most other categories: *S. thermophilus*
  lowers all six.
- Each other category has its own marker: *S. cerevisiae* for fermented beverages,
  *L. delbrueckii* for fermented grains, *L. sakei* for fermented meat,
  *P. agglomerans* for fruits and vegetables, *P. immobilis* for fish, *P. paraversuta*
  and *C. divergens* for meat.
- The SGB table carries eukaryotic bins (`EUK` ids) alongside the bacterial ones, hence
  the yeast.

### What the run cost

From `metrics/timings.csv`:

| learner | tuning, summed over the 5 outer folds | final model |
|---|---:|---:|
| TabPFN | 3.0 min | 0.6 min |
| Random forest | 9.3 min | 1.5 min |
| XGBoost | 10.2 min | 1.8 min |

- Per fold: TabPFN 0.6–0.7 min, the forest 1.6–2.6 min, XGBoost 1.9–2.4 min. The top
  of each range is fold 5, whose selection kept 300 SGBs.
- The final model is tuned once on all the training data, before the outer folds run.
- TabPFN is not trained: the training table is passed as context at prediction time, so
  its tuning time is the cost of fitting its one fixed setting once on the training rows,
  only to check that it runs.

| stage | wall clock |
|---|---:|
| start-up, import, preprocessing, final selection | 2.5 min |
| final models, three learners | 3.9 min |
| outer loop: per-fold selection, tuning (22.5 min) and scoring | 28.0 min |
| SHAP and the report | 17.2 min |
| **total** | **52 min** |

### Reproducing it

```bash
mkdir -p out ~/.cache/tabpfn
docker run --rm --gpus all --user "$(id -u):$(id -g)" -e TABPFN_TOKEN \
  -v "$HOME/.cache/tabpfn:/work/.cache/tabpfn" -v "$PWD/out:/work/out" \
  ghcr.io/ilivius/tabflux:1.7.0 Rscript scripts/run_multi_tax_levels.R config_cfmd_category.yaml
```

About 52 min on a 16-core Threadripper with one RTX 4090. Only TabPFN uses the card;
the forest, XGBoost, the feature selection and most of the SHAP pass are CPU work (each
SHAP call on TabPFN spends most of its time starting a fresh process), so the rows of
the timing tables scale with different hardware.

The numbers depend on two settings that follow the machine. Both are `auto` in the
shipped config and came to 32 on that machine. `execution.num_jobs`, the number of
worker processes that tune the R learners (one per dataset, up to the machine's 32
threads), also sets how many XGBoost settings are tried at once. `execution.num_threads`
divided by `num_jobs` is the number of threads each XGBoost fit gets, and XGBoost's
probabilities can differ in the last digits with another number of threads. To get the
same numbers on another machine, copy `config_cfmd_category.yaml` to `my_config.yaml`,
set `num_threads: 32` and `num_jobs: 32` there and mount it into the container as in
[Smaller and faster](../getting-started/quick-start.md#smaller-and-faster) (the command
above runs the image's own copy).

On a machine with fewer cores, the future package, which starts the workers, can refuse
to start 32 of them (it allows at most three per core the run may use), and the run then
stops when the tuning begins. `-e R_PARALLELLY_MAXWORKERS_LOCALHOST=1,32` raises that
limit to 32 per core; the run then warns about the extra workers, which share the cores
and make the run slower:

```bash
mkdir -p out ~/.cache/tabpfn
docker run --rm --gpus all --user "$(id -u):$(id -g)" -e TABPFN_TOKEN \
  -e R_PARALLELLY_MAXWORKERS_LOCALHOST=1,32 \
  -v "$HOME/.cache/tabpfn:/work/.cache/tabpfn" -v "$PWD/out:/work/out" \
  -v "$PWD/my_config.yaml:/work/my_config.yaml:ro" \
  ghcr.io/ilivius/tabflux:1.7.0 Rscript scripts/run_multi_tax_levels.R my_config.yaml
```

TabPFN's probabilities can differ slightly on another GPU (see
[Random numbers](../workflow/learners.md#random-numbers)).

The figures on this page are written by the run itself, at print resolution, into
`figures/` next to `metrics/`, as PNG and SVG both.
The across-level summary lands in
`<date>_<id>_<version>_multi_tax_results/lodo_metrics_all_tax_levels.png` (and `.svg`).
