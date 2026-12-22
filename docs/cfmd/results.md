# Results

**What this page covers.** The results of the cFMD case study, `config_cfmd_category.yaml`:
3,680 food metagenomes from 57 public datasets in seven food categories
([Carlino et al. 2024](https://doi.org/10.1016/j.cell.2024.07.039)), classified from
their species-level genome bins (SGBs), MetaPhlAn 4's species unit, by TabPFN, a random
forest and XGBoost. It gives scores, errors per category and per fold, the final model's
taxa, run time and how to reproduce the run.

**The problem.** Dairy is 2,467 of the 3,680 samples, so answering "dairy" for every
sample already gives 0.670 accuracy. Three categories (`fermented_beverages`, `fish`,
`fermented_grains`) come from three or four datasets each
([The database](database.md#how-the-categories-are-distributed)), and the outer folds
hold out whole datasets, so their scores measure how a model transfers between a few
studies.

**How TabFlux handles it.** The headline measure is balanced accuracy, the mean of the
per-category recalls (chance level 1/7 = 0.143;
[Brodersen et al. 2010](https://doi.org/10.1109/ICPR.2010.764)), given with its spread
across the five folds and broken down [per category](#per-category) and
[per fold](#per-fold). SHAP values of the final model show [which taxa](#which-taxa)
move each category's probability.

## The run

Settings: [The case study at a glance](index.md#the-case-study-at-a-glance); their
reasons: [Running it](running.md). Source: one run of `config_cfmd_category.yaml`, cFMD
case study (cFMD v1.3.2, SGB), TabFlux 1.7.0. Tables name their source; figures are the
run's print copies in `figures/`
([The run folder](../reference/output.md#the-run-folder)). The counts in the
`fermented_beverages` box and the bullets under Tables 2 and 4 come from
`metrics/oof_predictions.csv`, one row per sample and learner with the dataset, the true
and predicted category and the probabilities. The report prints the constant taxa per
fold and the SHAP prediction calls (Benchmark and Feature Importance sections).

## Scores

**Table 1.** Balanced accuracy, accuracy and log-loss of each learner: mean ± standard
deviation over the five outer folds (`metrics/benchmark_metrics_spread.csv`).

| learner | balanced accuracy | accuracy | log-loss |
|---|---:|---:|---:|
| TabPFN | 0.705 ± 0.129 | 0.864 ± 0.067 | 0.485 ± 0.339 |
| random forest | 0.657 ± 0.138 | 0.812 ± 0.068 | 0.698 ± 0.407 |
| XGBoost | 0.681 ± 0.146 | 0.882 ± 0.059 | 0.576 ± 0.406 |

Columns: accuracy is the share of samples predicted correctly; both accuracies run from 0
to 1, higher is better. Log-loss, the mean of -ln(probability given to the true
category), is 0 when perfect and ln 7 = 1.95 for seven equal probabilities; lower is
better ([What gets reported](../workflow/evaluation.md#what-gets-reported)).

- **One decision rule for all three**: the predicted category is the one with the
  largest probability divided by its share of the fold's training samples
  ([Which category is predicted](../workflow/evaluation.md#which-category-is-predicted)).
  Log-loss uses the probabilities unchanged.
- **No overall ranking.** The three means lie at most 0.049 apart, against a fold-to-fold
  standard deviation of 0.13–0.15. TabPFN is ahead of the random forest in all five folds
  and of XGBoost in three ([Per fold](#per-fold)). Five folds that share training data
  are too few for a formal test, so no overall ranking is claimed
  ([Comparing learners](comparison.md#per-fold)).

### Per category

**Table 2.** Recall per category, the share of its samples predicted as that category,
pooled over the test parts of the five folds (`metrics/per_class_recall_oof.csv`).

| category | n | TabPFN | random forest | XGBoost | TabPFN mistakes it for |
|---|---:|---:|---:|---:|---|
| `dairy` | 2,467 | 0.942 | 0.867 | 0.950 | fermented_grains, fruits_and_vegetables |
| `fermented_meat` | 154 | 0.877 | 0.838 | 0.831 | meat, dairy |
| `meat` | 197 | 0.797 | 0.721 | 0.782 | fish, fruits_and_vegetables |
| `fermented_beverages` | 422 | 0.780 | 0.841 | 0.912 | fermented_grains, dairy |
| `fruits_and_vegetables` | 224 | 0.723 | 0.750 | 0.777 | dairy, fish |
| `fish` | 141 | 0.709 | 0.794 | 0.709 | meat, fruits_and_vegetables |
| `fermented_grains` | 75 | 0.533 | 0.213 | 0.293 | dairy, fermented_beverages |
| **mean (pooled)** | 3,680 | **0.766** | **0.718** | **0.751** | |

Rows follow TabPFN's recall; the last column gives TabPFN's two most frequent wrong
labels, because the file describes the learner with the highest pooled mean recall (for
`fermented_grains`, `fruits_and_vegetables` ties with `fermented_beverages`, 8 samples
each).

The mean row, the pooled balanced accuracy (`metrics/oof_metrics.csv`), scores each
sample once, by the model of the fold that held it out. It differs from the fold mean of
Table 1 (TabPFN 0.766 against 0.705) because the folds differ in size and each tests only
some of the categories (Table 3;
[What gets reported](../workflow/evaluation.md#what-gets-reported)). The three learners
come in the same order both ways.

<figure markdown="span">
  ![Three panels, one per learner, with a stacked bar per food category: the share of its samples predicted correctly (blue) and wrongly (red).](../assets/figures/cfmd_category_out_of_fold_by_class.png){ width="720" loading=lazy }
  <figcaption>Figure 1. Out-of-fold predictions per food category, one panel per learner
  (random forest, TabPFN and XGBoost, from the top): the share of each category's samples
  labelled correctly (blue, TRUE) and wrongly (red, FALSE), pooled over the test parts of
  the five outer folds; the blue share is the recall of Table 2. cFMD case study (cFMD
  v1.3.2, SGB, default decision rule), TabFlux 1.7.0. fermented_grains is the weakest
  category for all three learners; every other category reaches 0.709 or more with every
  learner.</figcaption>
</figure>

!!! warning "`fermented_beverages`: one dataset decides the row"

    375 of the 422 samples come from one dataset, `MortensenS_xxxx` (cFMD's name; the
    release gives no year), held out in fold 4, whose training part has 35
    `fermented_beverages` samples from two other datasets. Under the default rule the
    learners assign most of the held-out dataset to `fermented_beverages`: TabPFN 325 of
    375, the forest 342, XGBoost 368. Under the largest probability: 259, 11 and 8; the
    forest puts most of it in `fermented_grains` (271), XGBoost in `dairy` (365). For the
    two tree learners the row rests on the decision rule. It measures transfer from two
    small studies to one large one and depends on the split
    ([Grouping and fold size](../workflow/grouping.md#when-it-does-not-work-and-what-to-do-instead)).
    With the folds of TabFlux 1.6.0, all three put most of the dataset in
    `fermented_grains` and recalled less than 0.09 of the row (the
    [1.6.0 version of this page](https://github.com/iLivius/TabFlux/blob/v1.6.0/docs/cfmd/results.md);
    [What's new in 1.7.0](../about/whats-new.md#the-case-study)).

- **`fermented_grains`**: 75 samples in three datasets (40, 30 and 5). The 40 and the 5
  are held out together in fold 5, so that fold trains on the other 30, from one dataset.
  The learners give the label 131–172 times, 16–40 of them correctly; half or more of the
  others are dairy samples. Fold 5's inner folds hold out whole datasets too, so one of
  them trains without any `fermented_grains` sample; the report warns about it for the
  feature selection and the tuning of the forest and XGBoost
  ([Grouped designs](../troubleshooting.md#grouped-designs)).
- **The learners differ by more than 0.1** only on `fermented_grains` and
  `fermented_beverages`.
- **Confusions** follow substrate and flora: `fermented_meat` with `meat`, `meat` and
  `fish` with each other, `fermented_grains` with `fermented_beverages` and `dairy`. The
  most common error of all three is a dairy sample called `fermented_grains`: 58 (TabPFN)
  to 112 (forest) times.

### Per fold

**Table 3.** Test samples of each category in each outer fold; each sample is tested once,
in the fold that holds out its dataset (`metrics/fold_metrics.csv`, columns
`class_counts` and `heldout_group`).

| | fold 1 | fold 2 | fold 3 | fold 4 | fold 5 |
|---|---:|---:|---:|---:|---:|
| datasets held out | 12 | 12 | 11 | 11 | 11 |
| `dairy` | 356 | 1,115 | 520 | 250 | 226 |
| `fermented_beverages` | 0 | 21 | 0 | 387 | 14 |
| `fermented_grains` | 0 | 30 | 0 | 0 | 45 |
| `fermented_meat` | 31 | 57 | 16 | 50 | 0 |
| `fish` | 79 | 0 | 57 | 5 | 0 |
| `fruits_and_vegetables` | 18 | 0 | 89 | 55 | 62 |
| `meat` | 66 | 57 | 59 | 15 | 0 |
| test samples | 550 | 1,280 | 741 | 762 | 347 |

A 0 means the category is absent from that fold's test part and does not enter its
balanced accuracy (fold 5 averages four categories). Every category is tested in at least
two folds, so every training part holds all seven.

**Table 4.** Balanced accuracy per outer fold (`metrics/fold_metrics.csv`), with the
categories the fold tests and the taxa its own feature selection kept on its training
part (`outer_fold_NN/selected_features.csv`). A random guess scores 1/7 = 0.143 in every
fold.

| fold | categories tested | taxa selected | TabPFN | random forest | XGBoost |
|---:|---:|---:|---:|---:|---:|
| 1 | 5 | 80 | 0.848 | 0.774 | 0.808 |
| 2 | 5 | 175 | 0.566 | 0.523 | 0.486 |
| 3 | 5 | 175 | 0.833 | 0.832 | 0.843 |
| 4 | 6 | 125 | 0.673 | 0.596 | 0.620 |
| 5 | 4 | 250 | 0.607 | 0.558 | 0.648 |

<figure markdown="span">
  ![Three bar charts, one per learner, of balanced accuracy per outer fold, with a mean line and a chance line at 0.14; fold 2 is lowest in all three.](../assets/figures/cfmd_category_per_group_balanced_accuracy.png){ width="720" loading=lazy }
  <figcaption>Figure 2. Balanced accuracy of each outer fold, one panel per learner. The
  label above a bar is the fold's number of test samples; the axis label gives the number
  of datasets (groups) it holds out. Folds are ordered by the three learners' mean,
  lowest on the left. Dashed red line: the learner's mean over the five folds. Dotted grey
  line: chance, 1/7 = 0.143 (printed 0.14). cFMD case study (cFMD v1.3.2, SGB), TabFlux
  1.7.0. Fold 2 is lowest for all three learners.</figcaption>
</figure>

- No learner is ahead in every fold: TabPFN is highest in folds 1, 2 and 4, XGBoost in
  folds 3 and 5.
- Within a fold the three learners are at most 0.090 apart; across folds each spans
  0.28–0.36. The three learners' mean per fold runs from 0.525 (fold 2) to 0.836
  (fold 3): which datasets a fold holds out moves the score more than which learner is
  used.
- Fold 2 averages five categories, two of them one small dataset each that the learners
  barely recognise: 21 `fermented_beverages` samples (XGBoost recognises one, the others
  none) and 30 `fermented_grains` (recall 0–0.33). Its accuracy is 0.86–0.92, because
  most of its test samples are dairy (Table 3).

### Which taxa

The scores above come from the fold models, the taxa and SHAP values below from the final
model, selected and tuned once on all 3,680 samples
([Evaluation design](../workflow/evaluation.md), Figure 1 there).

Inside every outer fold, feature selection leaves out the taxa constant in the training
part (462–1,407 of the 7,285 taxa with reads), ranks the rest by information gain,
passes at most 2,500 to random-forest elimination and keeps 80–250 taxa (Table 4). On
all samples it keeps 175 for the final model: 170 SGBs and five eukaryotic taxa (`EUK`
ids), listed in `metrics/selected_features.csv`. How many taxa it keeps changes with the
random seed
([Filtering and feature selection](../workflow/data-preparation.md#filtering-and-feature-selection)).

SHAP explains TabPFN, the learner with the highest mean balanced accuracy, refitted on
its 175 taxa. It explains 100 training samples drawn at random, not stratified by
category (`importance.tabpfn_shap_max_rows`); each value is averaged over 25 random
combinations of the other taxa (`importance.tabpfn_shap_sample_size`). A SHAP value is
one taxon's contribution to one category's predicted probability for one sample, in
probability units: 0.05 = five percentage points
([SHAP](../workflow/importance.md#shap)). The values are sampling estimates
([Štrumbelj and Kononenko 2014](https://doi.org/10.1007/s10115-013-0679-x)), so
near-equal values, such as *Pseudomonas paraversuta* and *Carnobacterium divergens*
(0.00489 and 0.00487), do not rank.

**Table 5.** The 15 of the final model's 175 taxa with the largest mean absolute SHAP
value, over the 100 explained samples and the seven categories
(`metrics/shap_importance.csv`, the full ranking; last column:
`metrics/shap_class_contributions.csv`).

| taxon | id | mean \|SHAP\|, all categories | category it moves most: mean \|SHAP\| there (ρ) |
|---|---|---:|---|
| *Streptococcus thermophilus* | SGB8002 | 0.0168 | `dairy`: 0.0565 (0.86) |
| *Lactococcus lactis* | SGB7985 | 0.0117 | `dairy`: 0.0374 (0.84) |
| *Latilactobacillus sakei* | SGB7248 | 0.0101 | `fermented_meat`: 0.0324 (0.42) |
| *Lactobacillus delbrueckii* | SGB7020 | 0.00679 | `dairy`: 0.0162 (0.78) |
| *Saccharomyces cerevisiae* | EUK4932 | 0.00659 | `fermented_beverages`: 0.0174 (0.50) |
| *Lactobacillus helveticus* | SGB7048 | 0.00628 | `dairy`: 0.0183 (0.79) |
| *Lactococcus cremoris* | SGB7984 | 0.00548 | `dairy`: 0.0152 (0.77) |
| *Pseudomonas paraversuta* | SGB12105 | 0.00489 | `meat`: 0.0109 (0.59) |
| *Carnobacterium divergens* | SGB7903 | 0.00487 | `meat`: 0.0132 (0.55) |
| *Staphylococcus equorum* | SGB7843 | 0.00436 | `dairy`: 0.0084 (0.64) |
| *Acinetobacter harbinensis* | SGB31329 | 0.00397 | `meat`: 0.0118 (0.58) |
| *Brochothrix thermosphacta* | SGB7517 | 0.00370 | `meat`: 0.00951 (0.61) |
| *Lacticaseibacillus paracasei* | SGB7142 | 0.00339 | `fermented_beverages`: 0.00672 (0.59) |
| *Photobacterium piscicola* | SGB9827 | 0.00329 | `fish`: 0.0114 (0.39) |
| *Psychrobacter immobilis* | SGB10459 | 0.00323 | `fish`: 0.00593 (0.60) |

Columns: mean |SHAP|, how far the taxon moves a category's predicted probability on
average, up or down. ρ is the Spearman (rank) correlation between the taxon's value and
its SHAP value for that category; every ρ here is 0.39 or more, so for each taxon more of
it raises the probability of the category it moves most.

<figure markdown="span">
  ![Horizontal bar chart of the mean absolute SHAP value of the 30 strongest of the final model's 175 taxa, Streptococcus thermophilus longest.](../assets/figures/cfmd_category_shap_importance.png){ width="720" loading=lazy }
  <figcaption>Figure 3. Mean absolute SHAP value of the 30 strongest of the 175 taxa of the
  final TabPFN model, over the 100 explained training samples and the seven categories.
  The axis title says "Shapley value", the same quantity. cFMD case study (cFMD v1.3.2,
  SGB), TabFlux 1.7.0. The first three taxa (<em>S. thermophilus</em>,
  <em>L. lactis</em>, <em>L. sakei</em>) reach 0.010 or more; the other 27 lie below
  0.007.</figcaption>
</figure>

The global ranking does not say which category a taxon speaks for; Figure 4, from the
report's Feature Importance section, shows each category's five strongest taxa
([The per-class figure](../workflow/importance.md#the-per-class-figure) says how to read
it).

<figure markdown="span">
  [![Seven panels, one per food category, each with the five taxa that move its probability most, blue bars raising and red bars lowering it, on one shared axis; Streptococcus thermophilus for dairy is longest, just past 0.05.](../assets/figures/cfmd_category_shap_by_class.png){ width="720" loading=lazy }](../assets/figures/cfmd_category_shap_by_class.png)
  <figcaption>Figure 4. The five taxa that move each category's predicted probability
  most, final TabPFN model. Bar length: mean |SHAP value| for that category, on one shared
  axis. Colour: sign of ρ (Table 5; <code>direction_rho</code> in
  <code>metrics/shap_class_contributions.csv</code>); blue: more of the taxon raises the
  probability, red: it lowers it. cFMD case study (cFMD v1.3.2, SGB), TabFlux 1.7.0.
  <em>S. thermophilus</em> moves P(dairy) by 0.057 on average (ρ = 0.86) and lowers the
  probability of the five other categories where it appears. Select the figure to open it
  at full size.</figcaption>
</figure>

**Table 6.** For each category, the taxa among its five strongest in Figure 4 whose SHAP
values follow their abundance in one direction (|ρ| of 0.3 or more), strongest first, and
how many of the 100 explained samples belong to the category
(`metrics/shap_class_contributions.csv`; explained samples: `metrics/shap_values.csv`,
their categories: `metrics/oof_predictions.csv`).

| category | explained samples | more of it raises P(category) | more of it lowers P(category) |
|---|---:|---|---|
| `dairy` | 63 | *S. thermophilus*, *L. lactis*, *L. helveticus*, *L. delbrueckii* | *L. sakei* |
| `fermented_beverages` | 11 | *S. cerevisiae* | *S. thermophilus*, *L. lactis*, *L. delbrueckii*, *L. helveticus* |
| `fermented_grains` | 2 | *L. delbrueckii*, *Levilactobacillus brevis*, *S. cerevisiae* | *S. thermophilus*, *L. lactis* |
| `fermented_meat` | 4 | *L. sakei*, *S. equorum*, *P. paraversuta*, *Leuconostoc carnosum* | *S. thermophilus* |
| `fish` | 5 | *P. piscicola*, *P. immobilis*, *Psychrobacter cryohalolentis*, *Photobacterium phosphoreum* | *S. thermophilus* |
| `fruits_and_vegetables` | 8 | *Acinetobacter junii*, *Pantoea agglomerans* | *S. thermophilus*, *L. lactis*, *L. cremoris* |
| `meat` | 7 | *C. divergens*, *A. harbinensis*, *P. paraversuta*, *B. thermosphacta*, *Pseudomonas weihenstephanensis* | – |

A category's directions describe how its probability moves over all 100 explained
samples, most of them dairy, not over that category's own samples. No taxon among a
category's five strongest has |ρ| below 0.3, so none is left out; *A. junii* sits at the
cut-off (ρ = 0.30).

- The dairy starter bacteria (*S. thermophilus*, the *Lactococcus* species,
  *L. helveticus*) count for dairy and against three to six of the other categories:
  *S. thermophilus* lowers all six.
- These are the model's markers, not proof of a food's flora: `fermented_grains` rests on
  three datasets and two explained samples, `fish` on four datasets and five samples, so a
  marker can be a study signal.

## What the run cost

**Table 7.** Minutes per learner for tuning and refitting the chosen setting
(`metrics/timings.csv`).

| learner | summed over the 5 outer folds (min) | per fold (min) | final model (min) |
|---|---:|---:|---:|
| TabPFN | 5.0 | 0.8–1.1 | 0.8 |
| random forest | 8.8 | 1.5–2.1 | 2.0 |
| XGBoost | 10.3 | 1.9–2.4 | 2.0 |

**Table 8.** Wall clock per stage, cFMD files already in the download cache, from the step
runner's console lines `== Step NN_<name> finished (…)`, which a run of your own prints
too. Total: the whole command, container start included; the rounded stage times do not
add up exactly to it.

| stage | step files | wall clock |
|---|---|---:|
| start-up, import, preprocessing, final selection | 01–12 | 2.6 min |
| final models, three learners | 13 | 4.7 min |
| outer loop: per-fold selection, tuning and refit, scoring | 14 | 30.3 min |
| prediction, saved metrics, SHAP and the report render | 15–19 and the render | 33.0 min |
| **total** | | **1 h 11 min** |

- The top of each per-fold range is fold 5, whose selection kept the most taxa (250).
- SHAP (step 19) took 32.8 min of the last stage: 100 explained samples, with 101
  TabPFN prediction calls
  ([Cost, and how to bound it](../workflow/importance.md#cost-and-how-to-bound-it)).
- TabPFN is not trained: it receives the training table as context when it predicts
  ([Hollmann et al. 2025](https://doi.org/10.1038/s41586-024-08328-6)), and it has one
  fixed setting. Its line in Table 7 is the cost of fitting that setting twice per
  training part, as a check that it runs and as the refit; the final model took 45 s.
- Some parts run on the GPU, others on the CPU, so other hardware changes the times
  unevenly ([What it costs](running.md#what-it-costs) describes the machine).

## Reproducing it

```bash
mkdir -p out ~/.cache/tabpfn
docker run --rm --gpus all --user "$(id -u):$(id -g)" -e TABPFN_TOKEN \
  -v "$HOME/.cache/tabpfn:/work/.cache/tabpfn" -v "$PWD/out:/work/out" \
  ghcr.io/ilivius/tabflux:1.7.0 Rscript scripts/run_multi_tax_levels.R config_cfmd_category.yaml
```

XGBoost's results depend on `execution.num_threads` and `execution.num_jobs`:
`num_jobs` decides how many XGBoost settings are tried at once and, with `num_threads`,
how many threads each fit gets
([Random numbers](../workflow/learners.md#random-numbers)). Both are `auto` in the
shipped config and came to 32 on the machine of this run
([Parallelism](../workflow/learners.md#parallelism)). To get the same numbers on another
machine, copy `config_cfmd_category.yaml` to `my_config.yaml`, set `num_threads: 32` and
`num_jobs: 32` there and mount it as in
[Smaller and faster](../getting-started/quick-start.md#smaller-and-faster) (the command
above runs the image's own copy).

The future package allows at most three workers per core the run may use, so
`num_jobs: 32` on 10 or fewer cores stops the run in step 09 (Define Task), before any
model is fitted, with a message naming the limit and the settings to change.
`-e R_PARALLELLY_MAXWORKERS_LOCALHOST=1,32` raises the limit to 32 per core; the run then
warns about the extra workers, which share the cores and slow it down, and gives the same
numbers:

```bash
mkdir -p out ~/.cache/tabpfn
docker run --rm --gpus all --user "$(id -u):$(id -g)" -e TABPFN_TOKEN \
  -e R_PARALLELLY_MAXWORKERS_LOCALHOST=1,32 \
  -v "$HOME/.cache/tabpfn:/work/.cache/tabpfn" -v "$PWD/out:/work/out" \
  -v "$PWD/my_config.yaml:/work/my_config.yaml:ro" \
  ghcr.io/ilivius/tabflux:1.7.0 Rscript scripts/run_multi_tax_levels.R my_config.yaml
```

TabPFN's probabilities can differ slightly on another GPU
([Random numbers](../workflow/learners.md#random-numbers)).

## References

1. Brodersen KH, Ong CS, Stephan KE, Buhmann JM (2010). The balanced accuracy and its
   posterior distribution. *20th International Conference on Pattern Recognition*,
   3121–3124. <https://doi.org/10.1109/ICPR.2010.764>
2. Carlino N, Blanco-Míguez A, Punčochář M, et al. (2024). Unexplored microbial diversity
   from 2,500 food metagenomes and links with the human microbiome. *Cell*
   187(20):5775–5795. <https://doi.org/10.1016/j.cell.2024.07.039>
3. Hollmann N, Müller S, Purucker L, Krishnakumar A, Körfer M, Hoo SB, Schirrmeister RT,
   Hutter F (2025). Accurate predictions on small data with a tabular foundation model.
   *Nature* 637:319–326. <https://doi.org/10.1038/s41586-024-08328-6>
4. Štrumbelj E, Kononenko I (2014). Explaining prediction models and individual
   predictions with feature contributions. *Knowledge and Information Systems*
   41:647–665. <https://doi.org/10.1007/s10115-013-0679-x>
