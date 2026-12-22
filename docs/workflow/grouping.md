# Grouping and fold size

**What this page covers.** How `dataset.group` and `evaluation.outer` decide what a test
fold holds when samples come from several studies, sites or fields; when leaving one
group out fails; how to read the scores per held-out group.

**The problem.** Samples from one study share a site, protocol and sequencing run, so
under random folds a test sample has neighbours from its own study in the training part,
and the score overstates how the model does on a new study ([Roberts et al.
2017](https://doi.org/10.1111/ecog.02881); [Wirbel et al.
2021](https://doi.org/10.1186/s13059-021-02306-1)). Holding out whole groups fixes that,
but a held-out group with a single class scores that class alone, and in cFMD v1.3.2, 96
of the 109 datasets hold one food category ([Carlino et al.
2024](https://doi.org/10.1016/j.cell.2024.07.039); [The
database](../cfmd/database.md#how-the-categories-are-distributed)).

**How TabFlux handles it.** With a grouping column set, no split divides a group, and
`evaluation.outer` sets how many groups a test fold holds, from one (`lodo`) to a share of them (`cv`), so
single-class groups can still be scored ([When it does not
work](#when-it-does-not-work-and-what-to-do-instead)). The report shows the groups and
folds before fitting ([What the report checks](#what-the-report-checks)) and one score
per held-out group after ([Reading the per-group
results](#reading-the-per-group-results)).

## Where groups stay whole

`dataset.group` names the metadata column whose values are never split across folds. It
does not switch leave-one-dataset-out on: `evaluation.outer` decides how the groups form
the folds. Step 09 (Define Task) takes
the column out of the features, so no model sees the study label.

**Table 1.** The four splits a run makes, with and without a grouping column.

| split | report section | with `dataset.group` | without |
|---|---|---|---|
| internal test set (`evaluation.test_split`) | Define Task | whole groups; the fraction counts groups | a draw within each class |
| outer folds (`evaluation.outer`) | Define Task, once for every learner | whole groups, not balanced by class (mlr3 cannot group and stratify at once) | stratified by class; fold count capped by the rarest class |
| feature-selection folds (`preprocessing.selecting`) | Feature Selection; Benchmark (nested outer folds) | whole groups | stratified by class |
| inner tuning folds (`evaluation.inner`) | Train Models; Benchmark | whole groups ([The inner loop](evaluation.md#4-the-inner-loop)) | k-fold or repeated k-fold, stratified by class |

A grouped design that cannot work stops the run early: in step 03, `outer: lodo` without
a grouping column; in step 05, a column missing from the metadata or with empty values
after filtering; in step 09, before any selection or tuning, a single group in the
training data or in a nested outer fold's training part. For data from one study or
site, set `dataset.group: ""`; changing `evaluation.outer` alone does not help
([Troubleshooting: Grouped designs](../troubleshooting.md#grouped-designs)).

## The menu

mlr3 keeps groups whole ([Lang et al. 2019](https://doi.org/10.21105/joss.01903)), and
the fold count is capped at the number of groups ([Evaluation design, section
2](evaluation.md#2-how-is-the-training-data-scored), which also says what a test part
holds).

**Table 2.** Each value of `evaluation.outer` on grouped data; "one row is" is what a
row of `metrics/lodo_metrics.csv` stands for.

| `evaluation.outer` | each group is tested | one row is | use it when |
|---|---|---|---|
| `lodo` | once | one group, by name | every group holds the classes being predicted |
| `loo` | once | one group | as `lodo` (the same folds); only `lodo` stops without a grouping column |
| `cv` | once | one fold of several groups, joined by `;` | groups are many, small or hold one class |
| `repeated_cv` | once per repeat | one fold of one repeat | the fold assignment visibly moves the numbers |
| `subsampling` | 0 to `outer_repeats` times | one split | a cheaper middle ground; not every group gets a score |

`cv` and `repeated_cv` deal the groups out by count, not by size, so test folds can
differ several-fold in samples (347–1,280 in the case study).

## Configuring a real leave-one-dataset-out

```yaml
dataset:
  group: "study"      # the grouping column in the metadata
evaluation:
  outer: "lodo"       # one fold per group
  nested: true
```

The amplicon demo (`config_metaflux_demo.yaml`) sets `group: "field"` and `outer:
"lodo"`, so each field is scored by a model that never saw it, as microbiome
meta-analyses do with studies ([Thomas et al.
2019](https://doi.org/10.1038/s41591-019-0405-7); [Wirbel et al.
2019](https://doi.org/10.1038/s41591-019-0406-6)). The template `config.yaml` ships
`outer: "lodo"`; without the key a config falls back to `cv` with 10 folds.

## When it does not work, and what to do instead

Leave-one-dataset-out needs **every held-out group to contain the classes you are
predicting**. A single-class group gives a fold that measures only that class
([Brodersen et al. 2010](https://doi.org/10.1109/ICPR.2010.764); [Forman and Scholz
2010](https://doi.org/10.1145/1882471.1882479)):

- balanced accuracy equals that class's recall;
- on a binary target, AUC, PR-AUC and the recall or specificity of the missing class are
  undefined (NaN in the report, NA in `metrics/lodo_metrics.csv`); log-loss is not.

When no other group carries the class, the fold's model has never seen it. Step 09
(Define Task) warns before any training about single-class test folds and training parts
without a class. Inner folds hold out whole groups too, so a class found in one group is
missing from some inner training parts: with `preprocessing.learner_fallback` off,
`glmnet`, `svm` on a binary target and `adasyn` balancing then stop the run in step 10
(Prepare Modeling Inputs), before training. The stop names the fixes: merge or drop the
class (on two classes: add groups that carry it), set `learner_fallback: true`, or, when
the final models are unaffected and every outer training part keeps at least two samples
of each class, set `nested: false` ([Troubleshooting: Grouped
designs](../troubleshooting.md#grouped-designs)).

<figure markdown="span">
  ![Left: 57 squares, 46 outlined in red and 11 in green. Right: a grid of five folds by seven food categories with sample counts.](../assets/diagrams/lodo-vs-grouped-cv.svg){ width="720" loading=lazy }
  <figcaption>Figure 1. What a test fold holds under two outer designs
  (config_cfmd_category.yaml). Left: under outer lodo each of the 57 datasets is a test
  fold; the 46 outlined in red hold one food category. Right: the run's five grouped
  folds (outer cv); each cell is one category's test samples in one fold, "–" none
  (metrics/fold_metrics.csv). cFMD case study (cFMD v1.3.2, SGB), TabFlux 1.7.0. Every
  fold tests 4–6 of the 7 categories, and each category is tested in at least 2 folds,
  so every training part holds all seven.</figcaption>
</figure>

The fix is fold size, not grouping: keep `group` on the study column and set `outer: cv`
with a few folds, as the case study does (Figure 1).

**Table 3.** A few large folds against one fold per group; k is the number of folds.

| | few folds (e.g. `outer_folds: 3`) | many, up to one group per fold (`lodo`) |
|---|---|---|
| per test fold | many groups, several classes | few groups, down to one |
| training part | (k - 1)/k of the groups; the estimate leans pessimistic | nearly all groups, close to the final model |
| a class found in g groups | all g more likely in one test fold, whose training part then lacks the class (TabFlux warns) | absent from at least k - g of the k test folds |
| fold scores | few, each over many samples | many, noisier |

The training-part row follows [Arlot and Celisse
2010](https://doi.org/10.1214/09-SS054): a model trained on less data tends to score
lower than the final model. In the case study `fermented_grains` lives in 3 datasets, so
10 folds would leave it out of at least 7 test folds; the shipped 5 folds put it in
folds 2 and 5.

Outside the cFMD module (`input.cfmd.min_samples_per_dataset`) there is no group-size
filter: merge tiny or single-class groups in the metadata, and drop rare classes with
`preprocessing.min_samples_per_class` ([Class filter and
subsampling](data-preparation.md#class-filter-and-subsampling)).

## Reading the per-group results

A grouped run gives one row per learner and held-out group (or fold) in the Benchmark
section and in `metrics/lodo_metrics.csv`, plotted in
`figures/per_group_balanced_accuracy.png` ([What gets
reported](evaluation.md#what-gets-reported), Figure 2; [Per
fold](../cfmd/results.md#per-fold)).

**Table 4.** One row of `metrics/lodo_metrics.csv`: the random forest on held-out field
2, amplicon demo (PRJNA562911, genus), TabFlux 1.7.0.

| `n_test` | `class_counts` | balanced accuracy | recall | specificity | AUC | log-loss |
|---:|---|---:|---:|---:|---:|---:|
| 16 | Diseased=8; Healthy=8 | 0.750 | 0.500 | 1.000 | 0.859 | 0.680 |

Columns: `class_counts` gives the fold's test samples per class, zeros included; recall
is the share of the positive class (`dataset.positive_class`, here Diseased) called
positive, specificity the share of the other class called correctly (binary targets
only). All columns: [Output files: Metrics](../reference/output.md#metrics).
AUC 0.859 with recall 0.500: the field's samples are ranked fairly well, but half of its
diseased samples fall below the cut-off ([Calibration](evaluation.md#calibration) shows
why one correction cannot fix that per field).

!!! note "Names in the report"

    Under `lodo` the Benchmark heading reads `Performance per held-out '<column>' (each
    held out once):`; under the other designs `Outer-fold performance per held-out group
    of '<column>':`, and the figure is titled `Balanced accuracy per outer fold (<outer>
    grouped by '<column>')`. Under grouped `repeated_cv` or `subsampling`, a group held
    out alone in several folds is labelled `<group> (fold i)` in the figure and the
    cross-level table.

## What the report checks

**Table 5.** The printouts that show a grouped design before fitting.

| printout | report section | what to look for |
|---|---|---|
| `Grouping column (dataset.group): …` | Import Data | the column, and the `evaluation.outer` value that forms the folds |
| "Groups distribution", "Groups x target" | Preprocess Data | samples per group and class; single-class groups; classes in only one or two groups |
| "Task summary" (`Grouping column`, `Groups`), "Training groups distribution", "Training groups x target" | Define Task | the groups left for training |
| `Evaluation design: …` and the fold table (`iteration`, `n_train`, `n_test`, `heldout_group`) | Define Task | the groups and size of each test fold |
| note `Outer folds reduced from … to …` | Define Task | fewer groups than `outer_folds` (`cv`, `repeated_cv`) |

## Choosing, in one rule

**The folds must mimic how the model will meet new data** ([Roberts et al.
2017](https://doi.org/10.1111/ecog.02881)). For new samples from studies already
represented, random folds are honest (set `dataset.group: ""`). For samples from a study
that contributed nothing, only grouped folds are; the question is then how many groups
to hold out at once.

## References

1. Arlot S, Celisse A (2010). A survey of cross-validation procedures for model
   selection. *Statistics Surveys* 4:40–79. <https://doi.org/10.1214/09-SS054>
2. Brodersen KH, Ong CS, Stephan KE, Buhmann JM (2010). The balanced accuracy and its
   posterior distribution. *20th International Conference on Pattern Recognition*,
   3121–3124. <https://doi.org/10.1109/ICPR.2010.764>
3. Carlino N, Blanco-Míguez A, Punčochář M, et al. (2024). Unexplored microbial
   diversity from 2,500 food metagenomes and links with the human microbiome. *Cell*
   187(20):5775–5795. <https://doi.org/10.1016/j.cell.2024.07.039>
4. Forman G, Scholz M (2010). Apples-to-apples in cross-validation studies: pitfalls in
   classifier performance measurement. *ACM SIGKDD Explorations Newsletter* 12:49–57.
   <https://doi.org/10.1145/1882471.1882479>
5. Lang M, Binder M, Richter J, et al. (2019). mlr3: a modern object-oriented machine
   learning framework in R. *Journal of Open Source Software* 4:1903.
   <https://doi.org/10.21105/joss.01903>
6. Roberts DR, Bahn V, Ciuti S, Boyce MS, et al. (2017). Cross-validation strategies for
   data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography*
   40:913–929. <https://doi.org/10.1111/ecog.02881>
7. Thomas AM, Manghi P, Asnicar F, Pasolli E, et al. (2019). Metagenomic analysis of
   colorectal cancer datasets identifies cross-cohort microbial diagnostic signatures
   and a link with choline degradation. *Nature Medicine* 25:667–678.
   <https://doi.org/10.1038/s41591-019-0405-7>
8. Wirbel J, Pyl PT, Kartal E, Zych K, et al. (2019). Meta-analysis of fecal metagenomes
   reveals global microbial signatures that are specific for colorectal cancer. *Nature
   Medicine* 25:679–689. <https://doi.org/10.1038/s41591-019-0406-6>
9. Wirbel J, Zych K, Essex M, et al. (2021). Microbiome meta-analysis and cross-disease
   comparison enabled by the SIAMCAT machine learning toolbox. *Genome Biology* 22:93.
   <https://doi.org/10.1186/s13059-021-02306-1>
