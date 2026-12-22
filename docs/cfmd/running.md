# Running it

**What this page covers.** The two cFMD configurations shipped with the repository and
the image: the quick demo, `config_cfmd_demo.yaml`, which is the image's default command,
and the full food-category analysis, `config_cfmd_category.yaml`, whose numbers
[Results](results.md) reports. For each: input, command, design and its reasons, and what
it needs from the machine.

**The problem.** Samples of one cFMD study share origin, DNA extraction and sequencing
run, so a model scored on studies it was trained on overstates how well it recognises a
food from a new study ([Wirbel et al. 2021](https://doi.org/10.1186/s13059-021-02306-1)).
Holding out one study at a time (leave-one-dataset-out;
[Pasolli et al. 2016](https://doi.org/10.1371/journal.pcbi.1004977)) fails here: 46 of
the 57 datasets of the full run hold a single category
([The database](database.md#how-the-categories-are-distributed)), so 46 of 57 test folds
would each score one category. Dairy is two thirds of the samples, so plain accuracy
rewards favouring it.

**How TabFlux handles it.** Both configurations group by `dataset`, so no study is split,
and put several studies in each outer fold (`evaluation.outer: cv`), so every test part
holds several categories ([The full run](#the-full-run)). Feature selection and tuning
are repeated inside every outer fold, on its training part only
([Varma and Simon 2006](https://doi.org/10.1186/1471-2105-7-91)). The decision rule, not
resampling, handles the imbalance; the score is balanced accuracy, chance level 1/7 =
0.143 for seven categories ([Brodersen et al. 2010](https://doi.org/10.1109/ICPR.2010.764)).

## The two configurations

Both use species-level genome bins (SGBs), MetaPhlAn 4's species unit
([Blanco-Míguez et al. 2023](https://doi.org/10.1038/s41587-023-01688-w)), as features,
not aggregated; grouping column `dataset`; `outer: cv`; nested; at least 10 samples per
dataset and 50 per category; no class balancing, no calibration; the default decision
rule; TabPFN-3.5 (`runtime.tabpfn.model_version: v3.5`); and the SHAP settings for a
TabPFN model (25 random draws per value, at most 100 samples). SHAP ranks the taxa by how
far each moves the predicted probabilities. Raw keys:
[Configuration](../reference/configuration.md).

**Table 1.** The six settings in which the two configurations differ (code font), and
what each run then holds: cFMD demo and cFMD case study (cFMD v1.3.2, SGB), TabFlux 1.7.0.

| setting, or what the run holds | `config_cfmd_demo.yaml` | `config_cfmd_category.yaml` |
|---|---|---|
| `methods.pick` | `tabpfn`, `ranger` | `tabpfn`, `ranger`, `xgboost` |
| `input.cfmd.datasets` | 18 named datasets | `[]`: all 107 with a profile file |
| `evaluation.outer_folds` | 3 | 5 |
| `importance.shap_max_rows` | 100 | 300 |
| `execution.future_globals_max_gb` | 2 | 4 |
| `dataset.version` (part of the run folder's name) | `demo` | `category` |
| how it starts | the image's default command | named on the command line |
| after the cFMD filters | 18 datasets, 1,020 samples, 4,494 taxa | 65 datasets, 3,886 samples, 7,847 taxa |
| after step 06 (class filter, taxa without reads) | 4 categories, 891 samples, 18 datasets, 3,953 taxa | 7 categories, 3,680 samples, 57 datasets, 7,285 taxa |
| datasets per test fold | 6 | 11 or 12 |
| learner SHAP explains (best fold-mean balanced accuracy) | random forest | TabPFN |
| training samples SHAP explains | 100 | 100 |

`shap_max_rows` caps the samples SHAP explains for any learner; a TabPFN model is capped
again at `tabpfn_shap_max_rows` (100 in both), so both runs explain 100.
`future_globals_max_gb` limits the data sent to each parallel worker, in GB
([when to raise it](../reference/configuration.md#execution)). How each configuration
builds its table from the release: [Figure 2 on The database](database.md#how-tabflux-reads-it).

## The quick demo

`config_cfmd_demo.yaml` is a slice of the full analysis: 18 datasets, listed in the
configuration and chosen so that each of its four categories occurs in at least five.

**Table 2.** The four categories the demo keeps: samples after the class filter
(`preprocessing.min_samples_per_class: 50`) and how many of the 18 datasets hold each.

| category | samples | datasets |
|---|---:|---:|
| `dairy` | 447 | 7 |
| `fruits_and_vegetables` | 159 | 6 |
| `fermented_meat` | 154 | 7 |
| `meat` | 131 | 5 |

```bash
mkdir -p out ~/.cache/tabpfn
docker run --rm --gpus all --user "$(id -u):$(id -g)" -e TABPFN_TOKEN \
  -v "$HOME/.cache/tabpfn:/work/.cache/tabpfn" -v "$PWD/out:/work/out" \
  ghcr.io/ilivius/tabflux:1.7.0                   # the image's default command
```

`-e TABPFN_TOKEN` passes the Prior Labs token from your shell
([installation](../getting-started/installation.md)). The run time is on
[Quick start](../getting-started/quick-start.md#the-two-demos-at-a-glance).

<figure markdown="span">
  ![Two stacked bar charts, random forest above and TabPFN below, with the balanced accuracy of each of the demo's three outer folds, a dashed red mean line near 0.9 and a dotted grey chance line at 0.25.](../assets/figures/cfmd_demo_per_group_balanced_accuracy.png){ width="720" loading=lazy }
  <figcaption markdown="span">Figure 1. Balanced accuracy in each of the demo's three
  outer folds, one panel per learner; each fold holds out six whole datasets, and the
  label above a bar is its number of test samples. Folds are sorted by the two learners'
  mean, lowest on the left. Dashed red line: the learner's mean; dotted grey line: chance for four
  categories, 1/4 = 0.250. Fold 2 has no meat sample in its test part, so it averages
  three categories. cFMD demo (cFMD v1.3.2, SGB), TabFlux 1.7.0; means: random forest
  0.902, TabPFN 0.897.</figcaption>
</figure>

!!! warning "A demonstration of the machinery, not a result"

    Four categories over 891 samples, half of them dairy, settle nothing about food
    metagenomes; the run shows the pipeline end to end, from download to report. It
    scores higher than the full run (balanced accuracy 0.897–0.902 against 0.657–0.705)
    with four categories instead of seven, in datasets picked so that each occurs in five
    or more: the two cannot be compared.

## The full run

`config_cfmd_category.yaml` is the analysis [Results](results.md) reports (Table 1). Two
design choices follow from the [structure of the database](database.md):

- **Five grouped folds instead of leave-one-dataset-out.** A fold that holds out a
  single-category dataset scores that category alone: balanced accuracy reduces to its
  recall, and AUC (the area under the ROC curve) cannot be computed
  ([Grouping and fold size](../workflow/grouping.md#when-it-does-not-work-and-what-to-do-instead)
  draws both designs on these 57 datasets). With `outer: cv`, each of the five test folds
  holds 11 or 12 whole datasets. In the split this run draws
  (`execution.seed: 42`), every training part holds all seven categories and every test
  part four to six ([Per fold](results.md#per-fold)).
- **No class balancing, no calibration.** The default
  [decision rule](../workflow/evaluation.md#which-category-is-predicted) already corrects
  for the class frequencies; balancing on top corrects twice and over-predicts the small
  classes, so with `evaluation.prior_correction: true` a run whose `preprocessing.smote`
  names a balancing method stops. A SMOTE variant
  ([Chawla et al. 2002](https://doi.org/10.1613/jair.953)) would not fit anyway: it serves
  one minority class, so with more than two classes TabFlux replaces it by `balance`
  ([Class balancing](../workflow/data-preparation.md#class-balancing)). Platt scaling is
  fitted for binary targets only and applied only to an external test set, which these
  runs lack.

Inside each outer fold, the random forest and XGBoost rank their candidate settings on
5-fold cross-validation over whole training datasets; TabPFN has one setting and is
fitted once. `evaluation.inner: auto` picks k-fold, not leave-one-group-out, because the
run holds more than 10 datasets, counted on all samples, outer test parts included
([The inner loop](../workflow/evaluation.md#4-the-inner-loop)).

```bash
mkdir -p out ~/.cache/tabpfn
docker run --rm --gpus all --user "$(id -u):$(id -g)" -e TABPFN_TOKEN \
  -v "$HOME/.cache/tabpfn:/work/.cache/tabpfn" -v "$PWD/out:/work/out" \
  ghcr.io/ilivius/tabflux:1.7.0 Rscript scripts/run_multi_tax_levels.R config_cfmd_category.yaml
```

## What it costs

- **Hardware.** The manual's run times come from one workstation: a 16-core (32-thread)
  Threadripper with one RTX 4090. With `execution.num_threads: auto` a run uses its 32
  threads; `num_jobs: auto` starts one tuning worker per dataset, at most one per thread:
  32 in the full run (57 datasets), 18 in the demo
  ([Parallelism](../workflow/learners.md#parallelism)).
- **GPU.** Only TabPFN uses the card; the random forest, XGBoost and feature selection
  run on the CPU. SHAP on TabPFN costs one TabPFN prediction per explained sample, each
  in its own R process
  ([Cost, and how to bound it](../workflow/importance.md#cost-and-how-to-bound-it)).
- **Run times.** Demo: [Quick start](../getting-started/quick-start.md#smaller-and-faster);
  case study, per stage and learner: [What the run cost](results.md#what-the-run-cost);
  both with the cFMD download already cached.
- **Downloads and disk.** A first run downloads 14.3 MB of cFMD files for the whole
  release (metadata and 107 profiles), 5.3 MB for the demo's 18 datasets, plus the
  [TabPFN weights](../getting-started/installation.md#tabpfn-weights). The run folder
  takes 557 MB for the full run and 74 MB for the demo (1 MB = 1,000,000 bytes).
- **Memory.** The demo held up to 11.3 GB on 16 threads; the full run was not measured. Memory
  grows with the number of parallel workers, each a separate R process with its own copy of
  the data. With less memory, lower `execution.num_jobs` (tuning, steps 13–14) or
  `execution.num_threads` (SHAP, step 19); what a killed run or worker prints:
  [Memory, workers and run time](../troubleshooting.md#memory-workers-and-run-time).

## Practicalities

- **Cache.** Both configurations cache under `/work/out/cfmd_cache`, inside the mounted
  volume, and share it: after the demo, a full run downloads only the other 89 profiles
  ([How TabFlux reads it](database.md#how-tabflux-reads-it)). Mount `~/.cache/tabpfn` as
  above to keep the TabPFN weights between runs.
- **Rate limit.** Listing the release is one GitHub API call per taxonomic level (one for
  the shipped configurations, SGB only). Anonymous calls are limited to 60 an hour per
  public IP address, shared by every machine behind it (an institute network, for
  example); downloads from raw.githubusercontent.com do not count. A `GITHUB_TOKEN` raises
  the limit (`-e GITHUB_TOKEN` in the container, `~/.Renviron` on a workstation); a token
  GitHub refuses is retried without it. When the listing fails:
  [How TabFlux reads it](database.md#how-tabflux-reads-it).
- **Without a GPU.** Drop `--gpus all` and set `input.cfmd.datasets` to a few datasets,
  for example the three of
  [Smaller and faster](../getting-started/quick-start.md#smaller-and-faster) (346
  samples). TabPFN runs much slower on the CPU
  ([GPU](../getting-started/installation.md#gpu)).
- **Any other target.** `dataset.target` accepts any metadata column: `category`, `type`,
  `subtype`, `country`, or `fermented`
  ([What a sample carries](database.md#what-a-sample-carries)). Before trusting a grouped
  design, check the "Groups x target" table in the report's Preprocess Data section
  (step 06) and read [Grouping and fold size](../workflow/grouping.md).

## References

1. Blanco-Míguez A, Beghini F, Cumbo F, et al. (2023). Extending and improving
   metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4.
   *Nature Biotechnology* 41(11):1633–1644. <https://doi.org/10.1038/s41587-023-01688-w>
2. Brodersen KH, Ong CS, Stephan KE, Buhmann JM (2010). The balanced accuracy and its
   posterior distribution. *20th International Conference on Pattern Recognition*,
   3121–3124. <https://doi.org/10.1109/ICPR.2010.764>
3. Chawla NV, Bowyer KW, Hall LO, Kegelmeyer WP (2002). SMOTE: synthetic minority
   over-sampling technique. *Journal of Artificial Intelligence Research* 16:321–357.
   <https://doi.org/10.1613/jair.953>
4. Pasolli E, Truong DT, Malik F, Waldron L, Segata N (2016). Machine learning
   meta-analysis of large metagenomic datasets: tools and biological insights. *PLOS
   Computational Biology* 12(7):e1004977. <https://doi.org/10.1371/journal.pcbi.1004977>
5. Varma S, Simon R (2006). Bias in error estimation when using cross-validation for model
   selection. *BMC Bioinformatics* 7:91. <https://doi.org/10.1186/1471-2105-7-91>
6. Wirbel J, Zych K, Essex M, et al. (2021). Microbiome meta-analysis and cross-disease
   comparison enabled by the SIAMCAT machine learning toolbox. *Genome Biology* 22:93.
   <https://doi.org/10.1186/s13059-021-02306-1>
