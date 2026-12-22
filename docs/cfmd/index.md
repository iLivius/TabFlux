# Case study: cFMD

**What this page covers.** TabFlux's public worked example: food
metagenomes from the curated Food Metagenomic Data (cFMD v1.3.2;
[Carlino et al. 2024](https://doi.org/10.1016/j.cell.2024.07.039)), profiled by
MetaPhlAn 4 as relative abundances of species-level genome bins (SGBs), its
species unit ([Blanco-Míguez et al. 2023](https://doi.org/10.1038/s41587-023-01688-w)).
The question: which of seven food categories a sample came from.

**The problem.** cFMD pools independent studies, and the food category nearly coincides
with the study: 46 of the 57 datasets analysed hold a single category
([The database](database.md#how-the-categories-are-distributed)). A model scored on
studies it was trained on can recognise the study instead of the food and overstate how
it does on a new study
([Wirbel et al. 2021](https://doi.org/10.1186/s13059-021-02306-1)). Dairy is 2,467 of
the 3,680 samples: always answering "dairy" is right 67 % of the time.

**How TabFlux handles it.** [Five outer folds](#the-case-study-at-a-glance) hold out whole
datasets; feature selection and tuning are repeated inside each fold on its training part
only ([Ambroise and McLachlan 2002](https://doi.org/10.1073/pnas.102102699);
[Varma and Simon 2006](https://doi.org/10.1186/1471-2105-7-91)). The score is balanced
accuracy, the categories' recalls averaged
([Brodersen et al. 2010](https://doi.org/10.1109/ICPR.2010.764)). One frequency-corrected
[decision rule](../workflow/evaluation.md#which-category-is-predicted), not resampling,
handles the imbalance. Result: [What the run finds](#what-the-run-finds).

<figure markdown="span">
  ![t-SNE map of 3,624 cFMD samples coloured by food category: dairy fills the right half, fermented_beverages an island at the top left, four smaller categories form partly overlapping islands on the left.](../assets/figures/cfmd_category_tsne.png){ width="720" loading=lazy }
  <figcaption markdown="span">Figure 1. t-SNE map of 3,624 of the 3,680 samples,
  coloured by food category: similar profiles lie close together; axes, island sizes and
  distances between islands carry no meaning ([Wattenberg et al. 2016](https://doi.org/10.23915/distill.00002)).
  Input: the taxa in at least 5 % of the samples, zeros replaced, centred log-ratio (CLR);
  the 56 samples without reads in them are not plotted, but are modelled.
  cFMD case study (cFMD v1.3.2, SGB), TabFlux 1.7.0. An island can be a study as much as
  a food: 375 of the 422 fermented_beverages samples come from one dataset.</figcaption>
</figure>

## The case study at a glance

**Table 1.** The settings of `config_cfmd_category.yaml`, shipped in the image, and what
they give on cFMD v1.3.2.

| aspect | in this case study | explained in |
|---|---|---|
| data | cFMD v1.3.2 (`input.cfmd.ref`), cached after the first download; 3,680 samples in 57 datasets: datasets of at least 10 samples (`input.cfmd.min_samples_per_dataset`), categories of at least 50 (`preprocessing.min_samples_per_class`) | [The database](database.md#how-tabflux-reads-it) |
| features | 7,285 taxa, not aggregated (`dataset.tax_level: SGB`); log-transformed relative abundances (`preprocessing.normalization: tss_log`) | [The database](database.md#what-a-sample-carries) |
| classes | 7 food categories (`dataset.target: category`) | [The database](database.md#how-the-categories-are-distributed) |
| groups | 57 datasets of 10 to 375 samples (`dataset.group: dataset`) | [Grouping and fold size](../workflow/grouping.md) |
| outer folds | 5, each holding out whole datasets (`evaluation.outer: cv`) | [Running it](running.md#the-full-run) |
| nested | selection and tuning inside every outer fold (`evaluation.nested: true`); settings ranked on 5 inner folds of whole datasets (`evaluation.inner: auto`, `inner_folds: 5`) | [Evaluation design](../workflow/evaluation.md#3-nested-or-not) |
| learners | TabPFN-3.5, random forest, XGBoost (`methods.pick`); cheaper tuning schedules (`preprocessing.fast_tuning: true`) | [Comparing learners](comparison.md) |
| class imbalance | no resampling (`preprocessing.smote: none`), no calibration (`preprocessing.calibration: none`), default decision rule (`evaluation.prior_correction: true`) | [Which category is predicted](../workflow/evaluation.md#which-category-is-predicted) |
| explanation | SHAP values (how far each taxon moves each category's probability) of the best learner's final model (TabPFN) on 100 training samples (`importance.tabpfn_shap_max_rows`) | [Results](results.md#which-taxa) |

<figure markdown="span">
  ![Bar chart of samples per food category; the tallest bar is dairy (2,467), the shortest fermented_grains (75).](../assets/figures/cfmd_category_class_distribution.png){ width="720" loading=lazy }
  <figcaption markdown="span">Figure 2. Samples per food category after the filters
  (3,680 samples, 57 datasets); bar labels give the counts. cFMD case study (cFMD v1.3.2, SGB),
  TabFlux 1.7.0. Dairy outnumbers fermented_grains 32.9 : 1, the reason the score is
  balanced accuracy
  ([What gets reported](../workflow/evaluation.md#what-gets-reported)).</figcaption>
</figure>

## What the run finds

Means ± SD over five outer folds; 0 to 1, higher is better. cFMD case
study (cFMD v1.3.2, SGB), TabFlux 1.7.0.

- **No overall ranking.** Balanced accuracy: TabPFN 0.705 ± 0.129, XGBoost
  0.681 ± 0.146, random forest 0.657 ± 0.138. TabPFN is ahead of the random forest in all
  five folds (+0.049 on average) and of XGBoost in three; five folds are too few for a
  formal test ([Comparing learners](comparison.md)).
- **Two references.** A uniform random guess scores 1/7 = 0.143. Always answering "dairy"
  scores 0.203 balanced accuracy (0.640 accuracy): a fold averages only the four to six
  categories its test part holds.
- **Where it fails.** `fermented_grains` (75 samples, 3 datasets) has the lowest pooled
  recall for all three learners: 0.213 (random forest) to 0.533 (TabPFN)
  ([Per category](results.md#per-category)). Which datasets share a test fold moves the
  score more than which learner is used ([Per fold](results.md#per-fold)).
- **Which taxa.** SHAP on the final TabPFN model ranks *Streptococcus thermophilus* and
  *Lactococcus lactis* first (more of either raises the probability of dairy), then
  *Latilactobacillus sakei*, which raises that of fermented meat
  ([Which taxa](results.md#which-taxa)).

## The four pages

**Table 2.** What the four case-study pages hold.

| page | what it holds |
|---|---|
| [The database](database.md) | sample columns, categories by dataset, releases, the module's filters |
| [Running it](running.md) | both configurations and commands, why five grouped folds, machine needs, cache, rate limit |
| [Results](results.md) | scores, recall per category and per fold, SHAP, run time, reproducing the run |
| [Comparing learners](comparison.md) | the two decision rules, paired per-fold differences, XGBoost's chosen settings |

!!! note "The image's default: a smaller demo"

    `config_cfmd_demo.yaml`: 891 samples, 18 datasets, four categories. Its scores are not
    results ([The quick demo](running.md#the-quick-demo)).

## References

1. Ambroise C, McLachlan GJ (2002). Selection bias in gene extraction on the basis of
   microarray gene-expression data. *PNAS* 99(10):6562–6566.
   <https://doi.org/10.1073/pnas.102102699>
2. Blanco-Míguez A, Beghini F, Cumbo F, et al. (2023). Extending and improving
   metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4.
   *Nature Biotechnology* 41(11):1633–1644. <https://doi.org/10.1038/s41587-023-01688-w>
3. Brodersen KH, Ong CS, Stephan KE, Buhmann JM (2010). The balanced accuracy and its
   posterior distribution. *20th International Conference on Pattern Recognition*,
   3121–3124. <https://doi.org/10.1109/ICPR.2010.764>
4. Carlino N, Blanco-Míguez A, Punčochář M, et al. (2024). Unexplored microbial diversity
   from 2,500 food metagenomes and links with the human microbiome. *Cell*
   187(20):5775–5795. <https://doi.org/10.1016/j.cell.2024.07.039>
5. Varma S, Simon R (2006). Bias in error estimation when using cross-validation for model
   selection. *BMC Bioinformatics* 7:91. <https://doi.org/10.1186/1471-2105-7-91>
6. Wattenberg M, Viégas F, Johnson I (2016). How to use t-SNE effectively. *Distill*
   1(10). <https://doi.org/10.23915/distill.00002>
7. Wirbel J, Zych K, Essex M, et al. (2021). Microbiome meta-analysis and cross-disease
   comparison enabled by the SIAMCAT machine learning toolbox. *Genome Biology* 22:93.
   <https://doi.org/10.1186/s13059-021-02306-1>
