# Overview

<p align="center"><img src="assets/logo.svg" alt="TabFlux" width="560"></p>

TabFlux is an R workflow, built on [mlr3](https://mlr3.mlr-org.com)
([Lang et al. 2019](https://doi.org/10.21105/joss.01903)), that turns a taxon table from
amplicon or shotgun profiling (read counts or relative abundances per sample) into a
classifier and into an *honest estimate of what that classifier is worth on data it has
never seen*. Such estimates are easily inflated: by samples of one study, site or field on
both sides of a split, where a model can recognise the group rather than the biology
([Roberts et al. 2017](https://doi.org/10.1111/ecog.02881);
[Wirbel et al. 2021](https://doi.org/10.1186/s13059-021-02306-1)), and by taxa or settings
chosen on all samples, the test samples included
([Ambroise and McLachlan 2002](https://doi.org/10.1073/pnas.102102699);
[Varma and Simon 2006](https://doi.org/10.1186/1471-2105-7-91)). TabFlux holds out whole
groups in every split once a grouping column is named, repeats feature selection and
tuning inside each outer fold, scores every learner on the same folds and explains the
best learner's final model with SHAP values ([What a run does](#what-a-run-does)). One
plain-text configuration file drives the run, and a container image pins every R and
Python package ([Installation](getting-started/installation.md)). This site documents
TabFlux 1.7.0, developed and shown on public data (the amplicon demo and cFMD); start
with [Where to go next](#where-to-go-next).

!!! abstract "Terms used on this page"

    | Term | Meaning |
    |---|---|
    | **ASV** | amplicon sequence variant: one exact sequence |
    | **SGB** | species-level genome bin: the species unit MetaPhlAn 4 reports for shotgun data |
    | **Outer fold** | one split of the estimate: the model is built on the training part, scored on the held-out test part |
    | **Nested** | feature selection and tuning repeated inside each outer fold, on its training part only |
    | **Learner** | one modelling method as TabFlux runs it, for example the random forest (`ranger`) or TabPFN (`tabpfn`) |
    | **Balanced accuracy** | the mean over classes of the share of each class's samples predicted correctly; chance level 1 / number of classes; higher is better ([What gets reported](workflow/evaluation.md#what-gets-reported)) |
    | **SHAP value** | the contribution of one taxon to one class's predicted probability, for one sample |

## What a run does

<figure markdown="span">
  [![Metro map of a TabFlux run. Your tables or a cFMD release go through a shared preparation, then split into two paths: the estimate, repeated in every outer fold, and the final model, fitted once on all training data. The final model predicts the test sets and is explained with SHAP; both paths end in the report, and the whole run is repeated for each taxonomic level.](assets/tabflux_metro.svg#only-light)](assets/tabflux_metro.svg)
  [![Metro map of a TabFlux run. Your tables or a cFMD release go through a shared preparation, then split into two paths: the estimate, repeated in every outer fold, and the final model, fitted once on all training data. The final model predicts the test sets and is explained with SHAP; both paths end in the report, and the whole run is repeated for each taxonomic level.](assets/tabflux_metro_dark.svg#only-dark)](assets/tabflux_metro_dark.svg)
  <figcaption>Figure 1. One TabFlux run, for one taxonomic level, as a metro map:
  stations are steps, lines are paths, and the map's legend names the lines and markers.
  Solid green: the estimate, repeated in every outer fold with feature selection and
  tuning inside the fold. Solid violet: each learner's final model, fitted once on all
  training samples. Dashed green: Platt calibration, binary targets only; dashed violet:
  test sets, when configured. Schematic, TabFlux 1.7.0. Select the map to open it at full
  size.</figcaption>
</figure>

Repeating selection and tuning in every fold is what the honest estimate costs
([Evaluation design](workflow/evaluation.md)).

**Table 1.** What happens in each numbered region of the map (Figure 1), and where it is
explained.

| Region | What happens there | Read more |
|---|---|---|
| 1 Input | your input files, or a cFMD release downloaded once and rewritten into the three-file input layout | [Your own data](getting-started/your-data.md), [The database](cfmd/database.md) |
| 2 Prepare | counts summed to the taxonomic level (or kept per ASV or SGB); small classes dropped, then the taxa left without reads; PCA and t-SNE of the samples; depth normalised per sample; an internal test set reserved if `evaluation.test_split` asks; outer folds drawn | [From table to features](workflow/data-preparation.md) |
| 3 Estimate · every outer fold | on the training part: features selected, classes balanced (if on), each learner tuned; then the test part scored, whole groups when `dataset.group` is set; nested by default (`evaluation.nested`) | [Evaluation design](workflow/evaluation.md), [Learners and tuning](workflow/learners.md) |
| 4 Estimate · across folds | fold scores and their mean (the headline); pooled out-of-fold scores; best learner by balanced accuracy, ties broken by log-loss; binary targets: Platt calibration fitted on its out-of-fold probabilities (`preprocessing.calibration`) | [What gets reported](workflow/evaluation.md#what-gets-reported) |
| 5 Final model · once | the same selection, balancing and tuning on all training samples; each learner's final model saved as `.rds` | [Learners and tuning](workflow/learners.md) |
| 6 Predict & explain | internal test set, if any, predicted and scored; external test set aligned to the training taxa and normalised, with Platt correction of the best learner's predictions; SHAP values (or permutation importance) for the best learner's final model | [The external test set](getting-started/your-data.md#the-external-test-set), [Explaining a model](workflow/importance.md) |
| 7 Report | one HTML report and one run folder (metric tables, saved models, figures) per taxonomic level | [Output files](reference/output.md) |
| 8 Across levels | the run repeated for each taxonomic level the configuration lists; the levels' tables stacked in one extra folder | [The multi-level folder](reference/output.md#the-multi-level-folder) |

The step files behind each region: [The pipeline at a glance](workflow/structure.md#the-pipeline-at-a-glance).

## Learners

TabFlux offers seven learners ([Learners and tuning](workflow/learners.md)). Every
shipped configuration picks the two below; the cFMD case study adds XGBoost.

**Random forest** (`ranger`; [Breiman 2001](https://doi.org/10.1023/A:1010933404324)):
the method mentioned most often in a survey of agricultural and environmental microbiome
articles ([Learners in use](introduction.md#learners-in-use)).

**TabPFN** ([Hollmann et al. 2025](https://doi.org/10.1038/s41586-024-08328-6);
[Jäger et al. 2026](https://doi.org/10.48550/arXiv.2609.17895)): a transformer
pre-trained on synthetic tables. It predicts from the training samples passed in as
context, without fitting its weights to them
([Where TabPFN fits](introduction.md#where-tabpfn-fits)). TabFlux uses the TabPFN-3.5
weights by default; their licence allows testing, evaluation and non-commercial research,
and covers their outputs ([Licensing](about/licensing.md)).

In the cFMD case study (cFMD v1.3.2, SGB), TabFlux 1.7.0, with one decision rule for
every learner ([Which category is predicted](workflow/evaluation.md#which-category-is-predicted)),
mean balanced accuracy over the five outer folds is 0.705 ± 0.129 for TabPFN,
0.681 ± 0.146 for XGBoost and 0.657 ± 0.138 for the random forest (mean ± SD over the
folds; chance 1/7 = 0.143). The three means lie at most 0.049 apart, less than the
fold-to-fold SD. TabPFN is ahead of the random forest in all five folds and of XGBoost
in three; five folds are too few for a formal test, so no overall ranking is claimed
([Comparing learners](cfmd/comparison.md)).

## Where to go next

**Table 2.** The pages to read next, in the order a new user needs them.

| Page | What it answers |
|---|---|
| [Introduction](introduction.md) | the microbial feature table, why classifiers trained on one are easily over-scored, where TabPFN fits |
| [Rationale](rationale.md) | why TabFlux is built this way, decision by decision |
| [Installation](getting-started/installation.md) | the container image, or conda; the TabPFN weights |
| [Quick start](getting-started/quick-start.md) | one command on public data: the cFMD demo (image default) or the amplicon demo (16S, field pea root rot) |
| [Your own data](getting-started/your-data.md) | the input files and the settings that matter; metagenomic profiles are at demo stage in 1.7.0 |
| [Evaluation design](workflow/evaluation.md) | how the reported score is made and what it means |
| [Case study: cFMD](cfmd/index.md) | 3,680 public food metagenomes from 57 datasets, seven food categories |
| [What's new in 1.7.0](about/whats-new.md) | coming from 1.6.0: what changed and what to change |

TabFlux belongs to the [BioFlux](https://github.com/stars/iLivius/lists/bioflux) family of
workflows, next to [BacFlux](https://github.com/iLivius/BacFlux) and
[MetaFlux](https://github.com/iLivius/MetaFlux), which made the amplicon demo's table.

## References

1. Ambroise C, McLachlan GJ (2002). Selection bias in gene extraction on the basis of
   microarray gene-expression data. *PNAS* 99(10):6562–6566.
   <https://doi.org/10.1073/pnas.102102699>
2. Breiman L (2001). Random forests. *Machine Learning* 45:5–32.
   <https://doi.org/10.1023/A:1010933404324>
3. Hollmann N, Müller S, Purucker L, et al. (2025). Accurate predictions on small data
   with a tabular foundation model. *Nature* 637:319–326.
   <https://doi.org/10.1038/s41586-024-08328-6>
4. Jäger B, et al. (2026). TabPFN-3.5: technical report. arXiv:2609.17895.
   <https://doi.org/10.48550/arXiv.2609.17895>
5. Lang M, Binder M, Richter J, et al. (2019). mlr3: a modern object-oriented machine
   learning framework in R. *Journal of Open Source Software* 4(44):1903.
   <https://doi.org/10.21105/joss.01903>
6. Roberts DR, Bahn V, Ciuti S, et al. (2017). Cross-validation strategies for data with
   temporal, spatial, hierarchical, or phylogenetic structure. *Ecography* 40(8):913–929.
   <https://doi.org/10.1111/ecog.02881>
7. Varma S, Simon R (2006). Bias in error estimation when using cross-validation for model
   selection. *BMC Bioinformatics* 7:91. <https://doi.org/10.1186/1471-2105-7-91>
8. Wirbel J, Zych K, Essex M, et al. (2021). Microbiome meta-analysis and cross-disease
   comparison enabled by the SIAMCAT machine learning toolbox. *Genome Biology* 22:93.
   <https://doi.org/10.1186/s13059-021-02306-1>
