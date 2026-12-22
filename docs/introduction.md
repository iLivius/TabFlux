# Introduction

**What this page covers.** The scientific background of TabFlux: how sequencing turns a
microbial community into a table of taxon abundances, why a classifier trained on such a
table is easily over-scored, which learners microbiome studies use, and where TabPFN, a
model pre-trained on synthetic tables, fits among them. It ends with what TabFlux takes in
and the licence of the TabPFN weights.

**The problem.** A microbial feature table usually has more taxa than samples, mostly
zeros, and values that depend on sequencing depth and sum to a fixed total
([Gloor et al. 2017](https://doi.org/10.3389/fmicb.2017.02224);
[Busato et al. 2023](https://doi.org/10.1016/j.pbi.2022.102326)). Its samples come in
blocks (studies, sites, sequencing batches), and a classifier can learn the block instead
of the biology: a random split then tests it on blocks it has already seen
([Wirbel et al. 2021](https://doi.org/10.1186/s13059-021-02306-1)). Selecting taxa or
tuning settings on all samples before the split makes the score optimistic a second time
([Ambroise and McLachlan 2002](https://doi.org/10.1073/pnas.102102699);
[Varma and Simon 2006](https://doi.org/10.1186/1471-2105-7-91)).

**How TabFlux handles it.** With a grouping column named, as in every shipped
configuration, each outer fold holds out whole studies, sites or batches, and taxon
selection and tuning are repeated inside every training part (nested evaluation;
[Evaluation design](workflow/evaluation.md)). Every learner gets the same per-sample depth
normalisation, folds, decision rule (how a class is picked from the predicted
probabilities) and metrics. The headline score is balanced accuracy, the mean over classes
of the share of each class's samples predicted correctly, so a large class cannot dominate
it ([What gets reported](workflow/evaluation.md#what-gets-reported)). Tables
[1](#from-a-microbial-community-to-a-feature-table) and [2](#the-evaluation-problem) pair
each property of the data and each source of optimism with TabFlux's answer.

## From a microbial community to a feature table

A gram of surface soil can contain on the order of a billion bacterial cells
([Delmont et al. 2015](https://doi.org/10.3389/fmicb.2015.00358)). A classifier sees none
of those cells or their genomes. Amplicon sequencing and shotgun taxonomic profiling reduce
each sample to a vector of observed features, such as amplicon sequence variants (ASVs: one
exact sequence each) or species-level genome bins (SGBs: the species unit of MetaPhlAn, a
shotgun profiler). The resulting table is often sparse, with many features relative to
the number of samples.

<figure markdown="span">
  ![Schematic: a soil sample with about a billion bacterial cells per gram is sequenced and profiled, giving one row per sample in a samples × features table in which zeros are common.](assets/intro/01-community-to-table.svg){ width="720" loading=lazy }
  <figcaption>Figure 1. From a sample to a row of the feature table. Left: a gram of
  surface soil holds about 10⁹ bacterial cells
  (<a href="https://doi.org/10.3389/fmicb.2015.00358">Delmont et al. 2015</a>). Middle:
  amplicon or shotgun sequencing and taxonomic assignment give one profile per sample.
  Right: the samples × features table a classifier sees, in which zeros are common.
  Schematic; soil is one example of the communities TabFlux accepts.</figcaption>
</figure>

**Table 1.** The properties of a microbial feature table that matter for a classifier,
measured in the two public datasets, and what TabFlux does about each.

| Property | Amplicon demo (genus) | cFMD case study (SGB) | What it does to a classifier | What TabFlux does (setting) |
|---|---|---|---|---|
| More taxa than samples | 906 genera, 144 samples | 7,285 taxa with reads (SGBs plus a few eukaryotes with `EUK` ids; 7,847 in the input), 3,680 samples | some taxa separate the training samples by chance | feature selection inside every outer fold (`preprocessing.selecting`); the amplicon demo's final model keeps 100 of 906 genera ([Filtering and feature selection](workflow/data-preparation.md#filtering-and-feature-selection)) |
| Sequencing depth varies | 359–60,774 reads per sample (169-fold); per-field medians 28,667–43,690 | does not apply | raw counts mix depth with abundance, and depth differs between groups | each count divided by its sample's total, then log10 with a fixed pseudocount of 1e-6; nothing estimated from other samples (`preprocessing.normalization: tss_log`; [Depth normalisation](workflow/data-preparation.md#depth-normalisation)) |
| Values are compositional | shares of each sample's reads | percentages summing to 100 in every sample | a rise in one taxon lowers every other share ([Gloor et al. 2017](https://doi.org/10.3389/fmicb.2017.02224)) | log relative abundance by default; centred log-ratio (CLR: each log abundance minus the sample's mean log abundance) with `tss_clr`; step 07's PCA and t-SNE use CLR |
| Many zeros | common | common | a zero can mean absence or a taxon below detection ([Silverman et al. 2020](https://doi.org/10.1016/j.csbj.2020.09.014)) | the fixed pseudocount before the log; taxa with no reads in the kept samples are dropped, and so are taxa constant within a training part |
| Reads not named at the modelled rank | 0.5–92.6 % of a sample's reads named at genus level; class medians 71.6 % (diseased) and 61.3 % (healthy) | does not apply | a share computed from the named reads alone is inflated in samples with few of them, here unequally between the classes | `preprocessing.relative_to` chooses the total ([Which total](workflow/data-preparation.md#which-total-preprocessingrelative_to)) |

Data: TabFlux 1.7.0 runs, report sections Import Data, Preprocess Data, Normalize
Abundances and, for the 100 selected genera, Feature Selection (steps 05, 06, 08 and 11);
amplicon demo (PRJNA562911, genus; 16S read counts from MetaFlux) and cFMD case study
(cFMD v1.3.2, SGB; percentages, so depth and unnamed reads do not apply).

## The evaluation problem

Machine learning has long been used on human microbiome profiles, including
associations with disease
([Pasolli et al. 2016](https://doi.org/10.1371/journal.pcbi.1004977)), and on
plant-associated and agricultural microbiomes
([Busato et al. 2023](https://doi.org/10.1016/j.pbi.2022.102326);
[Garcés-Ruiz et al. 2026](https://doi.org/10.1016/j.tibtech.2025.12.027)); the curated
Food Metagenomic Data (cFMD) provide profiles of food metagenomes
([Carlino et al. 2024](https://doi.org/10.1016/j.cell.2024.07.039)). In each setting,
samples may come from different studies, sites or sequencing batches (Figure 2).

<figure markdown="span">
  ![Schematic of samples from three studies, A, B and C, split two ways: a random split puts every study in both the training and the test part; a group-aware split tests on a study absent from training, with feature selection and tuning inside the training folds.](assets/intro/02-grouped-evaluation.svg){ width="720" loading=lazy }
  <figcaption>Figure 2. Two ways to split samples from three studies (A, B, C). Top: a
  random split puts every study on both sides, so the score measures performance on new
  samples from known studies. Bottom: a group-aware split tests on a study the model
  never saw, with taxon selection and tuning inside the training folds, so the score
  measures performance on a new study. Grouping does not remove biological or technical confounding between study and
  class. Schematic.</figcaption>
</figure>

**Table 2.** Three ways a cross-validated score can overstate performance on new samples,
and what TabFlux does about each;
[Whalen et al. 2022](https://doi.org/10.1038/s41576-021-00434-9) review these and other
pitfalls of machine learning in genomics.

| What inflates the score | What happens | What TabFlux does (setting) | Literature |
|---|---|---|---|
| Samples of one study, site or batch on both sides of a split | the model is partly scored on recognising that group's protocol, depth and sampling | whole groups held out in the outer and the inner folds once `dataset.group` names the grouping column (every shipped configuration) | [Wirbel et al. 2021](https://doi.org/10.1186/s13059-021-02306-1); [Roberts et al. 2017](https://doi.org/10.1111/ecog.02881) |
| Taxa selected or settings tuned on all samples before the split | the held-out samples helped choose the model that is then scored on them | selection and tuning repeated inside every outer fold, on its training part only (`evaluation.nested: true`, the default) | [Ambroise and McLachlan 2002](https://doi.org/10.1073/pnas.102102699); [Varma and Simon 2006](https://doi.org/10.1186/1471-2105-7-91) |
| Unbalanced classes scored by accuracy | naming the largest class for every sample scores well: "dairy" for all 3,680 cFMD samples gives accuracy 0.670 | balanced accuracy as the headline score, and by default a decision rule that does not favour the largest class (`evaluation.prior_correction: true`) | [Brodersen et al. 2010](https://doi.org/10.1109/ICPR.2010.764) |

The 0.670 is plain accuracy (0 to 1, higher is better): 2,467 of the 3,680 case-study
samples are dairy. Plain accuracy's no-skill level is the share of the largest class;
balanced accuracy's chance level is 1 / number of classes, 1/7 = 0.143 here.
[What gets reported](workflow/evaluation.md#what-gets-reported) defines balanced accuracy
and shows how far a grouped estimate moves with the held-out field across the amplicon
demo's nine fields.

## Learners in use

While preparing a review of machine learning for designing low-risk microbial consortia
pesticides ([Garcés-Ruiz et al. 2026](https://doi.org/10.1016/j.tibtech.2025.12.027)), its
authors tallied 74 method mentions in about 60 agricultural and environmental microbiome
articles published in 2020–2025 (Figure 3). The random forest
([Breiman 2001](https://doi.org/10.1023/A:1010933404324)) was the most frequent single
method (20 of 74 mentions); random forest and XGBoost together made 24 of 74, and neural
networks, convolutional ones included, 18 of 74.

<figure markdown="span">
  ![Bar chart of 74 method mentions in about 60 articles: random forest 20, neural network 15, SVM 13, logistic regression 11, XGBoost 4, LASSO or elastic net 4, kNN 3, convolutional neural network 3, linear discriminant analysis 1.](assets/intro/03-method-mentions.svg){ width="720" loading=lazy }
  <figcaption>Figure 3. Methods mentioned in about 60 agricultural and environmental
  microbiome articles published 2020–2025, tallied while preparing the review by
  <a href="https://doi.org/10.1016/j.tibtech.2025.12.027">Garcés-Ruiz et al. 2026</a>.
  Bar length: share of the 74 mentions; counts in parentheses. An article can mention
  several methods. Teal: tree-based; blue: neural networks; grey: other
  methods.</figcaption>
</figure>

## Where TabPFN fits

TabPFN is a different type of learner. The version described by
[Hollmann et al. 2025](https://doi.org/10.1038/s41586-024-08328-6) was trained on
synthetic tabular prediction tasks and uses a transformer to condition on labelled
examples at inference. Prior Labs released TabPFN-3.5 in 2026
([Jäger et al. 2026](https://doi.org/10.48550/arXiv.2609.17895)); its model card states
that it is trained purely on synthetic tabular tasks and predicts in a forward pass (one
run of the network over the table)
([Prior Labs 2026](https://huggingface.co/Prior-Labs/tabpfn_3_5)). TabFlux averages eight
such passes per prediction, the number stored in the checkpoint (four, with a softmax
temperature of 0.9, under v2.5). TabPFN-3.5 is the default checkpoint; v2.5 is selectable
through `runtime.tabpfn.model_version`
([TabPFN weights](getting-started/installation.md#tabpfn-weights)). Its performance on
microbial profiles has to be established on the same held-out groups, and with the same
metrics, as the other learners in a run.

**Table 3.** How TabPFN differs from the six learners TabFlux tunes.

| Aspect | `ranger`, `xgboost`, `glmnet`, `svm`, `kknn`, `mlp` | TabPFN |
|---|---|---|
| Learned from your training samples | the model's parameters (trees, coefficients, weights); kknn learns none and compares each new sample with the stored training samples | nothing: the pre-trained weights stay fixed; the training samples are passed in as context with the samples to classify |
| Prior knowledge | none beyond the model family | pre-trained on synthetic tabular tasks |
| Hyperparameters (settings chosen before fitting, such as the number of trees) | searched on the inner folds | one fixed setting per TabPFN generation, fitted once on the training rows only to check that it runs; tuned on the inner folds only when `preprocessing.filtering` or `preprocessing.smote` adds settings to tune ([Tuning](workflow/learners.md#tuning)) |
| Hardware | CPU | a GPU when visible, otherwise the CPU, much slower ([GPU](getting-started/installation.md#gpu)) |
| In a nested evaluation | tuned again in every outer fold | called again in every outer fold, with that fold's training samples as context |
| Size limits | none built in | TabPFN's own size checks (TabPFN-3.5: 1,000,000 rows, 20,000 features) are switched off by TabFlux, so a larger table runs instead of stopping; the class limit (160 for TabPFN-3.5, 10 for v2.5) still applies |

## What TabFlux does

**TabFlux is an R/mlr3 workflow for classification from existing microbial community
tables** ([Lang et al. 2019](https://doi.org/10.21105/joss.01903)). It starts from
profiles rather than raw reads: a feature table (read counts, or relative abundances such
as MetaPhlAn profiles) with a taxonomy table and sample metadata, or the single ASV table
that MetaFlux writes, with its metadata ([Your own data](getting-started/your-data.md)).
One YAML configuration names the outcome and, where it applies, the study, site or batch
to keep together. The seven learners are TabPFN, random forest, XGBoost, glmnet
(penalised regression), kknn (k-nearest neighbours), SVM (support vector machine) and MLP
(multilayer perceptron); MLP cannot share a run with TabPFN
([Learners and tuning](workflow/learners.md)). A run, drawn stage by stage on the home page
([What a run does](index.md#what-a-run-does)), writes an HTML report and machine-readable
results ([Output files](reference/output.md)).

The two datasets of Table 1 run without data of your own: the amplicon demo, 16S profiles
of field pea roots and rhizosphere from nine fields
([Hossain et al. 2021](https://doi.org/10.1007/s11104-020-04779-8);
[The amplicon demo](getting-started/quick-start.md#the-amplicon-demo)), and the cFMD case
study, food metagenomes in seven categories
([Carlino et al. 2024](https://doi.org/10.1016/j.cell.2024.07.039);
[Case study: cFMD](cfmd/index.md)), with a smaller cFMD demo for a first run
([Quick start](getting-started/quick-start.md)).

!!! note "Model licence"

    TabFlux and the `tabpfn` Python package it calls are Apache-2.0. The TabPFN-3.5
    weights are not: they download after a one-time licence acceptance and are licensed
    for testing, evaluation and non-commercial research, their outputs (predictions,
    probabilities, explanations) included
    ([Prior Labs 2026](https://huggingface.co/Prior-Labs/tabpfn_3_5/blob/main/LICENSE)).
    Excluded uses: [Licensing](about/licensing.md).

## References

1. Ambroise C, McLachlan GJ (2002). Selection bias in gene extraction on the basis of
   microarray gene-expression data. *PNAS* 99(10):6562–6566.
   <https://doi.org/10.1073/pnas.102102699>
2. Breiman L (2001). Random forests. *Machine Learning* 45:5–32.
   <https://doi.org/10.1023/A:1010933404324>
3. Brodersen KH, Ong CS, Stephan KE, Buhmann JM (2010). The balanced accuracy and its
   posterior distribution. *20th International Conference on Pattern Recognition*,
   3121–3124. <https://doi.org/10.1109/ICPR.2010.764>
4. Busato S, et al. (2023). Compositionality, sparsity, spurious heterogeneity, and other
   data-driven challenges for machine learning algorithms within plant microbiome
   studies. *Current Opinion in Plant Biology* 71:102326.
   <https://doi.org/10.1016/j.pbi.2022.102326>
5. Carlino N, Blanco-Míguez A, Punčochář M, et al. (2024). Unexplored microbial diversity
   from 2,500 food metagenomes and links with the human microbiome. *Cell*
   187(20):5775–5795. <https://doi.org/10.1016/j.cell.2024.07.039>
6. Delmont TO, et al. (2015). Reconstructing rare soil microbial genomes using in situ
   enrichments and metagenomics. *Frontiers in Microbiology* 6:358.
   <https://doi.org/10.3389/fmicb.2015.00358>
7. Garcés-Ruiz M, Guijarro Díaz-Otero B, Antonielli L, et al. (2026). Machine learning for
   designing low-risk microbial consortia pesticides. *Trends in Biotechnology*
   44(9):2596–2610. <https://doi.org/10.1016/j.tibtech.2025.12.027>
8. Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ (2017). Microbiome datasets are
   compositional: and this is not optional. *Frontiers in Microbiology* 8:2224.
   <https://doi.org/10.3389/fmicb.2017.02224>
9. Hollmann N, Müller S, Purucker L, Krishnakumar A, Körfer M, Hoo SB, Schirrmeister RT,
   Hutter F (2025). Accurate predictions on small data with a tabular foundation model.
   *Nature* 637:319–326. <https://doi.org/10.1038/s41586-024-08328-6>
10. Hossain Z, Hubbard M, Gan Y, Bainard LD (2021). Root rot alters the root-associated
    microbiome of field pea in commercial crop production systems. *Plant and Soil*
    460:593–607. <https://doi.org/10.1007/s11104-020-04779-8>
11. Jäger B, et al. (2026). TabPFN-3.5: technical report. arXiv:2609.17895.
    <https://doi.org/10.48550/arXiv.2609.17895>
12. Lang M, Binder M, Richter J, et al. (2019). mlr3: a modern object-oriented machine
    learning framework in R. *Journal of Open Source Software* 4(44):1903.
    <https://doi.org/10.21105/joss.01903>
13. Pasolli E, Truong DT, Malik F, Waldron L, Segata N (2016). Machine learning
    meta-analysis of large metagenomic datasets: tools and biological insights. *PLOS
    Computational Biology* 12(7):e1004977. <https://doi.org/10.1371/journal.pcbi.1004977>
14. Prior Labs (2026). TabPFN-3.5 model card <https://huggingface.co/Prior-Labs/tabpfn_3_5>
    and TabPFN-3.5 License v1.0
    <https://huggingface.co/Prior-Labs/tabpfn_3_5/blob/main/LICENSE>, accessed
    12 December 2026.
15. Roberts DR, Bahn V, Ciuti S, et al. (2017). Cross-validation strategies for data with
    temporal, spatial, hierarchical, or phylogenetic structure. *Ecography* 40(8):913–929.
    <https://doi.org/10.1111/ecog.02881>
16. Silverman JD, Roche K, Mukherjee S, David LA (2020). Naught all zeros in sequence
    count data are the same. *Computational and Structural Biotechnology Journal*
    18:2789–2798. <https://doi.org/10.1016/j.csbj.2020.09.014>
17. Varma S, Simon R (2006). Bias in error estimation when using cross-validation for model
    selection. *BMC Bioinformatics* 7:91. <https://doi.org/10.1186/1471-2105-7-91>
18. Whalen S, Schreiber J, Noble WS, Pollard KS (2022). Navigating the pitfalls of applying
    machine learning in genomics. *Nature Reviews Genetics* 23:169–181.
    <https://doi.org/10.1038/s41576-021-00434-9>
19. Wirbel J, et al. (2021). Microbiome meta-analysis and cross-disease comparison enabled
    by the SIAMCAT machine learning toolbox. *Genome Biology* 22:93.
    <https://doi.org/10.1186/s13059-021-02306-1>
